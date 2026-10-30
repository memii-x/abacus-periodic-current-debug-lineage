#include "all_k_candidate_density_jet.h"

#include "source_base/parallel_reduce.h"
#include "source_base/matrix.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_tools.h"
#include "source_cell/unitcell.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Blocks = std::vector<std::vector<std::complex<double>>>;

void require_world(const bool valid, const char* message)
{
    int failed = valid ? 0 : 1;
    Parallel_Reduce::reduce_max(failed);
    if (failed != 0) { throw std::invalid_argument(message); }
}

bool valid_blocks(const Blocks& values, const std::size_t nk, const long long count)
{
    if (count <= 0 || values.size() != nk) { return false; }
    for (const auto& block : values)
    {
        if (block.size() != static_cast<std::size_t>(count)) { return false; }
        for (const auto value : block)
        {
            if (!std::isfinite(value.real()) || !std::isfinite(value.imag())) { return false; }
        }
    }
    return true;
}

double maximum_component(const Blocks& values, const ModuleBase::matrix& wg,
                         const std::vector<int>& global_bands, const int nrow)
{
    double maximum = 0.0;
    for (std::size_t k = 0; k < values.size(); ++k)
    {
        for (std::size_t band = 0; band < global_bands.size(); ++band)
        {
            if (wg(k, global_bands[band]) == 0.0) { continue; }
            for (int row = 0; row < nrow; ++row)
            {
                const auto value = values[k][band * nrow + row];
                maximum = std::max(maximum, std::abs(value.real()));
                maximum = std::max(maximum, std::abs(value.imag()));
            }
        }
    }
    Parallel_Reduce::reduce_max(maximum);
    return maximum;
}

bool normal_product(const double a, const double b, const double c)
{
    int ea = 0;
    int eb = 0;
    int ec = 0;
    int adjustment = 0;
    const double ma = std::frexp(a, &ea);
    const double mb = std::frexp(b, &eb);
    const double mc = std::frexp(c, &ec);
    const double product = ma * mb * mc;
    (void)std::frexp(product, &adjustment);
    const int exponent = ea + eb + ec + adjustment;
    return exponent >= std::numeric_limits<double>::min_exponent
        && exponent <= std::numeric_limits<double>::max_exponent;
}

bool conditioned_probe_valid(const Blocks& probe, const ModuleBase::matrix& wg,
                             const std::vector<int>& global_bands, const int nrow)
{
    for (std::size_t k = 0; k < probe.size(); ++k)
    {
        for (std::size_t band = 0; band < global_bands.size(); ++band)
        {
            const double weight = wg(k, global_bands[band]);
            if (weight == 0.0) { continue; }
            double minimum = std::numeric_limits<double>::max();
            double maximum = 0.0;
            for (int row = 0; row < nrow; ++row)
            {
                const auto value = probe[k][band * nrow + row];
                const double components[] = {std::abs(value.real()), std::abs(value.imag())};
                for (const double component : components)
                {
                    if (!std::isfinite(component)) { return false; }
                    if (component != 0.0)
                    {
                        minimum = std::min(minimum, component);
                        maximum = std::max(maximum, component);
                    }
                }
            }
            if (maximum == 0.0) { continue; }
            if (!normal_product(weight, minimum, 1.0) || !normal_product(weight, minimum, minimum)
                || !normal_product(weight, maximum, 1.0) || !normal_product(weight, maximum, maximum))
            {
                return false;
            }
        }
    }
    return true;
}

double local_linf(const std::vector<double>& values)
{
    double maximum = 0.0;
    for (const double value : values) { maximum = std::max(maximum, std::abs(value)); }
    return maximum;
}

bool finite_values(const std::vector<double>& values)
{
    for (const double value : values) { if (!std::isfinite(value)) { return false; } }
    return true;
}

// Restore diff*a*b/2 without forming a*b. This handles a representable product
// even if a*b alone over/underflows. Reject nonzero results lost to underflow.
bool restore_cross(const double diff, const double a, const double b, double& result)
{
    if (diff == 0.0) { result = 0.0; return true; }
    if (!std::isfinite(diff)) { return false; }
    int exponent_diff = 0;
    int exponent_a = 0;
    int exponent_b = 0;
    const double mantissa_diff = std::frexp(diff, &exponent_diff);
    const double mantissa_a = std::frexp(a, &exponent_a);
    const double mantissa_b = std::frexp(b, &exponent_b);
    const double mantissa = mantissa_diff * mantissa_a * mantissa_b;
    const int exponent = exponent_diff + exponent_a + exponent_b - 1;
    result = std::ldexp(mantissa, exponent);
    return std::isfinite(result) && result != 0.0;
}
}

AllKCandidateDensityJet build_all_k_candidate_density_jet(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const Blocks& c0, const Blocks& c1, const Blocks& c2,
    const bool metric_is_fixed, const ModuleBase::Vector3<double>& a_ha,
    const CandidateDensityPolicy policy, const double target_nelec)
{
    const std::size_t nk = kvec_d.size();
    const long long local_count = static_cast<long long>(layout.nrow) * layout.ncol_bands;
    bool valid = nk > 0 && valid_blocks(c0, nk, local_count) && valid_blocks(c1, nk, local_count)
        && valid_blocks(c2, nk, local_count) && std::isfinite(target_nelec) && target_nelec > 0.0
        && (policy == CandidateDensityPolicy::UnnormalizedCandidate || policy == CandidateDensityPolicy::LegacyNormalized)
        && (policy != CandidateDensityPolicy::LegacyNormalized || target_nelec > 0.1);
    require_world(valid, "Invalid all-k density-jet C0/C1/C2 or normalization policy");
    int policy_min = static_cast<int>(policy);
    int policy_max = policy_min;
    double target_min = target_nelec;
    double target_max = target_nelec;
    Parallel_Reduce::reduce_min(policy_min);
    Parallel_Reduce::reduce_max(policy_max);
    Parallel_Reduce::reduce_min(target_min);
    Parallel_Reduce::reduce_max(target_max);
    const bool same_policy = policy_min == policy_max && target_min == target_max;
    require_world(same_policy, "All-k density-jet normalization metadata differs across WORLD");
    const CandidateDensityPolicy raw_policy = CandidateDensityPolicy::UnnormalizedCandidate;
    const auto evaluate = [&](const Blocks& coefficients) {
        return build_all_k_candidate_density(input, cell, reference_charge, reference_hr, grid, layout,
            kvec_d, wg, coefficients, metric_is_fixed, a_ha, raw_policy, target_nelec);
    };
    AllKCandidateDensityJet result;
    // This production call verifies all k/wg/descriptor/frame metadata before
    // distributed work. All three derivative groups have already been checked.
    result.base = evaluate(c0);
    ++result.raw_evaluations;
    result.raw_integrals[0] = result.base.raw_electron_count;
    if (policy == CandidateDensityPolicy::LegacyNormalized)
    {
        const bool valid_integral = result.raw_integrals[0] > 0.1;
        require_world(valid_integral, "Legacy density jet requires base integral >0.1");
    }
    const int nrxx = result.base.charge->nrxx;
    result.rho1.assign(nrxx, 0.0);
    result.rho2.assign(nrxx, 0.0);
    std::vector<int> global_bands;
    for (int band = 0; band < layout.get_wfc_global_nbands(); ++band)
    {
        if (layout.global2local_col(band) >= 0) { global_bands.push_back(band); }
    }
    result.coefficient_max[0] = maximum_component(c0, wg, global_bands, layout.nrow);
    result.coefficient_max[1] = maximum_component(c1, wg, global_bands, layout.nrow);
    result.coefficient_max[2] = maximum_component(c2, wg, global_bands, layout.nrow);
    if (result.coefficient_max[1] != 0.0)
    {
        const auto q1 = evaluate(c1);
        ++result.raw_evaluations;
        for (int ir = 0; ir < nrxx; ++ir) { result.rho2[ir] = 2.0 * q1.charge->rho[0][ir]; }
        result.reconstruction_linf[1] = local_linf(result.rho2);
    } // q1's private Psi/DM/Charge are released before the first pair map.
    for (int direction = 1; direction <= 2; ++direction)
    {
        const double a = result.coefficient_max[0];
        const double b = result.coefficient_max[direction];
        if (a == 0.0 || b == 0.0) { continue; } // Same WORLD-exact branch.
        const Blocks& derivative = direction == 1 ? c1 : c2;
        Blocks combination = c0;
        std::vector<double> positive;
        for (int sign = 1; sign >= -1; sign -= 2)
        {
            bool scaling_valid = true;
            for (std::size_t k = 0; k < nk; ++k)
            {
                for (std::size_t band = 0; band < global_bands.size(); ++band)
                {
                    const bool contributes = wg(k, global_bands[band]) != 0.0;
                    for (int row = 0; row < layout.nrow; ++row)
                    {
                        const std::size_t i = band * layout.nrow + row;
                        if (!contributes) { combination[k][i] = 0.0; continue; }
                        const auto left = c0[k][i] / a;
                        const auto right = derivative[k][i] / b;
                        scaling_valid = scaling_valid && !(c0[k][i].real() != 0.0 && left.real() == 0.0)
                            && !(c0[k][i].imag() != 0.0 && left.imag() == 0.0)
                            && !(derivative[k][i].real() != 0.0 && right.real() == 0.0)
                            && !(derivative[k][i].imag() != 0.0 && right.imag() == 0.0);
                        combination[k][i] = left + static_cast<double>(sign) * right;
                    }
                }
            }
            const bool normal_probe = conditioned_probe_valid(combination, wg, global_bands, layout.nrow);
            const bool valid_probe = scaling_valid && normal_probe;
            require_world(valid_probe, "All-k density-jet polarization probe exceeds normal conditioning domain");
            const auto sampled = evaluate(combination);
            ++result.raw_evaluations;
            if (sign == 1)
            {
                positive.assign(sampled.charge->rho[0], sampled.charge->rho[0] + nrxx);
                continue;
            }
            double reconstruction = 0.0;
            for (int ir = 0; ir < nrxx; ++ir)
            {
                const double difference = positive[ir] - sampled.charge->rho[0][ir];
                const double absolute_terms = std::abs(positive[ir]) + std::abs(sampled.charge->rho[0][ir]);
                double cross = 0.0;
                double bound = 0.0;
                const bool restored = restore_cross(difference, a, b, cross);
                const bool restored_bound = restore_cross(absolute_terms, a, b, bound);
                valid = restored && restored_bound && valid;
                reconstruction = std::max(reconstruction, bound);
                if (direction == 1) { result.rho1[ir] = cross; }
                else { result.rho2[ir] += cross; }
            }
            result.reconstruction_linf[direction - 1] += reconstruction;
        }
    }
    valid = valid && finite_values(result.rho1) && finite_values(result.rho2);
    require_world(valid, "Cannot restore finite all-k density-jet polarization");
    result.raw_linf[0] = local_linf(result.rho1);
    result.raw_linf[1] = local_linf(result.rho2);
    for (int direction = 0; direction < 2; ++direction)
    {
        Parallel_Reduce::reduce_max(result.raw_linf[direction]);
        Parallel_Reduce::reduce_max(result.reconstruction_linf[direction]);
        if (result.reconstruction_linf[direction] != 0.0)
        {
            result.signal_fraction[direction] = result.raw_linf[direction] / result.reconstruction_linf[direction];
        }
    }
    const bool finite_diagnostics = std::isfinite(result.reconstruction_linf[0])
        && std::isfinite(result.reconstruction_linf[1]) && std::isfinite(result.signal_fraction[0])
        && std::isfinite(result.signal_fraction[1]);
    require_world(finite_diagnostics, "Unrepresentable all-k density-jet reconstruction diagnostics");
    const int nxyz = result.base.charge->rhopw->nxyz;
    result.raw_integrals[1] = module_charge::cal_rho2ne(result.rho1.data(), nrxx, cell.omega, nxyz);
    result.raw_integrals[2] = module_charge::cal_rho2ne(result.rho2.data(), nrxx, cell.omega, nxyz);
    const bool finite_integrals = std::isfinite(result.raw_integrals[1]) && std::isfinite(result.raw_integrals[2]);
    require_world(finite_integrals, "Nonfinite raw all-k density-jet integrals");
    if (policy == CandidateDensityPolicy::LegacyNormalized)
    {
        const double f = target_nelec / result.raw_integrals[0];
        const double a = result.raw_integrals[1] / result.raw_integrals[0];
        const double b = result.raw_integrals[2] / result.raw_integrals[0];
        const double curvature = 2.0 * a * a - b;
        const bool finite_chain = std::isfinite(f) && std::isfinite(a) && std::isfinite(b) && std::isfinite(curvature);
        require_world(finite_chain, "Nonfinite legacy density-jet normalization chain");
        for (int ir = 0; ir < nrxx; ++ir)
        {
            const double rho0 = result.base.charge->rho[0][ir];
            const double rho1 = result.rho1[ir];
            result.rho1[ir] = f * (rho1 - a * rho0);
            result.rho2[ir] = f * (result.rho2[ir] - 2.0 * a * rho1 + curvature * rho0);
            result.base.charge->rho[0][ir] = f * rho0;
        }
        result.base.normalization_factor = f;
    }
    const bool finite_final = finite_values(result.rho1) && finite_values(result.rho2);
    require_world(finite_final, "Nonfinite final all-k density-jet directions");
    result.final_integrals[0] = module_charge::cal_rho2ne(result.base.charge->rho[0], nrxx, cell.omega, nxyz);
    result.final_integrals[1] = module_charge::cal_rho2ne(result.rho1.data(), nrxx, cell.omega, nxyz);
    result.final_integrals[2] = module_charge::cal_rho2ne(result.rho2.data(), nrxx, cell.omega, nxyz);
    for (const double integral : result.final_integrals) { valid = valid && std::isfinite(integral); }
    const bool legacy_domain = policy != CandidateDensityPolicy::LegacyNormalized || result.final_integrals[0] > 0.1;
    const bool final_valid = valid && legacy_domain;
    require_world(final_valid, "Invalid final all-k density-jet integrals");
    result.base.final_electron_count = result.final_integrals[0];
    return result;
}
}
