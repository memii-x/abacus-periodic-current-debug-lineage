#include "all_k_candidate_density_jet.h"
#include "all_k_candidate_quadratic_jet.h"
#include "source_base/parallel_reduce.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_tools.h"
#include "source_cell/unitcell.h"
#include <cmath>
#include <stdexcept>
#include <utility>
namespace module_rt
{
namespace
{
void require_world(const bool valid, const char* message)
{
    int failed = valid ? 0 : 1;
    Parallel_Reduce::reduce_max(failed);
    if (failed) { throw std::invalid_argument(message); }
}
bool finite_values(const std::vector<double>& values)
{
    for (const double value : values) { if (!std::isfinite(value)) { return false; } }
    return true;
}
}
void finalize_all_k_candidate_density_jet(
    AllKCandidateDensity& base, std::vector<double>& rho1, std::vector<double>& rho2,
    const UnitCell& cell, const CandidateDensityPolicy policy, const double target_nelec,
    std::array<double, 3>& raw_integrals, std::array<double, 3>& final_integrals)
{
    validate_candidate_density_policy(policy, target_nelec);
    const int nrxx = base.charge->nrxx;
    bool valid = rho1.size() == static_cast<std::size_t>(nrxx) && rho2.size() == static_cast<std::size_t>(nrxx);
    valid = valid && finite_values(rho1) && finite_values(rho2);
    for (int ir = 0; ir < nrxx; ++ir) { valid = valid && std::isfinite(base.charge->rho[0][ir]); }
    require_world(valid, "Invalid raw real-density jet shape/values");
    const int nxyz = base.charge->rhopw->nxyz;
    raw_integrals[0] = module_charge::cal_rho2ne(base.charge->rho[0], nrxx, cell.omega, nxyz);
    base.raw_electron_count = raw_integrals[0];
    const bool valid_base = std::isfinite(raw_integrals[0])
        && (policy != CandidateDensityPolicy::LegacyNormalized || raw_integrals[0] > 0.1);
    require_world(valid_base, "Invalid raw density-jet base integral");
    raw_integrals[1] = module_charge::cal_rho2ne(rho1.data(), nrxx, cell.omega, nxyz);
    raw_integrals[2] = module_charge::cal_rho2ne(rho2.data(), nrxx, cell.omega, nxyz);
    const bool finite_integrals = std::isfinite(raw_integrals[1]) && std::isfinite(raw_integrals[2]);
    require_world(finite_integrals, "Nonfinite raw all-k density-jet integrals");
    if (policy == CandidateDensityPolicy::LegacyNormalized)
    {
        const double f = target_nelec / raw_integrals[0];
        const double a = raw_integrals[1] / raw_integrals[0];
        const double b = raw_integrals[2] / raw_integrals[0];
        const double curvature = 2.0 * a * a - b;
        const bool finite_chain = std::isfinite(f) && std::isfinite(a) && std::isfinite(b) && std::isfinite(curvature);
        require_world(finite_chain, "Nonfinite legacy density-jet normalization chain");
        for (int ir = 0; ir < nrxx; ++ir)
        {
            const double rho0 = base.charge->rho[0][ir];
            const double raw_rho1 = rho1[ir];
            rho1[ir] = f * (raw_rho1 - a * rho0);
            rho2[ir] = f * (rho2[ir] - 2.0 * a * raw_rho1 + curvature * rho0);
            base.charge->rho[0][ir] = f * rho0;
        }
        base.normalization_factor = f;
    }
    const bool finite_final = finite_values(rho1) && finite_values(rho2);
    require_world(finite_final, "Nonfinite final all-k density-jet directions");
    final_integrals[0] = module_charge::cal_rho2ne(base.charge->rho[0], nrxx, cell.omega, nxyz);
    final_integrals[1] = module_charge::cal_rho2ne(rho1.data(), nrxx, cell.omega, nxyz);
    final_integrals[2] = module_charge::cal_rho2ne(rho2.data(), nrxx, cell.omega, nxyz);
    for (const double integral : final_integrals) { valid = valid && std::isfinite(integral); }
    const bool legacy_domain = policy != CandidateDensityPolicy::LegacyNormalized || final_integrals[0] > 0.1;
    const bool final_valid = valid && legacy_domain;
    require_world(final_valid, "Invalid final all-k density-jet integrals");
    base.final_electron_count = final_integrals[0];
}
AllKCandidateDensityJet build_all_k_candidate_density_jet(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const CandidateCoefficientBlocks& c0, const CandidateCoefficientBlocks& c1, const CandidateCoefficientBlocks& c2,
    const bool metric_is_fixed, const ModuleBase::Vector3<double>& a_ha,
    const CandidateDensityPolicy policy, const double target_nelec)
{
    validate_candidate_density_policy(policy, target_nelec);
    AllKCandidateDensityJet result;
    const CandidateDensityPolicy raw_policy = CandidateDensityPolicy::UnnormalizedCandidate;
    bool first_call = true;
    const CandidateRawQuadraticMap evaluator = [&](const CandidateCoefficientBlocks& coefficients) {
        auto owner = build_all_k_candidate_density(input, cell, reference_charge, reference_hr,
            grid, layout, kvec_d, wg, coefficients, metric_is_fixed, a_ha, raw_policy, target_nelec);
        std::vector<double> values(owner.charge->rho[0], owner.charge->rho[0] + owner.charge->nrxx);
        if (first_call)
        {
            const bool valid_base = policy != CandidateDensityPolicy::LegacyNormalized || owner.raw_electron_count > 0.1;
            require_world(valid_base, "Legacy density jet requires base integral >0.1");
            result.base = std::move(owner);
            first_call = false;
        }
        return values;
    };
    auto quadratic = evaluate_all_k_candidate_quadratic_jet(layout, wg, c0, c1, c2, evaluator);
    result.rho1 = std::move(quadratic.first);
    result.rho2 = std::move(quadratic.second);
    result.coefficient_max = quadratic.diagnostics.coefficient_max;
    result.raw_linf = quadratic.diagnostics.raw_linf;
    result.reconstruction_linf = quadratic.diagnostics.reconstruction_linf;
    result.signal_fraction = quadratic.diagnostics.signal_fraction;
    result.raw_evaluations = quadratic.diagnostics.evaluations;
    finalize_all_k_candidate_density_jet(result.base, result.rho1, result.rho2, cell, policy,
        target_nelec, result.raw_integrals, result.final_integrals);
    return result;
}
}
