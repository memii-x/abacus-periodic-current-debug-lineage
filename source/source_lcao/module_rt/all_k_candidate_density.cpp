#include "all_k_candidate_density.h"
#include "all_k_candidate_dmk.h"

#include "source_base/matrix.h"
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_tools.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_lcao/rho_tau_lcao.h"
#include "source_psi/psi.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace module_rt
{
AllKCandidateDensity::AllKCandidateDensity() = default;
AllKCandidateDensity::~AllKCandidateDensity() = default;
AllKCandidateDensity::AllKCandidateDensity(AllKCandidateDensity&& other) noexcept = default;
AllKCandidateDensity& AllKCandidateDensity::operator=(AllKCandidateDensity&& other) noexcept = default;

namespace
{
void require_world(const bool valid, const char* message)
{
    int invalid = valid ? 0 : 1;
    Parallel_Reduce::reduce_max(invalid);
    if (invalid != 0) { throw std::invalid_argument(message); }
}

void require_uniform(const std::vector<double>& values)
{
#ifdef __MPI
    std::vector<double> minimum(values.size());
    std::vector<double> maximum(values.size());
    const int count = static_cast<int>(values.size());
    Parallel_Reduce::reduce_comm(values.data(), minimum.data(), count, MPI_MIN, MPI_COMM_WORLD);
    Parallel_Reduce::reduce_comm(values.data(), maximum.data(), count, MPI_MAX, MPI_COMM_WORLD);
    require_world(minimum == maximum, "All-k candidate density metadata differs across WORLD ranks");
#endif
}

bool finite_density(const Charge& charge)
{
    for (int ir = 0; ir < charge.nrxx; ++ir)
    {
        if (!std::isfinite(charge.rho[0][ir])) { return false; }
    }
    return true;
}
}

void validate_candidate_density_policy(const CandidateDensityPolicy policy, const double target_nelec)
{
    const bool valid = std::isfinite(target_nelec) && target_nelec > 0.0
        && (policy == CandidateDensityPolicy::UnnormalizedCandidate || policy == CandidateDensityPolicy::LegacyNormalized)
        && (policy != CandidateDensityPolicy::LegacyNormalized || target_nelec > 0.1);
    require_world(valid, "Invalid candidate density policy/target");
    const std::vector<double> metadata{target_nelec, static_cast<double>(policy)};
    require_uniform(metadata);
}

AllKCandidateDensity build_all_k_candidate_density(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const std::vector<std::vector<std::complex<double>>>& coefficient_blocks,
    const bool metric_is_fixed, const ModuleBase::Vector3<double>& a_ha,
    const CandidateDensityPolicy policy, const double target_nelec)
{
    const bool frame_valid = metric_is_fixed && a_ha.x == 0.0 && a_ha.y == 0.0 && a_ha.z == 0.0;
    require_world(frame_valid, "A0 density factory requires a fixed metric and zero vector potential");
    validate_candidate_density_policy(policy, target_nelec);
    auto prepared = build_all_k_candidate_dmk(input, cell, reference_charge, reference_hr, grid,
                                              layout, kvec_d, wg, coefficient_blocks);
    AllKCandidateDensity result;
    result.orbitals = std::move(prepared.orbitals);
    result.density = std::move(prepared.density);
    bool valid = true;
    try
    {
        result.charge.reset(new Charge());
        result.charge->set_rhopw(reference_charge.rhopw);
        result.charge->allocate(1, false, false, 0);
        std::copy(reference_charge.rho_core, reference_charge.rho_core + reference_charge.nrxx,
                  result.charge->rho_core);
    }
    catch (...) { valid = false; }
    require_world(valid, "Cannot allocate independent candidate Charge");
    result.density->cal_dmr(-1); // Exact A=0 branch: sum all k, no second weight.
    LCAO_domain::dm2rho(result.density->get_dmr_vec(), 1, result.charge.get(), target_nelec, cell.omega, true);
    require_world(finite_density(*result.charge), "Nonfinite all-k candidate real density");
    result.raw_electron_count = module_charge::cal_rho2ne(result.charge->rho[0], result.charge->nrxx,
                                                        cell.omega, result.charge->rhopw->nxyz);
    require_world(std::isfinite(result.raw_electron_count), "Nonfinite all-k candidate density integral");
    if (policy == CandidateDensityPolicy::LegacyNormalized)
    {
        require_world(result.raw_electron_count > 0.1, "Legacy density normalization requires raw integral >0.1");
        result.normalization_factor = target_nelec / result.raw_electron_count;
        require_world(std::isfinite(result.normalization_factor), "Nonfinite legacy density normalization factor");
        for (int ir = 0; ir < result.charge->nrxx; ++ir)
        {
            result.charge->rho[0][ir] *= result.normalization_factor;
        }
        require_world(finite_density(*result.charge), "Nonfinite scaled legacy candidate density");
    }
    result.final_electron_count = module_charge::cal_rho2ne(result.charge->rho[0], result.charge->nrxx,
                                                          cell.omega, result.charge->rhopw->nxyz);
    require_world(std::isfinite(result.final_electron_count)
                  && (policy != CandidateDensityPolicy::LegacyNormalized || result.final_electron_count > 0.1),
                  "Invalid final all-k candidate density integral");
    return result;
}
}
