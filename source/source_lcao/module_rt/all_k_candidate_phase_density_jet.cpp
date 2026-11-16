#include "all_k_candidate_phase_density_jet.h"
#include "all_k_candidate_density_jet.h"
#include "all_k_candidate_dmk.h"
#include "candidate_density_hr_snapshot.h"
#include "accepted_curvature_error.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_tools.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_lcao/rho_tau_lcao.h"
#include "source_psi/psi.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace module_rt
{
AllKCandidatePhaseDensityJet::AllKCandidatePhaseDensityJet() = default;
AllKCandidatePhaseDensityJet::~AllKCandidatePhaseDensityJet() = default;
AllKCandidatePhaseDensityJet::AllKCandidatePhaseDensityJet(AllKCandidatePhaseDensityJet&& other) noexcept = default;
AllKCandidatePhaseDensityJet& AllKCandidatePhaseDensityJet::operator=(AllKCandidatePhaseDensityJet&& other) noexcept = default;
namespace
{
using Density = module_dm::DensityMatrix<std::complex<double>, double>;
void require_world(const bool valid, const char* message)
{
    int failed = valid ? 0 : 1;
    Parallel_Reduce::reduce_max(failed);
    if (failed) { throw std::invalid_argument(message); }
}
bool finite_hr(const hamilt::HContainer<double>& h)
{
    for (int pair_index = 0; pair_index < h.size_atom_pairs(); ++pair_index)
    {
        const auto& pair = h.get_atom_pair(pair_index);
        const int count = pair.get_row_size() * pair.get_col_size();
        for (int r = 0; r < pair.get_R_size(); ++r)
        {
            const double* values = pair.get_HR_values(r).get_pointer();
            if (count > 0 && !values) { return false; }
            for (int i = 0; i < count; ++i) { if (!std::isfinite(values[i])) { return false; } }
        }
    }
    return true;
}
std::vector<double> pack_dmk(const CandidateDmkBlocks& values)
{
    std::vector<double> packed;
    for (const auto& k : values)
    {
        for (const auto value : k)
        {
            packed.push_back(value.real());
            packed.push_back(value.imag());
        }
    }
    return packed;
}
CandidateDmkBlocks unpack_dmk(const std::vector<double>& values, const CandidateDmkBlocks& shape)
{
    CandidateDmkBlocks result = shape;
    std::size_t cursor = 0;
    for (auto& k : result)
    {
        for (auto& value : k)
        {
            if (cursor > values.size() || values.size() - cursor < 2)
            {
                throw std::invalid_argument("Incomplete complex DMK jet data");
            }
            value = std::complex<double>(values[cursor], values[cursor + 1]);
            cursor += 2;
        }
    }
    if (cursor != values.size()) { throw std::invalid_argument("Excess complex DMK jet data"); }
    return result;
}

bool reusable_primal(const CandidatePrimalDensityView* primal,
                     const AllKCandidateDensity& candidate, const Charge& reference,
                     const ModuleGint::GintInfo* grid)
{
    if (!primal || !primal->base || !primal->raw_rho || primal->grid != grid)
    {
        return false;
    }
    const AllKCandidateDensity& base = *primal->base;
    if (!base.charge || !base.density || !base.charge->rho || !base.charge->rho[0]
        || base.charge->rhopw != reference.rhopw
        || base.charge->pgrid != reference.pgrid || base.charge->nrxx != reference.nrxx
        || primal->raw_rho->size() != static_cast<std::size_t>(reference.nrxx)
        || !std::isfinite(base.normalization_factor))
    {
        return false;
    }
    for (int ir = 0; ir < reference.nrxx; ++ir)
    {
        const double raw = (*primal->raw_rho)[ir];
        if (!std::isfinite(raw) || raw * base.normalization_factor != base.charge->rho[0][ir])
        {
            return false;
        }
    }
    try
    {
        const auto& base_dmr = base.density->get_dmr_vec();
        const auto& candidate_dmr = candidate.density->get_dmr_vec();
        if (base_dmr.size() != 1 || candidate_dmr.size() != 1 || !base_dmr[0] || !candidate_dmr[0])
        {
            return false;
        }
        const HContainerL2Terms difference = local_hcontainer_l2_terms(
            *base_dmr[0], *candidate_dmr[0]);
        if (difference.squared_difference != 0.0) { return false; }
        // A squared norm can underflow: exact reuse also compares each value.
        for (int ip = 0; ip < base_dmr[0]->size_atom_pairs(); ++ip)
        {
            const auto& pair = base_dmr[0]->get_atom_pair(ip);
            const auto* other = candidate_dmr[0]->find_pair(pair.get_atom_i(), pair.get_atom_j());
            const int count = pair.get_row_size() * pair.get_col_size();
            for (int ir = 0; ir < pair.get_R_size(); ++ir)
            {
                const int match = other->find_R(pair.get_R_index(ir));
                const double* first = pair.get_pointer(ir);
                const double* second = other->get_pointer(match);
                for (int i = 0; i < count; ++i)
                {
                    if (first[i] != second[i]) { return false; }
                }
            }
        }
        return true;
    }
    catch (...) { return false; }
}
}
AllKCandidateDensity build_all_k_candidate_phase_density(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const CandidateCoefficientBlocks& coefficients, const ModuleBase::Vector3<double>& a_ha,
    const CandidateDensityPolicy policy, const double target_nelec, std::vector<double>* raw_rho)
{
    validate_candidate_density_policy(policy,target_nelec);
    validate_candidate_pbe_delta_hr_reference(input,cell,false,reference_charge,reference_hr,grid);
    std::vector<ModuleBase::Vector3<int>> keys;
    bool prepared = true;
    try
    {
        for (int ip=0;ip<reference_hr.size_atom_pairs();++ip)
        {
            const auto& pair = reference_hr.get_atom_pair(ip);
            for (int ir=0;ir<pair.get_R_size();++ir) { keys.push_back(pair.get_R_index(ir)); }
        }
    }
    catch (...) { prepared = false; }
    require_world(prepared,"Cannot prepare finite-A primal phase keys");
    HybridFieldJet field;
    field.a_ha = a_ha;
    field.e_ha = ModuleBase::Vector3<double>(0,0,0);
    field.e_dot_ha_per_au_time = ModuleBase::Vector3<double>(0,0,0);
    const auto phases = make_hybrid_translation_phase_jet(keys,cell.latvec,cell.lat0,field);
    auto dmk = build_all_k_candidate_dmk(input,cell,reference_charge,reference_hr,grid,layout,
                                        kvec_d,wg,coefficients);
    AllKCandidateDensity result;
    result.orbitals = std::move(dmk.orbitals);
    result.density = std::move(dmk.density);
    try
    {
        result.charge.reset(new Charge());
        result.charge->set_rhopw(reference_charge.rhopw);
        result.charge->allocate(1,false,false,0);
        result.charge->pgrid = reference_charge.pgrid;
        std::copy(reference_charge.rho_core,reference_charge.rho_core+reference_charge.nrxx,result.charge->rho_core);
    }
    catch (...) { prepared = false; }
    require_world(prepared,"Cannot allocate finite-A primal Charge");
    const int all_k = -1;
    result.density->cal_dmr_td(phases.derivative[0],a_ha,all_k);
    const bool finite_dmr = finite_hr(*result.density->get_dmr_vec()[0]);
    require_world(finite_dmr,"Nonfinite finite-A primal DMR");
    LCAO_domain::dm2rho(result.density->get_dmr_vec(),1,result.charge.get(),target_nelec,cell.omega,true);
    try
    {
        if (raw_rho)
        {
            raw_rho->assign(result.charge->rho[0],result.charge->rho[0]+reference_charge.nrxx);
        }
    }
    catch (...) { prepared = false; }
    require_world(prepared,"Cannot retain raw finite-A primal density");
    result.raw_electron_count = module_charge::cal_rho2ne(result.charge->rho[0],result.charge->nrxx,
                                                        cell.omega,result.charge->nxyz);
    const bool valid_integral = std::isfinite(result.raw_electron_count)
        && (policy != CandidateDensityPolicy::LegacyNormalized || result.raw_electron_count > .1);
    require_world(valid_integral,"Invalid finite-A primal density integral");
    if (policy == CandidateDensityPolicy::LegacyNormalized)
    {
        result.normalization_factor = target_nelec/result.raw_electron_count;
        const bool finite_scale = std::isfinite(result.normalization_factor);
        require_world(finite_scale,"Nonfinite finite-A primal density scale");
        for (int ir=0;ir<result.charge->nrxx;++ir) { result.charge->rho[0][ir] *= result.normalization_factor; }
    }
    bool finite_rho = true;
    for (int ir=0;ir<result.charge->nrxx;++ir) { finite_rho = finite_rho && std::isfinite(result.charge->rho[0][ir]); }
    require_world(finite_rho,"Nonfinite finite-A primal real density");
    result.final_electron_count = module_charge::cal_rho2ne(result.charge->rho[0],result.charge->nrxx,
                                                          cell.omega,result.charge->nxyz);
    const bool finite_final = std::isfinite(result.final_electron_count)
        && (policy != CandidateDensityPolicy::LegacyNormalized || result.final_electron_count > .1);
    require_world(finite_final,"Invalid finite-A primal final density integral");
    return result;
}

AllKCandidatePhaseDensityJet build_all_k_candidate_phase_density_jet(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const CandidateCoefficientBlocks& c0, const CandidateCoefficientBlocks& c1,
    const CandidateCoefficientBlocks& c2, const HybridFieldJet& field,
    const CandidateDensityPolicy policy, const double target_nelec,
    const CandidatePhaseDensityOrder order, const CandidatePrimalDensityView* primal)
{
    const bool valid_order = order == CandidatePhaseDensityOrder::First
        || order == CandidatePhaseDensityOrder::Second;
    require_world(valid_order, "Invalid finite-A density derivative order");
    int minimum_order = static_cast<int>(order);
    int maximum_order = minimum_order;
    Parallel_Reduce::reduce_min(minimum_order);
    Parallel_Reduce::reduce_max(maximum_order);
    const bool same_order = minimum_order == maximum_order;
    require_world(same_order, "Finite-A density derivative orders differ between ranks");
    const bool first_only = order == CandidatePhaseDensityOrder::First;
    validate_candidate_density_policy(policy, target_nelec);
    validate_candidate_pbe_delta_hr_reference(input, cell, false, reference_charge, reference_hr, grid);
    std::vector<ModuleBase::Vector3<int>> keys;
    bool valid = true;
    try
    {
        for (int ip = 0; ip < reference_hr.size_atom_pairs(); ++ip)
        {
            const auto& pair = reference_hr.get_atom_pair(ip);
            for (int ir = 0; ir < pair.get_R_size(); ++ir) { keys.push_back(pair.get_R_index(ir)); }
        }
    }
    catch (...) { valid = false; }
    require_world(valid, "Cannot collect candidate DMR phase keys");
    AllKCandidatePhaseDensityJet result;
    // All field/map validation precedes any DM GEMM, fold or Gint.
    result.phases = make_hybrid_translation_phase_jet(keys, cell.latvec, cell.lat0, field);
    AllKCandidateDmk base_dmk;
    bool first_call = true;
    const CandidateRawQuadraticMap evaluator = [&](const CandidateCoefficientBlocks& coefficients) {
        auto owner = build_all_k_candidate_dmk(input, cell, reference_charge, reference_hr, grid,
                                               layout, kvec_d, wg, coefficients);
        std::vector<double> values;
        bool packed = true;
        try { values = pack_dmk(owner.density->get_dmk_vec()); }
        catch (...) { packed = false; }
        require_world(packed, "Cannot pack independent complex DMK map");
        if (first_call)
        {
            base_dmk = std::move(owner);
            first_call = false;
        }
        return values;
    };
    auto quadratic = evaluate_all_k_candidate_quadratic_jet(layout, wg, c0, c1, c2, evaluator);
    result.dmk_diagnostics = quadratic.diagnostics;
    result.base.orbitals = std::move(base_dmk.orbitals);
    result.base.density = std::move(base_dmk.density);
    std::unique_ptr<Density> scratch;
    std::array<std::unique_ptr<Charge>, 2> direction_charges;
    try
    {
        const auto& original = result.base.density->get_dmk_vec();
        result.dmk_derivatives[0] = unpack_dmk(quadratic.first, original);
        result.dmk_derivatives[1] = unpack_dmk(quadratic.second, original);
        for (int i = 0; i < 2; ++i)
        {
            // HContainer copy creates fresh zero VALUES on cloned topology.
            result.dmr_derivatives[i].reset(new hamilt::HContainer<double>(reference_hr));
            direction_charges[i].reset(new Charge());
            direction_charges[i]->set_rhopw(reference_charge.rhopw);
            direction_charges[i]->allocate(1, false, false, 0);
            direction_charges[i]->pgrid = reference_charge.pgrid;
            std::fill(direction_charges[i]->rho_core, direction_charges[i]->rho_core + reference_charge.nrxx, 0.0);
        }
        const int nk = static_cast<int>(kvec_d.size());
        scratch.reset(new Density(&layout, 1, kvec_d, nk, 1));
        scratch->init_dmr(reference_hr);
        result.base.charge.reset(new Charge());
        result.base.charge->set_rhopw(reference_charge.rhopw);
        result.base.charge->allocate(1, false, false, 0);
        result.base.charge->pgrid = reference_charge.pgrid;
        std::copy(reference_charge.rho_core, reference_charge.rho_core + reference_charge.nrxx,
                  result.base.charge->rho_core);
    }
    catch (...) { valid = false; }
    require_world(valid, "Cannot allocate independent finite-A density-jet outputs");
    result.base.density->get_dmr_vec()[0]->set_zero();
    struct Term { int dmk; int phase; int output; double factor; };
    const Term terms[] = {{0,0,0,1.0}, {1,0,1,1.0}, {0,1,1,1.0},
                          {2,0,2,1.0}, {1,1,2,2.0}, {0,2,2,1.0}};
    const int all_k = -1;
    for (const auto& term : terms)
    {
        if (first_only && term.output == 2) { continue; }
        if (term.dmk == 0) { scratch->get_dmk_vec() = result.base.density->get_dmk_vec(); }
        else { scratch->get_dmk_vec() = result.dmk_derivatives[term.dmk - 1]; }
        // cal_dmr_td clears its output on every call. At is compatibility
        // data only; all derivatives reside in the explicit complete map.
        scratch->cal_dmr_td(result.phases.derivative[term.phase], field.a_ha, all_k);
        hamilt::HContainer<double>* destination = result.base.density->get_dmr_vec()[0];
        if (term.output != 0) { destination = result.dmr_derivatives[term.output - 1].get(); }
        destination->add_value_intersection(*scratch->get_dmr_vec()[0], term.factor);
        ++result.phase_folds;
    }
    valid = finite_hr(*result.base.density->get_dmr_vec()[0])
        && finite_hr(*result.dmr_derivatives[0]) && finite_hr(*result.dmr_derivatives[1]);
    require_world(valid, "Nonfinite folded candidate DMR jet");
    // No extra k weights, spin factors, or rho reductions are applied here.
    int reuse = reusable_primal(primal, result.base, reference_charge, grid) ? 1 : 0;
    Parallel_Reduce::reduce_min(reuse);
    if (reuse)
    {
        std::copy(primal->raw_rho->begin(), primal->raw_rho->end(), result.base.charge->rho[0]);
        result.reused_primal_density = true;
    }
    else
    {
        LCAO_domain::dm2rho(result.base.density->get_dmr_vec(), 1, result.base.charge.get(), target_nelec, cell.omega, true);
        ++result.gint_evaluations;
    }
    if (first_only)
    {
        std::fill(direction_charges[1]->rho[0], direction_charges[1]->rho[0]+reference_charge.nrxx, 0.0);
    }
    const int direction_count = static_cast<int>(order);
    for (int direction = 0; direction < direction_count; ++direction)
    {
        std::vector<hamilt::HContainer<double>*> view{result.dmr_derivatives[direction].get()};
        LCAO_domain::dm2rho(view, 1, direction_charges[direction].get(), target_nelec, cell.omega, true);
        ++result.gint_evaluations;
    }
    const int nrxx = result.base.charge->nrxx;
    result.rho1.assign(direction_charges[0]->rho[0], direction_charges[0]->rho[0] + nrxx);
    result.rho2.assign(direction_charges[1]->rho[0], direction_charges[1]->rho[0] + nrxx);
    direction_charges[0].reset();
    direction_charges[1].reset();
    finalize_all_k_candidate_density_jet(result.base, result.rho1, result.rho2, cell, policy,
        target_nelec, result.raw_integrals, result.final_integrals);
    if (first_only)
    {
        result.rho2.clear();
        result.dmk_derivatives[1].clear();
        result.dmr_derivatives[1].reset();
        result.raw_integrals[2] = 0.0;
        result.final_integrals[2] = 0.0;
    }
    return result;
}

AllKCandidateDensity build_all_k_candidate_phase_density(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const CandidateCoefficientBlocks& coefficients, const ModuleBase::Vector3<double>& a_ha,
    const CandidateDensityPolicy policy, const double target_nelec)
{
    return build_all_k_candidate_phase_density(input,cell,reference_charge,reference_hr,grid,
        layout,kvec_d,wg,coefficients,a_ha,policy,target_nelec,nullptr);
}

AllKCandidatePhaseDensityJet build_all_k_candidate_phase_density_jet(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const CandidateCoefficientBlocks& c0, const CandidateCoefficientBlocks& c1,
    const CandidateCoefficientBlocks& c2, const HybridFieldJet& field,
    const CandidateDensityPolicy policy, const double target_nelec)
{
    return build_all_k_candidate_phase_density_jet(input,cell,reference_charge,reference_hr,grid,
        layout,kvec_d,wg,c0,c1,c2,field,policy,target_nelec,CandidatePhaseDensityOrder::Second,nullptr);
}
}
