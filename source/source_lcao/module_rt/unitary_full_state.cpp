#include "unitary_full_state.h"
#include "native_restart_contract.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_io/module_parameter/input_parameter.h"
#include <cmath>
#include <stdexcept>
#include <algorithm>
#include <ostream>
#include <cstdint>
#include <limits>
#include <utility>

namespace ModuleRT
{
namespace
{
std::vector<int> coefficient_key(const Parallel_2D& layout)
{
    std::vector<int> key = {layout.get_global_row_size(), layout.get_global_col_size(),
        layout.get_row_size(), layout.get_col_size(), layout.get_block_size(),
        layout.get_dim0(), layout.get_dim1(), layout.get_coord_row(), layout.get_coord_col()};
#ifdef __MPI
    key.insert(key.end(), layout.desc, layout.desc + 9);
#endif
    return key;
}

bool same_k_point(const ModuleBase::Vector3<double>& left,
    const ModuleBase::Vector3<double>& right)
{
    constexpr double tolerance = 1e-12;
    return std::abs(left.x - right.x) <= tolerance
        && std::abs(left.y - right.y) <= tolerance
        && std::abs(left.z - right.z) <= tolerance;
}
}

bool is_identity_full_bz_map(const K_Vectors& representatives,
    const K_Vectors::UnitaryStarMap& mapping)
{
    const std::size_t full = mapping.full_points.size();
    if (full == 0 || representatives.kstars.size() != full
        || mapping.full_weights.size() != full
        || mapping.representative_points.size() != full
        || mapping.representative_indices.size() != full
        || mapping.member_operations.size() != full
        || mapping.restoration_indices.size() != full
        || mapping.star_sizes.size() != full
        || mapping.permitted_operations.size() != 1
        || mapping.permitted_operations.front() != 0)
    {
        return false;
    }
    for (std::size_t point = 0; point < full; ++point)
    {
        if (!std::isfinite(mapping.full_weights[point]) || mapping.full_weights[point] <= 0.0
            || mapping.representative_indices[point] != static_cast<int>(point)
            || mapping.member_operations[point] != 0
            || mapping.restoration_indices[point] != static_cast<int>(point)
            || mapping.star_sizes[point] != 1
            || !same_k_point(mapping.full_points[point], mapping.representative_points[point]))
        {
            return false;
        }
        const auto& star = representatives.kstars[point];
        if (star.size() != 1 || star.begin()->first != 0
            || !same_k_point(star.begin()->second, mapping.full_points[point]))
        {
            return false;
        }
    }
    return true;
}

const char* unitary_consumer_rejection(const Input_para& input, const bool exact_exchange)
{
    if (!input.td_kpoint_symmetry && !input.td_fixed_sewing_frame) { return nullptr; }
    const std::string functional = module_rt::zone_policy::lower_ascii(input.dft_functional);
    const bool hybrid_functional = functional == "hse" || functional == "pbe0";
    if (hybrid_functional && !exact_exchange) { return "Fixed-frame HSE/PBE0 requires an active EXX adapter"; }
    if (exact_exchange)
    {
        if (!input.td_fixed_sewing_frame || (input.nspin != 1 && input.nspin != 4)
            || !supported_restricted_hybrid(input))
        {
            return "Restricted EXX requires fixed-frame scalar or spinor complex HSE/direct-Fock PBE0 with cal_force=dump_force=0";
        }
    }
    if (input.dft_plus_u && (exact_exchange || !fixed_frame_onsite_dftu_supported(input)))
    {
        return "Fixed-frame DFT+U requires nspin=4 SOC with fixed onsite U (method 1), forces off and out_current=0 or 2";
    }
    if (input.deepks_scf || input.deepks_out_labels || input.deepks_out_unittest
        || input.deepks_out_base != "none") { return "DeepKS full-grid density/label adapters are not connected"; }
    if (input.rdmft || input.sc_mag_switch) { return "RDMFT/DeltaSpin restricted consumers are not connected"; }
    if (input.cal_stress) { return "Restricted stress is not connected"; }
    const bool native_io = native_fixed_frame_io_supported(input);
    const bool imag_time_seed = fresh_imag_time_handoff_input(input);
    if (((input.mdp.md_restart || input.init_wfc == "file") && !native_fixed_frame_restart(input) && !imag_time_seed)
        || input.restart_save || (input.out_freq_td > 0 && !native_io)
        || input.init_chg == "dm" || input.init_chg == "dm_no_renormalize" || input.init_chg == "hr")
    { return "Restricted restart and matrix/wavefunction initialization are not connected"; }
    if (input.out_current < 0 || input.out_current > 2) { return "Unsupported restricted current selector"; }
    if (input.out_dipole || input.towannier90 || input.rpa || input.rpa_out_vel
        || input.out_dos || input.out_proj_band || input.out_mul
        || (input.out_wfc_lcao && !(native_io && input.out_wfc_lcao == 2)) || input.out_wfc_pw
        || !input.out_pchg.empty() || !input.out_wfc_norm.empty() || !input.out_wfc_re_im.empty()
        || (!input.out_band.empty() && input.out_band[0]) || (!input.out_ldos.empty() && input.out_ldos[0]))
    { return "Requested optional physical output has no restricted full-state adapter"; }
    return nullptr;
}

void UnitaryFullState::require_accepted() const
{
    if (identity_.layer != UnitaryStateLayer::Accepted)
    {
        throw std::logic_error("RT observable requires an accepted full-state snapshot");
    }
}

void require_unitary_scf_progress(const bool converged, const bool oscillating,
    const int iteration, const int maximum_iterations, const Parallel_2D& layout)
{
    const int local[4] = {iteration <= 0 || maximum_iterations <= 0,
        !converged && (oscillating || iteration >= maximum_iterations), converged, !converged};
    int rejected[4] = {local[0], local[1], local[2], local[3]};
#ifdef __MPI
    Parallel_Reduce::reduce_comm(local, rejected, 4, MPI_MAX, layout.comm());
#endif
    if (rejected[0])
    { throw std::invalid_argument("Restricted RT SCF iteration metadata must be positive"); }
    if (rejected[2] && rejected[3])
    { throw std::logic_error("Restricted RT SCF acceptance differs across ranks"); }
    if (rejected[1])
    { throw std::runtime_error("Restricted RT SCF did not converge; refusing to advance an unaccepted endpoint"); }
}

bool unitary_exx_outer_restart(const bool exact_exchange, const int completed_iteration,
    const int next_iteration, const bool converged, const int maximum_iterations,
    const Parallel_2D& layout)
{
    const bool reset = next_iteration == 0;
    const bool invalid = reset && (!exact_exchange || converged || completed_iteration <= 0
        || maximum_iterations <= 0 || completed_iteration > maximum_iterations);
    const int local[3] = {reset, !reset, invalid};
    int global[3] = {local[0], local[1], local[2]};
#ifdef __MPI
    Parallel_Reduce::reduce_comm(local, global, 3, MPI_MAX, layout.comm());
#endif
    if (global[2])
    {
        throw std::invalid_argument("Invalid restricted EXX outer-loop restart");
    }
    if (global[0] && global[1])
    {
        throw std::logic_error("Restricted EXX outer-loop restart differs across ranks");
    }
    return global[0] != 0;
}

bool valid_insulating_berry_weights(const ModuleBase::matrix& weights,
    const std::vector<double>& k_weights, const double electrons,
    const int nspin, const double tolerance)
{
    const auto occupation = classify_berry_occupations(weights, k_weights, electrons, nspin, tolerance);
    return occupation.kind == BerryOccupationKind::ExactInsulator;
}

BerryOccupationDescriptor classify_berry_occupations(const ModuleBase::matrix& weights,
    const std::vector<double>& k_weights, const double electrons,
    const int nspin, const double tolerance)
{
    BerryOccupationDescriptor result;
    if ((nspin != 1 && nspin != 2 && nspin != 4) || weights.nr <= 0 || weights.nc <= 0
        || weights.c == nullptr || k_weights.size() != static_cast<std::size_t>(weights.nr)
        || !std::isfinite(electrons) || electrons <= 0.0
        || !std::isfinite(tolerance) || tolerance <= 0.0)
    {
        result.reason = "invalid Berry occupation metadata";
        return result;
    }
    const double occupied = nspin == 4 ? electrons : electrons / 2.0;
    if (occupied != std::floor(occupied) || occupied > weights.nc)
    {
        result.reason = "electron count does not define an integer occupied manifold";
        return result;
    }
    result.occupied_bands = static_cast<int>(occupied);
    bool exact_insulator = true;
    for (int point = 0; point < weights.nr; ++point)
    {
        const double full = k_weights[point];
        if (!std::isfinite(full) || full <= 0.0)
        {
            result.reason = "full-grid k weight is invalid";
            result.occupied_bands = 0;
            return result;
        }
        for (int band = 0; band < weights.nc; ++band)
        {
            const double weight = weights(point,band);
            if (!std::isfinite(weight) || weight < 0.0)
            {
                result.reason = "occupation weight is invalid";
                result.occupied_bands = 0;
                return result;
            }
            if (band < occupied)
            {
                if (std::abs(weight / full - 1.0) > tolerance)
                {
                    exact_insulator = false;
                }
            }
            else if (weight != 0.0)
            {
                exact_insulator = false;
            } // Preserve every density weight; only classify the Berry view.
        }
    }
    result.kind = BerryOccupationKind::ExactInsulator;
    result.reason = "exact insulating occupation";
    if (!exact_insulator)
    {
        result.kind = BerryOccupationKind::LeadingBandManifold;
        result.reason = "leading-band Berry manifold; fractional density weights retained";
    }
    return result;
}

AcceptedFullStateView make_accepted_full_state_view(const UnitaryFullState& state,
    const K_Vectors& grid, const psi::Psi<std::complex<double>>& psi,
    const double electrons, const int nspin, const double tolerance)
{
    state.require_accepted();
    const int channels = nspin == 2 ? 2 : 1;
    if (state.full_points().size() != static_cast<std::size_t>(grid.get_nkstot())
        || psi.get_nk() != grid.get_nkstot()
        || state.weights().nr != channels * grid.get_nkstot())
    {
        throw std::invalid_argument("Accepted Berry view has incompatible full-grid dimensions");
    }
    AcceptedFullStateView view;
    view.state = &state;
    view.grid = &grid;
    view.psi = &psi;
    view.occupation = classify_berry_occupations(state.weights(), grid.wk,
        electrons, nspin, tolerance);
    return view;
}

namespace
{
std::unique_ptr<psi::Psi<std::complex<double>>> make_unitary_psi(
    const UnitaryFullState& state, const Parallel_2D& ao_layout,
    const Parallel_2D& coefficient_layout,
    const std::vector<std::vector<std::complex<double>>>& coefficients)
{
    ModuleBase::timer::start("RTFullState", "make_unitary_psi");
    struct FinishTimer
    {
        ~FinishTimer() { ModuleBase::timer::end("RTFullState", "make_unitary_psi"); }
    } finish_timer;
    const int nk = coefficients.size();
    const int local_rows = coefficient_layout.get_row_size();
    const int local_bands = coefficient_layout.get_col_size();
    const std::size_t local_size = coefficient_layout.get_local_size();
    const auto layout_key = coefficient_key(coefficient_layout);
    int invalid = state.identity().layer != UnitaryStateLayer::Accepted || nk <= 0 || local_rows <= 0
        || state.weights().nr != nk || state.weights().nc != coefficient_layout.get_global_col_size()
        || coefficient_layout.get_global_row_size() != ao_layout.get_global_row_size();
    invalid |= state.coefficient_layout_key() != layout_key;
    for (const auto& block : coefficients) { invalid |= block.size() != local_size; }
#ifdef __MPI
    invalid |= ao_layout.blacs_ctxt != coefficient_layout.blacs_ctxt;
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, ao_layout.comm());
    invalid = rejected;
#endif
    if (invalid) { throw std::invalid_argument("RT full Psi requires accepted compatible coefficients"); }
    // Five-argument owning constructor has no borrowed ngk vector lifetime.
    const bool k_first = true;
    std::unique_ptr<psi::Psi<std::complex<double>>> result(
        new psi::Psi<std::complex<double>>(nk, local_bands, local_rows, local_rows, k_first));
    if (local_size > 0)
    {
        for (int ik = 0; ik < nk; ++ik)
        {
            result->fix_k(ik);
            const auto& block = coefficients[ik];
            std::copy(block.begin(), block.end(), result->get_pointer());
        }
        result->fix_k(0);
    }
    return result;
}
}

std::unique_ptr<psi::Psi<std::complex<double>>> make_unitary_psi(
    const UnitaryFullState& state, const Parallel_2D& ao_layout,
    const Parallel_2D& coefficient_layout)
{
    return make_unitary_psi(state, ao_layout, coefficient_layout, state.coefficients());
}

std::vector<std::vector<std::complex<double>>> pack_unitary_psi(
    psi::Psi<std::complex<double>>& source, const int nks,
    const Parallel_2D& ao_layout, const Parallel_2D& coefficient_layout)
{
    const std::size_t local_size = coefficient_layout.get_local_size();
    const std::size_t actual_size = static_cast<std::size_t>(source.get_nbasis()) * source.get_nbands();
    int invalid = local_size != actual_size || nks != source.get_nk();
#ifdef __MPI
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, ao_layout.comm());
    invalid = rejected;
#endif
    if (invalid) { throw std::invalid_argument("Accepted Psi does not match the representative coefficient layout"); }
    std::vector<std::vector<std::complex<double>>> result(nks);
    const int original_k = source.get_current_k();
    struct RestoreK
    {
        psi::Psi<std::complex<double>>& source;
        int index;
        ~RestoreK() { source.fix_k(index); }
    } restore_k = {source, original_k};
    for (int k = 0; k < nks; ++k)
    {
        source.fix_k(k);
        if (local_size > 0)
        {
            const auto* data = source.get_pointer();
            result[k].assign(data, data + local_size);
        }
    }
    return result;
}

std::unique_ptr<psi::Psi<std::complex<double>>> restore_shg_accepted_psi(
    const UnitaryFullState& state, const ModuleSymmetry::Symmetry_rotation_k& sewing,
    const K_Vectors& representatives, const K_Vectors::UnitaryStarMap& mapping,
    psi::Psi<std::complex<double>>& accepted_representatives,
    const Parallel_2D& ao_layout, const Parallel_2D& coefficient_layout,
    const ModuleSymmetry::ShgSewingSnapshot& snapshot)
{
    ModuleBase::timer::start("RTFullState", "restore_shg_accepted_psi");
    struct FinishTimer
    {
        ~FinishTimer() { ModuleBase::timer::end("RTFullState", "restore_shg_accepted_psi"); }
    } finish_timer;
    state.require_accepted();
    const auto& identity = state.identity();
    const int nks = representatives.get_nks();
    const auto packed = pack_unitary_psi(accepted_representatives, nks, ao_layout, coefficient_layout);
    const auto layer = ModuleSymmetry::SewingTimeLayer::Endpoint;
    const auto restored = sewing.restore_shg_wfc_full_order(representatives, mapping, packed,
        ao_layout, coefficient_layout, snapshot, identity.a_ha, identity.electronic_step, layer);
    return make_unitary_psi(state, ao_layout, coefficient_layout, restored);
}

void validate_unitary_density_source(const ModuleBase::matrix& weights,
    const UnitaryStateIdentity& identity, const int representatives, const int channels,
    const int bands, const std::size_t sewing_generation, const Parallel_2D& layout)
{
    UnitaryDensitySourceValidator validator;
    validator.validate(weights, identity, representatives, channels, bands, sewing_generation, layout);
}

void UnitaryDensitySourceValidator::validate(const ModuleBase::matrix& weights,
    const UnitaryStateIdentity& identity, const int representatives, const int channels,
    const int bands, const std::size_t sewing_generation, const Parallel_2D& layout)
{
    int invalid = representatives <= 0 || bands <= 0 || (channels != 1 && channels != 2)
        || representatives > std::numeric_limits<int>::max() / 2
        || weights.nr != channels * representatives || weights.nc != bands || !weights.c
        || (weights.nr > 0 && bands > std::numeric_limits<int>::max() / weights.nr)
        || identity.layer != UnitaryStateLayer::Trial || identity.electronic_step < 0
        || identity.scf_iteration < 0 || !std::isfinite(identity.time) || identity.time < 0.0
        || !std::isfinite(identity.a_ha.x) || !std::isfinite(identity.a_ha.y) || !std::isfinite(identity.a_ha.z)
        || identity.sewing_generation != sewing_generation;
#ifdef __MPI
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, layout.comm());
    invalid = rejected;
#endif
    if (invalid) { throw std::invalid_argument("Streamed density source has invalid weights/frame"); }
#ifdef __MPI
    const int metadata[] = {representatives, channels, bands, identity.electronic_step, identity.scf_iteration};
    int metadata_min[5];
    int metadata_max[5];
    Parallel_Reduce::reduce_comm(metadata, metadata_min, 5, MPI_MIN, layout.comm());
    Parallel_Reduce::reduce_comm(metadata, metadata_max, 5, MPI_MAX, layout.comm());
    for (int i = 0; i < 5; ++i) { invalid |= metadata_min[i] != metadata_max[i]; }
    if (invalid) { throw std::invalid_argument("Streamed density weights have rank-inconsistent shape"); }
#endif
    const int count = weights.nr * bands;
    int changed = weights_.size() != static_cast<std::size_t>(count);
    if (!changed)
    {
        changed = !std::equal(weights_.begin(), weights_.end(), weights.c);
    }
#ifdef __MPI
    int any_changed = 0;
    Parallel_Reduce::reduce_comm(&changed, &any_changed, 1, MPI_MAX, layout.comm());
    changed = any_changed;
#endif
    if (!changed) { return; }
    for (int i = 0; i < count; ++i)
    {
        invalid |= !std::isfinite(weights.c[i]) || weights.c[i] < 0.0;
    }
#ifdef __MPI
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, layout.comm());
    invalid = rejected;
#endif
    if (invalid) { throw std::invalid_argument("Streamed density source has invalid weights"); }
#ifdef __MPI

    std::vector<double> minimum(count);
    std::vector<double> maximum(count);
    Parallel_Reduce::reduce_comm(weights.c, minimum.data(), count, MPI_MIN, layout.comm());
    Parallel_Reduce::reduce_comm(weights.c, maximum.data(), count, MPI_MAX, layout.comm());
    if (minimum != maximum) { throw std::invalid_argument("Streamed density frozen weights differ across ranks"); }
#endif
    weights_.assign(weights.c, weights.c + count);
}

UnitaryFullState restore_unitary_state_impl(
    const ModuleSymmetry::Symmetry_rotation_k& sewing, const K_Vectors& representatives,
    const K_Vectors::UnitaryStarMap& mapping, const ModuleBase::matrix& representative_weights,
    const std::vector<std::vector<std::complex<double>>>& representative_coefficients,
    const std::vector<std::vector<std::complex<double>>>& representative_dmk,
    const UnitaryStateIdentity& identity, const Parallel_2D& ao_layout,
    const Parallel_2D& coefficient_layout, const ModuleSymmetry::ShgSewingSnapshot* snapshot,
    const bool include_coefficients)
{
    ModuleBase::timer::start("RTFullState", "restore_unitary_state_impl");
    struct FinishTimer
    {
        ~FinishTimer() { ModuleBase::timer::end("RTFullState", "restore_unitary_state_impl"); }
    } finish_timer;
    const int nk = representatives.kstars.size();
    const int nbands = coefficient_layout.get_global_col_size();
    const int channels = representative_weights.nr == 2 * nk ? 2 : 1;
    const bool restore_coefficients = include_coefficients && identity.layer == UnitaryStateLayer::Accepted;
    int invalid = nk <= 0 || nbands <= 0 || representative_weights.nr != channels * nk
        || representative_weights.nc != nbands || representative_weights.c == nullptr
        || representative_dmk.size() != static_cast<std::size_t>(representative_weights.nr)
        || (restore_coefficients
            && representative_coefficients.size() != static_cast<std::size_t>(representative_weights.nr))
        || identity.electronic_step < 0 || identity.scf_iteration < 0
        || !std::isfinite(identity.time) || identity.time < 0.0
        || !std::isfinite(identity.a_ha.x) || !std::isfinite(identity.a_ha.y) || !std::isfinite(identity.a_ha.z)
        || identity.sewing_generation != sewing.get_sewing_generation()
        || (identity.layer != UnitaryStateLayer::Trial && identity.layer != UnitaryStateLayer::Accepted);
    if (!invalid)
    {
        for (int row = 0; row < representative_weights.nr; ++row)
        {
            for (int band = 0; band < nbands; ++band)
            {
                const double value = representative_weights(row,band);
                invalid |= !std::isfinite(value) || value < 0.0;
            }
        }
    }
#ifdef __MPI
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, ao_layout.comm());
    invalid = rejected;
#endif
    if (invalid) { throw std::invalid_argument("RT full-state snapshot has invalid source/weight metadata"); }
#ifdef __MPI
    const int metadata[7] = {identity.electronic_step, identity.scf_iteration,
        static_cast<int>(identity.layer), nk, nbands, channels, restore_coefficients};
    int minimum[7];
    int maximum[7];
    Parallel_Reduce::reduce_comm(metadata, minimum, 7, MPI_MIN, ao_layout.comm());
    Parallel_Reduce::reduce_comm(metadata, maximum, 7, MPI_MAX, ao_layout.comm());
    for (int i = 0; i < 7; ++i) { invalid |= minimum[i] != maximum[i]; }
    const double endpoint[4] = {identity.time, identity.a_ha.x, identity.a_ha.y, identity.a_ha.z};
    double endpoint_min[4];
    double endpoint_max[4];
    Parallel_Reduce::reduce_comm(endpoint, endpoint_min, 4, MPI_MIN, ao_layout.comm());
    Parallel_Reduce::reduce_comm(endpoint, endpoint_max, 4, MPI_MAX, ao_layout.comm());
    for (int i = 0; i < 4; ++i) { invalid |= endpoint_min[i] != endpoint_max[i]; }
    unsigned long long version_min = 0;
    unsigned long long version_max = 0;
    Parallel_Reduce::reduce_comm(&identity.source_version, &version_min, 1, MPI_MIN, ao_layout.comm());
    Parallel_Reduce::reduce_comm(&identity.source_version, &version_max, 1, MPI_MAX, ao_layout.comm());
    invalid |= version_min != version_max;
    if (invalid) { throw std::invalid_argument("RT full-state snapshot has rank-inconsistent source identity"); }
    const int count = representative_weights.nr * nbands;
    std::vector<double> weights_min(count);
    std::vector<double> weights_max(count);
    Parallel_Reduce::reduce_comm(representative_weights.c, weights_min.data(), count, MPI_MIN, ao_layout.comm());
    Parallel_Reduce::reduce_comm(representative_weights.c, weights_max.data(), count, MPI_MAX, ao_layout.comm());
    if (weights_min != weights_max) { throw std::invalid_argument("RT frozen weights differ across ranks"); }
#endif
    UnitaryFullState result;
    // DM restoration validates mapping and divides its existing weights once.
    ModuleSymmetry::RestorationWorkCounts dm_work;
    ModuleSymmetry::RestorationWorkCounts wfc_work;
    if (snapshot != nullptr)
    {
        const auto layer = ModuleSymmetry::SewingTimeLayer::Endpoint;
        result.dmk_ = sewing.restore_shg_dm_full_order(representatives, mapping, representative_dmk,
            ao_layout, *snapshot, identity.a_ha, identity.electronic_step, layer, dm_work);
        if (restore_coefficients)
        {
            result.coefficients_ = sewing.restore_shg_wfc_full_order(representatives, mapping,
                representative_coefficients, ao_layout, coefficient_layout, *snapshot,
                identity.a_ha, identity.electronic_step, layer, wfc_work);
        }
    }
    else
    {
        result.dmk_ = sewing.restore_unitary_dm_full_order(representatives, mapping, representative_dmk,
            ao_layout, dm_work);
        if (restore_coefficients)
        {
            result.coefficients_ = sewing.restore_unitary_wfc_full_order(
                representatives, mapping, representative_coefficients, ao_layout, coefficient_layout, wfc_work);
        }
    }
    result.restored_dm_gemm_calls_ = 2 * dm_work.dense_members;
    result.restored_wfc_gemm_calls_ = wfc_work.dense_members;
    result.set_restored_metadata(identity, ao_layout, coefficient_layout, mapping, representative_weights);
    return result;
}

void UnitaryFullState::set_restored_metadata(const UnitaryStateIdentity& identity,
    const Parallel_2D& ao_layout, const Parallel_2D& coefficient_layout,
    const K_Vectors::UnitaryStarMap& mapping, const ModuleBase::matrix& representative_weights)
{
    identity_ = identity;
    coefficient_layout_key_ = coefficient_key(coefficient_layout);
    ao_layout_key_ = coefficient_key(ao_layout);
    const int nk = mapping.star_sizes.size();
    const int nbands = representative_weights.nc;
    const int channels = representative_weights.nr / nk;
    const int full_nk = mapping.full_points.size();
    const int rows = channels * full_nk;
    weights_.create(rows, nbands);
    for (int spin = 0; spin < channels; ++spin)
    {
        for (int member = 0; member < full_nk; ++member)
        {
            const int representative = mapping.representative_indices[member];
            const int source = spin * nk + representative;
            const int target = spin * full_nk + member;
            for (int band = 0; band < nbands; ++band)
            {
                weights_(target,band) = representative_weights(source,band) / mapping.star_sizes[representative];
            }
        }
    }
    full_points_ = mapping.full_points;
}

UnitaryFullState restore_static_unitary_state(
    const ModuleSymmetry::Symmetry_rotation_k& sewing, const K_Vectors& representatives,
    const K_Vectors::UnitaryStarMap& mapping, const ModuleBase::matrix& weights,
    const std::vector<std::vector<std::complex<double>>>& coefficients,
    const std::vector<std::vector<std::complex<double>>>& density,
    const UnitaryStateIdentity& identity, const Parallel_2D& ao_layout,
    const Parallel_2D& coefficient_layout)
{
    const ModuleSymmetry::ShgSewingSnapshot* snapshot = nullptr;
    return restore_unitary_state_impl(sewing, representatives, mapping, weights,
        coefficients, density, identity, ao_layout, coefficient_layout, snapshot, true);
}

UnitaryFullState restore_shg_unitary_state(
    const ModuleSymmetry::Symmetry_rotation_k& sewing, const K_Vectors& representatives,
    const K_Vectors::UnitaryStarMap& mapping, const ModuleBase::matrix& weights,
    const std::vector<std::vector<std::complex<double>>>& coefficients,
    const std::vector<std::vector<std::complex<double>>>& density,
    const UnitaryStateIdentity& identity, const Parallel_2D& ao_layout,
    const Parallel_2D& coefficient_layout, const ModuleSymmetry::ShgSewingSnapshot& snapshot)
{
    return restore_shg_unitary_state(sewing, representatives, mapping, weights,
        coefficients, density, identity, ao_layout, coefficient_layout, snapshot, true);
}

UnitaryFullState restore_shg_unitary_state(
    const ModuleSymmetry::Symmetry_rotation_k& sewing, const K_Vectors& representatives,
    const K_Vectors::UnitaryStarMap& mapping, const ModuleBase::matrix& weights,
    const std::vector<std::vector<std::complex<double>>>& coefficients,
    const std::vector<std::vector<std::complex<double>>>& density,
    const UnitaryStateIdentity& identity, const Parallel_2D& ao_layout,
    const Parallel_2D& coefficient_layout, const ModuleSymmetry::ShgSewingSnapshot& snapshot,
    const bool include_coefficients)
{
    const auto* view = &snapshot;
    return restore_unitary_state_impl(sewing, representatives, mapping, weights,
        coefficients, density, identity, ao_layout, coefficient_layout, view, include_coefficients);
}

UnitaryFullState restore_identity_full_state(
    const K_Vectors& representatives, const K_Vectors::UnitaryStarMap& mapping,
    const ModuleBase::matrix& full_weights,
    std::vector<std::vector<std::complex<double>>> full_coefficients,
    const std::vector<std::vector<std::complex<double>>>& full_dmk,
    const UnitaryStateIdentity& identity, const Parallel_2D& ao_layout,
    const Parallel_2D& coefficient_layout)
{
    const int full_nk = static_cast<int>(mapping.full_points.size());
    const int channels = full_weights.nr == full_nk ? 1
        : (full_weights.nr == 2 * full_nk ? 2 : 0);
    const std::size_t ao_size = ao_layout.get_local_size();
    const std::size_t coefficient_size = coefficient_layout.get_local_size();
    int invalid = !is_identity_full_bz_map(representatives, mapping)
        || channels == 0 || full_weights.nc != coefficient_layout.get_global_col_size()
        || coefficient_layout.get_global_row_size() != ao_layout.get_global_row_size()
        || full_dmk.size() != static_cast<std::size_t>(full_weights.nr)
        || (identity.layer == UnitaryStateLayer::Accepted
            && full_coefficients.size() != static_cast<std::size_t>(full_weights.nr))
        || (identity.layer != UnitaryStateLayer::Trial
            && identity.layer != UnitaryStateLayer::Accepted)
        || identity.electronic_step < 0 || identity.scf_iteration < 0
        || !std::isfinite(identity.time) || identity.time < 0.0
        || !std::isfinite(identity.a_ha.x) || !std::isfinite(identity.a_ha.y)
        || !std::isfinite(identity.a_ha.z) || full_weights.c == nullptr;
    if (!invalid)
    {
        for (int row = 0; row < full_weights.nr; ++row)
        {
            for (int band = 0; band < full_weights.nc; ++band)
            {
                invalid |= !std::isfinite(full_weights(row, band)) || full_weights(row, band) < 0.0;
            }
        }
        for (const auto& block : full_dmk) { invalid |= block.size() != ao_size; }
        if (identity.layer == UnitaryStateLayer::Accepted)
        {
            for (const auto& block : full_coefficients) { invalid |= block.size() != coefficient_size; }
        }
    }
#ifdef __MPI
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, ao_layout.comm());
    invalid = rejected;
    if (!invalid)
    {
        const int metadata[5] = {identity.electronic_step, identity.scf_iteration,
            static_cast<int>(identity.layer), full_nk, channels};
        int minimum[5];
        int maximum[5];
        Parallel_Reduce::reduce_comm(metadata, minimum, 5, MPI_MIN, ao_layout.comm());
        Parallel_Reduce::reduce_comm(metadata, maximum, 5, MPI_MAX, ao_layout.comm());
        for (int i = 0; i < 5; ++i) { invalid |= minimum[i] != maximum[i]; }
        const int count = full_weights.nr * full_weights.nc;
        std::vector<double> weights_min(count);
        std::vector<double> weights_max(count);
        Parallel_Reduce::reduce_comm(full_weights.c, weights_min.data(), count, MPI_MIN, ao_layout.comm());
        Parallel_Reduce::reduce_comm(full_weights.c, weights_max.data(), count, MPI_MAX, ao_layout.comm());
        invalid |= weights_min != weights_max;
    }
#endif
    if (invalid) { throw std::invalid_argument("RT identity full-state source is invalid"); }

    UnitaryFullState result;
    result.identity_ = identity;
    result.coefficient_layout_key_ = coefficient_key(coefficient_layout);
    result.ao_layout_key_ = coefficient_key(ao_layout);
    result.dmk_ = full_dmk;
    if (identity.layer == UnitaryStateLayer::Accepted) { result.coefficients_ = std::move(full_coefficients); }
    result.weights_.create(full_weights.nr, full_weights.nc);
    std::copy(full_weights.c, full_weights.c + full_weights.nr * full_weights.nc, result.weights_.c);
    result.full_points_ = mapping.full_points;
    return result;
}

namespace
{
template <typename T>
void snapshot_scalar(std::ostream& output, const T value)
{
    output.write(reinterpret_cast<const char*>(&value), sizeof(T));
}

void snapshot_identity(std::ostream& output, const UnitaryStateIdentity& identity)
{
    snapshot_scalar<std::uint64_t>(output, identity.electronic_step);
    snapshot_scalar<std::uint64_t>(output, identity.scf_iteration);
    snapshot_scalar<std::uint64_t>(output, identity.source_version);
    snapshot_scalar<std::uint64_t>(output, identity.sewing_generation);
    snapshot_scalar(output, identity.time);
    snapshot_scalar(output, identity.a_ha.x);
    snapshot_scalar(output, identity.a_ha.y);
    snapshot_scalar(output, identity.a_ha.z);
}

void snapshot_layout(std::ostream& output, const Parallel_2D& layout)
{
    const auto key = coefficient_key(layout);
    for (std::size_t i = 0; i < 9; ++i) { snapshot_scalar<std::uint64_t>(output, key[i]); }
    for (int i = 0; i < layout.get_row_size(); ++i)
    { snapshot_scalar<std::uint64_t>(output, layout.local2global_row(i)); }
    for (int i = 0; i < layout.get_col_size(); ++i)
    { snapshot_scalar<std::uint64_t>(output, layout.local2global_col(i)); }
}

void snapshot_block(std::ostream& output, const std::complex<double>* values, const std::size_t size)
{
    static_assert(sizeof(std::complex<double>) == 2*sizeof(double), "Snapshot requires complex double pair representation");
    static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559, "Snapshot requires IEEE binary64");
    const auto maximum = static_cast<std::size_t>(std::numeric_limits<std::streamsize>::max());
    if (size > maximum/sizeof(std::complex<double>))
    { throw std::overflow_error("Snapshot block exceeds stream capacity"); }
    snapshot_scalar<std::uint64_t>(output, size);
    if (size > 0)
    {
        const auto bytes = static_cast<std::streamsize>(size*sizeof(std::complex<double>));
        output.write(reinterpret_cast<const char*>(values), bytes);
    }
}

void snapshot_blocks(std::ostream& output, const std::vector<std::vector<std::complex<double>>>& blocks)
{
    snapshot_scalar<std::uint64_t>(output, blocks.size());
    for (const auto& block : blocks) { snapshot_block(output, block.data(), block.size()); }
}

void require_snapshot_blocks(const std::vector<std::vector<std::complex<double>>>& blocks,
                             const std::size_t count, const std::size_t size)
{
    if (blocks.size() != count) { throw std::invalid_argument("Snapshot k/spin count mismatch"); }
    for (const auto& block : blocks)
    {
        if (block.size() != size) { throw std::invalid_argument("Snapshot local block size mismatch"); }
    }
}
}

void write_unitary_state_snapshot(std::ostream& output, const UnitaryFullState& state,
    const Parallel_2D& ao_layout, const Parallel_2D& coefficient_layout,
    const std::vector<std::vector<std::complex<double>>>& hamiltonian,
    const std::vector<std::vector<std::complex<double>>>& overlap)
{
    state.require_accepted();
    if (coefficient_key(ao_layout) != state.ao_layout_key()
        || coefficient_key(coefficient_layout) != state.coefficient_layout_key())
    { throw std::invalid_argument("Snapshot layout does not own the accepted state"); }
    const std::size_t count = state.weights().nr;
    const std::size_t ao_size = ao_layout.get_local_size();
    const std::size_t coefficient_size = coefficient_layout.get_local_size();
    require_snapshot_blocks(state.coefficients(), count, coefficient_size);
    require_snapshot_blocks(state.dmk(), count, ao_size);
    require_snapshot_blocks(hamiltonian, count, ao_size);
    require_snapshot_blocks(overlap, count, ao_size);
    output.write("RTFS0001", 8);
    snapshot_scalar<std::uint64_t>(output, UINT64_C(0x0102030405060708));
    snapshot_identity(output, state.identity());
    snapshot_layout(output, ao_layout);
    snapshot_layout(output, coefficient_layout);
    snapshot_scalar<std::uint64_t>(output, state.full_points().size());
    for (const auto& point : state.full_points())
    {
        snapshot_scalar(output, point.x);
        snapshot_scalar(output, point.y);
        snapshot_scalar(output, point.z);
    }
    snapshot_scalar<std::uint64_t>(output, state.weights().nr);
    snapshot_scalar<std::uint64_t>(output, state.weights().nc);
    for (int k = 0; k < state.weights().nr; ++k)
    {
        for (int band = 0; band < state.weights().nc; ++band)
        { snapshot_scalar(output, state.weights()(k, band)); }
    }
    snapshot_blocks(output, state.coefficients());
    snapshot_blocks(output, state.dmk());
    snapshot_blocks(output, hamiltonian);
    snapshot_blocks(output, overlap);
    output.flush();
    if (!output) { throw std::runtime_error("Cannot write accepted state snapshot"); }
}

void write_unitary_edmk_snapshot(std::ostream& output, const UnitaryFullState& state,
    const Parallel_2D& ao_layout, const std::vector<const std::complex<double>*>& energy_density)
{
    state.require_accepted();
    if (coefficient_key(ao_layout) != state.ao_layout_key()
        || energy_density.size() != static_cast<std::size_t>(state.weights().nr))
    { throw std::invalid_argument("EDMK snapshot layout or k/spin count mismatch"); }
    const std::size_t size = ao_layout.get_local_size();
    for (const auto* block : energy_density)
    {
        if (size > 0 && block == nullptr) { throw std::invalid_argument("Missing EDMK snapshot block"); }
    }
    output.write("RTED0001", 8);
    snapshot_scalar<std::uint64_t>(output, UINT64_C(0x0102030405060708));
    snapshot_identity(output, state.identity());
    snapshot_layout(output, ao_layout);
    snapshot_scalar<std::uint64_t>(output, energy_density.size());
    for (const auto* block : energy_density) { snapshot_block(output, block, size); }
    output.flush();
    if (!output) { throw std::runtime_error("Cannot write consumer EDMK snapshot"); }
}
}
