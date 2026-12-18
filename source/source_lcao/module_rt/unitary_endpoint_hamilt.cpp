#include "unitary_endpoint_hamilt.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/parallel_reduce.h"
#include "source_base/spatial_kernel_scope.h"
#include "source_base/timer.h"
#include "source_cell/unitcell.h"
#include "real_space_hs_history.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#if defined(_OPENMP) && _OPENMP >= 200805
#include <omp.h>
#endif

namespace ModuleRT
{
namespace
{
std::vector<int> endpoint_layout_key(const Parallel_Orbitals& layout)
{
    std::vector<int> key = {layout.get_global_row_size(), layout.get_global_col_size(),
        layout.get_row_size(), layout.get_col_size(), layout.get_block_size(),
        layout.get_dim0(), layout.get_dim1(), layout.get_coord_row(), layout.get_coord_col()};
#ifdef __MPI
    key.insert(key.end(), layout.desc, layout.desc + 9);
#endif
    return key;
}

bool same_source(const UnitaryStateIdentity& a, const UnitaryStateIdentity& b)
{
    return a.layer == b.layer && a.electronic_step == b.electronic_step
        && a.scf_iteration == b.scf_iteration && a.source_version == b.source_version
        && a.sewing_generation == b.sewing_generation && a.time == b.time
        && a.a_ha.x == b.a_ha.x && a.a_ha.y == b.a_ha.y && a.a_ha.z == b.a_ha.z;
}

void reject_collectively(int invalid, const Parallel_Orbitals& layout)
{
#ifdef __MPI
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, layout.comm());
    invalid = rejected;
#endif
    if (invalid) { throw std::invalid_argument("RT full-grid endpoint has incompatible source/layout/matrices"); }
}
}

UnitaryEndpointHamilt::UnitaryEndpointHamilt(const UnitaryFullState& state,
    const UnitaryStateIdentity& matrix_source, const K_Vectors& full_grid,
    const Parallel_Orbitals& layout,
    const std::vector<std::vector<std::complex<double>>>& h,
    const std::vector<std::vector<std::complex<double>>>& s) : layout_(layout)
{
    const auto key = endpoint_layout_key(layout);
    const std::size_t count = state.dmk().size();
    const std::size_t local_size = layout.get_local_size();
    const std::size_t nk = state.full_points().size();
    int invalid = state.identity().layer != UnitaryStateLayer::Accepted
        || !same_source(state.identity(), matrix_source) || state.ao_layout_key() != key
        || count == 0 || nk == 0 || h.size() != count || s.size() != count
        || full_grid.get_nks() != static_cast<int>(count) || full_grid.para_k.kpar != 1
        || full_grid.kvec_d.size() != count || full_grid.isk.size() != count
        || layout.get_global_row_size() != layout.get_global_col_size();
    if (!invalid)
    {
        for (std::size_t k = 0; k < count; ++k)
        {
            invalid |= h[k].size() != local_size || s[k].size() != local_size;
            const auto& point = state.full_points()[k % nk];
            const auto& supplied = full_grid.kvec_d[k];
            invalid |= point.x != supplied.x || point.y != supplied.y || point.z != supplied.z
                || full_grid.isk[k] != static_cast<int>(k / nk);
            for (const auto& value : h[k])
            {
                invalid |= !std::isfinite(value.real()) || !std::isfinite(value.imag());
            }
            for (const auto& value : s[k])
            {
                invalid |= !std::isfinite(value.real()) || !std::isfinite(value.imag());
            }
        }
    }
    reject_collectively(invalid, layout);
    identity_ = matrix_source;
    layout_key_ = key;
    full_points_ = state.full_points();
    h_ = h;
    s_ = s;
    // BLAS consumers can require a non-null pointer even for empty local blocks.
    for (auto& block : h_) { if (block.empty()) { block.resize(1, 0.0); } }
    for (auto& block : s_) { if (block.empty()) { block.resize(1, 0.0); } }
    this->classname = "RT full-grid accepted endpoint";
}

void UnitaryEndpointHamilt::require_source(const UnitaryFullState& state) const
{
    const auto key = endpoint_layout_key(layout_);
    int invalid = !same_source(identity_, state.identity())
        || state.identity().layer != UnitaryStateLayer::Accepted
        || state.ao_layout_key() != layout_key_ || key != layout_key_
        || state.dmk().size() != h_.size();
    invalid |= state.full_points().size() != full_points_.size();
    if (!invalid)
    {
        for (std::size_t k = 0; k < full_points_.size(); ++k)
        {
            const auto& a = state.full_points()[k];
            const auto& b = full_points_[k];
            invalid |= a.x != b.x || a.y != b.y || a.z != b.z;
        }
    }
    reject_collectively(invalid, layout_);
}

double UnitaryEndpointHamilt::band_energy(const UnitaryFullState& state) const
{
    this->require_source(state);
    std::vector<const std::complex<double>*> blocks;
    blocks.reserve(h_.size());
    for (const auto& block : h_) { blocks.push_back(block.data()); }
    return endpoint_band_energy(layout_, state.dmk(), blocks);
}

double endpoint_band_energy(const Parallel_Orbitals& layout,
                            const std::vector<std::vector<std::complex<double>>>& dmk,
                            const std::vector<const std::complex<double>*>& h)
{
    // DMK already includes the band and k weights and is stored with the
    // conjugation on its first orbital index, matching H's column-major layout.
    const std::size_t local_size = layout.get_local_size();
    int invalid = h.size() != dmk.size();
    for (const auto& block : dmk) { invalid |= block.size() != local_size; }
    for (const auto* block : h) { invalid |= local_size && !block; }
    reject_collectively(invalid, layout);
    double local_energy = 0.0;
    for (std::size_t k = 0; k < dmk.size(); ++k)
    {
        for (std::size_t entry = 0; entry < local_size; ++entry)
        {
            local_energy += (dmk[k][entry] * h[k][entry]).real();
        }
    }
    double energy = local_energy;
#ifdef __MPI
    Parallel_Reduce::reduce_comm(&local_energy, &energy, 1, MPI_SUM, layout.comm());
#endif
    return energy;
}

void UnitaryEndpointHamilt::updateHk(const int ik)
{
    const auto key = endpoint_layout_key(layout_);
    int invalid = key != layout_key_ || ik < 0 || static_cast<std::size_t>(ik) >= h_.size();
#ifdef __MPI
    int minimum_index = 0;
    int maximum_index = 0;
    Parallel_Reduce::reduce_comm(&ik, &minimum_index, 1, MPI_MIN, layout_.comm());
    Parallel_Reduce::reduce_comm(&ik, &maximum_index, 1, MPI_MAX, layout_.comm());
    invalid |= minimum_index != maximum_index;
#endif
    reject_collectively(invalid, layout_);
    active_ = ik;
}

void UnitaryEndpointHamilt::matrix(hamilt::MatrixBlock<std::complex<double>>& h,
                                  hamilt::MatrixBlock<std::complex<double>>& s)
{
    const auto key = endpoint_layout_key(layout_);
    const int invalid = key != layout_key_;
    reject_collectively(invalid, layout_);
    h.p = h_[active_].data();
    s.p = s_[active_].data();
    h.row = layout_.get_row_size();
    s.row = layout_.get_row_size();
    h.col = layout_.get_col_size();
    s.col = layout_.get_col_size();
#ifdef __MPI
    h.desc = layout_.desc;
    s.desc = layout_.desc;
#else
    h.desc = nullptr;
    s.desc = nullptr;
#endif
}

namespace
{
template <typename TR>
ModuleBase::Vector3<double> validate_fold_source(
    const UnitaryFullState& state, const K_Vectors& full_grid,
    const Parallel_Orbitals& layout, const UnitCell& cell,
    const module_rt::RealSpaceHSHistory<TR>& history)
{
    const auto& source = state.identity();
    const std::size_t nk = state.full_points().size();
    const std::size_t count = state.dmk().size();
    const std::size_t channels = nk > 0 ? count / nk : 0;
    const auto key = endpoint_layout_key(layout);
    int invalid = source.layer != UnitaryStateLayer::Accepted || source.source_version == 0 || !history.ready()
        || history.electronic_step() != source.electronic_step
        || history.source_version() != source.source_version || history.layout_owner() != &layout
        || history.source_layout_key() != key
        || nk == 0 || (channels != 1 && channels != 2) || count != channels * nk
        || history.spin_count() != channels || key != state.ao_layout_key()
        || full_grid.get_nks() != static_cast<int>(count) || full_grid.para_k.kpar != 1
        || full_grid.kvec_d.size() != count || full_grid.isk.size() != count;
    reject_collectively(invalid, layout);
    const auto& a = source.a_ha;
    const double phase_x = (a * cell.a1) * cell.lat0;
    const double phase_y = (a * cell.a2) * cell.lat0;
    const double phase_z = (a * cell.a3) * cell.lat0;
    const ModuleBase::Vector3<double> lattice_phase(phase_x, phase_y, phase_z);
    invalid = !std::isfinite(phase_x) || !std::isfinite(phase_y) || !std::isfinite(phase_z);
    reject_collectively(invalid, layout);
#ifdef __MPI
    const double phase_components[3] = {phase_x, phase_y, phase_z};
    double minimum_phase[3];
    double maximum_phase[3];
    Parallel_Reduce::reduce_comm(phase_components, minimum_phase, 3, MPI_MIN, layout.comm());
    Parallel_Reduce::reduce_comm(phase_components, maximum_phase, 3, MPI_MAX, layout.comm());
    for (int component = 0; component < 3; ++component)
    {
        invalid |= minimum_phase[component] != maximum_phase[component];
    }
    reject_collectively(invalid, layout);
#endif
    return lattice_phase;
}
} // namespace

template <typename TR>
bool can_defer_unitary_endpoint(
    const UnitaryFullState& state, const K_Vectors& full_grid,
    const Parallel_Orbitals& layout, const UnitCell& cell,
    const module_rt::RealSpaceHSHistory<TR>& history)
{
    const auto phase = validate_fold_source(state, full_grid, layout, cell, history);
    const auto& points = state.full_points();
    // Outside the first reciprocal cell, leave phase evaluation to the full path.
    int eager = history.spin_count() != 1 || layout.get_global_row_size() != layout.get_global_col_size();
    for (std::size_t k = 0; k < points.size() && !eager; ++k)
    {
        const auto& point = points[k];
        const auto& supplied = full_grid.kvec_d[k];
        eager = full_grid.isk[k] != 0 || point.x != supplied.x || point.y != supplied.y
             || point.z != supplied.z || std::abs(point.x) > 1.0 || std::abs(point.y) > 1.0
             || std::abs(point.z) > 1.0;
    }
    if (!eager)
    {
        try
        {
            const int leading = std::max(layout.get_row_size(), 1);
            const std::size_t size = std::max<std::size_t>(layout.get_local_size(), 1);
            eager = !history.bounded_endpoint_fold(phase, leading, size);
        }
        catch (const std::exception&)
        {
            eager = 1;
        }
    }
#ifdef __MPI
    Parallel_Reduce::reduce_comm_in_place(&eager, 1, MPI_MAX, layout.comm());
#endif
    return eager == 0;
}

template bool can_defer_unitary_endpoint<double>(
    const UnitaryFullState&, const K_Vectors&, const Parallel_Orbitals&, const UnitCell&,
    const module_rt::RealSpaceHSHistory<double>&);
template bool can_defer_unitary_endpoint<std::complex<double>>(
    const UnitaryFullState&, const K_Vectors&, const Parallel_Orbitals&, const UnitCell&,
    const module_rt::RealSpaceHSHistory<std::complex<double>>&);

template <typename TR>
std::unique_ptr<UnitaryEndpointHamilt> fold_unitary_endpoint(
    const UnitaryFullState& state, const K_Vectors& full_grid,
    const Parallel_Orbitals& layout, const UnitCell& cell,
    const module_rt::RealSpaceHSHistory<TR>& history)
{
    ModuleBase::timer::start("RTEndpoint", "fold_unitary_endpoint");
    struct FinishTimer
    {
        ~FinishTimer() { ModuleBase::timer::end("RTEndpoint", "fold_unitary_endpoint"); }
    } finish_timer;
    const auto lattice_phase = validate_fold_source(state, full_grid, layout, cell, history);
    const auto& source = state.identity();
    const auto& a = source.a_ha;
    const std::size_t nk = state.full_points().size();
    const std::size_t count = state.dmk().size();
    int invalid = 0;
    const std::size_t local_size = layout.get_local_size();
    const std::size_t buffer_size = std::max<std::size_t>(local_size, 1);
    const int leading_dimension = std::max(layout.get_row_size(), 1);
    const int column_major = 1;
    std::vector<std::vector<std::complex<double>>> h(count);
    std::vector<std::vector<std::complex<double>>> s(count);
    try
    {
        const auto phase = history.phase_map(lattice_phase);
        const auto fold_point = [&](std::size_t k)
        {
            h[k].resize(buffer_size);
            s[k].resize(buffer_size);
            const std::size_t spin = k / nk;
            const auto& point = state.full_points()[k % nk];
            history.fold(spin, point, a, phase, leading_dimension, column_major, h[k], s[k]);
            h[k].resize(local_size);
            s[k].resize(local_size);
        };
#if defined(_OPENMP) && _OPENMP >= 200805
        // Each worker owns a complete local H/S block. With one active
        // level, folding_HR_td's pair loops run serially in their original
        // image order. Leave nested-team configurations on the usual path.
        const char* mode = std::getenv("ABACUS_RT_ENDPOINT_FOLD");
        if (ModuleBase::SpatialKernelScope::use_fixed(mode, "k") && omp_get_max_active_levels() == 1)
        {
#pragma omp parallel for schedule(static) reduction(|:invalid)
            for (std::size_t k = 0; k < count; ++k)
            {
                try
                {
                    fold_point(k);
                }
                catch (...)
                {
                    invalid = 1;
                }
            }
        }
        else
#endif
        {
            for (std::size_t k = 0; k < count; ++k)
            {
                fold_point(k);
            }
        }
    }
    catch (const std::exception&)
    {
        invalid = 1;
    }
    // Local folding has no collectives; collect failures before entering the
    // distributed provider constructor, so a rank-local missing R cannot hang.
    reject_collectively(invalid, layout);
    std::unique_ptr<UnitaryEndpointHamilt> result(
        new UnitaryEndpointHamilt(state, source, full_grid, layout, h, s));
    return result;
}

template std::unique_ptr<UnitaryEndpointHamilt> fold_unitary_endpoint<double>(
    const UnitaryFullState&, const K_Vectors&, const Parallel_Orbitals&, const UnitCell&,
    const module_rt::RealSpaceHSHistory<double>&);
template std::unique_ptr<UnitaryEndpointHamilt> fold_unitary_endpoint<std::complex<double>>(
    const UnitaryFullState&, const K_Vectors&, const Parallel_Orbitals&, const UnitCell&,
    const module_rt::RealSpaceHSHistory<std::complex<double>>&);
}
