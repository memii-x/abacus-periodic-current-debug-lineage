#include "unitary_endpoint_hamilt.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/parallel_reduce.h"
#include <cmath>
#include <stdexcept>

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
}
