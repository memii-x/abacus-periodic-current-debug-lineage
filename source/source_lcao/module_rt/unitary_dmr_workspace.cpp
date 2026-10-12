#include "unitary_dmr_workspace.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include <stdexcept>
#include <cmath>
#include <utility>

namespace ModuleRT
{
template <typename TR>
UnitaryDmrWorkspace<TR>::UnitaryDmrWorkspace(const UnitaryStateLayer layer) : layer_(layer) {}

template <typename TR>
UnitaryDmrWorkspace<TR>::~UnitaryDmrWorkspace() = default;

template <typename TR>
void UnitaryDmrWorkspace<TR>::invalidate()
{
    density_.reset();
    layout_owner_ = nullptr;
    layout_key_.clear();
    points_key_.clear();
    nnr_ = 0;
    channels_ = 0;
}

template <typename TR>
const UnitaryStateIdentity& UnitaryDmrWorkspace<TR>::identity() const
{
    if (!density_) { throw std::logic_error("Unitary DMR workspace is not initialized"); }
    return identity_;
}

template <typename TR>
const module_dm::DensityMatrix<std::complex<double>, TR>& UnitaryDmrWorkspace<TR>::refresh(
    const UnitaryFullState& state, const Parallel_Orbitals& layout,
    const hamilt::HContainer<TR>& shape,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase)
{
    ModuleBase::timer::start("RTDmrWorkspace", "refresh");
    struct FinishTimer
    {
        ~FinishTimer() { ModuleBase::timer::end("RTDmrWorkspace", "refresh"); }
    } finish_timer;
    const int nk = state.full_points().size();
    const int channels = nk > 0 ? state.dmk().size() / nk : 0;
    std::vector<int> ao_key = {layout.get_global_row_size(), layout.get_global_col_size(),
        layout.get_row_size(), layout.get_col_size(), layout.get_block_size(),
        layout.get_dim0(), layout.get_dim1(), layout.get_coord_row(), layout.get_coord_col()};
#ifdef __MPI
    ao_key.insert(ao_key.end(), layout.desc, layout.desc + 9);
#endif
    int invalid = nk <= 0 || (channels != 1 && channels != 2)
        || state.dmk().size() != static_cast<std::size_t>(channels * nk)
        || state.identity().layer != layer_ || shape.get_paraV() != &layout
        || state.ao_layout_key() != ao_key;
    for (const auto& block : state.dmk())
    {
        invalid |= block.size() != static_cast<std::size_t>(layout.get_local_size());
    }
    for (int pair = 0; pair < shape.size_atom_pairs(); ++pair)
    {
        const auto& block = shape.get_atom_pair(pair);
        if (block.get_row_size() > 0 && block.get_col_size() > 0)
        {
            invalid |= block.get_begin_row() < 0 || block.get_begin_col() < 0
                || block.get_begin_row() + block.get_row_size() > layout.get_row_size()
                || block.get_begin_col() + block.get_col_size() > layout.get_col_size();
        }
    }
    for (const auto& entry : phase)
    {
        invalid |= !std::isfinite(entry.second.real()) || !std::isfinite(entry.second.imag());
    }
    if (!phase.empty())
    {
        for (int pair = 0; pair < shape.size_atom_pairs(); ++pair)
        {
            const auto& atom_pair = shape.get_atom_pair(pair);
            for (std::size_t ir = 0; ir < atom_pair.get_R_size(); ++ir)
            {
                const int r_index = ir;
                invalid |= phase.count(atom_pair.get_R_index(r_index)) != 1;
            }
        }
    }
#ifdef __MPI
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, layout.comm());
    invalid = rejected;
#endif
    if (invalid) { throw std::invalid_argument("Unitary DMR has incompatible layer/layout/source"); }
    std::vector<int> key = ao_key;
    key.push_back(layout.atom_begin_row.size());
    key.insert(key.end(), layout.atom_begin_row.begin(), layout.atom_begin_row.end());
    key.push_back(layout.atom_begin_col.size());
    key.insert(key.end(), layout.atom_begin_col.begin(), layout.atom_begin_col.end());
    const auto ijr = shape.get_ijr_info();
    key.push_back(ijr.size());
    key.insert(key.end(), ijr.begin(), ijr.end());
    for (int pair = 0; pair < shape.size_atom_pairs(); ++pair)
    {
        key.push_back(shape.get_atom_pair(pair).get_row_size());
        key.push_back(shape.get_atom_pair(pair).get_col_size());
        key.push_back(shape.get_atom_pair(pair).get_begin_row());
        key.push_back(shape.get_atom_pair(pair).get_begin_col());
    }
    std::vector<double> points;
    for (const auto& point : state.full_points())
    {
        points.push_back(point.x);
        points.push_back(point.y);
        points.push_back(point.z);
    }
    int rebuild = !density_ || layout_owner_ != &layout || key != layout_key_
        || points != points_key_ || nnr_ != shape.get_nnr() || channels_ != channels;
#ifdef __MPI
    int collective_rebuild = 0;
    Parallel_Reduce::reduce_comm(&rebuild, &collective_rebuild, 1, MPI_MAX, layout.comm());
    rebuild = collective_rebuild;
#endif
    if (rebuild)
    {
        this->invalidate();
        std::unique_ptr<module_dm::DensityMatrix<std::complex<double>, TR>> next(
            new module_dm::DensityMatrix<std::complex<double>, TR>(&layout, channels, state.full_points(), nk, channels));
        next->init_dmr(shape);
        density_ = std::move(next);
        layout_owner_ = &layout;
        layout_key_ = key;
        points_key_ = points;
        nnr_ = shape.get_nnr();
        channels_ = channels;
        ++allocation_generation_;
    }
    // Always replace current values, even on an allocation hit. There is no
    // density-value cache and no additional k/star/spin/MPI scaling here.
    density_->get_dmk_vec() = state.dmk();
    const int all_k = -1;
    try
    {
        if (phase.empty()) { density_->cal_dmr(all_k); }
        else { density_->cal_dmr_td(phase, state.identity().a_ha, all_k); }
    }
    catch (...)
    {
        this->invalidate();
        throw;
    }
    identity_ = state.identity();
    return *density_;
}
template class UnitaryDmrWorkspace<double>;
template class UnitaryDmrWorkspace<std::complex<double>>;
}
