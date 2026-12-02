#include "density_matrix.h"

#include "source_base/libm/libm.h"
#include "source_base/tool_title.h"
#include "source_base/tool_quit.h"
#include "source_base/constants.h"
#include "source_base/timer.h"
#include "source_cell/klist.h"
#include "source_base/parallel_reduce.h"
#include <cmath>
#include <stdexcept>

namespace module_dm
{

template <typename TK, typename TR>
void DensityMatrix<TK, TR>::cal_dmr_from_stream(
    const DmrMemberProducer& produce,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase)
{
    this->_dmr_ready = false;
    int invalid = !produce || (this->nspin != 1 && this->nspin != 2 && this->nspin != 4)
        || this->_nk <= 0 || this->dmr.size() != static_cast<std::size_t>(this->spin_mult);
    // The ordinary SOC LCAO integral layout co-locates both spins of each AO.
    // Catch unsupported split pairs before indexing the four entries locally.
    if (this->nspin == 4)
    {
        const int rows = this->pv->get_row_size();
        const int cols = this->pv->get_col_size();
        invalid |= rows % 2 != 0 || cols % 2 != 0;
        for (int row = 0; row + 1 < rows; row += 2)
        {
            const int up = this->pv->local2global_row(row);
            invalid |= up % 2 != 0 || this->pv->local2global_row(row + 1) != up + 1;
        }
        for (int col = 0; col + 1 < cols; col += 2)
        {
            const int up = this->pv->local2global_col(col);
            invalid |= up % 2 != 0 || this->pv->local2global_col(col + 1) != up + 1;
        }
    }
    for (const auto& entry : phase)
    {
        invalid |= !std::isfinite(entry.second.real()) || !std::isfinite(entry.second.imag());
    }
    for (const auto* container : this->dmr)
    {
        for (int pair = 0; pair < container->size_atom_pairs(); ++pair)
        {
            const auto& atom_pair = container->get_atom_pair(pair);
            if (atom_pair.get_row_size() > 0 && atom_pair.get_col_size() > 0)
            {
                if (this->nspin == 4)
                {
                    invalid |= atom_pair.get_row_size() % 2 != 0 || atom_pair.get_col_size() % 2 != 0
                        || atom_pair.get_begin_row() % 2 != 0 || atom_pair.get_begin_col() % 2 != 0;
                }
                invalid |= atom_pair.get_begin_row() < 0 || atom_pair.get_begin_col() < 0
                    || atom_pair.get_begin_row() + atom_pair.get_row_size() > this->pv->get_row_size()
                    || atom_pair.get_begin_col() + atom_pair.get_col_size() > this->pv->get_col_size();
            }
            for (int ir = 0; ir < atom_pair.get_R_size(); ++ir)
            {
                const int index = ir;
                invalid |= !phase.empty() && phase.count(atom_pair.get_R_index(index)) != 1;
            }
        }
    }
    const auto reject_collectively = [&]() {
#ifdef __MPI
        int rejected = 0;
        Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, this->pv->comm());
        invalid = rejected;
#endif
        if (invalid) { throw std::invalid_argument("Streamed DMR has invalid layout, phase or member"); }
    };
    reject_collectively();
    for (auto* container : this->dmr) { container->set_zero(); }
    std::vector<unsigned char> seen(this->_nk * this->spin_mult, 0);
    const DmrMemberConsumer consume = [&](const int index, const std::vector<TK>& local) {
        invalid = index < 0 || index >= static_cast<int>(seen.size())
            || local.size() != static_cast<std::size_t>(this->pv->get_local_size());
        if (!invalid) { invalid |= seen[index] != 0; }
        for (const auto& value : local)
        {
            invalid |= !std::isfinite(value.real()) || !std::isfinite(value.imag());
        }
        reject_collectively();
        seen[index] = 1;
        const int spin = index / this->_nk;
        const int point = index % this->_nk;
        auto& container = *this->dmr[spin];
        for (int pair = 0; pair < container.size_atom_pairs(); ++pair)
        {
            auto& atom_pair = container.get_atom_pair(pair);
            const DmrBlock block = get_dmr_block(this->pv, atom_pair.get_atom_i(), atom_pair.get_atom_j());
            if (block.size() == 0) { continue; }
            std::vector<TK> row_major(block.size());
            const TK* source = local.data() + block.col0 * this->pv->get_row_size() + block.row0;
            transpose_dmk_block(source, this->pv->get_row_size(), block, row_major.data());
            if (this->nspin == 4)
            {
                // The complex Pauli transform is linear and commutes with each
                // lattice phase. Apply it once per member before the R loop.
                const int offsets[4] = {0, 1, block.ncols, block.ncols + 1};
                for (int row = 0; row < block.nrows; row += 2)
                {
                    for (int col = 0; col < block.ncols; col += 2)
                    {
                        auto* tile = row_major.data() + row * block.ncols + col;
                        const TK spin_block[4] = {tile[0], tile[1], tile[block.ncols], tile[block.ncols + 1]};
                        xyz_to_updown(spin_block, 0, offsets, tile);
                    }
                }
            }
            for (int ir = 0; ir < atom_pair.get_R_size(); ++ir)
            {
                const int r_index = ir;
                const auto r = atom_pair.get_R_index(r_index);
                const ModuleBase::Vector3<double> vector(r.x, r.y, r.z);
                const double angle = ModuleBase::TWO_PI * (this->_kvec_d[point] * vector);
                TK factor(std::cos(angle), std::sin(angle));
                if (!phase.empty()) { factor *= phase.at(r); }
                auto* target = atom_pair.find_matrix(r)->get_pointer();
                exp_mul_dmk(factor, row_major, target);
            }
        }
    };
    produce(consume);
    invalid = std::find(seen.begin(), seen.end(), 0) != seen.end();
    reject_collectively();
    // Q already includes normalized occupation/k weights. No 1/Nk here.
    this->_dmr_ready = true;
}

template void DensityMatrix<std::complex<double>, double>::cal_dmr_from_stream(
    const DmrMemberProducer&, const std::map<ModuleBase::Vector3<int>, std::complex<double>>&);
template void DensityMatrix<std::complex<double>, std::complex<double>>::cal_dmr_from_stream(
    const DmrMemberProducer&, const std::map<ModuleBase::Vector3<int>, std::complex<double>>&);

// The caller validates the source layout once before repeated per-k folds.
// Shape checks here are local and do not scan matrix contents or copy DMK.
template <typename TK, typename TR>
void DensityMatrix<TK, TR>::cal_dmr_from_blocks(
    const std::vector<std::vector<TK>>& source_dmk,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase, const int ik)
{
    ModuleBase::timer::start("DensityMatrix", "cal_dmr_from_blocks");
    if (ik < 0 || ik >= this->_nk || source_dmk.size() != this->_nk * this->spin_mult
        || this->dmr.size() != this->spin_mult)
    {
        throw std::invalid_argument("Borrowed DMK fold has incompatible k/spin layout");
    }
    for (int spin = 0; spin < this->spin_mult; ++spin)
    {
        if (source_dmk[ik + spin * this->_nk].size() != this->pv->get_local_size())
        {
            throw std::invalid_argument("Borrowed DMK fold has incompatible local matrix size");
        }
    }
    accumulate_dmr(*this, this->dmr, phase, ik, "cal_dmr_from_blocks", source_dmk);
    this->_dmr_ready = true;
    ModuleBase::timer::end("DensityMatrix", "cal_dmr_from_blocks");
}

template void DensityMatrix<std::complex<double>, double>::cal_dmr_from_blocks(
    const std::vector<std::vector<std::complex<double>>>&,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>&, int);
template void DensityMatrix<std::complex<double>, std::complex<double>>::cal_dmr_from_blocks(
    const std::vector<std::vector<std::complex<double>>>&,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>&, int);

template <typename TK, typename TR_in, typename TR_out>
void cal_dmr_td(
    DensityMatrix<TK, TR_in>& dm,
    std::vector<hamilt::HContainer<TR_out>*>& dmR_out,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_hybrid,
    const ModuleBase::Vector3<double> At,
    const int ik_in)
{
    ModuleBase::TITLE("DensityMatrix", "cal_dmr_td");
    assert(dmR_out.size() == dm.spin_mult && "DMR has not been initialized!");

    // validate ik_in: either -1 (all k-points) or a valid index
    if (ik_in < -1 || ik_in >= dm._nk)
    {
        ModuleBase::WARNING_QUIT("module_dm::cal_dmr_td",
                                 "ik_in out of range: must be -1 (all k) or 0 <= ik_in < nk");
    }

    ModuleBase::timer::start("DensityMatrix", "cal_dmr_td");
    accumulate_dmr(dm, dmR_out, phase_hybrid, ik_in, "module_dm::cal_dmr_td", dm.get_dmk_vec());
    dm._dmr_ready = true;
    ModuleBase::timer::end("DensityMatrix", "cal_dmr_td");
}

template <>
void DensityMatrix<double, double>::cal_dmr_td(
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_hybrid,
    const ModuleBase::Vector3<double> At,
    const int ik_in)
{
    return;
}
template <>
void DensityMatrix<std::complex<double>, double>::cal_dmr_td(
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_hybrid,
    const ModuleBase::Vector3<double> At,
    const int ik_in)
{
    module_dm::cal_dmr_td(*this, this->dmr, phase_hybrid, At, ik_in);
}

template <>
void DensityMatrix<std::complex<double>, std::complex<double>>::cal_dmr_td(
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_hybrid,
    const ModuleBase::Vector3<double> At,
    const int ik_in)
{
    module_dm::cal_dmr_td(*this, this->dmr, phase_hybrid, At, ik_in);
}

} // namespace module_dm
