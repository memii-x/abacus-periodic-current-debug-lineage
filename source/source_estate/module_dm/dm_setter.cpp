#include "density_matrix.h"

#include "source_io/module_parameter/parameter.h"
#include "source_base/libm/libm.h"
#include "source_base/memory_recorder.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_cell/klist.h"

#include <algorithm>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <cmath>
#include "source_base/parallel_reduce.h"

namespace module_dm
{

// set DMK using a pointer
template <typename TK, typename TR>
void DensityMatrix<TK, TR>::set_dmk_ptr(const int ik, TK* DMK_in)
{
#ifdef __DEBUG
    assert(ik < this->_nk * this->spin_mult);
#endif
    this->dmk[ik].assign(DMK_in, DMK_in + this->pv->nrow * this->pv->ncol);
}

// set dmk element
template <typename TK, typename TR>
void DensityMatrix<TK, TR>::set_dmk(const int ispin, const int ik, const int i, const int j, const TK value)
{
#ifdef __DEBUG
    assert(ispin > 0 && ispin <= this->spin_mult);
    assert(ik >= 0 && ik < this->_nk);
#endif
    // consider transpose col=>row
    this->dmk[ik + this->_nk * (ispin - 1)][i * this->pv->nrow + j] = value;
}

// set dmk element
template <typename TK, typename TR>
void DensityMatrix<TK, TR>::set_dmk_zero()
{
    for (int ik = 0; ik < spin_mult * _nk; ik++)
    {
        std::fill(this->dmk[ik].begin(), this->dmk[ik].end(), TK{});
    }
}

template <typename TK, typename TR>
void DensityMatrix<TK, TR>::save_dmr()
{
    ModuleBase::TITLE("DensityMatrix", "save_dmr");
    ModuleBase::timer::start("DensityMatrix", "save_dmr");

    const int nnr = this->dmr[0]->get_nnr();
    // allocate if dmr_save is empty
    if (dmr_save.size() == 0)
    {
        dmr_save.resize(this->dmr.size());
    }
    // resize if dmr_save[is].size is not equal to dmr.size
    for (int is = 0; is < dmr_save.size(); is++)
    {
        if (dmr_save[is].size() != nnr)
        {
            dmr_save[is].resize(nnr);
        }
    }
    // save dmr to dmr_save
    for (int is = 0; is < this->dmr.size(); is++)
    {
        TR* DMR_pointer = this->dmr[is]->get_wrapper();
        TR* DMR_save_pointer = dmr_save[is].data();
        // copy DMR_pointer into DMR_save_pointer over [0, nnr); the
        // destination is fully overwritten, so prior zeroing is a dead
        // store, and resize above value-initializes newly added elements.
        std::copy(DMR_pointer, DMR_pointer + nnr, DMR_save_pointer);
    }

    ModuleBase::timer::end("DensityMatrix", "save_dmr");
}

template <typename TK, typename TR>
void DensityMatrix<TK, TR>::import_dmr_values(const DensityMatrix<TK, TR>& source,
                                           const Parallel_Orbitals& layout)
{
    int invalid = !source._dmr_ready || this->pv != &layout || source.pv != &layout
        || source.nspin != this->nspin || source.spin_mult != this->spin_mult
        || this->dmr.size() != source.dmr.size() || this->dmr.empty()
        || !source.dmr_tmp.empty() || !this->dmr_tmp.empty();
    if (!invalid)
    {
        for (std::size_t spin = 0; spin < this->dmr.size(); ++spin)
        {
            const auto* target = this->dmr[spin];
            const auto* input = source.dmr[spin];
            if (target == nullptr || input == nullptr) { invalid = 1; break; }
            invalid |= target->get_paraV() != this->pv || input->get_paraV() != this->pv
                || target->get_nnr() != input->get_nnr() || target->get_ijr_info() != input->get_ijr_info();
            invalid |= target->get_nnr() > 0 && target->get_wrapper() == nullptr;
            if (!invalid)
            {
                for (int pair = 0; pair < target->size_atom_pairs(); ++pair)
                {
                    invalid |= target->get_atom_pair(pair).get_row_size() != input->get_atom_pair(pair).get_row_size()
                        || target->get_atom_pair(pair).get_col_size() != input->get_atom_pair(pair).get_col_size()
                        || target->get_atom_pair(pair).get_begin_row() != input->get_atom_pair(pair).get_begin_row()
                        || target->get_atom_pair(pair).get_begin_col() != input->get_atom_pair(pair).get_begin_col();
                }
            }
            const auto size = input->get_nnr();
            const auto* values = input->get_wrapper();
            if (size > 0 && values == nullptr) { invalid = 1; }
            else
            {
                for (std::size_t element = 0; element < size; ++element)
                {
                    invalid |= !std::isfinite(std::real(values[element])) || !std::isfinite(std::imag(values[element]));
                }
            }
        }
    }
#ifdef __MPI
    int rejected = 0;
    Parallel_Reduce::reduce_comm(&invalid, &rejected, 1, MPI_MAX, layout.comm());
    invalid = rejected;
#endif
    if (invalid) { throw std::invalid_argument("DMR import requires ready unswitched matching real-space layouts"); }
    for (std::size_t spin = 0; spin < this->dmr.size(); ++spin)
    {
        const auto size = this->dmr[spin]->get_nnr();
        if (size > 0)
        {
            const auto* input = source.dmr[spin]->get_wrapper();
            std::copy(input, input + size, this->dmr[spin]->get_wrapper());
        }
    }
    this->_dmr_ready = true;
}

template <typename TK, typename TR>
void DensityMatrix<TK, TR>::import_zone_dmr(const std::vector<TR>& values,
                                            const hamilt::HContainer<TR>& graph,
                                            const Parallel_Orbitals& layout)
{
    const bool spinor = this->nspin == 4 && this->dmr.size() == 1 && this->dmr[0] == &graph;
    // Carry the local validity into the common collective, including ranks
    // with no local elements. No rank may leave before its peers.
    import_zone_channels({spinor ? &values : nullptr}, layout);
}

template <typename TK, typename TR>
void DensityMatrix<TK, TR>::import_zone_channels(const std::vector<const std::vector<TR>*>& channels,
                                                const Parallel_Orbitals& layout)
{
    // Validate both collinear channels before making either one visible.
    int invalid = this->pv != &layout || this->spin_mult != static_cast<int>(channels.size())
        || this->dmr.size() != channels.size() || channels.empty() || !this->dmr_tmp.empty();
    for (std::size_t spin = 0; !invalid && spin < channels.size(); ++spin)
    {
        const auto* graph = this->dmr[spin];
        const auto* values = channels[spin];
        invalid = !graph || !values || graph->get_paraV() != &layout || graph->get_current_R() != -1
            || values->size() != graph->get_nnr();
        if (!invalid)
        {
            for (const TR& x : *values)
            {
                invalid |= !std::isfinite(std::real(x)) || !std::isfinite(std::imag(x));
            }
        }
    }
#ifdef __MPI
    Parallel_Reduce::reduce_comm_in_place(&invalid, 1, MPI_MAX, layout.comm());
#endif
    if (invalid)
    {
        throw std::invalid_argument("Invalid zone density import");
    }
    for (std::size_t spin = 0; spin < channels.size(); ++spin)
    {
        std::size_t offset = 0;
        auto& graph = *this->dmr[spin];
        for (int p = 0; p < graph.size_atom_pairs(); ++p)
        {
            auto& pair = graph.get_atom_pair(p);
            const int size = pair.get_size();
            for (std::size_t r = 0; size && r < pair.get_R_size(); ++r)
            {
                std::copy_n(channels[spin]->data() + offset, size, pair.get_pointer(r));
                offset += size;
            }
        }
    }
    this->_dmr_ready = true;
}

// T of HContainer can be double or std::complex<double>
template class DensityMatrix<double, double>;               // Gamma-Only case
template class DensityMatrix<std::complex<double>, double>; // Multi-k case
template class DensityMatrix<std::complex<double>, std::complex<double>>; // For EXX in future

} // namespace module_dm
