#ifndef HYBRID_GAUGE_PHASE_H
#define HYBRID_GAUGE_PHASE_H

#include "source_base/vector3.h"
#include "source_cell/unitcell.h"

#include <RI/global/Tensor.h>

#include <algorithm>
#include <array>
#include <complex>
#include <functional>
#include <map>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace RI_2D_Comm
{
inline std::complex<double> hybrid_input_phase(const ModuleBase::Vector3<double>& vector_potential,
                                               const ModuleBase::Vector3<double>& lattice_translation)
{
    return std::exp(std::complex<double>(0.0, -(vector_potential * lattice_translation)));
}

template <typename Tdata>
using HybridGaugeDensity
    = std::vector<std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>>>;

template <typename Tdata>
inline std::vector<std::vector<Tdata>> flatten_hybrid_density(const HybridGaugeDensity<Tdata>& density)
{
    std::vector<std::vector<Tdata>> flat_density(density.size());
    for (std::size_t is = 0; is < density.size(); ++is)
    {
        for (const auto& row_atom : density[is])
        {
            for (const auto& block : row_atom.second)
            {
                const RI::Tensor<Tdata>& tensor = block.second;
                const std::size_t block_size = std::accumulate(tensor.shape.begin(),
                                                               tensor.shape.end(),
                                                               std::size_t(1),
                                                               std::multiplies<std::size_t>());
                flat_density[is].insert(flat_density[is].end(), tensor.ptr(), tensor.ptr() + block_size);
            }
        }
    }
    return flat_density;
}

template <typename Tdata>
inline void assign_flat_hybrid_density(const std::vector<const std::vector<Tdata>*>& flat_density,
                                       HybridGaugeDensity<Tdata>& density)
{
    if (flat_density.size() != density.size())
    {
        throw std::invalid_argument("Hybrid-gauge density spin topology changed during mixing");
    }
    for (std::size_t is = 0; is < density.size(); ++is)
    {
        std::size_t offset = 0;
        for (auto& row_atom : density[is])
        {
            for (auto& block : row_atom.second)
            {
                RI::Tensor<Tdata>& tensor = block.second;
                const std::size_t block_size = std::accumulate(tensor.shape.begin(),
                                                               tensor.shape.end(),
                                                               std::size_t(1),
                                                               std::multiplies<std::size_t>());
                if (offset + block_size > flat_density[is]->size())
                {
                    throw std::invalid_argument("Hybrid-gauge density block topology changed during mixing");
                }
                std::copy(flat_density[is]->begin() + offset,
                          flat_density[is]->begin() + offset + block_size,
                          tensor.ptr());
                offset += block_size;
            }
        }
        if (offset != flat_density[is]->size())
        {
            throw std::invalid_argument("Hybrid-gauge density size changed during mixing");
        }
    }
}

template <typename Tdata>
inline void apply_hybrid_input_phase_impl(const UnitCell&,
                                          const ModuleBase::Vector3<double>&,
                                          HybridGaugeDensity<Tdata>&,
                                          std::false_type)
{
}

template <typename Tdata>
inline void apply_hybrid_input_phase_impl(const UnitCell& ucell,
                                          const ModuleBase::Vector3<double>& vector_potential,
                                          HybridGaugeDensity<Tdata>& density,
                                          std::true_type)
{
    for (auto& spin_density : density)
    {
        for (auto& row_atom : spin_density)
        {
            for (auto& block : row_atom.second)
            {
                const auto& cell = block.first.second;
                const ModuleBase::Vector3<int> cell_index(cell[0], cell[1], cell[2]);
                const ModuleBase::Vector3<double> lattice_translation = (cell_index * ucell.latvec) * ucell.lat0;
                block.second = block.second * hybrid_input_phase(vector_potential, lattice_translation);
            }
        }
    }
}

template <typename Tdata>
inline void apply_hybrid_input_phase(const UnitCell& ucell,
                                     const ModuleBase::Vector3<double>& vector_potential,
                                     HybridGaugeDensity<Tdata>& density)
{
    apply_hybrid_input_phase_impl(ucell,
                                  vector_potential,
                                  density,
                                  typename std::is_same<Tdata, std::complex<double>>::type{});
}
} // namespace RI_2D_Comm

#endif
