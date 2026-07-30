#ifndef HYBRID_GAUGE_PHASE_H
#define HYBRID_GAUGE_PHASE_H

#include "source_base/vector3.h"
#include "source_cell/unitcell.h"

#include <RI/global/Tensor.h>

#include <array>
#include <complex>
#include <map>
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
