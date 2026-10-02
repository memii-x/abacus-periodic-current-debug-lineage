#ifndef HYBRID_GAUGE_PHASE_H
#define HYBRID_GAUGE_PHASE_H

#include "source_base/vector3.h"
#include "source_base/matrix3.h"

#include <RI/global/Tensor.h>

#include <array>
#include <complex>
#include <map>
#include <utility>
#include <vector>

namespace RI_2D_Comm
{
// The RI Fourier convention is exp(-ik.R). Its sHG input therefore needs
// exp(-i A_source.R) to enter the ordinary NAO frame. A_source must identify
// the density's time layer, not merely the current Hamiltonian's stage.
inline std::complex<double> hybrid_input_phase(
    const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& lattice_translation)
{
    const double argument = -(vector_potential * lattice_translation);
    return std::exp(std::complex<double>(0.0, argument));
}

using HybridGaugeComplexDensity = std::vector<
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<std::complex<double>>>>>;

// Tensor copies share storage in LibRI. Allocate a new phased tensor rather
// than changing entries in place, so cached source density remains untouched.
inline void apply_hybrid_input_phase(const ModuleBase::Matrix3& lattice,
                                     const double lat0,
                                     const ModuleBase::Vector3<double>& source_A,
                                     HybridGaugeComplexDensity& density)
{
    for (auto& spin_density : density)
    {
        for (auto& row_atom : spin_density)
        {
            for (auto& block : row_atom.second)
            {
                const auto& cell = block.first.second;
                const ModuleBase::Vector3<double> cell_index(cell[0], cell[1], cell[2]);
                const ModuleBase::Vector3<double> translation = (cell_index * lattice) * lat0;
                const std::complex<double> phase = hybrid_input_phase(source_A, translation);
                block.second = block.second * phase;
            }
        }
    }
}
} // namespace RI_2D_Comm

#endif
