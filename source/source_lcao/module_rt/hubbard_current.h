#ifndef MODULE_RT_HUBBARD_CURRENT_H
#define MODULE_RT_HUBBARD_CURRENT_H

#include <array>
#include <complex>
#include <vector>

namespace ModuleRT
{
// First entry is <phi|alpha_m>; the remaining entries are <phi|r_d|alpha_m>.
using HubbardProjectorMoments = std::array<std::vector<double>, 4>;

// Potential is in Ry, packed as [spin_row*npol+spin_col][m_row][m_col].
// Returns velocity in Hartree atomic units, without charge, volume, k weights
// or occupations. For collinear spin call separately with each channel's V_U.
std::array<std::complex<double>, 3> hubbard_commutator(
    const HubbardProjectorMoments& left,
    const HubbardProjectorMoments& right,
    const std::vector<std::complex<double>>& potential_ry,
    int npol,
    int spin_row,
    int spin_col);
}

#endif
