#ifndef MODULE_GINT_GRID_ORBITALS_H
#define MODULE_GINT_GRID_ORBITALS_H

#include "gint_type.h"
#include <complex>
#include <vector>

namespace ModuleGint
{
// Replicated, conjugated LCAO coefficients, column-major (basis, band, k).
// Weights already include the k-point weight and spin degeneracy.
struct GridOrbitals
{
    int basis = 0;
    int bands = 0;
    std::vector<Vec3d> phases;
    std::vector<std::complex<double>> coefficients;
    std::vector<double> weights;
};
}
#endif
