#ifndef MODULE_GINT_TRAVELING_DENSITY_H
#define MODULE_GINT_TRAVELING_DENSITY_H

#include <complex>
#include <vector>

namespace ModuleGint
{
// Orbitals are column-major (orbital,point); DMR is row-major (bra,ket).
// Accumulate Re[(left+dl)^dagger DM (right+dr) - left^dagger DM right]
// without subtracting the two large densities. No Hermiticity is assumed.
void traveling_density_increment(int bra, int ket, int points,
    const std::complex<double>* left, const std::complex<double>* delta_left,
    const std::complex<double>* right, const std::complex<double>* delta_right,
    const std::complex<double>* matrix, std::vector<std::complex<double>>& scratch,
    double* increment);
}
#endif
