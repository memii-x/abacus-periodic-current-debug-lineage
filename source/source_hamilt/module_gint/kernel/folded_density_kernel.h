#ifndef MODULE_GINT_FOLDED_DENSITY_KERNEL_H
#define MODULE_GINT_FOLDED_DENSITY_KERNEL_H
#include <cuda_runtime.h>
#include <cuComplex.h>

namespace ModuleGint
{
struct FoldedGridPointers
{
    const int* offsets;
    const int* phi_indices;
    const int* phase_indices;
    const int* grid_strides;
};

void fold_orbital_grid(const FoldedGridPointers& mapping, const double* phi,
                      const cuDoubleComplex* phases, int rows, int basis, int mesh,
                      int images, int nk, cuDoubleComplex* folded, cudaStream_t stream);

void sum_orbital_density(const cuDoubleComplex* orbitals, const double* weights,
                        const int* mesh_indices, int rows, int bands, int nk,
                        double* rho, cudaStream_t stream);
}
#endif
