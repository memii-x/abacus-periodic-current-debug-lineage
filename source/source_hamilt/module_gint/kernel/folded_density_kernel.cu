#include "folded_density_kernel.h"
#include "source_base/module_device/device_check.h"

namespace ModuleGint
{
namespace
{
__global__ void fold_kernel(FoldedGridPointers mapping, const double* phi,
                            const cuDoubleComplex* phases, int rows, int basis,
                            int mesh, int images, int nk, cuDoubleComplex* folded)
{
    const size_t index = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (index >= static_cast<size_t>(rows) * basis * nk) { return; }
    const int row = index % rows;
    const int orbital = (index / rows) % basis;
    const int k = index / (static_cast<size_t>(rows) * basis);
    const int grid = row / mesh;
    const int key = grid * basis + orbital;
    const int mesh_offset = (row % mesh) * mapping.grid_strides[grid];
    double real = 0;
    double imag = 0;
    for (int p = mapping.offsets[key]; p < mapping.offsets[key + 1]; ++p)
    {
        const double value = phi[mapping.phi_indices[p] + mesh_offset];
        const cuDoubleComplex phase = phases[k * images + mapping.phase_indices[p]];
        real += value * phase.x;
        imag += value * phase.y;
    }
    folded[index] = make_cuDoubleComplex(real, imag);
}

__global__ void density_kernel(const cuDoubleComplex* orbitals, const double* weights,
                               const int* mesh_indices, int rows, int bands,
                               int nk, double* rho)
{
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= rows) { return; }
    double value = 0;
    const int columns = bands * nk;
    for (int column = 0; column < columns; ++column)
    {
        const cuDoubleComplex psi = orbitals[row + static_cast<size_t>(rows) * column];
        value += weights[column] * (psi.x * psi.x + psi.y * psi.y);
    }
    rho[mesh_indices[row]] = value;
}
}

void fold_orbital_grid(const FoldedGridPointers& mapping, const double* phi,
                      const cuDoubleComplex* phases, int rows, int basis, int mesh,
                      int images, int nk, cuDoubleComplex* folded, cudaStream_t stream)
{
    const size_t count = static_cast<size_t>(rows) * basis * nk;
    const unsigned blocks = (count + 127) / 128;
    fold_kernel<<<blocks, 128, 0, stream>>>(mapping, phi, phases, rows, basis,
                                          mesh, images, nk, folded);
    CHECK_LAST_CUDA_ERROR("fold orbital grid");
}

void sum_orbital_density(const cuDoubleComplex* orbitals, const double* weights,
                        const int* mesh_indices, int rows, int bands, int nk,
                        double* rho, cudaStream_t stream)
{
    const unsigned blocks = (rows + 127) / 128;
    density_kernel<<<blocks, 128, 0, stream>>>(orbitals, weights, mesh_indices,
                                             rows, bands, nk, rho);
    CHECK_LAST_CUDA_ERROR("sum orbital density");
}
}
