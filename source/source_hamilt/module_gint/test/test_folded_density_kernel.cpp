#include "../kernel/folded_density_kernel.h"
#include "gtest/gtest.h"
#include <complex>

TEST(FoldedDensity, PeriodicImagesComplexPhasesAndSignedWeights)
{
    int devices = 0;
    if (cudaGetDeviceCount(&devices) != cudaSuccess || devices == 0)
    {
        GTEST_SKIP() << "CUDA device required";
    }
    struct Data
    {
        int offsets[3];
        int phi_indices[3];
        int phase_indices[3];
        int strides[1];
        int mesh_indices[2];
        double phi[6];
        double weights[4];
        double rho[2];
        cuDoubleComplex phases[6];
        cuDoubleComplex folded[8];
    };
    Data* data = nullptr;
    ASSERT_EQ(cudaMallocManaged(&data, sizeof(Data)), cudaSuccess);
    const int offsets[] = {0, 2, 3};
    const int phi_indices[] = {0, 2, 1};
    const int phase_indices[] = {0, 2, 1};
    for (int i = 0; i < 3; ++i)
    {
        data->offsets[i] = offsets[i];
        data->phi_indices[i] = phi_indices[i];
        data->phase_indices[i] = phase_indices[i];
    }
    data->strides[0] = 3;
    data->mesh_indices[0] = 1;
    data->mesh_indices[1] = 0;
    for (int i = 0; i < 6; ++i) { data->phi[i] = i + 1; }
    data->weights[0] = 0.2;
    data->weights[1] = -0.01;
    data->weights[2] = 0;
    data->weights[3] = 0.7;
    for (int i = 0; i < 6; ++i)
    {
        const std::complex<double> value = std::polar(1.0, 0.31 * i);
        data->phases[i] = make_cuDoubleComplex(value.real(), value.imag());
    }
    ModuleGint::FoldedGridPointers mapping{data->offsets, data->phi_indices,
                                          data->phase_indices, data->strides};
    ModuleGint::fold_orbital_grid(mapping, data->phi, data->phases, 2, 2, 2, 3, 2, data->folded, 0);
    ASSERT_EQ(cudaDeviceSynchronize(), cudaSuccess);
    std::complex<double> expected[8];
    for (int k = 0; k < 2; ++k)
    {
        for (int orbital = 0; orbital < 2; ++orbital)
        {
            for (int row = 0; row < 2; ++row)
            {
                std::complex<double> value = 0;
                for (int p = offsets[orbital]; p < offsets[orbital + 1]; ++p)
                {
                    const cuDoubleComplex phase = data->phases[k * 3 + phase_indices[p]];
                    const std::complex<double> factor(phase.x, phase.y);
                    value += data->phi[phi_indices[p] + row * 3] * factor;
                }
                const int index = row + 2 * orbital + 4 * k;
                expected[index] = value;
                EXPECT_NEAR(data->folded[index].x, value.real(), 1e-13);
                EXPECT_NEAR(data->folded[index].y, value.imag(), 1e-13);
            }
        }
    }
    data->rho[0] = 0;
    data->rho[1] = 0;
    ModuleGint::sum_orbital_density(data->folded, data->weights, data->mesh_indices,
                                    2, 2, 2, data->rho, 0);
    ASSERT_EQ(cudaDeviceSynchronize(), cudaSuccess);
    for (int row = 0; row < 2; ++row)
    {
        double value = 0;
        for (int column = 0; column < 4; ++column)
        {
            value += data->weights[column] * std::norm(expected[row + column * 2]);
        }
        EXPECT_NEAR(data->rho[data->mesh_indices[row]], value, 1e-12);
    }
    EXPECT_EQ(cudaFree(data), cudaSuccess);
}
