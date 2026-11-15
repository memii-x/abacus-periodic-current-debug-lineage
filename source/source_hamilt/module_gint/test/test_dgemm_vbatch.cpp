#include "../kernel/dgemm_vbatch.h"
#include "../mesh_pair_window.h"
#include "gtest/gtest.h"
#include <algorithm>

namespace
{
template <typename T, int Size = 512>
struct Batch
{
    alignas(16) T a[Size];
    alignas(16) T b[Size];
    double c[Size];
    const T* a_ptr[1];
    const T* b_ptr[1];
    double* c_ptr[1];
    int grid_stride[1];
    int atom_stride[1];
};

template <typename T>
void compare_strides(bool transpose)
{
    int devices = 0;
    if (cudaGetDeviceCount(&devices) != cudaSuccess || devices == 0)
    {
        GTEST_SKIP() << "CUDA device required";
    }
    Batch<T>* batch = nullptr;
    ASSERT_EQ(cudaMallocManaged(&batch, sizeof(Batch<T>)), cudaSuccess);
    const int n = 7;
    batch->grid_stride[0] = 24;
    batch->atom_stride[0] = n;
    batch->a_ptr[0] = batch->a;
    batch->b_ptr[0] = batch->b;
    batch->c_ptr[0] = batch->c;
    for (int i = 0; i < 512; ++i)
    {
        batch->a[i] = T((i % 13) + 1);
        batch->b[i] = T((i % 11) + 1);
    }
    double expected[512];
    for (int trial = 0; trial < 2; ++trial)
    {
        std::fill_n(batch->c, 512, 0.0);
        const int* atom_stride = trial == 0 ? batch->atom_stride : nullptr;
        if (transpose)
        {
            gemm_tn_vbatch<T>(5, n, 9, batch->a_ptr, batch->grid_stride, batch->b_ptr,
                              batch->grid_stride, batch->c_ptr, atom_stride, 1, 0);
        }
        else
        {
            gemm_nn_vbatch<T>(9, n, 5, batch->a_ptr, batch->grid_stride, batch->b_ptr,
                              atom_stride, batch->c_ptr, batch->grid_stride, 1, 0);
        }
        ASSERT_EQ(cudaDeviceSynchronize(), cudaSuccess);
        if (trial == 0)
        {
            EXPECT_GT(batch->c[0], 0.0);
            std::copy_n(batch->c, 512, expected);
        }
        else
        {
            EXPECT_TRUE(std::equal(expected, expected + 512, batch->c));
        }
    }
    EXPECT_EQ(cudaFree(batch), cudaSuccess);
}
}

TEST(GintVbatch, PairWindowContainsEveryCommonMeshPoint)
{
    constexpr int mesh = 100;
    for (int first = 0; first < mesh; ++first)
    {
        for (int last = first; last < mesh; ++last)
        {
            std::uint64_t a[2] = {};
            std::uint64_t b[2] = {};
            a[first / 64] |= std::uint64_t(1) << (first % 64);
            b[last / 64] |= std::uint64_t(1) << (last % 64);
            const auto disjoint = ModuleGint::mesh_pair_window(a, b, mesh, 64);
            if (first != last) { ASSERT_EQ(disjoint.count, 0); }
            a[last / 64] |= b[last / 64];
            b[first / 64] |= a[first / 64];
            const auto window = ModuleGint::mesh_pair_window(a, b, mesh, 64);
            ASSERT_EQ(window.count, last - first < 64 ? 64 : mesh);
            ASSERT_LE(window.first, first);
            ASSERT_GT(window.first + window.count, last);
            ASSERT_LE(window.first + window.count, mesh);
        }
    }
}

TEST(GintVbatch, CompactAtomicStride)
{
    compare_strides<float>(false);
    compare_strides<float>(true);
    compare_strides<double>(false);
    compare_strides<double>(true);
}

TEST(GintVbatch, PartialOrbitalTilesMatchScalarProducts)
{
    int devices = 0;
    if (cudaGetDeviceCount(&devices) != cudaSuccess || devices == 0)
    {
        GTEST_SKIP() << "CUDA device required";
    }
    constexpr int stride = 80;
    constexpr int capacity = 100 * stride;
    Batch<double, capacity>* batch = nullptr;
    ASSERT_EQ(cudaMallocManaged(&batch, sizeof(*batch)), cudaSuccess);
    batch->a_ptr[0] = batch->a;
    batch->b_ptr[0] = batch->b;
    batch->c_ptr[0] = batch->c;
    batch->grid_stride[0] = stride;
    for (int i = 0; i < capacity; ++i)
    {
        batch->a[i] = (i % 13) - 6;
        batch->b[i] = (i % 11) - 5;
    }
    for (int left : {22, 34, 69})
    {
        for (int right : {22, 34, 69})
        {
            for (int mesh : {27, 100})
            {
                for (bool transpose : {false, true})
                {
                    std::fill_n(batch->c, capacity, 1.0);
                    if (transpose)
                    {
                        gemm_tn_vbatch<double>(left, right, mesh, batch->a_ptr, batch->grid_stride,
                            batch->b_ptr, batch->grid_stride, batch->c_ptr, nullptr, 1, 0);
                    }
                    else
                    {
                        gemm_nn_vbatch<double>(mesh, right, left, batch->a_ptr, batch->grid_stride,
                            batch->b_ptr, nullptr, batch->c_ptr, batch->grid_stride, 1, 0);
                    }
                    ASSERT_EQ(cudaDeviceSynchronize(), cudaSuccess);
                    const int rows = transpose ? left : mesh;
                    const int inner = transpose ? mesh : left;
                    const int ldc = transpose ? right : stride;
                    for (int i = 0; i < rows; ++i)
                    {
                        for (int j = 0; j < right; ++j)
                        {
                            double sum = 1;
                            for (int k = 0; k < inner; ++k)
                            {
                                sum += transpose ? batch->a[k * stride + i] * batch->b[k * stride + j]
                                                 : batch->a[i * stride + k] * batch->b[k * right + j];
                            }
                            ASSERT_EQ(batch->c[i * ldc + j], sum);
                        }
                    }
                }
            }
        }
    }
    EXPECT_EQ(cudaFree(batch), cudaSuccess);
}
