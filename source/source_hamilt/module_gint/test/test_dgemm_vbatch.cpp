#include "../kernel/dgemm_vbatch.h"
#include "gtest/gtest.h"
#include <algorithm>

namespace
{
template <typename T>
struct Batch
{
    alignas(16) T a[512];
    alignas(16) T b[512];
    double c[512];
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

TEST(GintVbatch, CompactAtomicStride)
{
    compare_strides<float>(false);
    compare_strides<float>(true);
    compare_strides<double>(false);
    compare_strides<double>(true);
}
