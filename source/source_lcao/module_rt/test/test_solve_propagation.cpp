#include "source_lcao/module_rt/solve_propagation.h"
#include "source_base/constants.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/parallel_global.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::array<Complex, 16>;

Matrix product(const Matrix& a, const Matrix& b)
{
    Matrix result = {};
    for (int i = 0; i < 4; ++i)
    {
        for (int j = 0; j < 4; ++j)
        {
            for (int k = 0; k < 4; ++k) { result[4*i+j] += a[4*i+k] * b[4*k+j]; }
        }
    }
    return result;
}

Matrix adjoint(const Matrix& a)
{
    Matrix result = {};
    for (int i = 0; i < 4; ++i)
    {
        for (int j = 0; j < 4; ++j) { result[4*i+j] = std::conj(a[4*j+i]); }
    }
    return result;
}

Matrix inverse(Matrix a)
{
    Matrix result = {};
    for (int i = 0; i < 4; ++i) { result[5*i] = 1.0; }
    for (int pivot = 0; pivot < 4; ++pivot)
    {
        const Complex diagonal = a[5*pivot];
        EXPECT_GT(std::abs(diagonal), 0.1);
        for (int j = 0; j < 4; ++j)
        {
            a[4*pivot+j] /= diagonal;
            result[4*pivot+j] /= diagonal;
        }
        for (int i = 0; i < 4; ++i)
        {
            if (i == pivot) { continue; }
            const Complex factor = a[4*i+pivot];
            for (int j = 0; j < 4; ++j)
            {
                a[4*i+j] -= factor * a[4*pivot+j];
                result[4*i+j] -= factor * result[4*pivot+j];
            }
        }
    }
    return result;
}

double difference(const Matrix& a, const Matrix& b)
{
    double result = 0.0;
    for (int i = 0; i < 16; ++i) { result = std::max(result, std::abs(a[i] - b[i])); }
    return result;
}

Matrix dense_cn(const Matrix& s, const Matrix& h_ry, const double dt_au)
{
    Matrix left = s;
    Matrix right = s;
    const Complex factor(0.0, 0.25 * dt_au);
    for (int i = 0; i < 16; ++i)
    {
        left[i] += factor * h_ry[i];
        right[i] -= factor * h_ry[i];
    }
    const auto left_inverse = inverse(left);
    return product(left_inverse, right);
}

std::vector<Complex> distribute(const Matrix& a, const Parallel_2D& layout)
{
    std::vector<Complex> result(layout.get_local_size());
    for (int j = 0; j < layout.ncol; ++j)
    {
        const int column = layout.local2global_col(j);
        for (int i = 0; i < layout.nrow; ++i)
        {
            const int row = layout.local2global_row(i);
            result[i + j*layout.nrow] = a[4*row+column];
        }
    }
    return result;
}

Matrix actual_cn(const Matrix& s, const Matrix& h, const double dt,
                 const Parallel_Orbitals& layout)
{
    const auto local_s = distribute(s, layout);
    const auto local_h = distribute(h, layout);
    Matrix identity = {};
    for (int i = 0; i < 4; ++i) { identity[5*i] = 1.0; }
    const auto input = distribute(identity, layout);
    std::vector<Complex> output(layout.nloc_wfc);
    const double dt_fs = dt * ModuleBase::AU_to_FS;
    module_rt::solve_propagation(&layout, 4, 4, dt_fs,
                                 local_s.data(), local_h.data(), input.data(), output.data());
    Matrix send = {};
    Matrix result = {};
    for (int j = 0; j < layout.ncol; ++j)
    {
        const int column = layout.local2global_col(j);
        for (int i = 0; i < layout.nrow; ++i)
        {
            const int row = layout.local2global_row(i);
            send[4*row+column] = output[i+j*layout.nrow];
        }
    }
    Parallel_Reduce::reduce_comm(send.data(), result.data(), 16, MPI_SUM, layout.comm());
    return result;
}

Matrix coefficient_sewing(const double time, const bool derivative)
{
    Matrix result = {};
    const double centers[4] = {0.0,0.0,0.5,0.5};
    const double rate = 0.43;
    const double a = 0.17 + rate*time;
    const double pi = std::acos(-1.0);
    for (int column = 0; column < 4; ++column)
    {
        const int row = (column + 2) % 4;
        const double phase = column < 2 ? 0.68*pi : 0.0;
        const double delta = centers[row] - centers[column];
        const Complex value = std::polar(1.0, phase + a*delta);
        const Complex factor = derivative ? Complex(0.0, rate*delta) : Complex(1.0,0.0);
        result[4*row+column] = value * factor;
    }
    return result;
}
}

TEST(SolvePropagation, FiniteASewingChecksActualCnWithNonorthogonalMetricAndReversedRanks)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    if (size != 1 && size != 2 && size != 4) { GTEST_SKIP(); }
    int context = 0;
    Cblacs_get(-1, 0, &context);
    std::vector<int> rank_map(size);
    for (int i = 0; i < size; ++i) { rank_map[i] = size - 1 - i; }
    const int rows = size == 1 ? 1 : 2;
    const int columns = size / rows;
    Cblacs_gridmap(&context, rank_map.data(), rows, rows, columns);
    {
        Parallel_Orbitals layout;
        layout.set(4,4,1,context);
        layout.nbands = 4;
        layout.ncol_bands = layout.ncol;
        layout.nrow_bands = layout.nrow;
        layout.nloc_wfc = layout.nloc;
        layout.nloc_Eij = layout.nloc;
        const int leading = std::max(1, layout.nrow);
        layout.set_desc_wfc_Eij(4,4,leading);
        Matrix s = {};
        Matrix h = {};
        for (int i = 0; i < 4; ++i)
        {
            s[5*i] = 1.1 + 0.1*i;
            h[5*i] = 0.37 - 0.2*i;
        }
        s[2] = Complex(0.13,0.04);
        s[8] = std::conj(s[2]);
        h[1] = Complex(0.19,0.07);
        h[4] = std::conj(h[1]);
        h[2] = 0.09;
        h[8] = 0.09;
        const auto s_inverse = inverse(s);
        const auto representative_generator = product(s_inverse,h);
        Matrix h_ry = h;
        for (auto& value : h_ry) { value *= 2.0; }
        const auto old = coefficient_sewing(0.0,false);
        const auto old_inverse = adjoint(old);
        const double steps[4] = {0.2,0.1,0.05,0.025};
        double previous_error = 0.0;
        for (const double dt : steps)
        {
            const auto mid = coefficient_sewing(0.5*dt,false);
            const auto dot = coefficient_sewing(0.5*dt,true);
            const auto next = coefficient_sewing(dt,false);
            const auto mid_inverse = adjoint(mid);
            const auto transformed_s = product(mid,s);
            const auto full_s = product(transformed_s,mid_inverse);
            const auto transformed_generator = product(mid,representative_generator);
            auto full_generator = product(transformed_generator,mid_inverse);
            const auto connection = product(dot,mid_inverse);
            for (int i = 0; i < 16; ++i) { full_generator[i] += Complex(0,1)*connection[i]; }
            auto full_h = product(full_s,full_generator);
            for (auto& value : full_h) { value *= 2.0; }
            const auto actual_representative = actual_cn(s,h_ry,dt,layout);
            const auto reference_representative = dense_cn(s,h_ry,dt);
            EXPECT_LT(difference(actual_representative,reference_representative), 2e-13);
            const auto actual_full = actual_cn(full_s,full_h,dt,layout);
            const auto reference_full = dense_cn(full_s,full_h,dt);
            EXPECT_LT(difference(actual_full,reference_full), 2e-13);
            const auto transformed_step = product(next,actual_representative);
            const auto endpoint_transport = product(transformed_step,old_inverse);
            const double error = difference(actual_full,endpoint_transport);
            EXPECT_GT(error, 1e-9);
            if (previous_error > 0.0)
            {
                EXPECT_GT(previous_error/error, 7.5);
                EXPECT_LT(previous_error/error, 8.5);
            }
            previous_error = error;
        }
    }
    Cblacs_gridexit(context);
}

TEST(SolvePropagation, SmallColumnGridPivotContractAndBothSolveOverloads)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank,&size);
    int context = 0;
    Cblacs_get(-1,0,&context);
    std::vector<int> ranks(size);
    for (int i = 0; i < size; ++i) { ranks[i] = size-1-i; }
    const int grid_rows = 1;
    Cblacs_gridmap(&context,ranks.data(),grid_rows,grid_rows,size);
    {
        Parallel_Orbitals layout;
        layout.set(2,2,1,context);
        const int leading = std::max(1,layout.nrow);
        layout.set_desc_wfc_Eij(2,2,leading);
        layout.nloc_wfc = layout.nloc;
        const std::size_t buffer = std::max<std::size_t>(1,layout.nloc);
        std::vector<Complex> s(buffer,0.0);
        std::vector<Complex> h(buffer,0.0);
        std::vector<Complex> p(buffer,0.0);
        std::vector<Complex> input(buffer,0.0);
        for (int col = 0; col < layout.ncol; ++col)
        {
            for (int row = 0; row < layout.nrow; ++row)
            {
                const int i = layout.local2global_row(row);
                const int j = layout.local2global_col(col);
                if (i != j) { continue; }
                const int index = row+col*layout.nrow;
                s[index] = i == 0 ? 1.1 : 1.3;
                h[index] = i == 0 ? 0.4 : -0.6;
                p[index] = i == 0 ? 0.12 : -0.08;
                input[index] = 1.0;
            }
        }
        // Safe probe: extra storage is allocated even when measuring where the
        // old local-area boundary lies. There is no deliberately invalid call.
        const std::size_t pivot_count = layout.nrow+layout.desc[4];
        const int canary = -1234567;
        std::vector<int> pivots(pivot_count+2,canary);
        auto factored = s;
        int info = 0;
        const int first = 1;
        ScalapackConnector::getrf(2,2,factored.data(),first,first,layout.desc,pivots.data(),&info);
        EXPECT_EQ(info,0);
        EXPECT_EQ(pivots[pivot_count],canary);
        EXPECT_EQ(pivots[pivot_count+1],canary);
        int legacy_overrun_observed = 0;
        for (std::size_t index = layout.nloc; index < pivot_count; ++index)
        { legacy_overrun_observed |= pivots[index] != canary; }
        Parallel_Reduce::reduce_max(legacy_overrun_observed);
        if (size > 2) { EXPECT_EQ(legacy_overrun_observed,1); }
        const double dt_au = 0.1;
        const double dt_fs = dt_au*ModuleBase::AU_to_FS;
        std::vector<Complex> output(buffer,0.0);
        for (int moving = 0; moving < 2; ++moving)
        {
            if (moving == 0)
            { module_rt::solve_propagation(&layout,2,2,dt_fs,s.data(),h.data(),input.data(),output.data()); }
            else
            { module_rt::solve_propagation(&layout,2,2,dt_fs,s.data(),h.data(),p.data(),input.data(),output.data()); }
            for (int col = 0; col < layout.ncol; ++col)
            {
                for (int row = 0; row < layout.nrow; ++row)
                {
                    const int i = layout.local2global_row(row);
                    const int j = layout.local2global_col(col);
                    Complex expected = 0;
                    if (i == j)
                    {
                        const double metric = i == 0 ? 1.1 : 1.3;
                        double generator = i == 0 ? 0.4 : -0.6;
                        if (moving != 0) { generator += i == 0 ? 0.12 : -0.08; }
                        const Complex alpha(0,0.25*dt_au*generator);
                        expected = (metric-alpha)/(metric+alpha);
                    }
                    EXPECT_NEAR(std::abs(output[row+col*layout.nrow]-expected),0.0,1e-13);
                }
            }
        }
        std::cout << "SmallColumnGrid legacy_pivot_boundary_written=" << legacy_overrun_observed << std::endl;
    }
    Cblacs_gridexit(context);
}

int main(int argc, char** argv)
{
    int process_count = 0;
    int threads_per_process = 0;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, process_count, threads_per_process, rank);
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return result;
}
