#include "source_lcao/module_rt/solve_propagation.h"
#include "source_base/constants.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/parallel_global.h"
#include "source_lcao/module_rt/fixed_sewing_frame.h"
#include "source_lcao/module_rt/occupied_lowdin.h"
#include "source_lcao/module_rt/occupied_lowdin_parallel.h"
#include "source_base/module_container/ATen/core/tensor.h"
#include "source_base/module_container/ATen/kernels/blas.h"
#include "source_base/module_container/ATen/kernels/lapack.h"
#ifdef __CUDA
#include <cuda_runtime.h>
#endif
#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

TEST(FixedSewingDensityPolicy, LegacyOnlyUsesCrystalAveraging)
{
    EXPECT_FALSE(module_rt::uses_restored_rt_density(false,false));
    EXPECT_TRUE(module_rt::uses_restored_rt_density(true,false));
    EXPECT_TRUE(module_rt::uses_restored_rt_density(false,true));
    EXPECT_TRUE(module_rt::uses_restored_rt_density(true,true));
}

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

TEST(SolvePropagation, MultioccupiedFixedFrameAccumulationAndSecondOrderConvergence)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank,&size);
    if (size != 1 && size != 2 && size != 4) { GTEST_SKIP(); }
    int context = 0;
    Cblacs_get(-1,0,&context);
    std::vector<int> ranks(size);
    for (int i = 0; i < size; ++i) { ranks[i] = size-1-i; }
    const int grid_rows = 1;
    Cblacs_gridmap(&context,ranks.data(),grid_rows,grid_rows,size);
    {
        Parallel_Orbitals layout;
        layout.set(4,4,1,context);
        const int leading = std::max(1,layout.nrow);
        layout.set_desc_wfc_Eij(4,2,leading);
        Parallel_2D wfc_layout;
        wfc_layout.set(4,2,1,context);
        layout.nbands = 2;
        layout.nrow_bands = wfc_layout.nrow;
        layout.ncol_bands = wfc_layout.ncol;
        layout.nloc_wfc = wfc_layout.nloc;
        const std::size_t wfc_size = std::max<std::size_t>(1,wfc_layout.nloc);
        const std::vector<int> occupied = {0,1};
        Matrix metric = {};
        for (int i = 0; i < 4; ++i) { metric[5*i] = 1.2+0.1*i; }
        metric[2] = Complex(0.13,0.04);
        metric[8] = std::conj(metric[2]);
        metric[7] = Complex(-0.07,0.03);
        metric[13] = std::conj(metric[7]);
        Matrix initial = {};
        initial[0] = Complex(0.7,0.1);
        initial[4] = Complex(0.2,-0.3);
        initial[8] = 0.1;
        initial[1] = Complex(0.2,0.3);
        initial[5] = 0.6;
        initial[13] = Complex(-0.1,0.2);
        Matrix identity = {};
        Matrix rotation = {};
        Matrix reflection = {};
        for (int col = 0; col < 4; ++col)
        {
            identity[5*col] = 1.0;
            rotation[4*((col+1)%4)+col] = 1.0;
            reflection[4*((4-col)%4)+col] = 1.0;
        }
        const auto left_order = product(rotation,reflection);
        const auto right_order = product(reflection,rotation);
        EXPECT_GT(difference(left_order,right_order),0.5);
        const std::vector<Matrix> routes = {identity,rotation,reflection};
        const double centers[4] = {-0.3,0.2,0.7,1.1};
        const auto gather_wfc = [&layout,&wfc_layout](const std::vector<Complex>& local) {
            Matrix send = {};
            Matrix result = {};
            for (int col = 0; col < wfc_layout.ncol; ++col)
            {
                for (int row = 0; row < wfc_layout.nrow; ++row)
                {
                    const int i = wfc_layout.local2global_row(row);
                    const int j = wfc_layout.local2global_col(col);
                    send[4*i+j] = local[row+col*wfc_layout.nrow];
                }
            }
            Parallel_Reduce::reduce_comm(send.data(),result.data(),16,MPI_SUM,layout.comm());
            return result;
        };
        const auto local_wfc = [&wfc_layout,wfc_size](const Matrix& dense) {
            std::vector<Complex> local(wfc_size,0.0);
            for (int col = 0; col < wfc_layout.ncol; ++col)
            {
                for (int row = 0; row < wfc_layout.nrow; ++row)
                {
                    const int i = wfc_layout.local2global_row(row);
                    const int j = wfc_layout.local2global_col(col);
                    local[row+col*wfc_layout.nrow] = dense[4*i+j];
                }
            }
            return local;
        };
        const auto dense_lowdin = [&occupied](const Matrix& s, const Matrix& c) {
            std::vector<Complex> overlap(16);
            std::vector<Complex> coefficients(8);
            for (int row = 0; row < 4; ++row)
            {
                for (int col = 0; col < 4; ++col) { overlap[row+4*col] = s[4*row+col]; }
                for (int band = 0; band < 2; ++band) { coefficients[row+4*band] = c[4*row+band]; }
            }
            module_rt::occupied_lowdin(4,2,overlap,occupied,1e-12,coefficients);
            Matrix result = {};
            for (int row = 0; row < 4; ++row)
            { for (int band = 0; band < 2; ++band) { result[4*row+band] = coefficients[row+4*band]; } }
            return result;
        };
        const Matrix normalized = dense_lowdin(metric,initial);
        double previous_difference = 0.0;
        for (const int step_count : {20,40,80})
        {
            const double dt_au = 0.8/step_count;
            const double dt_fs = dt_au*ModuleBase::AU_to_FS;
            Matrix representative = {};
            std::vector<Matrix> representative_history(step_count);
            double maximum_covariance = 0.0;
            double maximum_gram = 0.0;
            double maximum_oracle = 0.0;
            for (std::size_t route = 0; route < routes.size(); ++route)
            {
                const Matrix map = routes[route];
                const auto map_inverse = adjoint(map);
                const auto transformed_metric = product(map,metric);
                const Matrix sy = product(transformed_metric,map_inverse);
                Matrix oracle = product(map,normalized);
                auto coefficients = local_wfc(oracle);
                auto physical_coefficients = coefficients;
                std::vector<Complex> initial_phases(layout.nrow);
                for (int row = 0; row < layout.nrow; ++row)
                { initial_phases[row] = std::polar(1.0,0.17*centers[layout.local2global_row(row)]); }
                module_rt::fixed_sewing_frame_coefficients(initial_phases,layout.ncol_bands,
                    module_rt::SewingFrameDirection::ToPhysical,physical_coefficients);
                for (int step = 0; step < step_count; ++step)
                {
                    const double midpoint = (step+0.5)*dt_au;
                    const double endpoint = (step+1)*dt_au;
                    const double a_mid = 0.17+0.06*std::sin(midpoint);
                    const double a_end = 0.17+0.06*std::sin(endpoint);
                    const double e_ry = -0.12*std::cos(midpoint);
                    Matrix h = {};
                    for (int i = 0; i < 4; ++i) { h[5*i] = 0.4-0.13*i+0.07*std::sin(midpoint+0.3*i); }
                    h[1] = Complex(0.19,0.07);
                    h[4] = std::conj(h[1]);
                    h[6] = Complex(-0.09,0.05);
                    h[9] = std::conj(h[6]);
                    h[11] = 0.14;
                    h[14] = 0.14;
                    const auto transformed_h = product(map,h);
                    const Matrix hy = product(transformed_h,map_inverse);
                    Matrix physical_h = {};
                    Matrix physical_s = {};
                    Matrix endpoint_s = {};
                    for (int row = 0; row < 4; ++row)
                    {
                        for (int col = 0; col < 4; ++col)
                        {
                            const int index = 4*row+col;
                            const Complex phase = std::polar(1.0,a_mid*(centers[row]-centers[col]));
                            physical_s[index] = sy[index]*phase;
                            physical_h[index] = (hy[index]+sy[index]*e_ry*centers[col])*phase;
                            endpoint_s[index] = sy[index]*std::polar(1.0,a_end*(centers[row]-centers[col]));
                        }
                    }
                    auto local_h = distribute(physical_h,layout);
                    auto local_s = distribute(physical_s,layout);
                    const auto physical_local_h = local_h;
                    const auto physical_local_s = local_s;
                    std::vector<Complex> row_phases(layout.nrow);
                    std::vector<Complex> column_phases(layout.ncol);
                    std::vector<double> connections(layout.ncol);
                    for (int row = 0; row < layout.nrow; ++row)
                    { row_phases[row] = std::polar(1.0,a_mid*centers[layout.local2global_row(row)]); }
                    for (int col = 0; col < layout.ncol; ++col)
                    {
                        const int global = layout.local2global_col(col);
                        column_phases[col] = std::polar(1.0,a_mid*centers[global]);
                        connections[col] = e_ry*centers[global];
                    }
                    module_rt::fixed_sewing_frame_operators(row_phases,column_phases,connections,local_h,local_s);
                    std::vector<Complex> output(wfc_size,0.0);
                    module_rt::solve_propagation(&layout,2,4,dt_fs,local_s.data(),local_h.data(),coefficients.data(),output.data());
                    module_rt::occupied_lowdin_parallel(layout,4,2,local_s.data(),occupied,1e-12,output.data());
                    coefficients = output;
                    const auto dense_step = dense_cn(sy,hy,dt_au);
                    const auto advanced_oracle = product(dense_step,oracle);
                    oracle = dense_lowdin(sy,advanced_oracle);
                    const Matrix actual = gather_wfc(coefficients);
                    if (route == 0) { representative_history[step] = actual; }
                    else
                    {
                        const auto restored_at_step = product(map,representative_history[step]);
                        maximum_covariance = std::max(maximum_covariance,difference(actual,restored_at_step));
                    }
                    maximum_oracle = std::max(maximum_oracle,difference(actual,oracle));
                    const auto metric_coefficients = product(sy,actual);
                    const auto conjugate_coefficients = adjoint(actual);
                    const auto gram = product(conjugate_coefficients,metric_coefficients);
                    for (int row = 0; row < 2; ++row)
                    { for (int col = 0; col < 2; ++col)
                    { const Complex expected = row == col ? Complex(1) : Complex(0);
                      maximum_gram = std::max(maximum_gram,std::abs(gram[4*row+col]-expected)); } }
                    if (route == 0)
                    {
                        module_rt::solve_propagation(&layout,2,4,dt_fs,physical_local_s.data(),physical_local_h.data(),physical_coefficients.data(),output.data());
                        const auto end_s = distribute(endpoint_s,layout);
                        module_rt::occupied_lowdin_parallel(layout,4,2,end_s.data(),occupied,1e-12,output.data());
                        physical_coefficients = output;
                    }
                }
                const Matrix actual = gather_wfc(coefficients);
                if (route == 0)
                {
                    representative = actual;
                    auto physical_reference = coefficients;
                    const double a_final = 0.17+0.06*std::sin(0.8);
                    for (int row = 0; row < layout.nrow; ++row)
                    { initial_phases[row] = std::polar(1.0,a_final*centers[layout.local2global_row(row)]); }
                    module_rt::fixed_sewing_frame_coefficients(initial_phases,layout.ncol_bands,
                        module_rt::SewingFrameDirection::ToPhysical,physical_reference);
                    const auto frame_endpoint = gather_wfc(physical_reference);
                    const auto physical_endpoint = gather_wfc(physical_coefficients);
                    const double error = difference(frame_endpoint,physical_endpoint);
                    EXPECT_GT(error,1e-10);
                    if (previous_difference > 0.0)
                    { const double ratio = previous_difference/error; EXPECT_GT(ratio,3.8); EXPECT_LT(ratio,4.2); }
                    previous_difference = error;
                    std::cout << "Multioccupied global_frame_difference=" << error << " steps=" << step_count << std::endl;
                }
                else
                {
                    const auto restored = product(map,representative);
                    maximum_covariance = std::max(maximum_covariance,difference(actual,restored));
                }
            }
            EXPECT_LT(maximum_covariance,2e-13);
            EXPECT_LT(maximum_gram,2e-14);
            EXPECT_LT(maximum_oracle,2e-13);
            std::cout << "Multioccupied steps=" << step_count << " covariance=" << maximum_covariance
                      << " gram=" << maximum_gram << " dense_oracle=" << maximum_oracle << std::endl;
        }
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

namespace
{
using Complex = std::complex<double>;

ct::Tensor host_tensor(const std::vector<Complex>& values)
{
    const int size = static_cast<int>(values.size());
    const ct::TensorShape shape({size});
    ct::Tensor tensor(ct::DataType::DT_COMPLEX_DOUBLE, shape);
    std::copy(values.begin(), values.end(), tensor.data<Complex>());
    return tensor;
}

template <typename Device>
std::vector<Complex> check_direct_solve(const double dt)
{
    const int rows = 3;
    const int bands = 2;
    const std::vector<Complex> overlap = {
        {4.0, 0.0}, {0.2, -0.1}, {-0.1, 0.2},
        {0.2, 0.1}, {3.0, 0.0}, {0.1, -0.2},
        {-0.1, -0.2}, {0.1, 0.2}, {2.0, 0.0}};
    const std::vector<Complex> hamiltonian = {
        {0.5, 0.0}, {0.3, -0.4}, {0.2, 0.1},
        {0.3, 0.4}, {-0.6, 0.0}, {-0.2, 0.3},
        {0.2, -0.1}, {-0.2, -0.3}, {0.8, 0.0}};
    const std::vector<Complex> previous = {
        {0.2, 0.1}, {0.4, -0.2}, {-0.1, 0.5},
        {0.3, -0.4}, {-0.2, 0.1}, {0.5, 0.2}};
    using ContainerDevice = typename ct::PsiToContainer<Device>::type;
    ct::Tensor s = host_tensor(overlap).to_device<ContainerDevice>();
    ct::Tensor h = host_tensor(hamiltonian).to_device<ContainerDevice>();
    ct::Tensor old_psi = host_tensor(previous).to_device<ContainerDevice>();
    const ct::DeviceType device = ct::DeviceTypeToEnum<Device>::value;
    const int coefficients = rows * bands;
    const ct::TensorShape shape({coefficients});
    ct::Tensor next(ct::DataType::DT_COMPLEX_DOUBLE, device, shape);
    module_rt::solve_propagation_tensor<Device>(bands, rows, dt, s, h, old_psi, next);
    const ct::Tensor result = next.to_device<ct::DEVICE_CPU>();
    const Complex* output = result.data<Complex>();
    const Complex factor(0.0, 0.25 * dt / ModuleBase::AU_to_FS);
    for (int band = 0; band < bands; ++band)
    {
        for (int row = 0; row < rows; ++row)
        {
            Complex residual(0.0, 0.0);
            for (int column = 0; column < rows; ++column)
            {
                const int index = column * rows + row;
                residual += (overlap[index] + factor * hamiltonian[index]) * output[band * rows + column];
                residual -= (overlap[index] - factor * hamiltonian[index]) * previous[band * rows + column];
            }
            EXPECT_NEAR(std::abs(residual), 0.0, 2e-12);
        }
    }
    const ct::Tensor unchanged_s = s.to_device<ct::DEVICE_CPU>();
    const ct::Tensor unchanged_h = h.to_device<ct::DEVICE_CPU>();
    const ct::Tensor unchanged_psi = old_psi.to_device<ct::DEVICE_CPU>();
    for (int index = 0; index < rows * rows; ++index)
    {
        EXPECT_EQ(unchanged_s.data<Complex>()[index], overlap[index]);
        EXPECT_EQ(unchanged_h.data<Complex>()[index], hamiltonian[index]);
    }
    for (int index = 0; index < coefficients; ++index)
    {
        EXPECT_EQ(unchanged_psi.data<Complex>()[index], previous[index]);
    }
    return std::vector<Complex>(output, output + coefficients);
}
}

TEST(DirectTensorPropagation, CpuResidualAndInputPreservation)
{
    const double dt = 0.037;
    check_direct_solve<base_device::DEVICE_CPU>(dt);
    const double zero_dt = 0.0;
    check_direct_solve<base_device::DEVICE_CPU>(zero_dt);
}

#ifdef __CUDA
TEST(DirectTensorPropagation, GpuMatchesCpuForRectangularBandBlock)
{
    int count = 0;
    const cudaError_t status = cudaGetDeviceCount(&count);
    if (status != cudaSuccess || count == 0)
    {
        GTEST_SKIP() << "CUDA device unavailable";
    }
    ct::kernels::createGpuBlasHandle();
    ct::kernels::createGpuSolverHandle();
    const double dt = 0.037;
    const std::vector<Complex> cpu = check_direct_solve<base_device::DEVICE_CPU>(dt);
    const std::vector<Complex> gpu = check_direct_solve<base_device::DEVICE_GPU>(dt);
    for (std::size_t index = 0; index < cpu.size(); ++index)
    {
        EXPECT_NEAR(std::abs(gpu[index] - cpu[index]), 0.0, 2e-12);
    }
    const double zero_dt = 0.0;
    check_direct_solve<base_device::DEVICE_GPU>(zero_dt);
    ct::kernels::destroyGpuSolverHandle();
    ct::kernels::destroyGpuBlasHandle();
}
#endif
