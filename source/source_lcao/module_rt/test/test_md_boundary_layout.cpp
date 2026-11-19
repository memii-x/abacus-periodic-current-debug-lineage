#include "source_lcao/module_rt/boundary_fix.h"
#include "source_base/constants.h"
#include "source_base/parallel_cell.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_common.h"
#include <gtest/gtest.h>
#include <array>
#include <fstream>

namespace
{
using Complex = std::complex<double>;

class BoundaryLayoutTest : public testing::TestWithParam<bool>
{
  protected:
    UnitCell backing;
    ModuleBase::CommunicationDomain domain;
    void SetUp() override
    {
        domain = ModuleBase::world_comm_domain();
        backing.ntype = 1;
        backing.nat = 4;
        backing.atoms = new Atom[1];
        backing.set_atom_flag = true;
        auto& species = backing.atoms[0];
        species.na = 4;
        species.nw = 1;
        species.boundary_shift.resize(4);
        species.boundary_shift[0].x = -1;
        species.boundary_shift[1].x = 1;
        backing.set_iat2itia();
        backing.set_iat2iwt(1);
    }

    Complex phase_for(int index, int kpoint) const
    {
        const std::array<double, 4> kx_values = {{0.0, 0.25, -0.25, 0.375}};
        const double kx = kx_values[kpoint];
        const double argument = -ModuleBase::TWO_PI * kx * backing.atoms[0].boundary_shift[index].x;
        const Complex exponent(0.0, argument);
        return std::exp(exponent);
    }

    Complex matrix_value(int row, int column) const
    {
        const double real = 1.0 + row + column;
        const double imaginary = 0.1 * (row - column);
        return Complex(real, imaginary);
    }

    void expect_phase_correction(bool gathered)
    {
        const int basis_size = 4;
        const int band_count = 2;
        Parallel_Orbitals orbitals;
        const int block_size = 1;
        const int init_result = orbitals.init(basis_size, basis_size, block_size, MPI_COMM_WORLD);
        ASSERT_EQ(init_result, 0);
        std::ofstream log;
        const int band_result = orbitals.set_nloc_wfc_Eij(band_count, log, log);
        ASSERT_EQ(band_result, 0);
        orbitals.set_atomic_trace(backing.get_iat2iwt(), backing.nat, basis_size);
        std::vector<ModuleBase::Vector3<double>> points(4);
        points[1].set(0.25, 0.0, 0.0);
        points[2].set(-0.25, 0.0, 0.0);
        points[3].set(0.375, 0.0, 0.0);
        const int rows = gathered ? basis_size : orbitals.get_row_size();
        const int columns = gathered ? basis_size : orbitals.get_col_size();
        const int matrix_size = rows * columns;
        const ct::TensorShape shape({4, matrix_size});
        ct::Tensor h(ct::DataType::DT_COMPLEX_DOUBLE, shape);
        ct::Tensor s(ct::DataType::DT_COMPLEX_DOUBLE, shape);
        const std::vector<int> plane_wave_counts;
        psi::Psi<Complex> coefficients(4, orbitals.ncol_bands, orbitals.nrow, plane_wave_counts, true);
        for (int kpoint = 0; kpoint < 4; ++kpoint)
        {
            for (int column = 0; column < columns; ++column)
            {
                const int global_column = gathered ? column : orbitals.local2global_col(column);
                for (int row = 0; row < rows; ++row)
                {
                    const int global_row = gathered ? row : orbitals.local2global_row(row);
                    const int element = kpoint * matrix_size + column * rows + row;
                    h.data<Complex>()[element] = matrix_value(global_row, global_column);
                    s.data<Complex>()[element] = 0.1 * h.data<Complex>()[element];
                }
            }
            coefficients.fix_k(kpoint);
            const double coefficient_real = 1.0 + kpoint;
            const double coefficient_imaginary = 0.5 - kpoint;
            const Complex initial(coefficient_real, coefficient_imaginary);
            for (int element = 0; element < orbitals.nrow * orbitals.ncol_bands; ++element)
            {
                coefficients.get_pointer()[element] = initial;
            }
        }
        coefficients.fix_k(0);
        K_Vectors grid;
        grid.set_nks(4);
        grid.kvec_d = points;
        module_rt::reset_matrix_boundary(backing, grid,
                                         &orbitals, h, s, &coefficients, matrix_size, gathered);
        // Per-k coefficient access must not mutate a shared Psi cursor.
        EXPECT_EQ(coefficients.get_current_k(), 0);
        for (int kpoint = 0; kpoint < 4; ++kpoint)
        {
            for (int column = 0; column < columns; ++column)
            {
                const int global_column = gathered ? column : orbitals.local2global_col(column);
                for (int row = 0; row < rows; ++row)
                {
                    const int global_row = gathered ? row : orbitals.local2global_row(row);
                    const int element = kpoint * matrix_size + column * rows + row;
                    Complex phase(1.0, 0.0);
                    if (!gathered || domain.rank() == 0)
                    {
                        phase = std::conj(phase_for(global_row, kpoint)) * phase_for(global_column, kpoint);
                    }
                    const Complex expected_h = matrix_value(global_row, global_column) * phase;
                    const Complex expected_s = 0.1 * expected_h;
                    const double h_error = std::abs(h.data<Complex>()[element] - expected_h);
                    const double s_error = std::abs(s.data<Complex>()[element] - expected_s);
                    EXPECT_LT(h_error, 1.0e-12);
                    EXPECT_LT(s_error, 1.0e-12);
                }
            }
            coefficients.fix_k(kpoint);
            const double coefficient_real = 1.0 + kpoint;
            const double coefficient_imaginary = 0.5 - kpoint;
            const Complex initial(coefficient_real, coefficient_imaginary);
            for (int column = 0; column < orbitals.ncol_bands; ++column)
            {
                for (int row = 0; row < orbitals.nrow; ++row)
                {
                    const int global_row = orbitals.local2global_row(row);
                    const Complex expected = initial * std::conj(phase_for(global_row, kpoint));
                    const int element = column * orbitals.nrow + row;
                    const double error = std::abs(coefficients.get_pointer()[element] - expected);
                    EXPECT_LT(error, 1.0e-12);
                }
            }
        }
    }
};

TEST_P(BoundaryLayoutTest, MatchesAtomicPhasesForEachK)
{
    expect_phase_correction(GetParam());
}
INSTANTIATE_TEST_SUITE_P(MatrixOwnership, BoundaryLayoutTest, testing::Bool());
}

int main(int argc, char** argv)
{
    int process_count = 1;
    int thread_count = 1;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, process_count, thread_count, rank);
    // These application communicators are not created by this focused test.
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    ::testing::InitGoogleTest(&argc, argv);
    const int local_result = RUN_ALL_TESTS();
    const ModuleBase::CommunicationDomain domain = ModuleBase::world_comm_domain();
    const int result = domain.max(local_result);
    Parallel_Global::finalize_mpi();
    return result;
}
