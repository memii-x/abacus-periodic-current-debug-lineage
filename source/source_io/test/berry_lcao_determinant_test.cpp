#include "gtest/gtest.h"

#include "../module_unk/berryphase_lcao_determinant.h"
#include "../module_unk/berryphase_lcao_moments.h"
#include "source_base/constants.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/parallel_comm.h"
#include "source_base/ylm.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iomanip>
#include <limits>
#include <iostream>
#include <vector>

namespace
{

using Complex = std::complex<double>;

struct MatrixCase
{
    const char* name;
    int size;
    std::vector<Complex> values;
    Complex expected;
    bool expect_lu_success;
    bool expect_phase;
};

std::vector<Complex> column_major(const std::vector<Complex>& row_major, const int size)
{
    std::vector<Complex> result(static_cast<std::size_t>(size * size));
    for (int row = 0; row < size; ++row)
    {
        for (int column = 0; column < size; ++column)
        {
            result[static_cast<std::size_t>(column * size + row)] =
                row_major[static_cast<std::size_t>(row * size + column)];
        }
    }
    return result;
}

std::vector<Complex> local_matrix(const std::vector<Complex>& global, const Parallel_Orbitals& para_orb, const int size)
{
    std::vector<Complex> local(static_cast<std::size_t>(para_orb.nloc));
    for (int column = 0; column < para_orb.ncol; ++column)
    {
        const int global_column = para_orb.local2global_col(column);
        for (int row = 0; row < para_orb.nrow; ++row)
        {
            const int global_row = para_orb.local2global_row(row);
            local[static_cast<std::size_t>(column * para_orb.nrow + row)] =
                global[static_cast<std::size_t>(global_column * size + global_row)];
        }
    }
    return local;
}

int global_info(const int local_info)
{
    int result = 0;
    MPI_Allreduce(&local_info, &result, 1, MPI_INT, MPI_MAX, DIAG_WORLD);
    return result;
}

MatrixCase pivot_case()
{
    // det([[0, 1+2i], [3-i, 4]]) = -5-5i; this forces a row pivot.
    return {"pivot_2x2",
            2,
            {Complex(0.0, 0.0), Complex(1.0, 2.0), Complex(3.0, -1.0), Complex(4.0, 0.0)},
            Complex(-5.0, -5.0),
            true,
            true};
}

MatrixCase near_singular_case()
{
    return {"near_singular_2x2",
            2,
            {Complex(1.0, 0.0), Complex(1.0, 0.0), Complex(1.0, 0.0), Complex(1.0, 1.0e-12)},
            Complex(0.0, 1.0e-12),
            true,
            true};
}

MatrixCase singular_case()
{
    return {"singular_2x2",
            2,
            {Complex(1.0, 0.0), Complex(2.0, 0.0), Complex(2.0, 0.0), Complex(4.0, 0.0)},
            Complex(0.0, 0.0),
            false,
            false};
}

MatrixCase overflow_case()
{
    return {"overflow_2x2",
            2,
            {Complex(1.0e200, 0.0), Complex(0.0, 0.0), Complex(0.0, 0.0), Complex(1.0e200, 0.0)},
            Complex(0.0, 0.0),
            true,
            false};
}

MatrixCase underflow_case()
{
    return {"underflow_2x2",
            2,
            {Complex(1.0e-200, 0.0), Complex(0.0, 0.0), Complex(0.0, 0.0), Complex(1.0e-200, 0.0)},
            Complex(0.0, 0.0),
            true,
            false};
}

} // namespace

TEST(BerryLcaoDeterminant, UsesDistributedGetrfPivotAndProduct)
{
    DIAG_WORLD = MPI_COMM_WORLD;
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    const std::vector<MatrixCase> cases{pivot_case(), near_singular_case(), singular_case(), overflow_case(), underflow_case()};

    for (const MatrixCase& matrix_case : cases)
    {
        Parallel_Orbitals para_orb;
        ASSERT_EQ(para_orb.init(matrix_case.size, matrix_case.size, 1, MPI_COMM_WORLD), 0);
        std::vector<Complex> local = local_matrix(column_major(matrix_case.values, matrix_case.size), para_orb, matrix_case.size);
        const int pivot_size = std::max(1, para_orb.nrow + para_orb.get_block_size());
        std::vector<int> ipiv(static_cast<std::size_t>(pivot_size));
        int info = 0;
        ScalapackConnector::getrf(matrix_case.size,
                                  matrix_case.size,
                                  local.data(),
                                  1,
                                  1,
                                  para_orb.desc,
                                  ipiv.data(),
                                  &info);
        const int info_global = global_info(info);
        const Complex local_determinant =
            berryphase_lcao::determinant_from_local_lu(matrix_case.size, para_orb, local.data(), ipiv.data());
        const Complex result = berryphase_lcao::reduce_determinant_product(local_determinant);
        berryphase_lcao::DeterminantPhase local_phase =
            berryphase_lcao::determinant_phase_from_local_lu(matrix_case.size, para_orb, local.data(), ipiv.data());
        if (info != 0)
        {
            const double invalid = std::numeric_limits<double>::quiet_NaN();
            local_phase.phase = invalid;
            local_phase.log_abs = invalid;
        }
        const berryphase_lcao::DeterminantPhase phase = berryphase_lcao::reduce_determinant_phase(local_phase);
        const Complex phase_result = berryphase_lcao::complex_from_determinant_phase(phase);
        const double magnitude = std::abs(result);
        const bool finite = std::isfinite(magnitude);
        const bool phase_defined = berryphase_lcao::determinant_has_defined_phase(info_global, result);
        const bool stable_phase_defined = berryphase_lcao::determinant_phase_is_defined(phase)
                                          && berryphase_lcao::determinant_has_defined_phase(0, phase_result);

        if (rank == 0)
        {
            std::cout << std::setprecision(17) << "BERRY_LU_PROBE case=" << matrix_case.name << " info="
                      << info_global << " real=" << result.real() << " imag=" << result.imag()
                      << " finite=" << (finite ? 1 : 0) << " phase_defined=" << (phase_defined ? 1 : 0)
                      << " stable_phase=" << phase_result.real() << "," << phase_result.imag()
                      << " stable_log_abs=" << phase.log_abs
                      << " stable_phase_ok=" << (stable_phase_defined ? 1 : 0)
                      << std::endl;
        }

        EXPECT_EQ(info_global == 0, matrix_case.expect_lu_success) << matrix_case.name;
        EXPECT_EQ(phase_defined, matrix_case.expect_phase) << matrix_case.name;
        EXPECT_EQ(stable_phase_defined, matrix_case.expect_lu_success) << matrix_case.name;
        if (matrix_case.expect_lu_success)
        {
            const double expected_phase = std::arg(matrix_case.expected);
            const double phase_error = std::abs(
                std::remainder(phase.phase - expected_phase, 2.0 * std::acos(-1.0)));
            EXPECT_LT(phase_error, 1.0e-10) << matrix_case.name;
            EXPECT_NEAR(phase_result.real(), std::cos(expected_phase), 1.0e-10) << matrix_case.name;
            EXPECT_NEAR(phase_result.imag(), std::sin(expected_phase), 1.0e-10) << matrix_case.name;
            if (std::abs(matrix_case.expected) > 0.0)
            {
                EXPECT_NEAR(phase.log_abs, std::log(std::abs(matrix_case.expected)), 1.0e-10)
                    << matrix_case.name;
            }
        }
        if (matrix_case.expect_lu_success && matrix_case.expect_phase)
        {
            const double tolerance = 1.0e-15 + 1.0e-10 * std::abs(matrix_case.expected);
            EXPECT_NEAR(result.real(), matrix_case.expected.real(), tolerance) << matrix_case.name;
            EXPECT_NEAR(result.imag(), matrix_case.expected.imag(), tolerance) << matrix_case.name;
            const double phase_error = std::abs(
                std::remainder(std::arg(result) - std::arg(matrix_case.expected), 2.0 * std::acos(-1.0)));
            EXPECT_LT(phase_error, 1.0e-10) << matrix_case.name;
        }
        if (!matrix_case.expect_phase)
        {
            EXPECT_TRUE(!finite || magnitude == 0.0 || info_global != 0) << matrix_case.name;
        }
    }
}

TEST(BerryLcaoDeterminant, RejectsInvalidPhaseInputs)
{
    EXPECT_TRUE(berryphase_lcao::determinant_has_defined_phase(0, Complex(1.0, -2.0)));
    EXPECT_FALSE(berryphase_lcao::determinant_has_defined_phase(1, Complex(1.0, 0.0)));
    EXPECT_FALSE(berryphase_lcao::determinant_has_defined_phase(0, Complex(0.0, 0.0)));
    EXPECT_FALSE(berryphase_lcao::determinant_has_defined_phase(
        0, Complex(std::numeric_limits<double>::quiet_NaN(), 0.0)));
    EXPECT_FALSE(berryphase_lcao::determinant_has_defined_phase(
        0, Complex(std::numeric_limits<double>::infinity(), 0.0)));
}

TEST(BerryLcaoDeterminant, IndependentReferenceMatchesKnownMatrices)
{
    const std::vector<MatrixCase> cases{pivot_case(), near_singular_case(), singular_case(), overflow_case(), underflow_case()};
    for (const MatrixCase& matrix_case : cases)
    {
        const std::vector<Complex> column_major_matrix = column_major(matrix_case.values, matrix_case.size);
        const berryphase_lcao::DeterminantPhase phase = berryphase_lcao::determinant_phase_from_reference_matrix(
            matrix_case.size, column_major_matrix.data());
        const bool defined = berryphase_lcao::determinant_phase_is_defined(phase);
        EXPECT_EQ(defined, matrix_case.expect_lu_success) << matrix_case.name;
        if (matrix_case.expect_lu_success)
        {
            EXPECT_NEAR(std::remainder(phase.phase - std::arg(matrix_case.expected), 2.0 * std::acos(-1.0)),
                        0.0,
                        1.0e-10)
                << matrix_case.name;
            if (std::abs(matrix_case.expected) > 0.0)
            {
                EXPECT_NEAR(phase.log_abs, std::log(std::abs(matrix_case.expected)), 1.0e-10)
                    << matrix_case.name;
            }
        }
    }
}

TEST(BerryLcaoDeterminant, ConvertsInvalidStablePhaseToNaN)
{
    berryphase_lcao::DeterminantPhase invalid_phase;
    invalid_phase.phase = std::numeric_limits<double>::quiet_NaN();
    invalid_phase.log_abs = std::numeric_limits<double>::quiet_NaN();
    const Complex result = berryphase_lcao::complex_from_determinant_phase(invalid_phase);
    EXPECT_FALSE(berryphase_lcao::complex_is_finite(result));
    EXPECT_FALSE(berryphase_lcao::determinant_phase_is_defined(invalid_phase));
}

TEST(BerryLcaoDeterminant, RejectsNonfiniteComplexValues)
{
    EXPECT_TRUE(berryphase_lcao::complex_is_finite(Complex(1.0, -2.0)));
    EXPECT_FALSE(berryphase_lcao::complex_is_finite(
        Complex(std::numeric_limits<double>::quiet_NaN(), 0.0)));
    EXPECT_FALSE(berryphase_lcao::complex_is_finite(
        Complex(0.0, std::numeric_limits<double>::infinity())));
}

TEST(BerryLcaoDeterminant, PropagatesInvalidLuFromAnyRank)
{
    DIAG_WORLD = MPI_COMM_WORLD;
    int rank = 0;
    int world_size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);
    const int local_info = rank == world_size - 1 ? -3 : 0;
    const double invalid = std::numeric_limits<double>::quiet_NaN();
    const Complex local_determinant = local_info == 0 ? Complex(1.0, 0.0) : Complex(invalid, invalid);
    const Complex result = berryphase_lcao::reduce_determinant_product(local_determinant);
    EXPECT_FALSE(berryphase_lcao::determinant_has_defined_phase(0, result));
}

TEST(BerryLcaoDeterminant, PropagatesInvalidStablePhaseFromAnyRank)
{
    DIAG_WORLD = MPI_COMM_WORLD;
    int rank = 0;
    int world_size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);

    berryphase_lcao::DeterminantPhase local_phase;
    if (rank == world_size - 1)
    {
        const double invalid = std::numeric_limits<double>::quiet_NaN();
        local_phase.phase = invalid;
        local_phase.log_abs = invalid;
    }
    const berryphase_lcao::DeterminantPhase global_phase = berryphase_lcao::reduce_determinant_phase(local_phase);
    EXPECT_FALSE(berryphase_lcao::determinant_phase_is_defined(global_phase));
    EXPECT_FALSE(berryphase_lcao::complex_is_finite(berryphase_lcao::complex_from_determinant_phase(global_phase)));
}

TEST(BerryLcaoDeterminant, NaNHasNoDefinedPhase)
{
    DIAG_WORLD = MPI_COMM_WORLD;
    int rank = 0;
    int world_size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);
    const int matrix_size = world_size;
    std::vector<Complex> global_values(static_cast<std::size_t>(matrix_size * matrix_size), Complex(0.0, 0.0));
    for (int index = 0; index < matrix_size; ++index)
    {
        global_values[static_cast<std::size_t>(index * matrix_size + index)] = Complex(1.0, 0.0);
    }
    global_values[0] = Complex(std::numeric_limits<double>::quiet_NaN(), 0.0);

    Parallel_Orbitals para_orb;
    ASSERT_EQ(para_orb.init(matrix_size, matrix_size, 1, MPI_COMM_WORLD), 0);
    std::vector<Complex> factors = local_matrix(column_major(global_values, matrix_size), para_orb, matrix_size);
    std::vector<int> ipiv(static_cast<std::size_t>(para_orb.nrow));
    for (int row = 0; row < para_orb.nrow; ++row)
    {
        ipiv[static_cast<std::size_t>(row)] = para_orb.local2global_row(row) + 1;
    }
    const Complex local_determinant =
        berryphase_lcao::determinant_from_local_lu(matrix_size, para_orb, factors.data(), ipiv.data());
    const Complex result = berryphase_lcao::reduce_determinant_product(local_determinant);
    const bool finite = std::isfinite(std::abs(result));
    if (rank == 0)
    {
        std::cout << std::setprecision(17) << "BERRY_LU_PROBE case=nan_1x1 info=0 real=" << result.real()
                  << " imag=" << result.imag() << " finite=" << (finite ? 1 : 0)
                  << " phase_defined=0" << std::endl;
    }
    EXPECT_FALSE(finite);
}

TEST(BerryLcaoMoments, RealSphericalChannelsRoundTripToCartesianTensor)
{
    const berryphase_lcao::SecondPositionMoment expected = {1.2, -0.3, 0.7, 2.4, 0.6, 3.1};
    const double scalar = expected[0] + expected[3] + expected[5];
    const double tensor20 = (3.0 * expected[5] - scalar) / (4.0 * std::sqrt(ModuleBase::PI / 5.0));
    const double tensor21 = -expected[2] / (2.0 * std::sqrt(ModuleBase::PI / 15.0));
    const double tensor2m1 = -expected[4] / (2.0 * std::sqrt(ModuleBase::PI / 15.0));
    const double tensor22 = (expected[0] - expected[3]) / (4.0 * std::sqrt(ModuleBase::PI / 15.0));
    const double tensor2m2 = expected[1] / (2.0 * std::sqrt(ModuleBase::PI / 15.0));

    const berryphase_lcao::SecondPositionMoment recovered = berryphase_lcao::cartesian_second_position_moment(
        scalar, tensor20, tensor21, tensor2m1, tensor22, tensor2m2);
    for (std::size_t index = 0; index < expected.size(); ++index)
    {
        EXPECT_NEAR(recovered[index], expected[index], 5.0e-15) << "component=" << index;
    }
}

TEST(BerryLcaoMoments, RealThirdOrderChannelsRoundTripToCartesianTensor)
{
    // A point mass at (x,y,z) has r^3 Y_lm channels and Cartesian third
    // moments equal to the ten homogeneous cubic monomials below.  This
    // supplies an independent, non-collinear probe of the L=1/L=3 mapping.
    const double x = 0.7;
    const double y = -0.4;
    const double z = 1.1;
    const double radius = std::sqrt(x * x + y * y + z * z);
    std::vector<double> harmonics;
    ModuleBase::Ylm::sph_harm(3, x / radius, y / radius, z / radius, harmonics);

    const std::array<int, 10> harmonic_indices = {1, 2, 3, 9, 10, 11, 12, 13, 14, 15};
    const double radius_cubed = radius * radius * radius;
    std::array<double, 3> vector{};
    std::array<double, 7> tensor{};
    for (int channel = 0; channel < 3; ++channel)
    {
        vector[static_cast<std::size_t>(channel)] = radius_cubed * harmonics[harmonic_indices[channel]];
    }
    for (int channel = 0; channel < 7; ++channel)
    {
        tensor[static_cast<std::size_t>(channel)] =
            radius_cubed * harmonics[harmonic_indices[static_cast<std::size_t>(channel + 3)]];
    }

    const berryphase_lcao::ThirdPositionMoment expected = {x * x * x,
                                                            x * x * y,
                                                            x * x * z,
                                                            x * y * y,
                                                            x * y * z,
                                                            x * z * z,
                                                            y * y * y,
                                                            y * y * z,
                                                            y * z * z,
                                                            z * z * z};
    const berryphase_lcao::ThirdPositionMoment recovered =
        berryphase_lcao::cartesian_third_position_moment(vector, tensor);
    for (std::size_t index = 0; index < expected.size(); ++index)
    {
        EXPECT_NEAR(recovered[index], expected[index], 5.0e-13) << "component=" << index;
    }
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    ::testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
    MPI_Finalize();
    return result;
}
