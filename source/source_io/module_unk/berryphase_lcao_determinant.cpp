#include "berryphase_lcao_determinant.h"

#include "source_base/parallel_comm.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <cmath>
#include <limits>
#include <utility>
#include <vector>

#ifdef __MPI
#include "mpi.h"
#endif

namespace berryphase_lcao
{

std::complex<double> determinant_from_local_lu(const int occ_bands,
                                               const Parallel_Orbitals& para_orb,
                                               const std::complex<double>* factored_matrix,
                                               const int* ipiv)
{
    const std::complex<double> minus(-1.0, 0.0);
    std::complex<double> determinant(1.0, 0.0);

    for (int i = 0; i < occ_bands; ++i)
    {
        const int local_row = para_orb.global2local_row(i);
        const int local_column = para_orb.global2local_col(i);
        if (local_row >= 0 && local_column >= 0)
        {
            const int index = local_column * para_orb.nrow + local_row;
            const std::complex<double> diagonal = factored_matrix[index];
            if (ipiv[local_row] != (i + 1))
            {
                determinant = minus * determinant * diagonal;
            }
            else
            {
                determinant = determinant * diagonal;
            }
        }
    }

    return determinant;
}

DeterminantPhase determinant_phase_from_local_lu(const int occ_bands,
                                                 const Parallel_Orbitals& para_orb,
                                                 const std::complex<double>* factored_matrix,
                                                 const int* ipiv)
{
    DeterminantPhase determinant_phase;
    const double invalid = std::numeric_limits<double>::quiet_NaN();

    for (int i = 0; i < occ_bands; ++i)
    {
        const int local_row = para_orb.global2local_row(i);
        const int local_column = para_orb.global2local_col(i);
        if (local_row >= 0 && local_column >= 0)
        {
            const int index = local_column * para_orb.nrow + local_row;
            const std::complex<double> diagonal = factored_matrix[index];
            const double magnitude = std::abs(diagonal);
            if (!complex_is_finite(diagonal) || !std::isfinite(magnitude) || magnitude <= 0.0)
            {
                determinant_phase.phase = invalid;
                determinant_phase.log_abs = invalid;
                return determinant_phase;
            }

            // A row interchange contributes the phase of -1.  Summing the
            // arguments and logarithmic magnitudes prevents intermediate
            // complex products from overflowing or underflowing.
            determinant_phase.phase += std::arg(diagonal);
            determinant_phase.log_abs += std::log(magnitude);
            if (ipiv[local_row] != (i + 1))
            {
                determinant_phase.phase += std::acos(-1.0);
            }
        }
    }

    return determinant_phase;
}

DeterminantPhase determinant_phase_from_reference_matrix(const int size, const std::complex<double>* matrix)
{
    DeterminantPhase determinant_phase;
    const double invalid = std::numeric_limits<double>::quiet_NaN();
    const auto invalid_phase = [invalid]() {
        DeterminantPhase result;
        result.phase = invalid;
        result.log_abs = invalid;
        return result;
    };

    if (size < 0 || (size > 0 && matrix == nullptr))
    {
        return invalid_phase();
    }
    if (size == 0)
    {
        return determinant_phase;
    }

    const std::size_t dimension = static_cast<std::size_t>(size);
    std::vector<std::complex<double>> work(matrix, matrix + dimension * dimension);
    for (const std::complex<double>& value : work)
    {
        if (!complex_is_finite(value))
        {
            return invalid_phase();
        }
    }

    const double pi = std::acos(-1.0);
    for (int pivot_column = 0; pivot_column < size; ++pivot_column)
    {
        int pivot_row = pivot_column;
        double pivot_magnitude = 0.0;
        for (int row = pivot_column; row < size; ++row)
        {
            const std::complex<double> value =
                work[static_cast<std::size_t>(pivot_column) * dimension + static_cast<std::size_t>(row)];
            const double magnitude = std::abs(value);
            if (!std::isfinite(magnitude))
            {
                return invalid_phase();
            }
            if (magnitude > pivot_magnitude)
            {
                pivot_magnitude = magnitude;
                pivot_row = row;
            }
        }
        if (!(pivot_magnitude > 0.0))
        {
            return invalid_phase();
        }

        if (pivot_row != pivot_column)
        {
            for (int column = 0; column < size; ++column)
            {
                std::swap(work[static_cast<std::size_t>(column) * dimension + static_cast<std::size_t>(pivot_column)],
                          work[static_cast<std::size_t>(column) * dimension + static_cast<std::size_t>(pivot_row)]);
            }
            determinant_phase.phase += pi;
        }

        const std::complex<double> pivot =
            work[static_cast<std::size_t>(pivot_column) * dimension + static_cast<std::size_t>(pivot_column)];
        const double pivot_abs = std::abs(pivot);
        if (!complex_is_finite(pivot) || !std::isfinite(pivot_abs) || !(pivot_abs > 0.0))
        {
            return invalid_phase();
        }
        determinant_phase.phase += std::arg(pivot);
        determinant_phase.log_abs += std::log(pivot_abs);

        for (int row = pivot_column + 1; row < size; ++row)
        {
            const std::size_t pivot_entry =
                static_cast<std::size_t>(pivot_column) * dimension + static_cast<std::size_t>(row);
            const std::complex<double> multiplier = work[pivot_entry] / pivot;
            work[pivot_entry] = std::complex<double>(0.0, 0.0);
            for (int column = pivot_column + 1; column < size; ++column)
            {
                const std::size_t entry =
                    static_cast<std::size_t>(column) * dimension + static_cast<std::size_t>(row);
                const std::size_t pivot_row_entry =
                    static_cast<std::size_t>(column) * dimension + static_cast<std::size_t>(pivot_column);
                work[entry] -= multiplier * work[pivot_row_entry];
                if (!complex_is_finite(work[entry]))
                {
                    return invalid_phase();
                }
            }
        }
    }
    return determinant_phase;
}

std::complex<double> reduce_determinant_product(const std::complex<double>& local_determinant)
{
#ifdef __MPI
    std::complex<double> global_determinant;
    MPI_Allreduce(&local_determinant, &global_determinant, 1, MPI_DOUBLE_COMPLEX, MPI_PROD, DIAG_WORLD);
    return global_determinant;
#else
    return local_determinant;
#endif
}

DeterminantPhase reduce_determinant_phase(const DeterminantPhase& local_phase)
{
#ifdef __MPI
    const double local_values[2] = {local_phase.phase, local_phase.log_abs};
    double global_values[2] = {0.0, 0.0};
    MPI_Allreduce(local_values, global_values, 2, MPI_DOUBLE, MPI_SUM, DIAG_WORLD);
    DeterminantPhase global_phase;
    global_phase.phase = global_values[0];
    global_phase.log_abs = global_values[1];
    return global_phase;
#else
    return local_phase;
#endif
}

std::complex<double> complex_from_determinant_phase(const DeterminantPhase& determinant_phase)
{
    if (!determinant_phase_is_defined(determinant_phase))
    {
        const double invalid = std::numeric_limits<double>::quiet_NaN();
        return std::complex<double>(invalid, invalid);
    }
    return std::complex<double>(std::cos(determinant_phase.phase), std::sin(determinant_phase.phase));
}

bool determinant_has_defined_phase(const int lu_info, const std::complex<double>& determinant)
{
    if (lu_info != 0 || !complex_is_finite(determinant))
    {
        return false;
    }
    const double magnitude = std::abs(determinant);
    return std::isfinite(magnitude) && magnitude > 0.0;
}

bool determinant_phase_is_defined(const DeterminantPhase& determinant_phase)
{
    return std::isfinite(determinant_phase.phase) && std::isfinite(determinant_phase.log_abs);
}

bool complex_is_finite(const std::complex<double>& value)
{
    return std::isfinite(value.real()) && std::isfinite(value.imag());
}

} // namespace berryphase_lcao
