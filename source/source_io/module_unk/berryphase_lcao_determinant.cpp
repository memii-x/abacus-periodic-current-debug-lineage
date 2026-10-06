#include "berryphase_lcao_determinant.h"
#include "source_base/parallel_reduce.h"

#include "source_base/parallel_comm.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <cmath>
#include <limits>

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

std::complex<double> reduce_determinant_product(const std::complex<double>& local_determinant)
{
#ifdef __MPI
    std::complex<double> global_determinant;
    Parallel_Reduce::reduce_comm(&local_determinant, &global_determinant, 1, MPI_PROD, DIAG_WORLD);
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
    Parallel_Reduce::reduce_comm(local_values, global_values, 2, MPI_SUM, DIAG_WORLD);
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
