#include "berryphase_lcao_determinant.h"

#include "source_base/parallel_comm.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <cmath>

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

bool determinant_has_defined_phase(const int lu_info, const std::complex<double>& determinant)
{
    if (lu_info != 0 || !complex_is_finite(determinant))
    {
        return false;
    }
    const double magnitude = std::abs(determinant);
    return std::isfinite(magnitude) && magnitude > 0.0;
}

bool complex_is_finite(const std::complex<double>& value)
{
    return std::isfinite(value.real()) && std::isfinite(value.imag());
}

} // namespace berryphase_lcao
