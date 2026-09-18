#ifndef MODULE_IO_BERRYPHASE_LCAO_DETERMINANT_H
#define MODULE_IO_BERRYPHASE_LCAO_DETERMINANT_H

#include <complex>

class Parallel_Orbitals;

namespace berryphase_lcao
{

// The Berry phase only needs the argument of a link determinant.  Keeping the
// argument and logarithmic magnitude separate avoids forming a product that
// can overflow or underflow before its phase is used.
struct DeterminantPhase
{
    double phase = 0.0;
    double log_abs = 0.0;
};

// The raw determinant helpers are retained for diagnostics and reference tests.
// The production Berry phase uses the stable phase/log-magnitude helpers below;
// keeping both paths lets diagnostics retain the historical determinant scale
// without putting that overflow-prone product on the production path.
std::complex<double> determinant_from_local_lu(const int occ_bands,
                                               const Parallel_Orbitals& para_orb,
                                               const std::complex<double>* factored_matrix,
                                               const int* ipiv);

DeterminantPhase determinant_phase_from_local_lu(const int occ_bands,
                                                 const Parallel_Orbitals& para_orb,
                                                 const std::complex<double>* factored_matrix,
                                                 const int* ipiv);

// Independent serial reference used only by the diagnostics channel.  The
// input is a complete column-major matrix and is factored by a small explicit
// partial-pivoting elimination, independently of ScaLAPACK getrf.
DeterminantPhase determinant_phase_from_reference_matrix(const int size,
                                                         const std::complex<double>* matrix);

std::complex<double> reduce_determinant_product(const std::complex<double>& local_determinant);

DeterminantPhase reduce_determinant_phase(const DeterminantPhase& local_phase);

std::complex<double> complex_from_determinant_phase(const DeterminantPhase& determinant_phase);

bool determinant_has_defined_phase(int lu_info, const std::complex<double>& determinant);

bool determinant_phase_is_defined(const DeterminantPhase& determinant_phase);

bool complex_is_finite(const std::complex<double>& value);

} // namespace berryphase_lcao

#endif
