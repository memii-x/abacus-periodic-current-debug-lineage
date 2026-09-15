#ifndef MODULE_IO_BERRYPHASE_LCAO_DETERMINANT_H
#define MODULE_IO_BERRYPHASE_LCAO_DETERMINANT_H

#include <complex>

class Parallel_Orbitals;

namespace berryphase_lcao
{

// These two functions are the production LU/pivot and communicator-reduction
// path used by unkOverlap_lcao::det_berryphase. Keeping them separate lets the
// diagnostic build time the same stages without duplicating their algorithm in
// a test-only implementation.
std::complex<double> determinant_from_local_lu(const int occ_bands,
                                               const Parallel_Orbitals& para_orb,
                                               const std::complex<double>* factored_matrix,
                                               const int* ipiv);

std::complex<double> reduce_determinant_product(const std::complex<double>& local_determinant);

bool determinant_has_defined_phase(int lu_info, const std::complex<double>& determinant);

bool complex_is_finite(const std::complex<double>& value);

} // namespace berryphase_lcao

#endif
