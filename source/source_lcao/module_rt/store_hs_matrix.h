#ifndef STORE_HS_MATRIX_H
#define STORE_HS_MATRIX_H

#include "source_base/matrix_block.h"

#include <complex>
#include <cstddef>

namespace module_rt
{
// Copy a distributed local block, or gather to BLACS root for tensor LAPACK.
// Output storage and the chosen layout are explicit; no solver/global state.
void store_hs_matrix(const ModuleBase::MatrixBlock<std::complex<double>>& source,
                     const bool gather_global,
                     const std::size_t output_size,
                     std::complex<double>* output);
}

#endif
