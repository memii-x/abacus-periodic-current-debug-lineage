#ifndef MODULE_RT_SELECTED_BAND_LAYOUT_H
#define MODULE_RT_SELECTED_BAND_LAYOUT_H

#include <complex>
#include <vector>

class Parallel_Orbitals;

namespace module_rt
{
#ifdef __MPI
// Shared production packing primitives. The caller has already collectively
// validated the full BLACS layout, dimensions, unique in-range band indices,
// identical selection/order and sufficient buffers on all participating ranks.
// These are not independent input validators or physical occupation selectors.
// A separate packed descriptor is created; the full descriptor is not changed.
// Empty local packed columns require an allocated sentinel when redistributed.
void selected_band_layout(const Parallel_Orbitals& full, int basis_size,
                          int selected_count, Parallel_Orbitals& packed);

// pack=true gathers the named full-band columns into selection order;
// pack=false writes only those columns back, preserving every other entry.
// To construct a density candidate, the caller must ZERO the full destination
// first and ensure the selection contains every strictly positive occupation.
// dense_storage uses global column-major buffers; otherwise both buffers use
// their respective block-cyclic desc_wfc layouts. No normalization or weights.
void transfer_selected_bands(const Parallel_Orbitals& full,
                             const Parallel_Orbitals& packed,
                             const std::vector<int>& bands,
                             std::complex<double>* full_coefficients,
                             std::complex<double>* packed_coefficients,
                             bool pack, bool dense_storage);
#endif
}
#endif
