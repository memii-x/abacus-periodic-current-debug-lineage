#include "selected_band_layout.h"

#ifdef __MPI
#include "source_base/module_external/scalapack_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <algorithm>

namespace module_rt
{
void selected_band_layout(const Parallel_Orbitals& full, const int nlocal,
                          const int count, Parallel_Orbitals& packed)
{
    packed.set(nlocal, nlocal, full.nb, full.desc[1]);
    const int zero = 0;
    const int col = packed.get_coord_col();
    packed.nbands = count;
    packed.ncol_bands = numroc_(&count, &packed.nb, &col, &zero, &packed.dim1);
    packed.nrow_bands = packed.nrow;
    packed.nloc_wfc = static_cast<long>(packed.nrow) * packed.ncol_bands;
    packed.nloc_Eij = packed.nloc;
    const int leading_dimension = std::max(1, packed.nrow);
    packed.set_desc_wfc_Eij(nlocal, count, leading_dimension);
}

void transfer_selected_bands(const Parallel_Orbitals& full,
                             const Parallel_Orbitals& packed,
                             const std::vector<int>& bands,
                             std::complex<double>* full_coefficients,
                             std::complex<double>* packed_coefficients,
                             const bool pack, const bool dense_storage)
{
    const int nlocal = full.desc_wfc[2];
    for (std::size_t i = 0; i < bands.size(); ++i)
    {
        auto* source = pack ? full_coefficients : packed_coefficients;
        auto* target = pack ? packed_coefficients : full_coefficients;
        const int source_col = pack ? bands[i] : static_cast<int>(i);
        const int target_col = pack ? static_cast<int>(i) : bands[i];
        if (dense_storage)
        {
            std::copy(source + source_col * nlocal, source + (source_col + 1) * nlocal,
                       target + target_col * nlocal);
        }
        else
        {
            const int* source_desc = pack ? full.desc_wfc : packed.desc_wfc;
            const int* target_desc = pack ? packed.desc_wfc : full.desc_wfc;
            const int source_start = source_col + 1;
            const int target_start = target_col + 1;
            Cpxgemr2d(nlocal, 1, source, 1, source_start, const_cast<int*>(source_desc),
                       target, 1, target_start, const_cast<int*>(target_desc), full.desc[1]);
        }
    }
}
}
#endif
