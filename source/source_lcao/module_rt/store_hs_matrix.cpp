#include "store_hs_matrix.h"

#include "gather_mat.h"
#include "source_base/module_external/blacs_connector.h"

#include <algorithm>
#include <stdexcept>

namespace module_rt
{
void store_hs_matrix(const ModuleBase::MatrixBlock<std::complex<double>>& source,
                     const bool gather_global,
                     const std::size_t output_size,
                     std::complex<double>* output)
{
    std::size_t expected = source.row * source.col;
#ifdef __MPI
    if (gather_global)
    {
        if (source.desc == nullptr)
        {
            throw std::invalid_argument("Missing descriptor for global H/S storage");
        }
        expected = static_cast<std::size_t>(source.desc[2]) * source.desc[3];
    }
#endif
    if (output_size != expected || (output_size > 0 && output == nullptr)
        || (source.row * source.col > 0 && source.p == nullptr))
    {
        throw std::invalid_argument("Invalid H/S storage buffer");
    }
#ifdef __MPI
    if (gather_global)
    {
        int grid_rows = 0;
        int grid_cols = 0;
        int row = 0;
        int col = 0;
        Cblacs_gridinfo(source.desc[1], &grid_rows, &grid_cols, &row, &col);
        Matrix_g<std::complex<double>> gathered;
        // gatherMatrix uses the descriptor's (0,0) owner, not world rank.
        const int owner_tag = row == 0 && col == 0 ? 0 : 1;
        gatherMatrix(owner_tag, 0, source, gathered);
        if (owner_tag == 0)
        {
            std::copy(gathered.p.get(), gathered.p.get() + expected, output);
        }
        return;
    }
#endif
    if (expected > 0)
    {
        std::copy(source.p, source.p + expected, output);
    }
}
}
