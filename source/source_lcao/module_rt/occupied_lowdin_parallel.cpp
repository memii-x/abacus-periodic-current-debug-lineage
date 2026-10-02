#include "occupied_lowdin_parallel.h"

#include "occupied_lowdin.h"
#include "gather_mat.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_2d.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace module_rt
{
#ifdef __MPI
void occupied_lowdin_parallel(const Parallel_Orbitals& orbitals,
                              const int basis_size,
                              const int band_count,
                              const std::complex<double>* overlap,
                              const std::vector<int>& selected_bands,
                              const double eigenvalue_floor,
                              std::complex<double>* coefficients)
{
    using Complex = std::complex<double>;
    const int context = orbitals.desc[1];
    if (basis_size <= 0 || band_count <= 0 || orbitals.nb <= 0 || !overlap || !coefficients
        || !std::isfinite(eigenvalue_floor) || eigenvalue_floor <= 0.0
        || orbitals.desc[2] != basis_size || orbitals.desc[3] != basis_size
        || orbitals.desc_wfc[1] != context || orbitals.desc_wfc[2] != basis_size
        || orbitals.desc_wfc[3] != band_count)
    {
        throw std::invalid_argument("Invalid distributed occupied Lowdin layout");
    }
    std::vector<bool> seen(band_count, false);
    for (const int band : selected_bands)
    {
        if (band < 0 || band >= band_count || seen[band])
        {
            throw std::invalid_argument("Invalid distributed occupied Lowdin selection");
        }
        seen[band] = true;
    }
    const int count = static_cast<int>(selected_bands.size());
    if (count == 0)
    {
        return;
    }
    int rows = 0;
    int cols = 0;
    int my_row = 0;
    int my_col = 0;
    Cblacs_gridinfo(context, &rows, &cols, &my_row, &my_col);
    if (my_row < 0 || my_col < 0)
    {
        throw std::invalid_argument("Occupied Lowdin rank is outside the BLACS grid");
    }
    Parallel_2D occupied_layout;
    Parallel_2D gram_layout;
    // set() returns a zero-local-size flag, not a descriptor error. Empty
    // local blocks are valid when the selected set is smaller than the grid.
    occupied_layout.set(basis_size, count, orbitals.nb, context);
    gram_layout.set(count, count, orbitals.nb, context);
    // Allocate one sentinel on ranks with zero local elements for ScaLAPACK.
    const std::size_t occupied_size = std::max<std::size_t>(1, occupied_layout.get_local_size());
    const std::size_t gram_size = std::max<std::size_t>(1, gram_layout.get_local_size());
    std::vector<Complex> occupied(occupied_size);
    std::vector<Complex> sc(occupied_size);
    std::vector<Complex> corrected(occupied_size);
    std::vector<Complex> gram(gram_size);
    for (int col = 0; col < count; ++col)
    {
        const int source_col = selected_bands[col] + 1;
        const int target_col = col + 1;
        Cpxgemr2d(basis_size, 1, coefficients, 1, source_col,
                  const_cast<int*>(orbitals.desc_wfc), occupied.data(), 1, target_col,
                  occupied_layout.desc, context);
    }
    ScalapackConnector::gemm('N', 'N', basis_size, count, basis_size, 1.0,
                             overlap, 1, 1, orbitals.desc,
                             occupied.data(), 1, 1, occupied_layout.desc, 0.0,
                             sc.data(), 1, 1, occupied_layout.desc);
    ScalapackConnector::gemm('C', 'N', count, count, basis_size, 1.0,
                             occupied.data(), 1, 1, occupied_layout.desc,
                             sc.data(), 1, 1, occupied_layout.desc, 0.0,
                             gram.data(), 1, 1, gram_layout.desc);
    const std::size_t local_gram_rows = gram_layout.nrow;
    const std::size_t local_gram_cols = gram_layout.ncol;
    hamilt::MatrixBlock<Complex> gram_block = {gram.data(), local_gram_rows,
                                              local_gram_cols, gram_layout.desc};
    Matrix_g<Complex> gathered;
    const bool root = my_row == 0 && my_col == 0;
    const int gather_rank = root ? 0 : 1;
    gatherMatrix(gather_rank, 0, gram_block, gathered);
    int failure = 0;
    if (root)
    {
        try
        {
            const std::vector<Complex> dense_gram(gathered.p.get(), gathered.p.get() + count * count);
            std::vector<Complex> transform(static_cast<std::size_t>(count) * count);
            std::vector<int> all_columns(count);
            for (int col = 0; col < count; ++col)
            {
                all_columns[col] = col;
                transform[col * count + col] = Complex(1.0, 0.0);
            }
            occupied_lowdin(count, count, dense_gram, all_columns, eigenvalue_floor, transform);
            std::copy(transform.begin(), transform.end(), gathered.p.get());
        }
        catch (const std::exception&)
        {
            failure = 1;
        }
    }
    // Broadcast on this grid, not MPI_COMM_WORLD: grid root need not be rank 0.
    char scope[] = "All";
    char topology[] = " ";
    if (root)
    {
        Cxgebs2d(context, scope, topology, 1, 1, &failure, 1);
    }
    else
    {
        Cxgebr2d(context, scope, topology, 1, 1, &failure, 1, 0, 0);
    }
    if (failure)
    {
        throw std::runtime_error("Distributed occupied Lowdin metric diagonalization failed");
    }
    distributeMatrix(gram_block, gathered);
    ScalapackConnector::gemm('N', 'N', basis_size, count, count, 1.0,
                             occupied.data(), 1, 1, occupied_layout.desc,
                             gram.data(), 1, 1, gram_layout.desc, 0.0,
                             corrected.data(), 1, 1, occupied_layout.desc);
    for (int col = 0; col < count; ++col)
    {
        const int source_col = col + 1;
        const int target_col = selected_bands[col] + 1;
        Cpxgemr2d(basis_size, 1, corrected.data(), 1, source_col,
                  occupied_layout.desc, coefficients, 1, target_col,
                  const_cast<int*>(orbitals.desc_wfc), context);
    }
}
#endif
}
