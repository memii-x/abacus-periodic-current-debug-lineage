#include "../selected_band_layout.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <complex>
#include <vector>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
class Grid
{
  public:
    explicit Grid(const bool rows)
    {
        int rank = 0;
        int size = 0;
        Cblacs_pinfo(&rank, &size);
        Cblacs_get(-1, 0, &context);
        std::vector<int> map(size);
        for (int i = 0; i < size; ++i) { map[i] = size - 1 - i; }
        const int nrow = rows ? size : 1;
        const int ncol = rows ? 1 : size;
        Cblacs_gridmap(&context, map.data(), nrow, nrow, ncol);
    }
    ~Grid() { Cblacs_gridexit(context); }
    int context = 0;
};
Complex value(const int row, const int band)
{
    return Complex(10.0 * band + row + .25, .5 * row - 2.0 * band);
}
void roundtrip(const bool rows, const bool dense, const std::vector<int>& bands)
{
    Grid grid(rows);
    Parallel_Orbitals full;
    Parallel_Orbitals rhs;
    full.set(6, 6, 1, grid.context);
    rhs.set(6, 5, 1, grid.context);
    full.nbands = 5;
    full.ncol_bands = rhs.ncol;
    full.nrow_bands = rhs.nrow;
    full.nloc_wfc = rhs.nloc;
    const int leading = std::max(1, rhs.nrow);
    full.set_desc_wfc_Eij(6, 5, leading);
    std::array<int, 9> before;
    std::copy(full.desc_wfc, full.desc_wfc + 9, before.begin());
    Parallel_Orbitals packed;
    const int count = static_cast<int>(bands.size());
    module_rt::selected_band_layout(full, 6, count, packed);
    const int full_rows = dense ? 6 : full.nrow;
    const int full_cols = dense ? 5 : full.ncol_bands;
    const int packed_rows = dense ? 6 : packed.nrow;
    const int packed_cols = dense ? count : packed.ncol_bands;
    const int full_ld = dense ? 6 : full.desc_wfc[8];
    const int packed_ld = dense ? 6 : packed.desc_wfc[8];
    const int full_storage_cols = std::max(1, full_cols);
    const int packed_storage_cols = std::max(1, packed_cols);
    Matrix input(static_cast<std::size_t>(full_ld) * full_storage_cols);
    for (int col = 0; col < full_cols; ++col)
    {
        const int band = dense ? col : full.local2global_col(col);
        for (int row = 0; row < full_rows; ++row)
        {
            const int global_row = dense ? row : full.local2global_row(row);
            input[row + full_ld * col] = value(global_row, band);
        }
    }
    const Matrix saved = input;
    Matrix selected(static_cast<std::size_t>(packed_ld) * packed_storage_cols);
    module_rt::transfer_selected_bands(full, packed, bands, input.data(), selected.data(), true, dense);
    for (int col = 0; col < packed_cols; ++col)
    {
        const int index = dense ? col : packed.local2global_col(col);
        for (int row = 0; row < packed_rows; ++row)
        {
            const int global_row = dense ? row : packed.local2global_row(row);
            const Complex expected = value(global_row, bands[index]);
            EXPECT_EQ(selected[row + packed_ld * col], expected);
        }
    }
    if (packed_cols == 0)
    {
        for (const auto& entry : selected) { EXPECT_EQ(entry, Complex(0.0, 0.0)); }
    }
    Matrix candidate(input.size()); // full density candidate starts from zero.
    module_rt::transfer_selected_bands(full, packed, bands, candidate.data(), selected.data(), false, dense);
    for (auto& entry : selected) { entry *= 2.0; }
    Matrix published(input); // publishing preserves all unselected Psi columns.
    module_rt::transfer_selected_bands(full, packed, bands, published.data(), selected.data(), false, dense);
    for (int col = 0; col < full_cols; ++col)
    {
        const int band = dense ? col : full.local2global_col(col);
        const bool active = std::find(bands.begin(), bands.end(), band) != bands.end();
        const double candidate_scale = active ? 1.0 : 0.0;
        const double publish_scale = active ? 2.0 : 1.0;
        for (int row = 0; row < full_rows; ++row)
        {
            const int index = row + full_ld * col;
            EXPECT_EQ(candidate[index], candidate_scale * saved[index]);
            EXPECT_EQ(published[index], publish_scale * saved[index]);
        }
    }
    for (int i = 0; i < 9; ++i) { EXPECT_EQ(full.desc_wfc[i], before[i]); }
    EXPECT_EQ(input, saved);
}
}
TEST(SelectedBandLayout, PermutedNonleadingBandsOnBothGridShapes)
{
    const std::vector<int> bands{3,0,4};
    roundtrip(false, false, bands);
    roundtrip(true, false, bands);
}
TEST(SelectedBandLayout, EmptyPackedColumnSentinelAndUnchangedFullDescriptor)
{
    const std::vector<int> bands{2};
    roundtrip(false, false, bands);
    roundtrip(true, false, bands);
}
TEST(SelectedBandLayout, DenseStorageKeepsHolesAndSelectionOrder)
{
    const std::vector<int> bands{3,0,4};
    roundtrip(false, true, bands);
}
