#include "selected_band_transfer.h"

#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"

#include <algorithm>
#include <stdexcept>

namespace module_rt
{
#ifdef __MPI
std::size_t transfer_selected_band_columns(const int basis_size,
                                          const std::vector<int>& bands,
                                          std::complex<double>* full_coefficients,
                                          const int* full_descriptor,
                                          std::complex<double>* packed_coefficients,
                                          const int* packed_descriptor,
                                          const bool pack)
{
    if (bands.empty())
    {
        return 0;
    }
    const int count = static_cast<int>(bands.size());
    if (basis_size <= 0 || !full_coefficients || !packed_coefficients
        || !full_descriptor || !packed_descriptor
        || full_descriptor[4] <= 0 || full_descriptor[5] <= 0
        || packed_descriptor[4] <= 0 || packed_descriptor[5] <= 0
        || full_descriptor[1] != packed_descriptor[1]
        || full_descriptor[2] != basis_size || packed_descriptor[2] != basis_size
        || packed_descriptor[3] != count)
    {
        throw std::invalid_argument("Invalid selected-band transfer layout");
    }
    bool leading = true;
    for (int col = 0; col < count; ++col)
    {
        if (bands[col] < 0 || bands[col] >= full_descriptor[3])
        {
            throw std::invalid_argument("Invalid selected-band transfer column");
        }
        leading = leading && bands[col] == col;
    }
    bool matching_ownership = true;
    for (const int field : {0, 1, 2, 4, 5, 6, 7})
    {
        matching_ownership = matching_ownership
                             && full_descriptor[field] == packed_descriptor[field];
    }
    if (leading && matching_ownership)
    {
        int grid_rows = 0;
        int grid_cols = 0;
        int row = 0;
        int col = 0;
        Cblacs_gridinfo(full_descriptor[1], &grid_rows, &grid_cols, &row, &col);
        if (row < 0 || col < 0)
        {
            throw std::invalid_argument("Selected-band transfer rank outside BLACS grid");
        }
        const int local_rows = numroc_(&basis_size, &full_descriptor[4], &row,
                                        &full_descriptor[6], &grid_rows);
        const int local_cols = numroc_(&count, &full_descriptor[5], &col,
                                        &full_descriptor[7], &grid_cols);
        if (local_rows == 0 || local_cols == 0)
        {
            return 0;
        }
        const auto* source = pack ? full_coefficients : packed_coefficients;
        auto* target = pack ? packed_coefficients : full_coefficients;
        const int source_stride = pack ? full_descriptor[8] : packed_descriptor[8];
        const int target_stride = pack ? packed_descriptor[8] : full_descriptor[8];
        for (int local_col = 0; local_col < local_cols; ++local_col)
        {
            const auto* source_column = source + local_col * source_stride;
            auto* target_column = target + local_col * target_stride;
            if (source_column != target_column)
            {
                std::copy_n(source_column, local_rows, target_column);
            }
        }
        return 0;
    }
    std::size_t calls = 0;
    int begin = 0;
    while (begin < count)
    {
        int end = begin + 1;
        while (end < count && bands[end] == bands[end - 1] + 1)
        {
            ++end;
        }
        auto* source = pack ? full_coefficients : packed_coefficients;
        auto* target = pack ? packed_coefficients : full_coefficients;
        const int* source_descriptor = pack ? full_descriptor : packed_descriptor;
        const int* target_descriptor = pack ? packed_descriptor : full_descriptor;
        const int source_start = pack ? bands[begin] + 1 : begin + 1;
        const int target_start = pack ? begin + 1 : bands[begin] + 1;
        const int width = end - begin;
        auto* source_desc = const_cast<int*>(source_descriptor);
        auto* target_desc = const_cast<int*>(target_descriptor);
        const int context = full_descriptor[1];
        Cpxgemr2d(basis_size, width, source, 1, source_start, source_desc,
                  target, 1, target_start, target_desc, context);
        ++calls;
        begin = end;
    }
    return calls;
}
#endif
}
