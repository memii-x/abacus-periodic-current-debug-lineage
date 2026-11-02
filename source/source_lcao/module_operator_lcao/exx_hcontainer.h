#ifndef EXX_HCONTAINER_H
#define EXX_HCONTAINER_H

#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <RI/global/Tensor.h>
#include <array>
#include <map>
#include <vector>

namespace hamilt
{
// Extend the local HR topology for all EXX spin blocks in a single allocation.
// Preserve values already contributed by preceding Hamiltonian operators.
template <typename T, typename TR>
bool extend_exx_hcontainer(
    const std::vector<std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<T>>>>& blocks,
    HContainer<TR>& hR)
{
    const auto* pv = hR.get_paraV();
    std::vector<AtomPair<TR>> missing;
    for (const auto& spin : blocks)
    {
        for (const auto& row : spin)
        {
            for (const auto& block : row.second)
            {
                const int other_atom = block.first.first;
                const auto& cell = block.first.second;
                if (pv->get_nrow_atom(row.first) > 0 && pv->get_ncol_atom(other_atom) > 0
                    && hR.find_matrix(row.first, other_atom, cell[0], cell[1], cell[2]) == nullptr)
                {
                    missing.emplace_back(row.first, other_atom, cell[0], cell[1], cell[2], pv);
                }
            }
        }
    }
    if (missing.empty())
    {
        return false;
    }

    HContainer<TR> saved(hR);
    saved.add_value_intersection(hR);
    for (const auto& pair : missing)
    {
        hR.insert_pair(pair);
    }
    hR.allocate(nullptr, true);
    hR.add_value_intersection(saved);
    return true;
}
} // namespace hamilt

#endif
