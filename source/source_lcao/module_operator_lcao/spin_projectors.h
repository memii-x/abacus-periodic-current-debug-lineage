#ifndef MODULE_OPERATOR_LCAO_SPIN_PROJECTORS_H
#define MODULE_OPERATOR_LCAO_SPIN_PROJECTORS_H

#include <complex>
#include <vector>

class AdjacentAtomInfo;
class Parallel_Orbitals;
class TwoCenterIntegrator;
class UnitCell;
namespace hamilt
{
template<class T> class HContainer;

namespace spin_projectors
{
// Adjacent spin rows form a complete two-component basis function.
inline bool paired(const std::vector<int>& ids, int n)
{
    if (ids.size() % 2) { return false; }
    for (std::size_t i = 0; i < ids.size(); i += 2)
    {
        if (ids[i] < 0 || ids[i] % 2 || ids[i] / 2 >= n || ids[i + 1] != ids[i] + 1) { return false; }
    }
    return true;
}

// A false result leaves the original operator bank unchanged.
bool accumulate(const UnitCell& cell, const TwoCenterIntegrator& integrator, const Parallel_Orbitals& pv,
                const std::vector<AdjacentAtomInfo>& neighbors, HContainer<std::complex<double>>& h);
inline bool accumulate(const UnitCell&, const TwoCenterIntegrator&, const Parallel_Orbitals&,
                       const std::vector<AdjacentAtomInfo>&, HContainer<double>&)
{
    return false;
}
} // namespace spin_projectors
} // namespace hamilt
#endif
