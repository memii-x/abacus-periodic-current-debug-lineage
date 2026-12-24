#if defined(__MPI) && defined(__MKL)
#include "hg_field_mesh.h"
#include "source_base/tool_quit.h"
#include "source_cell/unitcell.h"
#include "source_cell/klist.h"
#include <array>
#include <cmath>

namespace
{
using Vec = ModuleBase::Vector3<double>;
void check_mesh(bool condition, const std::string &message)
{
    if (!condition)
    {
        ModuleBase::WARNING_QUIT("HG k mesh", message);
    }
}
} // namespace
namespace hg_fft
{
FieldMesh::FieldMesh(const UnitCell &cell, const K_Vectors &kv, const ModuleBase::Vector3<double> &direction)
{
    // The down-spin block repeats the spatial mesh in native ABACUS order.
    // Sweep indices are spatial; the callbacks select the spin block.
    const int nk = kv.get_nks() / (kv.get_spin_mult() == 2 ? 2 : 1);
    if (direction.norm() == 0.0)
    {
        hg_fft::Direction independent;
        independent.projected_length = 0.0;
        for (int k = 0; k < nk; ++k)
        {
            independent.lines.push_back({k});
        }
        families.push_back(std::move(independent));
        return;
    }
    const int *dims = kv.nmp;
    check_mesh(
        dims[0] > 0 && dims[1] > 0 && dims[2] > 0 && static_cast<long long>(dims[0]) * dims[1] * dims[2] == nk,
        "Finite field requires a full regular k mesh.");
    const Vec lattice[] = {cell.a1, cell.a2, cell.a3};
    for (int a = 0; a < 3; ++a)
    {
        const double projection = lattice[a] * direction;
        if (std::abs(projection) <= 1e-13 * lattice[a].norm())
        {
            continue;
        }
        check_mesh(dims[a] >= 3, "An active lattice direction has fewer than three k points.");
        axes.push_back(a);
        const int u = (a + 1) % 3;
        const int v = (a + 2) % 3;
        hg_fft::Direction family;
        family.projected_length = projection * cell.lat0;
        family.lines.assign(dims[u] * dims[v], std::vector<int>(dims[a], -1));
        for (int k = 0; k < nk; ++k)
        {
            std::array<int, 3> pos;
            for (int j = 0; j < 3; ++j)
            {
                const double x = kv.kvec_d[k][j] * dims[j];
                const int m = static_cast<int>(std::lround(x));
                check_mesh(std::abs(x - m) < 1e-7, "Finite field requires a Gamma-centred mesh.");
                pos[j] = (m % dims[j] + dims[j]) % dims[j];
            }
            int &slot = family.lines[pos[u] + dims[u] * pos[v]][pos[a]];
            check_mesh(slot < 0, "Duplicate k point in a field string.");
            slot = k;
        }
        families.push_back(std::move(family));
    }
    check_mesh(!families.empty(), "Nonzero field has no lattice projection.");
}
} // namespace hg_fft

#endif
