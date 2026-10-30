#include "density_potential_response.h"

#include "source_base/parallel_reduce.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_tools.h"
#include "source_hamilt/module_xc/xc_functional.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace elecstate
{
namespace
{
void require_pool(const bool ok, const char* message)
{
    int invalid = ok ? 0 : 1;
    Parallel_Reduce::reduce_pool(&invalid, 1);
    if (invalid != 0) { throw std::invalid_argument(message); }
}

bool valid_direction(const Charge& base, const std::vector<double>& direction, const double epsilon)
{
    if (!XC_Functional::is_builtin_pbe() || base.nspin != 1 || base.nrxx <= 0
        || direction.size() != static_cast<std::size_t>(base.nrxx)
        || !std::isfinite(epsilon) || epsilon < std::numeric_limits<double>::min()
        || epsilon > std::numeric_limits<double>::max() / 2.0)
    {
        return false;
    }
    for (const double value : direction)
    {
        if (!std::isfinite(value)) { return false; }
    }
    return true;
}

bool finite_matrix(const ModuleBase::matrix& values)
{
    for (int i = 0; i < values.nr * values.nc; ++i)
    {
        if (!std::isfinite(values.c[i])) { return false; }
    }
    return true;
}

void require_uniform_epsilon(const double epsilon)
{
    int ranks = 1;
    Parallel_Reduce::reduce_pool(&ranks, 1);
    double lower = epsilon;
    double upper = epsilon;
    Parallel_Reduce::reduce_min_pool(ranks, lower);
    Parallel_Reduce::reduce_max_pool(ranks, upper);
    require_pool(lower == upper, "PBE response epsilon differs across pool ranks");
}

void copy_perturbed(const Charge& base, const std::vector<double>& direction,
                    const double epsilon, Charge& target)
{
    target.set_rhopw(base.rhopw);
    target.allocate(1, false, false, 0);
    target.pgrid = base.pgrid;
    for (int ir = 0; ir < base.nrxx; ++ir)
    {
        target.rho[0][ir] = base.rho[0][ir] + epsilon * direction[ir];
        target.rho_core[ir] = base.rho_core[ir];
    }
}

ModuleBase::matrix difference(const ModuleBase::matrix& plus,
                              const ModuleBase::matrix& minus, const double epsilon)
{
    ModuleBase::matrix result(plus.nr, plus.nc);
    for (int i = 0; i < plus.nr * plus.nc; ++i)
    {
        result.c[i] = (plus.c[i] - minus.c[i]) / (2.0 * epsilon);
    }
    return result;
}
}

DensityPotentialResponse evaluate_pbe_hxc_response_fd(
    const Charge& base, const std::vector<double>& delta_rho, const UnitCell& cell,
    const DensitySnapshotPseudopotential pseudopotential, const int gga_grad,
    const double epsilon)
{
    const bool valid = valid_direction(base, delta_rho, epsilon);
    require_pool(valid, "Invalid builtin-PBE directional response input on a pool rank");
    require_uniform_epsilon(epsilon);
    // Validate the complete base before borrowing its grid or dereferencing rho.
    // This also preserves the snapshot's collective scope/failure contract.
    const auto base_snapshot = evaluate_pbe_hxc_snapshot(base, cell, pseudopotential, gga_grad);
    static_cast<void>(base_snapshot);
    Charge plus;
    Charge minus;
    copy_perturbed(base, delta_rho, epsilon, plus);
    copy_perturbed(base, delta_rho, -epsilon, minus);
    const auto vp = evaluate_pbe_hxc_snapshot(plus, cell, pseudopotential, gga_grad);
    const auto vm = evaluate_pbe_hxc_snapshot(minus, cell, pseudopotential, gga_grad);
    DensityPotentialResponse result;
    result.hartree_ry = difference(vp.hartree_ry, vm.hartree_ry, epsilon);
    result.xc_ry = difference(vp.xc_ry, vm.xc_ry, epsilon);
    result.hxc_ry = result.hartree_ry;
    result.hxc_ry += result.xc_ry;
    result.direction_electrons = module_charge::cal_rho2ne(
        delta_rho.data(), base.nrxx, cell.omega, base.nxyz);
    result.finite_difference_epsilon = epsilon;
    const bool finite = finite_matrix(result.hartree_ry) && finite_matrix(result.xc_ry)
        && finite_matrix(result.hxc_ry) && std::isfinite(result.direction_electrons);
    require_pool(finite, "Nonfinite builtin-PBE directional response on a pool rank");
    return result;
}
}
