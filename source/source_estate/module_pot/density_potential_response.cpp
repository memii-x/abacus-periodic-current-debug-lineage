#include "density_potential_response.h"
#include "h_hartree_pw.h"

#include "source_base/parallel_reduce.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_tools.h"
#include "source_hamilt/module_xc/xc_functional.h"

#include <algorithm>
#include <array>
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

bool valid_direction(const Charge& base, const std::vector<double>& direction)
{
    if (!XC_Functional::is_builtin_pbe() || base.nspin != 1 || base.nrxx <= 0
        || direction.size() != static_cast<std::size_t>(base.nrxx))
    {
        return false;
    }
    for (const double value : direction)
    {
        if (!std::isfinite(value)) { return false; }
    }
    return true;
}

bool finite_values(const double* values, const int count)
{
    if (values == nullptr) { return false; }
    for (int i = 0; i < count; ++i)
    {
        if (!std::isfinite(values[i])) { return false; }
    }
    return true;
}

bool compatible(const double first, const double second)
{
    const double scale = std::max(1.0, std::max(std::abs(first), std::abs(second)));
    return std::isfinite(first) && std::isfinite(second) && std::abs(first - second) <= 1e-12 * scale;
}

// Match the snapshot's supported geometry without spending a primal potential
// evaluation just to validate an analytic response. No input cache is touched.
bool valid_base(const Charge& base, const UnitCell& cell,
                const DensitySnapshotPseudopotential pseudopotential, const int gga_grad)
{
    if (pseudopotential != DensitySnapshotPseudopotential::NormConserving || gga_grad != 0
        || base.nspin != 1 || base.meta_gga || !base.get_allocate_rho()
        || !XC_Functional::is_builtin_pbe())
    {
        return false;
    }
    const auto* pw = base.rhopw;
    if (pw == nullptr || pw->get_device() != "cpu" || pw->get_precision() != "double" || pw->gamma_only
        || pw->nrxx <= 0 || pw->npw <= 0 || pw->nxyz <= 0 || pw->nmaxgr < pw->nrxx
        || pw->nmaxgr < pw->npw || pw->gg == nullptr || pw->gcar == nullptr
        || base.nrxx != pw->nrxx || base.nxyz != pw->nxyz || base.ngmc != pw->npw
        || base.rho == nullptr || !finite_values(base.rho[0], base.nrxx)
        || !finite_values(base.rho_core, base.nrxx))
    {
        return false;
    }
    if (!std::isfinite(cell.omega) || cell.omega <= 0.0 || !std::isfinite(cell.tpiba) || cell.tpiba <= 0.0
        || !std::isfinite(cell.tpiba2) || cell.tpiba2 <= 0.0 || cell.ntype < 0
        || (cell.ntype > 0 && cell.atoms == nullptr)
        || !compatible(cell.tpiba * cell.tpiba, cell.tpiba2)
        || !compatible(cell.omega, pw->omega) || !compatible(cell.tpiba, pw->tpiba)
        || !compatible(cell.lat0, pw->lat0))
    {
        return false;
    }
    const std::array<double, 9> lattice{{cell.latvec.e11, cell.latvec.e12, cell.latvec.e13,
        cell.latvec.e21, cell.latvec.e22, cell.latvec.e23, cell.latvec.e31, cell.latvec.e32, cell.latvec.e33}};
    const std::array<double, 9> grid{{pw->latvec.e11, pw->latvec.e12, pw->latvec.e13,
        pw->latvec.e21, pw->latvec.e22, pw->latvec.e23, pw->latvec.e31, pw->latvec.e32, pw->latvec.e33}};
    for (std::size_t i = 0; i < lattice.size(); ++i)
    {
        if (!compatible(lattice[i], grid[i])) { return false; }
    }
    for (int type = 0; type < cell.ntype; ++type)
    {
        const auto& pp = cell.atoms[type].ncpp;
        if (pp.tvanp || (!pp.pp_type.empty() && pp.pp_type != "NC")) { return false; }
    }
    for (int ir = 0; ir < base.nrxx; ++ir)
    {
        if (!std::isfinite(base.rho[0][ir] + base.rho_core[ir])) { return false; }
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

DensityPotentialResponse evaluate_pbe_hxc_response(
    const Charge& base, const std::vector<double>& delta_rho, const UnitCell& cell,
    const DensitySnapshotPseudopotential pseudopotential, const int gga_grad)
{
    const bool direction_valid = valid_direction(base, delta_rho);
    const bool base_valid = valid_base(base, cell, pseudopotential, gga_grad);
    require_pool(direction_valid && base_valid, "Invalid analytic builtin-PBE response input on a pool rank");
    DensityPotentialResponse result;
    const double* direction_channels[] = {delta_rho.data()};
    double unused_direction_energy = 0.0;
    result.hartree_ry = H_Hartree_pw::evaluate_hartree(
        cell, base.rhopw, 1, direction_channels, unused_direction_energy);
    const bool hartree_finite = finite_matrix(result.hartree_ry);
    require_pool(hartree_finite, "Nonfinite analytic Hartree response");
    result.xc_ry = XC_Functional::pbe_vxc_directional(base, cell, delta_rho);
    result.hxc_ry = result.hartree_ry;
    result.hxc_ry += result.xc_ry;
    result.direction_electrons = module_charge::cal_rho2ne(
        delta_rho.data(), base.nrxx, cell.omega, base.nxyz);
    const bool finite = finite_matrix(result.hartree_ry) && finite_matrix(result.xc_ry)
        && finite_matrix(result.hxc_ry) && std::isfinite(result.direction_electrons);
    require_pool(finite, "Nonfinite analytic builtin-PBE response output on a pool rank");
    return result;
}

DensityPotentialSecondResponse evaluate_pbe_hxc_second_response(
    const Charge& base, const std::vector<double>& rho1, const std::vector<double>& rho2,
    const UnitCell& cell, const DensitySnapshotPseudopotential pseudopotential, const int gga_grad)
{
    const bool first_valid = valid_direction(base, rho1);
    const bool second_valid = valid_direction(base, rho2);
    const bool base_valid = valid_base(base, cell, pseudopotential, gga_grad);
    require_pool(first_valid && second_valid && base_valid, "Invalid builtin-PBE second response input on a pool rank");
    DensityPotentialSecondResponse result;
    const double* first_channels[] = {rho1.data()};
    const double* second_channels[] = {rho2.data()};
    double unused_direction_energy = 0.0;
    result.first.hartree_ry = H_Hartree_pw::evaluate_hartree(
        cell, base.rhopw, 1, first_channels, unused_direction_energy);
    const bool first_hartree_finite = finite_matrix(result.first.hartree_ry);
    require_pool(first_hartree_finite, "Nonfinite first Hartree path response");
    result.second.hartree_ry = H_Hartree_pw::evaluate_hartree(
        cell, base.rhopw, 1, second_channels, unused_direction_energy);
    const bool second_hartree_finite = finite_matrix(result.second.hartree_ry);
    require_pool(second_hartree_finite, "Nonfinite second Hartree path response");
    auto xc = XC_Functional::pbe_vxc_path_second(base, cell, rho1, rho2);
    result.first.xc_ry = std::move(xc.first);
    result.second.xc_ry = std::move(xc.second);
    result.first.hxc_ry = result.first.hartree_ry;
    result.first.hxc_ry += result.first.xc_ry;
    result.second.hxc_ry = result.second.hartree_ry;
    result.second.hxc_ry += result.second.xc_ry;
    result.first.direction_electrons = module_charge::cal_rho2ne(rho1.data(), base.nrxx, cell.omega, base.nxyz);
    result.second.direction_electrons = module_charge::cal_rho2ne(rho2.data(), base.nrxx, cell.omega, base.nxyz);
    const bool finite = finite_matrix(result.first.hxc_ry) && finite_matrix(result.second.hxc_ry)
        && std::isfinite(result.first.direction_electrons) && std::isfinite(result.second.direction_electrons);
    require_pool(finite, "Nonfinite builtin-PBE first/second path response output");
    return result;
}

DensityPotentialResponse evaluate_pbe_hxc_response_fd(
    const Charge& base, const std::vector<double>& delta_rho, const UnitCell& cell,
    const DensitySnapshotPseudopotential pseudopotential, const int gga_grad,
    const double epsilon)
{
    const bool epsilon_valid = std::isfinite(epsilon) && epsilon >= std::numeric_limits<double>::min()
        && epsilon <= std::numeric_limits<double>::max() / 2.0;
    const bool valid = valid_direction(base, delta_rho) && epsilon_valid;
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
