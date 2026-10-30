#include "density_potential_snapshot.h"

#include "h_hartree_pw.h"
#include "source_base/parallel_reduce.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_tools.h"
#include "source_hamilt/module_xc/xc_functional.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace elecstate
{
namespace
{
bool finite_values(const double* values, const int count)
{
    if (values == nullptr) { return false; }
    for (int i = 0; i < count; ++i)
    {
        if (!std::isfinite(values[i])) { return false; }
    }
    return true;
}

bool compatible(const double left, const double right)
{
    const double scale = std::max(1.0, std::max(std::abs(left), std::abs(right)));
    return std::isfinite(left) && std::isfinite(right) && std::abs(left - right) <= 1e-12 * scale;
}

void require_pool(const bool local_ok, const char* message)
{
    int invalid = local_ok ? 0 : 1;
    Parallel_Reduce::reduce_pool(&invalid, 1);
    if (invalid != 0) { throw std::invalid_argument(message); }
}

bool valid_inputs(const Charge& candidate, const UnitCell& cell,
                  const DensitySnapshotPseudopotential pseudopotential, const int gga_grad)
{
    const auto ids = XC_Functional::get_func_id();
    if (pseudopotential != DensitySnapshotPseudopotential::NormConserving || gga_grad != 0
        || candidate.nspin != 1 || candidate.meta_gga || !candidate.get_allocate_rho()
        || XC_Functional::get_func_type() != 2 || XC_Functional::get_ked_flag()
        || XC_Functional::get_need_laplacian() || ids.size() != 2
        || ids[0] != XC_GGA_X_PBE || ids[1] != XC_GGA_C_PBE)
    {
        return false;
    }
    const auto* pw = candidate.rhopw;
    if (pw == nullptr || pw->get_device() != "cpu" || pw->get_precision() != "double" || pw->gamma_only
        || pw->nrxx <= 0 || pw->npw <= 0 || pw->nxyz <= 0 || pw->nmaxgr < pw->nrxx
        || pw->nmaxgr < pw->npw || pw->gg == nullptr || pw->gcar == nullptr
        || candidate.nrxx != pw->nrxx || candidate.nxyz != pw->nxyz || candidate.ngmc != pw->npw
        || candidate.rho == nullptr || !finite_values(candidate.rho[0], candidate.nrxx)
        || !finite_values(candidate.rho_core, candidate.nrxx))
    {
        return false;
    }
    if (!std::isfinite(cell.omega) || cell.omega <= 0.0 || !std::isfinite(cell.tpiba) || cell.tpiba <= 0.0
        || !std::isfinite(cell.tpiba2) || cell.tpiba2 <= 0.0 || cell.ntype < 0
        || (cell.ntype > 0 && cell.atoms == nullptr))
    {
        return false;
    }
    const double scale = std::max(1.0, cell.tpiba2);
    if (std::abs(cell.tpiba * cell.tpiba - cell.tpiba2) > 1e-12 * scale) { return false; }
    if (!compatible(cell.omega, pw->omega) || !compatible(cell.tpiba, pw->tpiba)
        || !compatible(cell.lat0, pw->lat0))
    {
        return false;
    }
    const std::array<double, 9> lattice{{cell.latvec.e11, cell.latvec.e12, cell.latvec.e13,
        cell.latvec.e21, cell.latvec.e22, cell.latvec.e23, cell.latvec.e31, cell.latvec.e32, cell.latvec.e33}};
    const std::array<double, 9> grid_lattice{{pw->latvec.e11, pw->latvec.e12, pw->latvec.e13,
        pw->latvec.e21, pw->latvec.e22, pw->latvec.e23, pw->latvec.e31, pw->latvec.e32, pw->latvec.e33}};
    for (std::size_t i = 0; i < lattice.size(); ++i)
    {
        if (!compatible(lattice[i], grid_lattice[i])) { return false; }
    }
    for (int type = 0; type < cell.ntype; ++type)
    {
        const auto& pp = cell.atoms[type].ncpp;
        if (pp.tvanp || (!pp.pp_type.empty() && pp.pp_type != "NC")) { return false; }
    }
    return true;
}

bool valid_potential(const ModuleBase::matrix& potential, const int size)
{
    return potential.nr == 1 && potential.nc == size && finite_values(potential.c, size);
}
}

DensityPotentialSnapshot evaluate_pbe_hxc_snapshot(const Charge& candidate, const UnitCell& cell,
    const DensitySnapshotPseudopotential pseudopotential, const int gga_grad)
{
    const bool valid = valid_inputs(candidate, cell, pseudopotential, gga_grad);
    require_pool(valid, "Unsupported or invalid PBE density snapshot input on a pool rank");

    Charge scratch;
    scratch.set_rhopw(candidate.rhopw);
    scratch.allocate(1, false, false, 0);
    scratch.pgrid = candidate.pgrid;
    std::copy(candidate.rho[0], candidate.rho[0] + candidate.nrxx, scratch.rho[0]);
    std::copy(candidate.rho_core, candidate.rho_core + candidate.nrxx, scratch.rho_core);

    DensityPotentialSnapshot result;
    result.valence_electron_count = module_charge::cal_rho2ne(
        scratch.rho[0], scratch.nrxx, cell.omega, scratch.nxyz);
    result.hartree_ry = H_Hartree_pw::evaluate_hartree(
        cell, scratch.rhopw, scratch.nspin, scratch.rho, result.hartree_energy_ry);
    const double hybrid_alpha = XC_Functional::get_hybrid_alpha();
    const double hse_omega = XC_Functional::get_hse_omega();
    auto xc = XC_Functional::v_xc(
        scratch.nrxx, &scratch, &cell, scratch.nspin, false, false, gga_grad, hybrid_alpha, hse_omega);
    result.xc_energy_ry = std::get<0>(xc);
    result.xc_potential_integral_ry = std::get<1>(xc);
    result.xc_ry = std::move(std::get<2>(xc));
    result.hxc_ry = result.hartree_ry;
    result.hxc_ry += result.xc_ry;
    const bool finite = std::isfinite(result.valence_electron_count) && std::isfinite(result.hartree_energy_ry)
        && std::isfinite(result.xc_energy_ry) && std::isfinite(result.xc_potential_integral_ry)
        && valid_potential(result.hartree_ry, candidate.nrxx) && valid_potential(result.xc_ry, candidate.nrxx)
        && valid_potential(result.hxc_ry, candidate.nrxx);
    require_pool(finite, "Nonfinite PBE density snapshot output on a pool rank");
    return result;
}
}
