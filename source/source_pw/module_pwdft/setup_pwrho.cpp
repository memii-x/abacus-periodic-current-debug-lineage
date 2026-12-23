#include "source_pw/module_pwdft/setup_pwrho.h"
#include "source_io/module_output/print_info.h" // use print_rhofft
#include "source_base/parallel_comm.h" // use POOL_WORLD
#include "rt_grid_setup.h"
#include "rt_spatial_tiles.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_lcao/module_rt/zone_policy.h"
#include "source_base/spatial_kernel_scope.h"
#include "source_base/parallel_reduce.h"
#include "source_base/parallel_common.h"
#include <algorithm>
#include <sstream>

namespace
{
void select_spatial_tiles(ModulePW::PW_Basis_Big& grid, const UnitCell& cell,
                          const Input_para& in, bool report, std::ostream& output)
{
    const bool supported_spin = in.nspin == 1 || in.nspin == 2 || in.nspin == 4;
    const bool explicit_rt_symmetry = (in.td_fixed_sewing_frame || in.td_kpoint_symmetry) && in.symmetry == "1";
    const bool symmetry_ok = in.symmetry == "-1" || explicit_rt_symmetry;
    const bool semilocal_xc = module_rt::zone_policy::semilocal_operator(
        XC_Functional::get_func_type(), false, XC_Functional::get_ked_flag(),
        XC_Functional::get_need_laplacian(), in.mixing_tau);
    if (in.esolver_type != "tddft" || in.basis_type != "lcao" || in.calculation != "md"
        || in.td_stype != 2 || !supported_spin || !symmetry_ok || in.mdp.md_type != "nve"
        || in.device != "cpu" || in.precision != "double" || in.gint_precision != "double"
        || !semilocal_xc || in.kpar != 1
        || in.bndpar != 1 || in.cal_stress || in.deepks_scf || in.imp_sol
        || in.td_orthonormalize_diagnostics || in.td_sewing_diagnostics
        || in.shg_imag_time || in.bx || in.by || in.bz || cell.ntype <= 0) { return; }

    // Only tune extended-width panels unless the default z partition leaves
    // empty ranks. The scalar mixed kernel also handles thin 13/27 panels.
    int eligible = module_rt::zone_policy::automatic() && !std::getenv("ABACUS_RT_GRID")
        && !std::getenv("ABACUS_RT_SLAB");
    bool extended = false;
    double radius = cell.atoms[0].Rcut;
    for (int i = 0; i < cell.ntype; ++i)
    {
        const int width = cell.atoms[i].nw;
        if (width < 7 || width > 40 || !(cell.atoms[i].Rcut > 0.0)) { eligible = 0; }
        extended = extended || (width != 13 && width != 27);
        radius = std::min(radius, cell.atoms[i].Rcut);
    }
    const bool split = pw::spatial::needs_split(grid.nz, grid.bz, grid.poolnproc);
    if (!extended && !split) { eligible = 0; }
    Parallel_Reduce::reduce_min(eligible);
    if (!eligible) { return; }
    const pw::spatial::Shape mesh = {{grid.nx,grid.ny,grid.nz}};
    const pw::spatial::Shape original = {{grid.bx,grid.by,grid.bz}};
    const double factor = cell.lat0 / (2.0 * radius);
    const std::array<double, 3> ratios = {{factor * cell.a1.norm() / grid.nx,
        factor * cell.a2.norm() / grid.ny, factor * cell.a3.norm() / grid.nz}};
    auto b = pw::spatial::choose(mesh, original, grid.poolnproc, ratios);
    // Use the same layout even if two CPUs round tied candidate scores differently.
#ifdef __MPI
    Parallel_Common::bcast_int(b.data(), 3);
#endif
    grid.setbxyz(b[0], b[1], b[2]);
    grid.nbx = grid.nx / grid.bx;
    grid.nby = grid.ny / grid.by;
    grid.nbz = grid.nz / grid.bz;
    if (report)
    {
        output << "RT_GRID_TILES mesh=" << grid.nx << 'x' << grid.ny << 'x' << grid.nz
               << " original=" << original[0] << 'x' << original[1] << 'x' << original[2]
               << " selected=" << grid.bx << 'x' << grid.by << 'x' << grid.bz << '\n';
    }
}
} // namespace

void pw::setup_pwrho(
        UnitCell& ucell, // unitcell 
        const bool double_grid, // for USPP
        bool &pw_rho_flag, // flag for allocation of pw_rho
        ModulePW::PW_Basis* &pw_rho, // pw for rhod
        ModulePW::PW_Basis* &pw_rhod, // pw for rhod
        ModulePW::PW_Basis_Big* &pw_big, // pw for rhod
        const std::string &classname,
        const Input_para& inp) // input parameters *
{
    ModuleBase::TITLE("pw", "setup_pwrho");

    std::string fft_device = inp.device;
    std::string fft_precision = inp.precision;

    // LCAO basis doesn't support GPU acceleration on FFT currently
    if(inp.basis_type == "lcao")
    {
        fft_device = "cpu";
    }

    // single, double, or mixing precision calculations
    if ((inp.precision=="single") || (inp.precision=="mixing"))
    {
        fft_precision = "mixing";
    }
    else if (inp.precision=="double")
    {
        fft_precision = "double";
    }

    // for GPU
#if (not defined(__FLOAT_FFTW) and (defined(__CUDA) || defined(__RCOM)))
    if (fft_device == "gpu")
    {
        fft_precision = "double";
    }
#endif

    // initialize pw_rho
    pw_rho = new ModulePW::PW_Basis_Big(fft_device, fft_precision);
    pw_rho_flag = true;

    // initialize pw_rhod
    if (double_grid)
    {
        pw_rhod = new ModulePW::PW_Basis_Big(fft_device, fft_precision);
    }
    else
    {
        pw_rhod = pw_rho;
    }

    // initialize pw_big
    pw_big = static_cast<ModulePW::PW_Basis_Big*>(pw_rhod);
    pw_big->setbxyz(inp.bx, inp.by, inp.bz);

    //! initialie the plane wave basis for rho
#ifdef __MPI
    pw_rho->initmpi(GlobalV::NPROC_IN_POOL, GlobalV::RANK_IN_POOL, POOL_WORLD);
#endif

    //! for OFDFT calculations
    if (classname == "ESolver_OF" || inp.of_ml_gene_data == 1)
    {
        pw_rho->setfullpw(inp.of_full_pw, inp.of_full_pw_dim);
    }

    //! initialize the FFT grid
    // NOTE(liuyu): ref_cell_factor is currently forced to 1.0 in
    // read_input_item_md.cpp because the reference-cell mechanism is
    // disabled. When ref_cell_factor != 1, the PW_Basis lattice members
    // (lat0/tpiba/G/GGT/omega) become stale relative to ucell in NPT,
    // breaking sum_rho/get_local_pp_energy/cal_delta_escf/makov_payne.
    // If the reference-cell feature is re-enabled in the future, this
    // call site (and the equivalent in setup_pwwfc.cpp) MUST be updated
    // to use the proposed initgrids_ref/initgrids_actual split so that
    // only nx/ny/nz come from the reference cell while lat0/tpiba/G/GGT/omega
    // track the physical cell. Until then, ref_cell_factor * ucell.lat0
    // below is effectively just ucell.lat0.
    if (inp.nx * inp.ny * inp.nz == 0)
    {
        pw_rho->initgrids(inp.ref_cell_factor * ucell.lat0, ucell.latvec, 4.0 * inp.ecutwfc);
    }
    else
    {
        pw_rho->initgrids(inp.ref_cell_factor * ucell.lat0, ucell.latvec, inp.nx, inp.ny, inp.nz);
    }

    const bool report_grid = GlobalV::MY_RANK == 0;
    std::ostringstream grid_report;
    auto& base_grid = *static_cast<ModulePW::PW_Basis_Big*>(pw_rho);
    try
    {
        pw::apply_rt_grid_policy(base_grid, ucell, inp, report_grid, grid_report);
        if (!double_grid) { select_spatial_tiles(base_grid, ucell, inp, report_grid, grid_report); }
    }
    catch (const pw::RtGridError& error)
    {
        if (report_grid) { GlobalV::ofs_running << error.what() << '\n'; }
        throw;
    }
    if (report_grid && !grid_report.str().empty())
    {
        std::cout << grid_report.str();
        GlobalV::ofs_running << grid_report.str();
    }

    pw_rho->initparameters(false, 4.0 * inp.ecutwfc);
    pw_rho->fft_bundle.initfftmode(inp.fft_mode);
    {
        // Real-space FFT line batching operates purely on the real-space grid
        // and is independent of k-point symmetry or fixed-sewing-frame choices.
        const bool supported_spin = inp.nspin == 1 || inp.nspin == 2 || inp.nspin == 4;
        const bool semilocal_xc = module_rt::zone_policy::semilocal_operator(
            XC_Functional::get_func_type(), false, XC_Functional::get_ked_flag(),
            XC_Functional::get_need_laplacian(), inp.mixing_tau);
        const bool supported_u = !inp.dft_plus_u
            || module_rt::zone_policy::static_onsite_u(inp.dft_plus_u, inp.yukawa_potential,
                                                       inp.uramping_eV, inp.occ_mat_ctrl, inp.mixing_dftu);
        const bool batch_lines = !double_grid && module_rt::zone_policy::automatic()
            && inp.esolver_type == "tddft" && inp.basis_type == "lcao" && inp.calculation == "md"
            && inp.mdp.md_type == "nve" && supported_spin && inp.td_stype == 2 && inp.device == "cpu"
            && inp.precision == "double" && inp.gint_precision == "double"
            && semilocal_xc
            && inp.kpar == 1 && inp.bndpar == 1 && !inp.shg_imag_time
            && !inp.td_orthonormalize_diagnostics && !inp.td_sewing_diagnostics
            && supported_u && !inp.deepks_scf && !inp.cal_stress && !inp.imp_sol;
        ModuleBase::SpatialKernelScope planning(batch_lines);
        pw_rho->setuptransform();
    }
    pw_rho->collect_local_pw();
    pw_rho->collect_uniqgg(pw::density_shells(inp));

    //! initialize the double grid (for uspp) if necessary
    if (double_grid)
    {
        ModulePW::PW_Basis_Sup* pw_rhod_sup = static_cast<ModulePW::PW_Basis_Sup*>(pw_rhod);
#ifdef __MPI
        pw_rhod->initmpi(GlobalV::NPROC_IN_POOL, GlobalV::RANK_IN_POOL, POOL_WORLD);
#endif
        if (classname == "ESolver_OF")
        {
            pw_rhod->setfullpw(inp.of_full_pw, inp.of_full_pw_dim);
        }
        // NOTE(liuyu): same ref_cell_factor warning applies to pw_rhod.
        if (inp.ndx * inp.ndy * inp.ndz == 0)
        {
            pw_rhod->initgrids(inp.ref_cell_factor * ucell.lat0, ucell.latvec, inp.ecutrho);
        }
        else
        {
            pw_rhod->initgrids(inp.ref_cell_factor * ucell.lat0, ucell.latvec, inp.ndx, inp.ndy, inp.ndz);
        }
        pw_rhod->initparameters(false, inp.ecutrho);
        pw_rhod->fft_bundle.initfftmode(inp.fft_mode);
        pw_rhod_sup->setuptransform(pw_rho);
        pw_rhod->collect_local_pw();
        pw_rhod->collect_uniqgg(pw::density_shells(inp));
    }

    ModuleIO::print_rhofft(pw_rhod, pw_rho, pw_big, GlobalV::ofs_running);

    return;
}


void pw::teardown_pwrho(bool &pw_rho_flag,
        const bool double_grid,
        ModulePW::PW_Basis* &pw_rho, // pw for rhod
        ModulePW::PW_Basis* &pw_rhod) // pw for rhod
{
    if (pw_rho_flag == true)
    {
        delete pw_rho;
        pw_rho = nullptr;
        pw_rho_flag = false;
    }

    if (double_grid == true)
    {
        delete pw_rhod;
        pw_rhod = nullptr;
    }

   return;
}

