#include "run_md.h"
#include "prescribed_trajectory.h"
#include "source_io/module_energy/rt_eig_stream.h"
#include "source_lcao/module_rt/endpoint_banks.h"
#include "source_lcao/module_rt/zone_policy.h"
#include "source_lcao/rt_force_policy.h"
#include "source_base/spatial_kernel_scope.h"
#include "source_basis/module_pw/stick_scope.h"
#include <chrono>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <cstdint>
#include "source_io/module_current/current_streams.h"

#include "source_base/constants.h"
#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/parallel_reduce.h"
#include "source_base/parallel_cell.h"
#include "source_cell/mdcell_reader.h"
#include "source_cell/mdcell.h"
#include "source_cell/domain_decomposition.h"
#include "source_io/module_parameter/parameter.h"
#include "fire.h"
#include "langevin.h"
#include "md_func.h"
#include "source_base/global_file.h"
#include "source_base/timer.h"
#ifdef __JSON
#include "source_io/module_json/output_info.h"
#endif
#include "source_io/module_output/print_info.h"
#include "msst.h"
#include "nhchain.h"
#include "verlet.h"
#include "source_cell/update_cell.h"
#include "source_cell/print_cell.h"
#include "source_lcao/module_rt/native_restart_contract.h"

#include <stdexcept>
#include <memory>
#include <vector>

namespace Run_MD
{

void prepare_mdcell(MDCell& mdcell, const Parameter& param_in, DomainDecomposition& decomp)
{
    const Input_para& input = param_in.inp;
    std::vector<int> effective_replicate = input.cell_replica;
    if (input.mdp.md_restart)
    {
        effective_replicate = {1, 1, 1};
    }

    const ModuleBase::CommunicationDomain comm_domain = ModuleBase::world_comm_domain();
    mdcell = MDCellReader::read_stru(param_in.globalv.global_in_stru,
                                     effective_replicate,
                                     input.mdp.md_neighbor_skin / ModuleBase::BOHR_TO_A,
                                     comm_domain,
                                     decomp);
    GlobalV::ofs_running << std::endl;
    ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "TOTAL ATOM NUMBER", mdcell.nat());
    GlobalV::ofs_running << std::endl;
}

void prepare_mdcell(MDCell& mdcell, UnitCell& ucell, DomainDecomposition& decomp)
{
    const ModuleBase::CommunicationDomain comm_domain = ModuleBase::world_comm_domain();
    decomp.init(comm_domain, ucell.latvec, ucell.lat0, 0.0, 0.0);
    const std::vector<LocalAtom> owned_atoms = decomp.split_owned_atoms_from_ucell(ucell);
    std::vector<std::string> type_labels;
    std::vector<double> type_masses;
    std::vector<std::int64_t> type_atom_counts;
    for (int it = 0; it < ucell.ntype; ++it)
    {
        type_labels.push_back(ucell.atoms[it].label);
        type_masses.push_back(ucell.atoms[it].mass);
        type_atom_counts.push_back(ucell.atoms[it].na);
    }
    mdcell.initialize_from_owned_atoms(ucell.latvec,
                                       ucell.GT,
                                       ucell.lat0,
                                       ucell.omega,
                                       ucell.nat,
                                       owned_atoms,
                                       type_labels,
                                       type_masses,
                                       type_atom_counts,
                                       0.0,
                                       comm_domain);
    mdcell.set_backing_unitcell(ucell);
    mdcell.mutable_stru_meta() = unitcell::make_stru_meta(ucell);
}

void md_line(MDCell& mdcell,
             ModuleESolver::ESolver* p_esolver,
             const Parameter& param_in,
             DomainDecomposition& decomp)
{
    ModuleBase::TITLE("Run_MD", "md_line");
    ModuleBase::timer::start("Run_MD", "md_line");
    // Keep the same interval even when the percentage-filtered timer
    // table omits a short setup in a long propagation.
    using WallClock = std::chrono::steady_clock;
    const auto start = WallClock::now();
    double setup_seconds = 0.0;
    ModuleIO::CurrentStreams current_streams;
    /// determine the md_type
    MD_base* mdrun = nullptr;
    /// the integrators take the values they use, not the whole Parameter
    const MD_para& mdp = param_in.mdp;
    const bool cal_stress = param_in.inp.cal_stress;
    const bool init_vel = param_in.inp.init_vel;
    const int my_rank = param_in.globalv.myrank;
    if (param_in.mdp.md_type == "fire")
    {
        mdrun = new FIRE(mdp, cal_stress, init_vel, my_rank, param_in.inp.force_thr, mdcell);
    }
    else if ((param_in.mdp.md_type == "nvt" && param_in.mdp.md_thermostat == "nhc") || param_in.mdp.md_type == "npt")
    {
        mdrun = new Nose_Hoover(mdp, cal_stress, init_vel, my_rank, mdcell);
    }
    else if (param_in.mdp.md_type == "nve" || param_in.mdp.md_type == "nvt")
    {
        mdrun = new Verlet(mdp, cal_stress, init_vel, my_rank, mdcell);
    }
    else if (param_in.mdp.md_type == "langevin")
    {
        mdrun = new Langevin(mdp, cal_stress, init_vel, my_rank, mdcell);
    }
    else if (param_in.mdp.md_type == "msst")
    {
        mdrun = new MSST(mdp, cal_stress, init_vel, my_rank, mdcell);
    }
    else
    {
        ModuleBase::WARNING_QUIT("md_line", "no such md_type!");
    }

    const auto& input = param_in.inp;
    const bool spatial_td = mdcell.has_backing_unitcell() && input.esolver_type == "tddft"
        && input.basis_type == "lcao" && input.td_stype == 2 && (input.nspin == 1 || input.nspin == 2)
        && (input.out_wfc_lcao == 2 || mdp.md_restart);
    const bool scalar_td = spatial_td && input.nspin == 1;
    const char* connection = std::getenv("ABACUS_RT_MOVING_GAUGE_PROBE");
    bool generation = false;
#ifdef __MPI
    generation = spatial_td && connection && module_rt::zone_policy::density_checkpoint(input)
        && input.out_wfc_lcao == 2 && !input.out_app_flag && input.out_freq_td > 0 && !input.init_vecpot_file;
#endif
    const char* exchange = std::getenv("ABACUS_RT_FFT_EXCHANGE");
    int shared = 0;
    if (exchange && scalar_td && input.device == "cpu" && input.kpar == 1 && input.bndpar == 1)
    {
        if (!std::strcmp(exchange,"shared")) { shared = 1; }
        if (!std::strcmp(exchange,"local")) { shared = 2; }
    }
    if (scalar_td) { Parallel_Reduce::reduce_min(shared); }
    const char* eig = std::getenv("ABACUS_RT_EIG");
    const bool ordinary = spatial_td && input.device == "cpu" && input.kpar == 1 && input.bndpar == 1
        && module_rt::zone_policy::ordinary_grid(input)
        && !input.shg_imag_time;
    const bool automatic = ordinary && !input.td_orthonormalize_diagnostics && module_rt::zone_policy::automatic();
    // Spatial arithmetic is independent of wavefunction output format.
    const bool spatial_defaults = mdcell.has_backing_unitcell() && module_rt::zone_policy::spatial_defaults(input);
    using Family = ModuleBase::SpatialKernelScope::Family;
    Family family = spatial_defaults ? Family::Ordinary : Family::Off;
    if (mdcell.has_backing_unitcell() && input.esolver_type == "tddft" && input.basis_type == "lcao"
        && input.nspin == 4 && input.td_stype == 2 && input.device == "cpu" && input.precision == "double"
        && input.kpar == 1 && input.bndpar == 1 && module_rt::zone_policy::ordinary_grid(input)
        && module_rt::zone_policy::automatic())
    {
        family = Family::Spinor;
    }
    if (input.td_fixed_sewing_frame && mdcell.has_backing_unitcell())
    {
        int fixed = module_rt::zone_policy::fixed_defaults(input);
        Parallel_Reduce::reduce_min(fixed);
        if (fixed) { family = Family::FixedScalar; }
    }
    ModuleBase::SpatialKernelScope spatial_kernels(family);
    // Eigenvalue and current streams have no dependency on the checkpoint
    // format. Keep the restart and matrix-reuse eligibility independent.
    const bool single_pool = mdcell.has_backing_unitcell() && input.esolver_type == "tddft"
        && input.basis_type == "lcao" && input.td_stype == 2 && input.device == "cpu"
        && input.kpar == 1 && input.bndpar == 1 && module_rt::zone_policy::ordinary_grid(input);
    const bool stream_auto = single_pool && !input.td_orthonormalize_diagnostics && module_rt::zone_policy::automatic();
    current_streams.automatic = stream_auto;
    int persist = single_pool && module_rt::zone_policy::selected(eig, "stream", stream_auto);
    if (single_pool) { Parallel_Reduce::reduce_min(persist); }
    ModuleIO::RtEigStream eigen_output(persist != 0);
    ModulePW::StickScope sticks(shared != 0);
    sticks.local = shared == 2;
#ifdef __MPI
    const char* share_banks = std::getenv("ABACUS_RT_ENDPOINT_BANKS");
    int reuse = scalar_td && input.device == "cpu" && input.kpar == 1 && input.bndpar == 1
        && module_rt::zone_policy::ordinary_grid(input)
        && module_rt::zone_policy::selected(share_banks, "exact", automatic && !input.dft_plus_u
            && !input.deepks_scf && !input.td_sewing_diagnostics && input.smearing_method == "fixed");
    if (scalar_td) { Parallel_Reduce::reduce_min(reuse); }
    module_rt::EndpointBanks endpoint_banks(reuse != 0);
#endif
    const bool soc_checkpoint = mdcell.has_backing_unitcell() && ModuleRT::ordinary_soc_layout(input)
        && (input.out_wfc_lcao == 2 || mdp.md_restart);
    const bool direct_replay = (spatial_td || soc_checkpoint) && mdp.md_restart
        && mdcell.backing_unitcell().Coordinate == "Direct";
    if (ModuleRT::mobile_imaginary_rt(input) || direct_replay)
    {
        // Domain ownership can snap coordinates near a face to zero. Keep
        // the checkpoint image and AO phases for the actual propagation.
        const UnitCell& cell = mdcell.backing_unitcell();
        for (auto& atom : mdcell.owned_atoms())
        {
            atom.frac = cell.atoms[atom.type].taud[atom.type_index];
            atom.cart = atom.frac * cell.latvec;
            if (input.td_ion_release_step > 0 && !mdp.md_restart)
            {
                atom.vel.set(0.0, 0.0, 0.0);
            }
        }
    }

    std::unique_ptr<PrescribedTrajectory> prescribed;
    const char* trajectory_path = std::getenv("ABACUS_MD_TRAJECTORY");
    if (trajectory_path && *trajectory_path)
    {
        if (mdp.md_type != "nve") { throw std::runtime_error("Prescribed trajectory requires NVE input"); }
        prescribed.reset(new PrescribedTrajectory(trajectory_path));
    }
    /// md cycle, mohan update 2026-01-04, change '<=' to '<'
    while ((mdrun->step_ + mdrun->step_rst_) < param_in.mdp.md_nstep && !mdrun->stop)
    {
#ifdef __JSON
        // JSON output currently follows the UnitCell-backed electronic-structure path.
        // Start one output record before the solver appends SCF information for this MD step.
        if (mdcell.has_backing_unitcell())
        {
            Json::init_output_array_obj();
        }
#endif

        if (mdrun->step_ == 0)
        {
            const auto before_setup = WallClock::now();
            mdrun->setup(p_esolver, param_in.globalv.global_readin_dir, decomp);
            if (prescribed) { prescribed->check_start(mdcell, mdrun->step_rst_); }
            setup_seconds += std::chrono::duration<double>(WallClock::now() - before_setup).count();
        }
        else
        {
            // mohan add 2026-01-04
            const int stress_step = 0;
            const int force_step = 0;
            const int istep_print = mdrun->step_ + mdrun->step_rst_ + 1;
            ModuleIO::print_screen(stress_step, force_step, istep_print);
            const bool hold = ModuleRT::mobile_ions_held(input, mdrun->step_ + mdrun->step_rst_);
            if (prescribed) { prescribed->arrive(mdcell, mdrun->step_ + mdrun->step_rst_); }
            else if (!hold) { mdrun->first_half(GlobalV::ofs_running); }

            /// update force and virial due to the update of atom positions
            const bool finish_current = stream_auto && istep_print == param_in.mdp.md_nstep;
            MD_func::force_virial(p_esolver,
                                  mdrun->step_,
                                  mdcell,
                                  decomp,
                                  mdrun->potential,
                                  param_in.inp.cal_stress,
                                  mdrun->virial,
                                  param_in.mdp.md_out_force,
                                  finish_current ? &current_streams : nullptr);

            if (prescribed) { prescribed->finish(mdcell, mdrun->step_ + mdrun->step_rst_); }
            else if (!hold) { mdrun->second_half(); }

            MD_func::compute_stress(mdcell,
                                    param_in.inp.cal_stress,
                                    mdrun->virial,
                                    mdrun->stress);
            mdrun->t_current = MD_func::current_temp(mdrun->kinetic,
                                                     mdcell,
                                                     mdrun->frozen_freedom_);
        }

        mdrun->print_md(GlobalV::ofs_running, PARAM.inp.cal_stress);
        if (param_in.mdp.md_dumpfreq > 0
            && (mdrun->step_ + mdrun->step_rst_) % param_in.mdp.md_dumpfreq == 0)
        {
            MD_func::dump_info(mdrun->step_ + mdrun->step_rst_,
                               PARAM.globalv.global_out_dir,
                               mdcell,
                               mdp,
                               cal_stress,
                               mdrun->virial);
        }

        const bool replay = generation && mdp.md_restart && mdrun->step_ == 0;
        if (!replay && param_in.mdp.md_restartfreq > 0
            && (mdrun->step_ + mdrun->step_rst_) % param_in.mdp.md_restartfreq == 0)
        {
            if (mdcell.has_backing_unitcell())
            {
                mdcell.sync_backing_unitcell(false);
            }
            std::stringstream file;
            file << PARAM.globalv.global_stru_dir << "STRU_MD_" << mdrun->step_ + mdrun->step_rst_;
            if (ModuleRT::mobile_imaginary_rt(input))
            {
                mdrun->write_mobile_restart(param_in.globalv.global_out_dir, file.str(),
                                             input.estep_per_md, input.td_ion_release_step);
            }
            else if (spatial_td || soc_checkpoint)
            {
                // Binary WFC rows use (species, atom, orbital), independent of MPI domains.
                // The sync above includes the final velocity after the second Verlet kick.
                int failed = 0;
                if (my_rank == 0)
                {
                    try
                    {
                        if (soc_checkpoint)
                        {
                            unitcell::write_spinor_structure(file.str(), mdcell.backing_unitcell(), true);
                        }
                        else if (scalar_td)
                        {
                            unitcell::write_scalar_td_restart(file.str(), mdcell.backing_unitcell());
                        }
                        else
                        {
                            unitcell::write_collinear_td_restart(file.str(), mdcell.backing_unitcell());
                        }
                        const long long q = 1LL * (mdrun->step_ + mdrun->step_rst_) * input.estep_per_md;
                        if (generation && q > 0 && q % input.out_freq_td == 0)
                        {
                            const std::string charge = input.out_chg[0] == -1 ? "" : input.suffix;
                            const int scale = connection[0] == '1' ? 1 : 0;
                            const char* raw = std::getenv("ABACUS_RT_KEEP_RAW_FORCE");
                            const int convention = LCAO_domain::checkpoint_force_mode(input, raw);
                            mdrun->write_spatial_restart(param_in.globalv.global_out_dir, charge,
                                                        input.estep_per_md, input.nspin, scale, convention);
                        }
                    }
                    catch (const std::exception& error)
                    {
                        std::fprintf(stderr, "RT checkpoint: %s\n", error.what());
                        failed = 1;
                    }
                }
                Parallel_Reduce::reduce_max(failed);
                if (failed) { throw std::runtime_error("Cannot write spatial TD restart " + file.str()); }
                if (!generation) { mdrun->write_restart(param_in.globalv.global_out_dir); }
            }
            else
            {
                mdcell::print_stru_file(mdcell, mdcell.stru_meta(), file.str());
                mdrun->write_restart(param_in.globalv.global_out_dir);
            }
        }

        mdrun->step_++;
    }

    if (shared)
    {
        std::fprintf(stderr, "RT_STICK_EXCHANGE rank=%d bytes=%zu forward=%d backward=%d checks=%d mismatch=%d unavailable=%d gathers=%d staged=%d\n",
                     my_rank, sticks.bytes, sticks.forward, sticks.backward, sticks.checks,
                     sticks.mismatch, int(sticks.unavailable), sticks.gathers, sticks.staged);
#if defined(__linux__)
        if (sticks.storage && my_rank == 0)
        {
            // These are pages mapped by rank zero, not a sum of RSS.
            std::ifstream maps("/proc/self/numa_maps");
            std::string line;
            while (std::getline(maps, line))
            {
                const auto address = std::strtoull(line.c_str(), nullptr, 16);
                if (address != reinterpret_cast<std::uintptr_t>(sticks.storage.get())) { continue; }
                const auto pages = line.find(" N");
                if (pages != std::string::npos) { std::fprintf(stderr,"RT_STICK_PAGES%s\n",line.c_str()+pages); }
                break;
            }
        }
#endif
    }
    delete mdrun;
    ModuleBase::timer::start("Run_MD", "close_current");
    int close_failed = !current_streams.close();
    if (single_pool) { Parallel_Reduce::reduce_max(close_failed); }
    ModuleBase::timer::end("Run_MD", "close_current");
    if (close_failed) { ModuleBase::WARNING_QUIT("Run_MD", "Cannot close per-k current files"); }
    ModuleBase::timer::end("Run_MD", "md_line");
    if (my_rank == 0 && input.esolver_type == "tddft")
    {
        const double elapsed = std::chrono::duration<double>(WallClock::now() - start).count();
        std::printf("RT_MD_TIMING md_line=%.9f setup=%.9f advance=%.9f\n",
                    elapsed, setup_seconds, elapsed - setup_seconds);
    }
    return;
}

} // namespace Run_MD
