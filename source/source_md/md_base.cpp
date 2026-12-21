#include "md_base.h"
#include "md_func.h"
#include "source_cell/unitcell.h"
#include "source_cell/print_cell.h"
#include "source_base/parallel_reduce.h"
#include "source_io/module_restart/td_generation.h"
#include <cstdio>
#include <fstream>
#include <sstream>
#include <limits>
#include <stdexcept>
#ifdef __MPI
#include "mpi.h"
#endif
#include "source_io/module_output/print_info.h"
#include <algorithm>
#include <iomanip>

MD_base::MD_base(const MD_para& mdp_in,
                 const bool cal_stress_in,
                 const bool init_vel,
                 const int my_rank_in,
                 MDCell& mdcell_in)
: mdp(mdp_in), mdcell(mdcell_in)
{
#ifdef __MPI
    my_rank = mdcell.mpi_rank();
#else
    my_rank = my_rank_in;
#endif
    cal_stress = cal_stress_in;
    srand((mdp.md_seed >= 0 ? mdp.md_seed : 1) + my_rank);

    stop = false;

    virial.create(3, 3);
    stress.create(3, 3);

    assert(ModuleBase::AU_to_FS!=0.0);
    assert(ModuleBase::Hartree_to_K!=0.0);

    /// convert to a.u. unit
    md_dt = mdp.md_dt / ModuleBase::AU_to_FS;
    md_tfirst = mdp.md_tfirst / ModuleBase::Hartree_to_K;
    md_tlast = mdp.md_tlast / ModuleBase::Hartree_to_K;

    step_ = 0;
    step_rst_ = 0;

    const bool constrain_com = !(mdp.md_type == "nvt" && mdp.md_thermostat == "anderson");
    MD_func::init_vel(mdcell, init_vel, mdp.md_restart, constrain_com, md_tfirst, frozen_freedom_);
    t_current = MD_func::current_temp(kinetic, mdcell, frozen_freedom_);
}


MD_base::~MD_base() {}


void MD_base::setup(ModuleESolver::ESolver* p_esolver, const std::string& global_readin_dir, DomainDecomposition& decomp)
{
    if (mdp.md_restart)
    {
        restart(global_readin_dir);
    }
    // The initial temperature is now known from INPUT, STRU velocities, or Restart_md.txt.
    if (mdp.md_tlast < 0.0)
    {
        md_tlast = md_tfirst;
    }

    // mohan add 2026-01-04
    const int stress_step = 0;
    const int force_step = 0;
    const int istep_print = step_ + step_rst_ + 1;

	ModuleIO::print_screen(stress_step, force_step, istep_print);

    MD_func::force_virial(p_esolver, step_, mdcell, decomp, potential, cal_stress, virial, mdp.md_out_force);
    MD_func::compute_stress(mdcell, cal_stress, virial, stress);
    if (mdcell.has_backing_unitcell())
    {
        mdcell.backing_unitcell().ionic_position_updated = true;
    }

    return;
}


void MD_base::first_half(std::ofstream& ofs)
{
    update_vel();
    update_pos();

    return;
}


void MD_base::second_half()
{
    update_vel();

    return;
}


void MD_base::update_pos()
{
    std::vector<LocalAtom>& atoms = mdcell.owned_atoms();
    for (std::size_t i = 0; i < atoms.size(); ++i)
    {
        LocalAtom& atom = atoms[i];
        ModuleBase::Vector3<double> pos;
        for (int k = 0; k < 3; ++k)
        {
            if (atom.mbl[k])
            {
                pos[k] = atom.vel[k] * md_dt / mdcell.lat0();
            }
            else
            {
                pos[k] = 0;
            }
        }
        pos = pos * mdcell.GT();
        atom.displacement = pos;
        atom.frac += pos;
    }
    mdcell.wrap_owned_positions();

    return;
}


void MD_base::update_vel()
{
    std::vector<LocalAtom>& atoms = mdcell.owned_atoms();
    for (std::size_t i = 0; i < atoms.size(); ++i)
    {
        LocalAtom& atom = atoms[i];
        for (int k = 0; k < 3; ++k)
        {
            if (atom.mbl[k])
            {
                atom.vel[k] += 0.5 * atom.force[k] * md_dt / atom.mass;
            }
        }
    }
    return;
}


void MD_base::print_md(std::ofstream& ofs, const bool& cal_stress)
{
    t_current = MD_func::current_temp(kinetic, mdcell, frozen_freedom_);

    if (my_rank!=0)
    {
        return;
    }

    assert(ModuleBase::BOHR_RADIUS_SI>0.0);

    const double unit_transform = ModuleBase::HARTREE_SI / pow(ModuleBase::BOHR_RADIUS_SI, 3) * 1.0e-8;
    double press = 0.0;
    for (int i = 0; i < 3; i++)
    {
        press += stress(i, i) / 3;
    }

    // screen output
    std::cout << std::setprecision(8);
    std::cout << " ------------------------------------------------------------------------------------------------"
              << std::endl;
    std::cout << " " << std::left << std::setw(20) << "Energy (Ry)" << std::left << std::setw(20) << "Potential (Ry)"
              << std::left << std::setw(20) << "Kinetic (Ry)" << std::left << std::setw(20) << "Temperature (K)";

    if (cal_stress)
    {
        std::cout << std::left << std::setw(20) << "Pressure (kbar)";
    }

    std::cout << std::endl;
    std::cout << std::setprecision(10);
    std::cout << " " << std::left << std::setw(20) << 2 * (potential + kinetic) << std::left << std::setw(20)
              << 2 * potential << std::left << std::setw(20) << 2 * kinetic << std::left << std::setw(20)
              << t_current * ModuleBase::Hartree_to_K;
    std::cout << std::setprecision(8);

    if (cal_stress)
    {
        std::cout << std::left << std::setw(20) << press * unit_transform;
    }

    std::cout << std::endl;
    std::cout << " ------------------------------------------------------------------------------------------------"
              << std::endl;

    // running_log output
    ofs.unsetf(std::ios::fixed);
    ofs << std::setprecision(8);

    if (cal_stress)
    {
        MD_func::print_stress(ofs, virial, stress);
	    ofs << std::endl;
    }

    ofs << " ------------------------------------------------------------------------------------------------"
        << std::endl;
    ofs << " " << std::left << std::setw(20) << "Energy (Ry)" << std::left << std::setw(20) << "Potential (Ry)"
        << std::left << std::setw(20) << "Kinetic (Ry)" << std::left << std::setw(20) << "Temperature (K)";

    if (cal_stress)
    {
        ofs << std::left << std::setw(20) << "Pressure (kbar)";
    }

    ofs << std::endl;
    ofs << std::setprecision(10);
    ofs << " " << std::left << std::setw(20) << 2 * (potential + kinetic) << std::left << std::setw(20) << 2 * potential
        << std::left << std::setw(20) << 2 * kinetic << std::left << std::setw(20)
        << t_current * ModuleBase::Hartree_to_K;
    ofs << std::setprecision(8);

    if (cal_stress)
    {
        ofs << std::left << std::setw(20) << press * unit_transform;
    }

    ofs << std::endl;
    ofs << " ------------------------------------------------------------------------------------------------"
        << std::endl;
    ofs << std::endl;
    return;
}


void MD_base::write_restart(const std::string& global_out_dir)
{
    if (!my_rank)
    {
        std::stringstream ssc;
        ssc << global_out_dir << "Restart_md.txt";
        std::ofstream file(ssc.str().c_str());

        file << step_ + step_rst_ << std::endl;
        file << md_tfirst << std::endl;
        file.close();
    }
#ifdef __MPI
    MPI_Barrier(mdcell.communicator());
#endif

    return;
}


// Publish only after the last kick. The next electronic output may overwrite
// Restart_td.txt before the next MD checkpoint, so commit its clock with the
// step pointer. H/S, WFC and STRU already have step-indexed names.
void MD_base::write_mobile_restart(const std::string& directory, const std::string& structure,
                                   const int electronic_steps, const int release_step) const
{
    int failed = 0;
    if (my_rank == 0)
    {
        try
        {
            const std::string path = directory + "Restart_md.txt";
            const std::string temp = path + ".tmp";
            unitcell::write_spinor_structure(structure, mdcell.backing_unitcell(), true);
            std::ifstream clock(directory + "Restart_td.txt");
            std::ofstream out(temp);
            out << std::setprecision(std::numeric_limits<double>::max_digits10)
                << step_ + step_rst_ << '\n' << md_tfirst << '\n'
                << "RT_NVE_1 " << electronic_steps << ' ' << release_step << '\n' << clock.rdbuf();
            out.close();
            if (!out || clock.bad() || std::rename(temp.c_str(), path.c_str()) != 0) { failed = 1; }
        }
        catch (const std::exception&) { failed = 1; }
    }
#ifdef __MPI
    Parallel_Reduce::reduce_max(failed);
#endif
    if (failed) { throw std::runtime_error("Cannot commit mobile RT structure and clock"); }
}

// Called by the root after the force, both kicks, the structure write and
// all deferred electronic writers. Later SCF steps can truncate the ordinary
// backup in place, so the committed bytes cannot be a hard link to it.
void MD_base::write_spatial_restart(const std::string& directory, const std::string& charge_prefix,
                                    int stride, int spins, int connection, int force_mode) const
{
    ModuleIO::TDGeneration generation;
    generation.step = step_ + step_rst_;
    const long long q = 1LL * generation.step * stride;
    if (q <= 0 || q > std::numeric_limits<int>::max() || !std::isfinite(md_tfirst) || force_mode < 0)
    {
        throw std::invalid_argument("Invalid electronic checkpoint step");
    }
    generation.q = static_cast<int>(q);
    const std::string density = directory + "Restart_density_" + std::to_string(q) + ".bin";
    std::ifstream history(density, std::ios::binary);
    std::ifstream clock(directory + "Restart_td.txt");
    int format = 0;
    int saved_step = 0;
    history.read(reinterpret_cast<char*>(&format), sizeof(format));
    history.read(reinterpret_cast<char*>(&saved_step), sizeof(saved_step));
    const bool supported = spins == 2 ? format == 0x52544434 : format == 0x52544432 || format == 0x52544433;
    if (!history || !supported || saved_step != q || !clock)
    {
        throw std::runtime_error("Missing or mismatched moving PBE checkpoint component");
    }
    std::string line;
    std::ostringstream rows;
    int count = 0;
    while (std::getline(clock, line))
    {
        const auto body = line.substr(0, line.find('#'));
        if (body.find_first_not_of(" \r\t") == std::string::npos) { continue; }
        std::istringstream row(body);
        if (count == 0)
        {
            int right = 0;
            int left = 0;
            int gauge = 0;
            int source = 0;
            double dt = 0.0;
            if (!(row >> right >> left >> gauge >> dt >> source) || right != q || left != q - 1
                || gauge != 2 || source != 0 || !std::isfinite(dt) || dt <= 0.0)
            {
                throw std::runtime_error("Incompatible PBE generation field clock");
            }
        }
        else
        {
            double value = 0.0;
            for (int i = 0; i < 3; ++i)
            {
                if (!(row >> value) || !std::isfinite(value)) { throw std::runtime_error("Invalid field vector"); }
            }
        }
        row >> std::ws;
        if (!row.eof()) { throw std::runtime_error("Unexpected PBE field data"); }
        rows << line << '\n';
        ++count;
    }
    if (clock.bad() || count != 3 || !rows) { throw std::runtime_error("Incomplete PBE field clock"); }
    if (!charge_prefix.empty())
    {
        if (charge_prefix == generation.charge_prefix()) { throw std::invalid_argument("Reserved RT charge name"); }
        const std::string tail = "-CHARGE-DENSITY.restart";
        std::ifstream source(directory + charge_prefix + tail, std::ios::binary | std::ios::ate);
        generation.charge_bytes = static_cast<std::streamoff>(source.tellg());
        source.seekg(0);
        const std::string path = directory + generation.charge_prefix() + tail;
        std::ofstream copy(path, std::ios::binary);
        copy << source.rdbuf();
        const auto copied = static_cast<std::streamoff>(copy.tellp());
        copy.close();
        if (generation.charge_bytes <= 0 || !source || !copy || copied != generation.charge_bytes)
        {
            throw std::runtime_error("Cannot preserve the moving PBE charge backup");
        }
    }
    const std::string path = directory + "Restart_md.txt";
    const std::string temp = path + ".part";
    std::ofstream out(temp);
    out << std::setprecision(std::numeric_limits<double>::max_digits10)
        << generation.step << ' ' << md_tfirst << ' '
        << "RT_PBE_1 " << q << ' ' << stride << ' ' << spins << ' ' << connection << ' '
        << force_mode << ' ' << generation.charge_bytes << '\n' << rows.str();
    out.close();
    if (!out || clock.bad() || std::rename(temp.c_str(), path.c_str()) != 0)
    {
        throw std::runtime_error("Cannot publish the moving PBE checkpoint");
    }
}

void MD_base::restart(const std::string& global_readin_dir)
{
    MD_func::current_md_info(mdcell, global_readin_dir, step_rst_, md_tfirst);

    return;
}
