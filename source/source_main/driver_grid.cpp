#include "driver.h"
#include "source_base/parallel_comm.h"
#include "source_basis/module_pw/pw_basis_sup.h"
#include "source_cell/unitcell.h"
#include "source_io/module_parameter/parameter.h"
#include "source_pw/module_pwdft/rt_grid_setup.h"

#include <iostream>
#include <sstream>

void Driver::check_rt_grid()
{
    // Reuse INPUT/STRU and symmetry/backend code, but never create OUT, read
    // pseudopotential matrices, construct a solver, initialize FFTs or run SCF.
    // Keep the existing readers' verbose stdout in memory, not a new log file.
    // INPUT errors still use the legacy reader's immediate exit path, so do
    // not hide its stdout (exit does not unwind a stream-buffer guard).
    this->reading(true, nullptr);
    const auto& parameter = PARAM;
    const auto& input = parameter.inp;
    if (!input.td_kpoint_symmetry)
    { throw pw::RtGridError("TD symmetry: --check-rt-grid requires td_kpoint_symmetry=true."); }
    std::ostringstream suppressed;
    std::streambuf* previous = std::cout.rdbuf(suppressed.rdbuf());
    std::ostringstream report;
    try
    {
        UnitCell cell;
        this->initialize_unitcell(cell);
        const int representation[2] = {input.cal_symm_repr[0], input.cal_symm_repr[1]};
        std::ofstream discarded;
        cell.symm.analy_sys(cell.lat, cell.st, cell.atoms, discarded,
                            input.symmetry_prec, input.nspin, input.calculation, representation);
        ModulePW::PW_Basis_Big grid;
        grid.setbxyz(input.bx, input.by, input.bz);
#ifdef __MPI
        grid.initmpi(parameter.globalv.nproc, parameter.globalv.myrank, POOL_WORLD);
#endif
        const double lattice_scale = input.ref_cell_factor * cell.lat0;
        if (input.nx == 0 || input.ny == 0 || input.nz == 0)
        {
            const double cutoff = 4.0 * input.ecutwfc;
            grid.initgrids(lattice_scale, cell.latvec, cutoff);
        }
        else
        { grid.initgrids(lattice_scale, cell.latvec, input.nx, input.ny, input.nz); }
        const bool root = parameter.globalv.myrank == 0;
        pw::apply_rt_grid_policy(grid, cell, input, root, report);
    }
    catch (...)
    {
        std::cout.rdbuf(previous);
        throw;
    }
    std::cout.rdbuf(previous);
    std::cout << report.str();
}
