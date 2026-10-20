#include "rt_grid_setup.h"
#include "source_basis/module_pw/pw_basis_sup.h"
#include "source_cell/module_symmetry/grid_compatibility.h"
#include "source_cell/module_symmetry/rt_field_operations.h"
#include "source_cell/unitcell.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_base/parallel_reduce.h"

#include <array>
#include <sstream>

namespace
{
std::array<int, 3> blocks_for(const std::array<int, 3>& n,
                              const Input_para& input, const int processes)
{
    ModulePW::PW_Basis_Big backend;
    std::array<int, 3> blocks = {{input.bx, input.by, input.bz}};
    if (blocks[2] == 0) { backend.autoset_big_cell_size(blocks[2], n[2], processes); }
    for (int axis = 0; axis < 2; ++axis)
    {
        if (blocks[axis] == 0)
        {
            if (n[axis] == n[2]) { blocks[axis] = blocks[2]; }
            else { backend.autoset_big_cell_size(blocks[axis], n[axis]); }
        }
    }
    return blocks;
}

std::string dimensions_text(const std::array<int, 3>& n)
{
    std::ostringstream text;
    text << n[0] << 'x' << n[1] << 'x' << n[2];
    return text.str();
}
}

void pw::apply_rt_grid_policy(ModulePW::PW_Basis_Big& grid, const UnitCell& cell,
                              const Input_para& input, const bool report, std::ostream& output)
{
    if (!input.td_kpoint_symmetry) { return; }
    const std::array<int, 3> base = {{grid.nx, grid.ny, grid.nz}};
    const bool manual = input.nx != 0 || input.ny != 0 || input.nz != 0;
    std::array<int, 3> selected = base;
    bool compatible = true;
    int failure = 0;
    std::string error;
    try
    {
        if (input.basis_type != "lcao" || input.esolver_type != "tddft")
        { throw RtGridError("TD symmetry: grid selection requires LCAO TDDFT."); }
        if (manual && (input.nx <= 0 || input.ny <= 0 || input.nz <= 0))
        { throw RtGridError("TD symmetry: specify nx, ny and nz together."); }
        const auto operations = ModuleSymmetry::select_rt_field_operations(cell, input);
        std::vector<ModuleBase::Matrix3> rotations;
        std::vector<ModuleBase::Vector3<double>> translations;
        for (const int operation : operations)
        {
            rotations.push_back(cell.symm.gmatrix[operation]);
            translations.push_back(cell.symm.gtrans[operation]);
        }
        const ModuleBase::Vector3<double> origin;
        for (std::size_t i = 0; i < rotations.size(); ++i)
        {
            const auto checked = ModuleSymmetry::check_uniform_grid_operation(
                base, origin, rotations[i], translations[i], 1e-10);
            if (!checked.input_valid) { throw RtGridError("TD symmetry: invalid grid or operation metadata."); }
            compatible = compatible && checked.compatible() && checked.max_node_residual_bound() <= 1e-10;
        }
        if (rotations.empty()) { throw RtGridError("TD symmetry: no permitted operations for grid selection."); }
        if (!manual && !compatible)
        {
            const int processes = grid.poolnproc;
            const auto policy = [&input, processes](const std::array<int, 3>& n)
            { return blocks_for(n, input, processes); };
            const auto candidates = ModuleSymmetry::nearest_uniform_grids(
                base, policy, origin, rotations, translations, 1e-10);
            if (!candidates.input_valid) { throw RtGridError("TD symmetry: invalid grid selection metadata."); }
            if (candidates.candidates.empty())
            {
                const std::string base_text = dimensions_text(base);
                throw RtGridError("TD symmetry: no compatible grid near " + base_text
                    + " within search limits. Set nx/ny/nz manually.");
            }
            selected = candidates.candidates.front().dimensions;
        }
    }
    catch (const std::exception& caught)
    {
        failure = 1;
        error = caught.what();
    }
    // Finish the collective decision before any rank can enter initgrids.
    Parallel_Reduce::reduce_max(failure);
    if (failure)
    {
        if (error.empty()) { error = "TD symmetry: grid selection failed on another rank."; }
        throw RtGridError(error);
    }
    if (selected != base)
    {
        // Cutoff initialization already chose blocks. Re-evaluate from INPUT
        // for the selected explicit mesh, just as the candidate policy did.
        grid.setbxyz(input.bx, input.by, input.bz);
        grid.initgrids(grid.lat0, grid.latvec, selected[0], selected[1], selected[2]);
    }
    const std::array<int, 3> actual = {{grid.nx, grid.ny, grid.nz}};
    failure = actual != selected;
    Parallel_Reduce::reduce_max(failure);
    if (failure) { throw RtGridError("TD symmetry: initialized grid differs from selected grid."); }
    if (report)
    {
        if (manual)
        {
            const std::array<int, 3> requested = {{input.nx, input.ny, input.nz}};
            if (!compatible)
            { output << "TD symmetry: warning: manual grid " << dimensions_text(actual) << " is incompatible; automatic adjustment disabled"; }
            else
            { output << "TD symmetry: manual grid " << dimensions_text(actual) << " is compatible"; }
            if (requested != actual)
            { output << " (requested " << dimensions_text(requested) << "; backend block rounding)"; }
            output << ".\n";
        }
        else
        {
            const double ratio = static_cast<double>(actual[0]) * actual[1] * actual[2]
                / (static_cast<double>(base[0]) * base[1] * base[2]);
            output << "TD symmetry: grid " << dimensions_text(base) << " -> " << dimensions_text(actual)
                   << ", points " << (ratio - 1.0) * 100.0 << "%, compatible.\n";
        }
    }
}
