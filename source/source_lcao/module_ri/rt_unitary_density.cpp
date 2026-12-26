#include "rt_unitary_density.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_cell/unitcell.h"
#include "source_basis/module_ao/parallel_orbitals.h"

namespace RI_2D_Comm
{
ExxDensityRestorer<std::complex<double>> make_rt_unitary_density_restorer(
    ModuleSymmetry::Symmetry_rotation_k& sewing, const K_Vectors& representatives,
    const K_Vectors::UnitaryStarMap& mapping, const Parallel_Orbitals& layout,
    const UnitCell& cell, const int nspin, const bool identity)
{
    if ((nspin != 1 && nspin != 4) || mapping.full_points.empty())
    {
        throw std::invalid_argument("RT EXX restoration requires a scalar or spinor full-grid map");
    }
    return [&sewing, &representatives, &mapping, &layout, &cell, nspin, identity](
        const std::vector<std::vector<std::complex<double>>>& density, const ExxDensityFrame& frame)
        -> std::vector<std::vector<std::complex<double>>> {
        if (!frame.hybrid || frame.electronic_step < 0)
        {
            throw std::invalid_argument("RT EXX restoration requires a labelled endpoint density");
        }
        for (int axis = 0; axis < 3; ++axis)
        {
            if (!std::isfinite(frame.source_A_ha[axis]))
            {
                throw std::invalid_argument("RT EXX restoration received a nonfinite source A");
            }
        }
        if (identity)
        {
            if (density.size() != mapping.full_points.size())
            {
                throw std::invalid_argument("Identity EXX density has an incomplete full-grid order");
            }
            return density;
        }
        sewing.cal_Ms_for_operations(representatives, cell, layout, nspin, mapping.permitted_operations);
        const auto snapshot = sewing.make_shg_sewing_snapshot(representatives, cell, layout, nspin,
            mapping.permitted_operations, frame.source_A_ha, frame.electronic_step,
            ModuleSymmetry::SewingTimeLayer::Endpoint);
        std::vector<std::vector<std::complex<double>>> restored(mapping.full_points.size());
        ModuleSymmetry::RestorationWorkCounts work;
        sewing.visit_shg_dm_blocks(representatives, mapping, density, layout, snapshot,
            frame.source_A_ha, frame.electronic_step, ModuleSymmetry::SewingTimeLayer::Endpoint,
            [&restored](const int index, const std::vector<std::complex<double>>& block) {
                restored[index] = block;
            },
            work, true);
        return restored;
    };
}
}
