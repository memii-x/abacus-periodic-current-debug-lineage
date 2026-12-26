#include "../field_symmetry.h"
#include "../rt_field_operations.h"
#include "source_cell/unitcell.h"
#include "source_io/module_parameter/input_parameter.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <vector>

pseudo::pseudo()
{
}
pseudo::~pseudo()
{
}
Atom::Atom()
{
}
Atom::~Atom()
{
}
Atom_pseudo::Atom_pseudo()
{
}
Atom_pseudo::~Atom_pseudo()
{
}
UnitCell::UnitCell()
{
}
UnitCell::~UnitCell()
{
}
Magnetism::Magnetism()
{
}
Magnetism::~Magnetism()
{
}
SepPot::SepPot()
{
}
SepPot::~SepPot()
{
}
Sep_Cell::Sep_Cell() noexcept
{
}
Sep_Cell::~Sep_Cell() noexcept
{
}

namespace
{

class ScopedUnitCell
{
  public:
    UnitCell cell;

    ScopedUnitCell(const ModuleBase::Vector3<double>& a1,
                   const ModuleBase::Vector3<double>& a2,
                   const ModuleBase::Vector3<double>& a3,
                   const std::vector<ModuleBase::Vector3<double>>& direct_positions)
    {
        cell.a1 = a1;
        cell.a2 = a2;
        cell.a3 = a3;
        cell.latvec.e11 = a1.x;
        cell.latvec.e12 = a1.y;
        cell.latvec.e13 = a1.z;
        cell.latvec.e21 = a2.x;
        cell.latvec.e22 = a2.y;
        cell.latvec.e23 = a2.z;
        cell.latvec.e31 = a3.x;
        cell.latvec.e32 = a3.y;
        cell.latvec.e33 = a3.z;
        cell.GT = cell.latvec.Inverse();
        cell.G = cell.GT.Transpose();
        cell.ntype = 1;
        cell.atoms = new Atom[1];
        cell.atoms[0].label = "Si";
        cell.atoms[0].na = static_cast<int>(direct_positions.size());
        cell.atoms[0].taud.resize(cell.atoms[0].na);
        cell.atoms[0].tau.resize(cell.atoms[0].na);
        for (int i = 0; i < cell.atoms[0].na; ++i)
        {
            const ModuleBase::Vector3<double>& direct = direct_positions[static_cast<std::size_t>(i)];
            cell.atoms[0].taud[i] = direct;
            cell.atoms[0].tau[i] = direct * cell.latvec;
        }
        cell.nat = cell.atoms[0].na;
        std::ofstream ofs_null;
        const int cal_symm_repr[2] = {0, 6};
        cell.symm.analy_sys(cell.lat, cell.st, cell.atoms, ofs_null, 1.0e-6, 1, "scf", cal_symm_repr);
    }

    ~ScopedUnitCell()
    {
        delete[] cell.atoms;
        cell.atoms = nullptr;
    }
};

void expect_all_ops_preserve_field(const UnitCell& cell,
                                   const std::vector<int>& ops,
                                   const ModuleBase::Vector3<double>& field)
{
    ASSERT_FALSE(ops.empty());
    EXPECT_EQ(ops.front(), 0);
    for (const int op : ops)
    {
        ASSERT_GE(op, 0);
        ASSERT_LT(op, cell.symm.nrotk);
        const ModuleBase::Matrix3 rot_cart
            = ModuleSymmetry::FieldSymmetry::cartesian_rotation(cell.symm.gmatrix[op], cell.latvec);
        const ModuleBase::Vector3<double> rotated = field * rot_cart;
        EXPECT_NEAR((rotated - field).norm(), 0.0, 1.0e-10);
    }
}

TEST(RtFieldOperationsTest, StaticEfieldAloneIgnoresDisabledDefaultPulseAndSelectsUnitarySubgroup)
{
    ScopedUnitCell cubic(ModuleBase::Vector3<double>(5.0, 0.0, 0.0),
                         ModuleBase::Vector3<double>(0.0, 5.0, 0.0),
                         ModuleBase::Vector3<double>(0.0, 0.0, 5.0),
                         {ModuleBase::Vector3<double>(0.0, 0.0, 0.0)});
    ASSERT_EQ(cubic.cell.symm.nrotk, 48);

    // Input_para defaults have td_vext = false with td_vext_dire = {1}, td_gauss_amp = {0.25}.
    // Disabled td_vext must not inject the default x-pulse direction when static_efield is along z.
    Input_para input;
    input.td_vext = false;
    input.static_efield = {0.0, 0.0, 0.05};
    input.symmetry_prec = 1.0e-6;

    const std::vector<int> conservative_ops = ModuleSymmetry::select_rt_field_operations(cubic.cell, input);
    EXPECT_EQ(conservative_ops.size(), 8U);
    expect_all_ops_preserve_field(cubic.cell, conservative_ops, ModuleBase::Vector3<double>(0.0, 0.0, 0.05));

    input.td_fixed_sewing_frame = true;
    const std::vector<int> fixed_frame_ops = ModuleSymmetry::select_rt_field_operations(cubic.cell, input);
    EXPECT_EQ(fixed_frame_ops, conservative_ops);

    // Zero pulse amplitude with td_vext = true and nonzero static_efield also works.
    input.td_vext = true;
    input.td_ttype = {0};
    input.td_vext_dire = {1};
    input.td_gauss_amp = {0.0};
    const std::vector<int> zero_pulse_ops = ModuleSymmetry::select_rt_field_operations(cubic.cell, input);
    EXPECT_EQ(zero_pulse_ops, conservative_ops);
}

TEST(RtFieldOperationsTest, StaticEfieldParallelAndPerpendicularToTdVext)
{
    ScopedUnitCell cubic(ModuleBase::Vector3<double>(5.0, 0.0, 0.0),
                         ModuleBase::Vector3<double>(0.0, 5.0, 0.0),
                         ModuleBase::Vector3<double>(0.0, 0.0, 5.0),
                         {ModuleBase::Vector3<double>(0.0, 0.0, 0.0)});
    ASSERT_EQ(cubic.cell.symm.nrotk, 48);

    Input_para pulse_only;
    pulse_only.td_vext = true;
    pulse_only.td_ttype = {0};
    pulse_only.td_vext_dire = {3};
    pulse_only.td_gauss_amp = {0.1};
    pulse_only.static_efield = {0.0, 0.0, 0.0};
    pulse_only.symmetry_prec = 1.0e-6;
    const std::vector<int> ops_pulse_z = ModuleSymmetry::select_rt_field_operations(cubic.cell, pulse_only);
    EXPECT_EQ(ops_pulse_z.size(), 8U);

    // Parallel static_efield along +z preserves the same 8-operation C4v subgroup.
    Input_para parallel = pulse_only;
    parallel.static_efield = {0.0, 0.0, 0.05};
    const std::vector<int> ops_parallel = ModuleSymmetry::select_rt_field_operations(cubic.cell, parallel);
    EXPECT_EQ(ops_parallel, ops_pulse_z);
    expect_all_ops_preserve_field(cubic.cell, ops_parallel, ModuleBase::Vector3<double>(0.0, 0.0, 1.0));

    // Antiparallel static_efield and pulse (step-off quench) must not cancel to an empty field list.
    Input_para antiparallel = pulse_only;
    antiparallel.static_efield = {0.0, 0.0, -0.1};
    const std::vector<int> ops_antiparallel = ModuleSymmetry::select_rt_field_operations(cubic.cell, antiparallel);
    EXPECT_EQ(ops_antiparallel, ops_pulse_z);

    // Perpendicular static_efield along x with pulse along z shrinks subgroup to the 2-op intersection
    // {E, mirror_y} preserving both x and z.
    Input_para perpendicular = pulse_only;
    perpendicular.static_efield = {0.05, 0.0, 0.0};
    const std::vector<int> ops_perp = ModuleSymmetry::select_rt_field_operations(cubic.cell, perpendicular);
    EXPECT_EQ(ops_perp.size(), 2U);
    expect_all_ops_preserve_field(cubic.cell, ops_perp, ModuleBase::Vector3<double>(0.0, 0.0, 1.0));
    expect_all_ops_preserve_field(cubic.cell, ops_perp, ModuleBase::Vector3<double>(1.0, 0.0, 0.0));
    for (const int op : ops_perp)
    {
        EXPECT_NE(std::find(ops_pulse_z.begin(), ops_pulse_z.end(), op), ops_pulse_z.end());
    }

    // Adding a y-component to static_efield with z-pulse shrinks further to identity {0}.
    Input_para oblique = pulse_only;
    oblique.static_efield = {0.05, 0.03, 0.0};
    const std::vector<int> ops_oblique = ModuleSymmetry::select_rt_field_operations(cubic.cell, oblique);
    EXPECT_EQ(ops_oblique, (std::vector<int>{0}));
}

TEST(RtFieldOperationsTest, FixedSewingFrameRetainsGlideUnderStaticEfieldAlone)
{
    ScopedUnitCell diamond(ModuleBase::Vector3<double>(0.0, 5.0, 5.0),
                           ModuleBase::Vector3<double>(5.0, 0.0, 5.0),
                           ModuleBase::Vector3<double>(5.0, 5.0, 0.0),
                           {ModuleBase::Vector3<double>(0.0, 0.0, 0.0),
                            ModuleBase::Vector3<double>(0.25, 0.25, 0.25)});
    ASSERT_EQ(diamond.cell.symm.nrotk, 48);

    Input_para input;
    input.td_vext = false;
    input.static_efield = {0.0, 0.0, 0.05};
    input.symmetry_prec = 1.0e-6;

    input.td_fixed_sewing_frame = false;
    const std::vector<int> conservative_ops = ModuleSymmetry::select_rt_field_operations(diamond.cell, input);
    EXPECT_EQ(conservative_ops.size(), 4U);
    expect_all_ops_preserve_field(diamond.cell, conservative_ops, ModuleBase::Vector3<double>(0.0, 0.0, 1.0));

    input.td_fixed_sewing_frame = true;
    const std::vector<int> complete_ops = ModuleSymmetry::select_rt_field_operations(diamond.cell, input);
    EXPECT_EQ(complete_ops.size(), 8U);
    expect_all_ops_preserve_field(diamond.cell, complete_ops, ModuleBase::Vector3<double>(0.0, 0.0, 1.0));

    // Finite-field Wilson imag_time handoff restricts oblique primitive-cell RT ops to
    // the 4 forward-string ops, while zero-static-field RT retains all 8 C4v ops.
    Input_para wilson_handoff = input;
    wilson_handoff.esolver_type = "tddft";
    wilson_handoff.scf_algorithm = "imag_time";
    wilson_handoff.imag_time_method = "wilson";
    const std::vector<int> forward_ops = ModuleSymmetry::select_rt_field_operations(diamond.cell, wilson_handoff);
    EXPECT_EQ(forward_ops.size(), 4U);
    expect_all_ops_preserve_field(diamond.cell, forward_ops, ModuleBase::Vector3<double>(0.0, 0.0, 1.0));

    Input_para zero_static_handoff = wilson_handoff;
    zero_static_handoff.static_efield = {0.0, 0.0, 0.0};
    zero_static_handoff.td_vext = true;
    zero_static_handoff.td_ttype = {0};
    zero_static_handoff.td_vext_dire = {3};
    zero_static_handoff.td_gauss_amp = {0.1};
    const std::vector<int> zero_static_ops
        = ModuleSymmetry::select_rt_field_operations(diamond.cell, zero_static_handoff);
    EXPECT_EQ(zero_static_ops.size(), 8U);
}

TEST(RtFieldOperationsTest, RejectsEmptyOrNonFiniteFieldConfiguration)
{
    ScopedUnitCell cubic(ModuleBase::Vector3<double>(5.0, 0.0, 0.0),
                         ModuleBase::Vector3<double>(0.0, 5.0, 0.0),
                         ModuleBase::Vector3<double>(0.0, 0.0, 5.0),
                         {ModuleBase::Vector3<double>(0.0, 0.0, 0.0)});

    Input_para empty_input;
    empty_input.td_vext = false;
    empty_input.static_efield = {0.0, 0.0, 0.0};
    EXPECT_THROW(ModuleSymmetry::select_rt_field_operations(cubic.cell, empty_input), std::invalid_argument);

    Input_para nan_input;
    nan_input.td_vext = false;
    nan_input.static_efield = {std::numeric_limits<double>::quiet_NaN(), 0.0, 0.05};
    EXPECT_THROW(ModuleSymmetry::select_rt_field_operations(cubic.cell, nan_input), std::invalid_argument);
}

} // namespace
