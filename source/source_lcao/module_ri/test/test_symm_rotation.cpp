#include "source_lcao/module_ri/module_exx_symmetry/symm_rotation.h"
#include <gtest/gtest.h>
#include <complex>

namespace ModuleSymmetry
{
class SymmetrySewingGeometryTestAccess
{
public:
    static void prepare_atom_map(Symmetry& symmetry, const Atom* atoms) { symmetry.set_atom_map(atoms); }
};
}

TEST(RtExchangeSector, FiniteFieldComplexPBlocksAndIdentityCacheRebuild)
{
    UnitCell cell;
    Atom atom;
    cell.atoms = &atom;
    cell.nat = 1;
    cell.ntype = 1;
    cell.lmax = 1;
    cell.latvec = ModuleBase::Matrix3();
    cell.st.iat2it = new int[1]{0};
    cell.st.iat2ia = new int[1]{0};
    atom.na = 1;
    atom.nw = 3;
    atom.iw2l = {1, 1, 1};
    atom.taud = {{0, 0, 0}};
    int counts[1] = {1};
    int starts[1] = {0};
    double positions[3] = {};
    double rotated[3] = {};
    auto& symmetry = cell.symm;
    symmetry.nat = 1;
    symmetry.ntype = 1;
    symmetry.na = counts;
    symmetry.istart = starts;
    symmetry.newpos = positions;
    symmetry.rotpos = rotated;
    symmetry.nrotk = 2;
    symmetry.gmatrix[0] = ModuleBase::Matrix3();
    symmetry.gmatrix[1] = ModuleBase::Matrix3(-1, 0, 0, 0, -1, 0, 0, 0, 1);
    symmetry.gtrans[0] = {0, 0, 0};
    symmetry.gtrans[1] = {0, 0, 0};
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry, &atom);
    ModuleSymmetry::Symmetry_rotation rotation;
    const ModuleSymmetry::TC period{{3, 3, 3}};
    const std::vector<int> operations = {0, 1};
    rotation.prepare_unitary_realspace(cell, period, operations);
    using Complex = std::complex<double>;
    using Blocks = std::map<int, std::map<std::pair<int, ModuleSymmetry::TC>, RI::Tensor<Complex>>>;
    Blocks complete;
    for (int x = -1; x <= 1; ++x)
    {
        for (int y = -1; y <= 1; ++y)
        {
            for (int z = -1; z <= 1; ++z)
            {
                const ModuleSymmetry::TC r{{x, y, z}};
                const double u[3] = {double(z), double(x), double(y)};
                const double v[3] = {0, double(x), -double(y)};
                const Complex phase = std::exp(Complex(0, .23 * z));
                RI::Tensor<Complex> tensor({3, 3});
                for (int i = 0; i < 3; ++i)
                {
                    for (int j = 0; j < 3; ++j)
                    {
                        tensor(i, j) = phase * Complex(u[i] * u[j], u[i] * v[j] - v[i] * u[j]);
                    }
                }
                complete[0][{0, r}] = tensor;
            }
        }
    }
    Blocks irreducible;
    for (const auto& pair : rotation.get_irreducible_sector())
    {
        for (const auto& r : pair.second) { irreducible[0][{0, r}] = complete.at(0).at({0, r}); }
    }
    EXPECT_EQ(irreducible.at(0).size(), 15U);
    const auto restored = rotation.restore_HR(symmetry, &atom, cell.st, 'H', irreducible);
    ASSERT_EQ(restored.at(0).size(), complete.at(0).size());
    for (const auto& entry : complete.at(0))
    {
        const auto& actual = restored.at(0).at(entry.first);
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < 3; ++j) { EXPECT_NEAR(std::abs(actual(i, j)-entry.second(i, j)), 0, 2e-14); }
        }
    }
    const std::vector<int> identity = {0};
    rotation.prepare_unitary_realspace(cell, period, identity);
    EXPECT_EQ(rotation.get_irreducible_sector().at({0, 0}).size(), 27U);
    const ModuleSymmetry::TC smaller{{1, 1, 1}};
    rotation.prepare_unitary_realspace(cell, smaller, operations);
    EXPECT_EQ(rotation.get_irreducible_sector().at({0, 0}).size(), 1U);
    cell.atoms = nullptr;
}
