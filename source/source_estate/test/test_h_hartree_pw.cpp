#include "source_estate/module_pot/h_hartree_pw.h"
#include "source_base/constants.h"

#include "gtest/gtest.h"

#include <cmath>
#include <vector>

// Uses real serial PW transforms; the existing potential fixture provides
// geometry constructor stubs. No material inputs or scheduler are involved.
TEST(HartreeProbe, AnalyticFFTAndEnergyIsolation)
{
    ModulePW::PW_Basis basis("cpu", "double");
    const ModuleBase::Matrix3 lattice(1, 0, 0, 0, 1, 0, 0, 0, 1);
    basis.initgrids(4.0, lattice, 8, 8, 8);
    basis.initparameters(false, 20.0, 1, false);
    basis.setuptransform();
    basis.collect_local_pw();
    basis.collect_uniqgg();
    UnitCell cell;
    cell.omega = 64.0;
    cell.tpiba2 = ModuleBase::TWO_PI * ModuleBase::TWO_PI / 16.0;
    const double factor = ModuleBase::e2 * ModuleBase::FOUR_PI / cell.tpiba2;
    const double saved_energy = elecstate::H_Hartree_pw::hartree_energy;
    const double sentinel = 123.456;
    for (const int nspin : {1, 2, 4})
    {
        std::vector<std::vector<double>> rho(nspin, std::vector<double>(basis.nrxx));
        std::vector<const double*> pointers;
        for (int spin = 0; spin < nspin; ++spin)
        {
            pointers.push_back(rho[spin].data());
            for (int ir = 0; ir < basis.nrxx; ++ir)
            {
                const int ix = ir / (basis.ny * basis.nz);
                const double phase = ModuleBase::TWO_PI * ix / basis.nx;
                const double amplitude = spin == 0 ? 0.04 : 0.03;
                rho[spin][ir] = 1.0 + amplitude * std::cos(phase);
            }
        }
        const auto original = rho;
        const double amplitude = nspin == 2 ? 0.07 : 0.04;
        const double expected_energy = 0.25 * cell.omega * factor * amplitude * amplitude;
        double probe_energy = -1.0;
        elecstate::H_Hartree_pw::hartree_energy = sentinel;
        const auto probe = elecstate::H_Hartree_pw::evaluate_hartree(
            cell, &basis, nspin, pointers.data(), probe_energy);
        EXPECT_DOUBLE_EQ(elecstate::H_Hartree_pw::hartree_energy, sentinel);
        EXPECT_NEAR(probe_energy, expected_energy, 1e-12);
        EXPECT_EQ(rho, original);
        const auto legacy = elecstate::H_Hartree_pw::v_hartree(cell, &basis, nspin, pointers.data());
        EXPECT_NEAR(elecstate::H_Hartree_pw::hartree_energy, probe_energy, 1e-12);
        for (int spin = 0; spin < nspin; ++spin)
        {
            for (int ir = 0; ir < basis.nrxx; ++ir)
            {
                const int ix = ir / (basis.ny * basis.nz);
                const double phase = ModuleBase::TWO_PI * ix / basis.nx;
                const double expected = nspin == 4 && spin != 0
                    ? 0.0 : factor * amplitude * std::cos(phase);
                EXPECT_NEAR(probe(spin, ir), expected, 1e-12);
                EXPECT_DOUBLE_EQ(probe(spin, ir), legacy(spin, ir));
            }
        }
    }
    elecstate::H_Hartree_pw::hartree_energy = saved_energy;
}
