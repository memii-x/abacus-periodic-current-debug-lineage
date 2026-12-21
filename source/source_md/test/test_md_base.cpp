#include "source_base/constants.h"
#include "source_base/parallel_cell.h"
#include "source_cell/domain_decomposition.h"
#include "source_esolver/esolver_lj.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_io/module_restart/td_generation.h"
#include "source_md/md_func.h"
#include "source_md/verlet.h"

#include <gtest/gtest.h>
#include <cstdio>
#include <fstream>

namespace
{
class BathTemperatureTest : public testing::Test
{
  protected:
    Input_para input;
    MDCell cell;
    DomainDecomposition decomposition;
    ModuleESolver::ESolver_LJ solver;

    void SetUp() override
    {
        input.mdp.md_type = "nvt";
        input.mdp.md_thermostat = "rescale_v";
        input.mdp.md_nraise = 1;
        input.mdp.md_nstep = 4;
        input.mdp.md_out_force = false;
        input.mdp.lj_rcut = {1.0};
        input.mdp.lj_epsilon = {0.01};
        input.mdp.lj_sigma = {1.0};
        ModuleBase::Matrix3 lattice;
        std::vector<LocalAtom> atoms(2);
        atoms[0].vel.x = 0.03;
        atoms[1].vel.x = -0.03;
        atoms[1].frac.x = 0.5;
        atoms[1].cart.x = 0.5;
        atoms[1].type_index = 1;
        const auto domain = ModuleBase::world_comm_domain();
        cell.initialize_from_owned_atoms(lattice, lattice, 10.0, 1000.0, 2, atoms,
                                         {"X"}, {1.0}, {2}, 0.0, domain);
        decomposition.init(domain, lattice, 10.0, 0.0, 0.0);
        solver.before_all_runners(cell, input);
    }

    double rescale_at_midpoint(const std::string& read_prefix)
    {
        Verlet integrator(input.mdp, false, true, 0, cell);
        MD_base& run = integrator;
        run.setup(&solver, read_prefix, decomposition);
        run.step_ = 2 - run.step_rst_;
        run.second_half();
        double kinetic = 0.0;
        return MD_func::current_temp(kinetic, cell, run.frozen_freedom_);
    }
};

TEST_F(BathTemperatureTest, DefaultEndpointUsesSuppliedVelocities)
{
    const double speed = cell.owned_atoms()[0].vel.x;
    // Two unit masses moving oppositely have three internal degrees of freedom.
    const double expected = 2.0 * speed * speed / 3.0;
    EXPECT_NEAR(rescale_at_midpoint(""), expected, 1e-14);
}

TEST_F(BathTemperatureTest, CommitMovingPbeOnlyWithMatchingClockAndPrivateCharge)
{
    input.mdp.md_type = "nve";
    Verlet integrator(input.mdp, false, true, 0, cell);
    const std::string prefix = "td_generation_test_";
    const std::string marker = prefix + "Restart_md.txt";
    const std::string field = prefix + "Restart_td.txt";
    const std::string charge = prefix + "sample-CHARGE-DENSITY.restart";
    const auto history = [&](int q) {
        const auto name = prefix + "Restart_density_" + std::to_string(q) + ".bin";
        std::ofstream out(name, std::ios::binary);
        const int header[] = {0x52544432, q};
        out.write(reinterpret_cast<const char*>(header), sizeof(header));
    };
    integrator.step_ = 1;
    integrator.step_rst_ = 0;
    history(5);
    std::ofstream(field) << "5 4 2 0.2 0\n0 0 0\n1 2 3\n";
    std::ofstream(charge) << "old";
    integrator.write_spatial_restart(prefix, "sample", 5, 1, 1, 1);
    integrator.step_ = 2;
    history(10);
    std::ofstream(charge) << "later";
    for (const auto* bad : {"9 8 2", "10 8 2", "10 9 1"})
    {
        std::ofstream(field) << bad << " 0.2 0\n0 0 0\n1 2 3\n";
        EXPECT_THROW(integrator.write_spatial_restart(prefix, "sample", 5, 1, 1, 1), std::runtime_error);
    }
    ModuleIO::TDGeneration generation;
    std::ifstream in(marker);
    ASSERT_TRUE(generation.read(in));
    EXPECT_EQ(5, generation.q);
    EXPECT_EQ(1, generation.force);
    EXPECT_EQ(3, generation.charge_bytes);
    in.close();
    const std::string saved = prefix + generation.charge_prefix() + "-CHARGE-DENSITY.restart";
    std::string bytes;
    std::ifstream(saved) >> bytes;
    EXPECT_EQ("old", bytes);
    for (const auto& path : {field, marker, charge, saved, prefix + "Restart_density_5.bin",
                             prefix + "Restart_density_10.bin"})
    {
        std::remove(path.c_str());
    }
}

TEST_F(BathTemperatureTest, RestartResolvesDefaultAfterLoadingInitialTemperature)
{
    const std::string prefix = "bath_temperature_test_";
    const std::string filename = prefix + "Restart_md.txt";
    const double saved_temperature = 0.002;
    {
        std::ofstream output(filename);
        ASSERT_TRUE(output);
        output << 1 << '\n' << saved_temperature << '\n';
    }
    input.mdp.md_restart = true;
    EXPECT_NEAR(rescale_at_midpoint(prefix), saved_temperature, 1e-14);
    input.mdp.md_tlast = 2.0 * saved_temperature * ModuleBase::Hartree_to_K;
    EXPECT_NEAR(rescale_at_midpoint(prefix), 1.5 * saved_temperature, 1e-14);
    std::remove(filename.c_str());
}
} // namespace
