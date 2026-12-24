#include "source_base/constants.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_lcao/module_dftu/spinor_hubbard.h"
#include "source_lcao/module_rt/hubbard_current.h"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <complex>
#include <unordered_map>
#include <vector>

namespace
{
using Complex = std::complex<double>;

TEST(HgMergeContractTest, InputParameterHelpersAndDefaults)
{
    Input_para inp;
    EXPECT_EQ(inp.scf_algorithm, "diagonalization");
    EXPECT_FALSE(inp.static_hg());
    EXPECT_FALSE(inp.hg_symmetry);
    EXPECT_FALSE(inp.td_lowdin);
    EXPECT_EQ(inp.td_scf_nmax, -1);
    EXPECT_DOUBLE_EQ(inp.hg_it_step, 0.5);
    EXPECT_DOUBLE_EQ(inp.hg_it_thr, 1.0e-7);

    inp.esolver_type = "ksdft";
    inp.scf_algorithm = "hg_it";
    inp.hg_dc_field = {0.0, 0.0, 0.2};
    EXPECT_TRUE(inp.static_hg());

    const ModuleBase::Vector3<double> field_cart = inp.hg_field_cart();
    EXPECT_DOUBLE_EQ(field_cart.x, 0.0);
    EXPECT_DOUBLE_EQ(field_cart.y, 0.0);
    EXPECT_DOUBLE_EQ(field_cart.z, 0.2);

    const double expected_z = 0.2 * ModuleBase::BOHR_TO_A / ModuleBase::Ry_to_eV;
    const ModuleBase::Vector3<double> field_ry = inp.hg_field_ry_bohr();
    EXPECT_NEAR(field_ry.z, expected_z, 1.0e-15);

    inp.esolver_type = "tddft";
    inp.scf_algorithm = "hg_rt";
    EXPECT_FALSE(inp.static_hg());
    EXPECT_NEAR(inp.hg_field_ry_bohr().z, expected_z, 1.0e-15);
}

TEST(HgMergeContractTest, TdFieldManagerStaticHgAndDcBiasAdvance)
{
    Input_para static_inp;
    static_inp.esolver_type = "ksdft";
    static_inp.scf_algorithm = "hg_it";
    static_inp.hg_dc_field = {0.1, -0.05, 0.2};
    static_inp.mdp.md_dt = 0.05;
    static_inp.estep_per_md = 1;

    auto static_mgr = elecstate::create_td_field_manager(static_inp);
    ASSERT_NE(static_mgr, nullptr);
    EXPECT_TRUE(static_mgr->is_static_hg());
    EXPECT_EQ(static_mgr->gauge(), 2);
    static_mgr->prepare_sample(0);
    const ModuleBase::Vector3<double> expected_ha = static_inp.hg_field_ry_bohr() * 0.5;
    EXPECT_NEAR((static_mgr->efield_ha() - expected_ha).norm(), 0.0, 1.0e-15);

    Input_para rt_inp;
    rt_inp.esolver_type = "tddft";
    rt_inp.scf_algorithm = "hg_rt";
    rt_inp.td_stype = 2;
    rt_inp.td_vext = 0;
    rt_inp.hg_dc_field = {0.0, 0.0, 0.15};
    rt_inp.mdp.md_dt = 0.02;
    rt_inp.estep_per_md = 1;

    auto rt_mgr = elecstate::create_td_field_manager(rt_inp);
    ASSERT_NE(rt_mgr, nullptr);
    EXPECT_FALSE(rt_mgr->is_static_hg());
    EXPECT_EQ(rt_mgr->gauge(), 2);

    rt_mgr->prepare_arrival(0);
    const ModuleBase::Vector3<double> rt_bias_ha = rt_inp.hg_field_ry_bohr() * 0.5;
    EXPECT_NEAR((rt_mgr->efield_ha() - rt_bias_ha).norm(), 0.0, 1.0e-15);
    EXPECT_NEAR(rt_mgr->A_state_ha().norm(), 0.0, 1.0e-15);
    EXPECT_NEAR(rt_mgr->A_prop_ha().norm(), 0.0, 1.0e-15);

    rt_mgr->prepare_arrival(1);
    const double dt_ha = rt_inp.mdp.md_dt / ModuleBase::AU_to_FS;
    const ModuleBase::Vector3<double> expected_a1 = -rt_bias_ha * dt_ha;
    EXPECT_NEAR((rt_mgr->efield_ha() - rt_bias_ha).norm(), 0.0, 1.0e-15);
    EXPECT_NEAR((rt_mgr->A_state_ha() - expected_a1).norm(), 0.0, 1.0e-14);
    EXPECT_NEAR((rt_mgr->A_prop_ha() - 0.5 * expected_a1).norm(), 0.0, 1.0e-14);
}

TEST(HgMergeContractTest, SpinorHubbardHermiticityForceAndCurrentLayout)
{
    const int width = 3;
    const double U = 0.4;
    const std::vector<int> rows = {0, 1};
    const std::vector<int> cols = {0, 1};

    std::unordered_map<int, std::vector<double>> left;
    std::unordered_map<int, std::vector<double>> right;
    // Value + (dx, dy, dz) derivatives for width=3.
    left[0] = {0.6, -0.3, 0.2, 0.1, -0.2, 0.05, -0.15, 0.25, -0.1, 0.08, 0.12, -0.04};
    right[0] = {0.5, 0.4, -0.1, -0.07, 0.11, 0.09, 0.03, -0.06, 0.14, -0.05, 0.02, 0.13};

    const Complex density[4] = {
        Complex(0.7, 0.0), Complex(0.15, -0.2),
        Complex(0.15, 0.2), Complex(0.4, 0.0)
    };

    hamilt::spinor_hubbard::Matrix occ(4 * width * width, Complex(0.0, 0.0));
    hamilt::spinor_hubbard::project(width, rows, cols, left, right, density, occ);

    hamilt::spinor_hubbard::Matrix pot;
    const double corr = hamilt::spinor_hubbard::potential(occ, width, U, pot);
    EXPECT_GT(corr, 0.0);
    ASSERT_EQ(pot.size(), static_cast<std::size_t>(4 * width * width));

    for (int s = 0; s < 2; ++s)
    {
        for (int t = 0; t < 2; ++t)
        {
            for (int m = 0; m < width; ++m)
            {
                for (int n = 0; n < width; ++n)
                {
                    const Complex v_ij = pot[hamilt::spinor_hubbard::index(s, t, m, n, width)];
                    const Complex v_ji = pot[hamilt::spinor_hubbard::index(t, s, n, m, width)];
                    EXPECT_NEAR(std::abs(v_ij - std::conj(v_ji)), 0.0, 1.0e-14);
                }
            }
        }
    }

    double f_orb[3] = {0.0, 0.0, 0.0};
    double f_proj[3] = {0.0, 0.0, 0.0};
    const std::array<double, 3> dr1 = {0.5, -0.2, 0.3};
    const std::array<double, 3> dr2 = {-0.4, 0.1, 0.2};
    hamilt::spinor_hubbard::derivative(width, rows, cols, left, right, density, pot, dr1, dr2, f_orb, f_proj, nullptr);
    for (int d = 0; d < 3; ++d)
    {
        EXPECT_NEAR(f_orb[d] + f_proj[d], 0.0, 1.0e-15);
    }

    // Verify spinor_hubbard potential storage matches ModuleRT::hubbard_commutator layout.
    ModuleRT::HubbardProjectorMoments m_left;
    ModuleRT::HubbardProjectorMoments m_right;
    for (int c = 0; c < 4; ++c)
    {
        m_left[c].assign(left[0].begin() + c * width, left[0].begin() + (c + 1) * width);
        m_right[c].assign(right[0].begin() + c * width, right[0].begin() + (c + 1) * width);
    }
    const auto vel01 = ModuleRT::hubbard_commutator(m_left, m_right, pot, 2, 0, 1);
    const auto vel10 = ModuleRT::hubbard_commutator(m_right, m_left, pot, 2, 1, 0);
    for (int d = 0; d < 3; ++d)
    {
        EXPECT_NEAR(std::abs(vel01[d] - std::conj(vel10[d])), 0.0, 1.0e-14);
    }

    // Verify TD10 conjugated DM(R) convention on a +y spinor |psi> = (1, i)/sqrt(2):
    // physical P = 0.5 * [[1, -i], [i, 1]], TD10 stored D = conj(P) = 0.5 * [[1, i], [-i, 1]].
    std::unordered_map<int, std::vector<double>> unit_overlap;
    unit_overlap[0] = {1.0, 1.0, 0.0, 0.0};
    const Complex d_plus_y[4] = {
        Complex(0.5, 0.0), Complex(0.0, 0.5),
        Complex(0.0, -0.5), Complex(0.5, 0.0)
    };
    hamilt::spinor_hubbard::Matrix occ_y(4, Complex(0.0, 0.0));
    hamilt::spinor_hubbard::project(1, rows, cols, unit_overlap, unit_overlap, d_plus_y, occ_y);
    EXPECT_NEAR(std::abs(occ_y[hamilt::spinor_hubbard::index(0, 1, 0, 0, 1)] - Complex(0.0, -0.5)), 0.0, 1.0e-15);
    hamilt::spinor_hubbard::Matrix pot_y;
    hamilt::spinor_hubbard::potential(occ_y, 1, U, pot_y);
    EXPECT_NEAR(std::abs(pot_y[hamilt::spinor_hubbard::index(0, 1, 0, 0, 1)] - Complex(0.0, 0.5 * U)), 0.0, 1.0e-15);
    double fy_orb[3] = {0.0, 0.0, 0.0};
    double fy_proj[3] = {0.0, 0.0, 0.0};
    hamilt::spinor_hubbard::derivative(1, rows, cols, unit_overlap, unit_overlap, d_plus_y, pot_y,
                                       dr1, dr2, fy_orb, fy_proj, nullptr);
    EXPECT_NEAR(fy_orb[0], -0.5 * U, 1.0e-15);
}
} // namespace
