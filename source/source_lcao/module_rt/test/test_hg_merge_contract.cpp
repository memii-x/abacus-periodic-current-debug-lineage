#include "source_base/constants.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_io/module_restart/td_generation.h"
#include "source_lcao/module_dftu/spinor_hubbard.h"
#include "source_lcao/module_rt/hubbard_current.h"
#include "source_lcao/module_rt/zone_policy.h"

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
    EXPECT_EQ(inp.imag_time_method, "wilson");
    EXPECT_FALSE(inp.uses_imag_time());
    EXPECT_FALSE(inp.static_imag_time());
    EXPECT_FALSE(inp.rt_imag_time());
    EXPECT_FALSE(inp.td_lowdin);
    EXPECT_EQ(inp.td_scf_nmax, -1);
    EXPECT_DOUBLE_EQ(inp.imag_time_step, 0.5);
    EXPECT_DOUBLE_EQ(inp.imag_time_thr, 1.0e-7);

    inp.esolver_type = "ksdft";
    inp.scf_algorithm = "imag_time";
    inp.static_efield = {0.0, 0.0, 0.2};
    EXPECT_TRUE(inp.uses_imag_time());
    EXPECT_TRUE(inp.static_imag_time());
    EXPECT_FALSE(inp.rt_imag_time());

    const ModuleBase::Vector3<double> field_cart = inp.static_efield_cart();
    EXPECT_DOUBLE_EQ(field_cart.x, 0.0);
    EXPECT_DOUBLE_EQ(field_cart.y, 0.0);
    EXPECT_DOUBLE_EQ(field_cart.z, 0.2);

    const double expected_z = 0.2 * ModuleBase::BOHR_TO_A / ModuleBase::Ry_to_eV;
    const ModuleBase::Vector3<double> field_ry = inp.static_efield_ry_bohr();
    EXPECT_NEAR(field_ry.z, expected_z, 1.0e-15);

    inp.esolver_type = "tddft";
    EXPECT_TRUE(inp.uses_imag_time());
    EXPECT_FALSE(inp.static_imag_time());
    EXPECT_TRUE(inp.rt_imag_time());
    EXPECT_NEAR(inp.static_efield_ry_bohr().z, expected_z, 1.0e-15);

    inp.imag_time_method = "fft";
    EXPECT_EQ(inp.imag_time_method, "fft");
}

TEST(HgMergeContractTest, TdFieldManagerStaticHgAndDcBiasAdvance)
{
    Input_para static_inp;
    static_inp.esolver_type = "ksdft";
    static_inp.scf_algorithm = "imag_time";
    static_inp.static_efield = {0.1, -0.05, 0.2};
    static_inp.mdp.md_dt = 0.05;
    static_inp.estep_per_md = 1;

    auto static_mgr = elecstate::create_td_field_manager(static_inp);
    ASSERT_NE(static_mgr, nullptr);
    EXPECT_TRUE(static_mgr->is_static_hg());
    EXPECT_EQ(static_mgr->gauge(), 2);
    static_mgr->prepare_sample(0);
    const ModuleBase::Vector3<double> expected_ha = static_inp.static_efield_ry_bohr() * 0.5;
    EXPECT_NEAR((static_mgr->efield_ha() - expected_ha).norm(), 0.0, 1.0e-15);

    Input_para rt_inp;
    rt_inp.esolver_type = "tddft";
    rt_inp.scf_algorithm = "imag_time";
    rt_inp.td_stype = 2;
    rt_inp.td_vext = 0;
    rt_inp.static_efield = {0.0, 0.0, 0.15};
    rt_inp.mdp.md_dt = 0.02;
    rt_inp.estep_per_md = 1;

    auto rt_mgr = elecstate::create_td_field_manager(rt_inp);
    ASSERT_NE(rt_mgr, nullptr);
    EXPECT_FALSE(rt_mgr->is_static_hg());
    EXPECT_EQ(rt_mgr->gauge(), 2);

    rt_mgr->prepare_arrival(0);
    const ModuleBase::Vector3<double> rt_bias_ha = rt_inp.static_efield_ry_bohr() * 0.5;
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

TEST(HgMergeContractTest, DiscreteBerryLinkEnergyMatchesAnalyticGradient)
{
    // Verify -w * Im log det(C_l^H B C_r) matches the Wirtinger link gradient
    // G_l = +i * 0.5 * w * B C_r M^{-1}, G_r = -i * 0.5 * w * B^H C_l M^{-H}
    // under directional finite differences for a 2-band occupied manifold in n=4 AOs.
    const int n = 4;
    const int o = 2;
    const double weight = 0.73;
    const std::vector<Complex> b_mat = {
        Complex(1.0, 0.05),  Complex(0.12, -0.04), Complex(-0.07, 0.02), Complex(0.03, 0.06),
        Complex(0.08, 0.03), Complex(0.95, -0.02), Complex(0.11, 0.05),  Complex(-0.04, 0.01),
        Complex(-0.05, 0.04), Complex(0.09, -0.06), Complex(1.02, 0.01), Complex(0.14, -0.03),
        Complex(0.02, -0.05), Complex(-0.06, 0.03), Complex(0.10, 0.04), Complex(0.98, -0.04)
    };
    const std::vector<Complex> c_l = {
        Complex(0.7, 0.1),  Complex(-0.2, 0.3), Complex(0.4, -0.1), Complex(0.1, 0.5),
        Complex(-0.3, 0.2), Complex(0.6, -0.1), Complex(0.2, 0.4),  Complex(-0.4, 0.2)
    };
    const std::vector<Complex> c_r = {
        Complex(0.65, -0.15), Complex(0.25, 0.2),  Complex(-0.3, 0.35), Complex(0.2, -0.4),
        Complex(0.15, 0.4),   Complex(0.55, 0.25), Complex(0.35, -0.2), Complex(0.3, 0.35)
    };
    const std::vector<Complex> dc_l = {
        Complex(0.11, -0.07), Complex(0.05, 0.09),  Complex(-0.08, 0.04), Complex(0.06, -0.03),
        Complex(-0.04, 0.08), Complex(0.07, -0.06), Complex(0.03, 0.05),  Complex(-0.09, 0.02)
    };
    const std::vector<Complex> dc_r = {
        Complex(-0.06, 0.05), Complex(0.08, -0.04), Complex(0.04, 0.07),  Complex(-0.05, -0.06),
        Complex(0.09, -0.03), Complex(-0.07, 0.06), Complex(0.05, -0.08), Complex(0.04, 0.07)
    };
    auto mat_mul = [](int m, int k_dim, int p, const std::vector<Complex>& a, const std::vector<Complex>& b,
                      bool adj_a, bool adj_b) {
        std::vector<Complex> out(static_cast<std::size_t>(m) * p, Complex(0.0, 0.0));
        for (int j = 0; j < p; ++j)
        {
            for (int i = 0; i < m; ++i)
            {
                Complex acc(0.0, 0.0);
                for (int t = 0; t < k_dim; ++t)
                {
                    const Complex av = adj_a ? std::conj(a[t + i * k_dim]) : a[i + t * m];
                    const Complex bv = adj_b ? std::conj(b[j + t * p]) : b[t + j * k_dim];
                    acc += av * bv;
                }
                out[i + j * m] = acc;
            }
        }
        return out;
    };
    auto eval_energy = [&](const std::vector<Complex>& cl, const std::vector<Complex>& cr) {
        const auto bc = mat_mul(n, n, o, b_mat, cr, false, false);
        const auto m = mat_mul(o, n, o, cl, bc, true, false);
        const Complex det = m[0] * m[3] - m[1] * m[2];
        return -weight * std::arg(det);
    };
    const auto bc = mat_mul(n, n, o, b_mat, c_r, false, false);
    const auto m = mat_mul(o, n, o, c_l, bc, true, false);
    const Complex det = m[0] * m[3] - m[1] * m[2];
    const std::vector<Complex> inv = {m[3] / det, -m[1] / det, -m[2] / det, m[0] / det};
    const auto g_l_raw = mat_mul(n, o, o, bc, inv, false, false);
    const auto bh_cl = mat_mul(n, n, o, b_mat, c_l, true, false);
    const auto g_r_raw = mat_mul(n, o, o, bh_cl, inv, false, true);

    double analytic_deriv = 0.0;
    for (std::size_t i = 0; i < c_l.size(); ++i)
    {
        const Complex g_l = Complex(0.0, 0.5 * weight) * g_l_raw[i];
        const Complex g_r = Complex(0.0, -0.5 * weight) * g_r_raw[i];
        analytic_deriv += 2.0 * std::real(std::conj(dc_l[i]) * g_l + std::conj(dc_r[i]) * g_r);
    }
    const double eps = 1.0e-6;
    std::vector<Complex> cl_p(c_l.size());
    std::vector<Complex> cl_m(c_l.size());
    std::vector<Complex> cr_p(c_r.size());
    std::vector<Complex> cr_m(c_r.size());
    for (std::size_t i = 0; i < c_l.size(); ++i)
    {
        cl_p[i] = c_l[i] + eps * dc_l[i];
        cl_m[i] = c_l[i] - eps * dc_l[i];
        cr_p[i] = c_r[i] + eps * dc_r[i];
        cr_m[i] = c_r[i] - eps * dc_r[i];
    }
    const double fd_deriv = (eval_energy(cl_p, cr_p) - eval_energy(cl_m, cr_m)) / (2.0 * eps);
    EXPECT_NEAR(analytic_deriv, fd_deriv, 1.0e-9);
}

TEST(HgMergeContractTest, FiniteFieldBfgsAndTdGenerationExclusion)
{
    Input_para inp;
    inp.esolver_type = "ksdft";
    inp.calculation = "relax";
    inp.relax_method = {"bfgs", "2"};
    EXPECT_FALSE(inp.uses_imag_time_bfgs());

    inp.scf_algorithm = "imag_time";
    EXPECT_TRUE(inp.uses_imag_time_bfgs());

    inp.calculation = "scf";
    EXPECT_FALSE(inp.uses_imag_time_bfgs());

    inp.calculation = "relax";
    inp.relax_method = {"cg", "2"};
    EXPECT_FALSE(inp.uses_imag_time_bfgs());

    Input_para rt_ord;
    rt_ord.esolver_type = "tddft";
    rt_ord.calculation = "md";
    rt_ord.mdp.md_type = "nve";
    rt_ord.mdp.md_restart = true;
    rt_ord.td_stype = 2;
    rt_ord.nspin = 1;
    rt_ord.scf_algorithm = "diagonalization";
    EXPECT_TRUE(ModuleIO::TDGeneration::ordinary(rt_ord));
    rt_ord.scf_algorithm = "imag_time";
    EXPECT_FALSE(ModuleIO::TDGeneration::ordinary(rt_ord));

    Input_para rt_chk = rt_ord;
    rt_chk.basis_type = "lcao";
    rt_chk.device = "cpu";
    rt_chk.precision = "double";
    rt_chk.gint_precision = "double";
    rt_chk.dft_functional = "pbe";
    rt_chk.smearing_method = "fixed";
    rt_chk.propagator = 3;
    rt_chk.td_orthonormalize = true;
    rt_chk.td_orthonormalize_every = 1;
    rt_chk.cal_force = true;
    rt_chk.symmetry = "-1";
    rt_chk.kpar = 1;
    rt_chk.bndpar = 1;
    rt_chk.scf_algorithm = "diagonalization";
    EXPECT_TRUE(module_rt::zone_policy::density_checkpoint(rt_chk));
    rt_chk.scf_algorithm = "imag_time";
    EXPECT_FALSE(module_rt::zone_policy::density_checkpoint(rt_chk));

    Input_para rt_spinor;
    rt_spinor.esolver_type = "tddft";
    rt_spinor.calculation = "md";
    rt_spinor.basis_type = "lcao";
    rt_spinor.mdp.md_type = "nve";
    rt_spinor.device = "cpu";
    rt_spinor.precision = "double";
    rt_spinor.gint_precision = "double";
    rt_spinor.dft_functional = "pbe";
    rt_spinor.nspin = 4;
    rt_spinor.lspinorb = true;
    rt_spinor.dft_plus_u = 0;
    rt_spinor.td_stype = 2;
    rt_spinor.propagator = 3;
    rt_spinor.td_orthonormalize = true;
    rt_spinor.td_orthonormalize_every = 1;
    rt_spinor.symmetry = "-1";
    rt_spinor.kpar = 1;
    rt_spinor.bndpar = 1;
    rt_spinor.smearing_method = "fixed";
    rt_spinor.scf_algorithm = "diagonalization";
    EXPECT_TRUE(ModuleIO::TDGeneration::ordinary_spinor(rt_spinor));
    rt_spinor.scf_algorithm = "imag_time";
    EXPECT_FALSE(ModuleIO::TDGeneration::ordinary_spinor(rt_spinor));

    rt_spinor.dft_plus_u = 1;
    rt_spinor.scf_algorithm = "imag_time";
    EXPECT_TRUE(module_rt::zone_policy::hg_spinor_u(rt_spinor));
    EXPECT_FALSE(module_rt::zone_policy::hg_spinor_u_mixing_dmr(rt_spinor));
    rt_spinor.mixing_restart = 1e-3;
    rt_spinor.mixing_dmr = true;
    EXPECT_TRUE(module_rt::zone_policy::hg_spinor_u_mixing_dmr(rt_spinor));
    rt_spinor.scf_algorithm = "diagonalization";
    EXPECT_FALSE(module_rt::zone_policy::hg_spinor_u(rt_spinor));
    EXPECT_FALSE(module_rt::zone_policy::hg_spinor_u_mixing_dmr(rt_spinor));
}
} // namespace
