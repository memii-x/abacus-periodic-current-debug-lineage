#include <algorithm>
#include <cmath>
#include <cstddef>
#include <complex>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

#include "mpi.h"
#include "gtest/gtest.h"

#include "source_base/constants.h"
#include "source_base/global_variable.h"
#include "source_base/matrix3.h"
#include "source_base/parallel_2d.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/timer.h"
#include "source_cell/atom_spec.h"
#include "source_cell/module_symmetry/symm_other.h"
#include "source_cell/module_symmetry/symmetry_basic.h"
#include "source_cell/unitcell_data.h"
#include "source_io/module_parameter/parameter.h"
#include "source_lcao/module_ri/abfs-vector3_order.h"

// Include the dependency class definitions first.  The test-only visibility
// shim then exposes only the already-defined classes used to seed a minimal
// restoration service; it does not alter their object layout.
#define private public
#define protected public
#include "source_cell/module_symmetry/symmetry.h"
#include "source_lcao/module_ri/module_exx_symmetry/irreducible_sector.h"
#include "source_lcao/module_ri/module_exx_symmetry/symmetry_rotation.h"
#include "source_lcao/module_rt/td_kpoint_symmetry.h"
#undef protected
#undef private

class TestParameters
{
  public:
    static void set_nspin_and_nlocal(const int nspin, const int nlocal)
    {
        PARAM.input.nspin = nspin;
        PARAM.sys.nlocal = nlocal;
    }
};

namespace
{

using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

void set_environment(const char* name, const std::string& value)
{
#ifdef _WIN32
    ASSERT_EQ(_putenv_s(name, value.c_str()), 0);
#else
    ASSERT_EQ(setenv(name, value.c_str(), 1), 0);
#endif
}

class ScopedEnvironment
{
  public:
    explicit ScopedEnvironment(const char* name) : name_(name)
    {
        const char* previous = std::getenv(name_.c_str());
        if (previous != nullptr)
        {
            had_previous_ = true;
            previous_ = previous;
        }
    }

    ~ScopedEnvironment()
    {
#ifdef _WIN32
        if (had_previous_)
        {
            _putenv_s(name_.c_str(), previous_.c_str());
        }
        else
        {
            _putenv_s(name_.c_str(), "");
        }
#else
        if (had_previous_)
        {
            setenv(name_.c_str(), previous_.c_str(), 1);
        }
        else
        {
            unsetenv(name_.c_str());
        }
#endif
    }

  private:
    std::string name_;
    std::string previous_;
    bool had_previous_ = false;
};

Complex matrix_at(const Matrix& matrix, const int row, const int col)
{
    return matrix[static_cast<std::size_t>(col * 2 + row)];
}

Matrix expected_sewn_matrix(const Matrix& ordinary,
                            const ModuleBase::Vector3<double>& A_cart,
                            const UnitCell& ucell)
{
    const double factor = ucell.lat0 / ModuleBase::TWO_PI;
    const double Ax = factor * (A_cart.x * ucell.latvec.e11
                                + A_cart.y * ucell.latvec.e12
                                + A_cart.z * ucell.latvec.e13);
    const double Ay = factor * (A_cart.x * ucell.latvec.e21
                                + A_cart.y * ucell.latvec.e22
                                + A_cart.z * ucell.latvec.e23);
    const double Az = factor * (A_cart.x * ucell.latvec.e31
                                + A_cart.y * ucell.latvec.e32
                                + A_cart.z * ucell.latvec.e33);
    std::vector<Complex> phase(2, Complex(1.0, 0.0));
    for (int iat = 0; iat < ucell.st.nat; ++iat)
    {
        const int it = ucell.st.iat2it[iat];
        const int ia = ucell.st.iat2ia[iat];
        const auto& tau = ucell.atoms[it].taud[ia];
        const double arg = ModuleBase::TWO_PI * (Ax * tau.x + Ay * tau.y + Az * tau.z);
        const Complex atom_phase(std::cos(arg), std::sin(arg));
        const int start = ucell.atoms[it].stapos_wf + ia * ucell.atoms[it].nw;
        for (int iw = 0; iw < ucell.atoms[it].nw; ++iw)
        {
            phase[static_cast<std::size_t>(start + iw)] = atom_phase;
        }
    }

    Matrix sewn(ordinary.size(), Complex(0.0, 0.0));
    for (int col = 0; col < 2; ++col)
    {
        for (int row = 0; row < 2; ++row)
        {
            sewn[static_cast<std::size_t>(col * 2 + row)]
                = std::conj(phase[static_cast<std::size_t>(row)])
                  * matrix_at(ordinary, row, col)
                  * phase[static_cast<std::size_t>(col)];
        }
    }
    return sewn;
}

Matrix expected_rotated_density(const Matrix& density,
                                const Matrix& sewing,
                                const int star_size)
{
    Matrix result(4, Complex(0.0, 0.0));
    for (int col = 0; col < 2; ++col)
    {
        for (int row = 0; row < 2; ++row)
        {
            Complex value(0.0, 0.0);
            for (int k = 0; k < 2; ++k)
            {
                for (int l = 0; l < 2; ++l)
                {
                    value += std::conj(matrix_at(sewing, k, row))
                             * matrix_at(density, k, l)
                             * matrix_at(sewing, l, col);
                }
            }
            result[static_cast<std::size_t>(col * 2 + row)]
                = value / static_cast<double>(star_size);
        }
    }
    return result;
}

module_rt::detail::SparseSewingMatrix grouped_sparse_matrix(const Matrix& dense)
{
    module_rt::detail::SparseSewingMatrix sparse;
    for (int col = 0; col < 2; ++col)
    {
        for (int row = 0; row < 2; ++row)
        {
            const Complex value = dense[static_cast<std::size_t>(col * 2 + row)];
            if (value != Complex(0.0, 0.0))
            {
                module_rt::detail::SparseSewingEntry entry;
                entry.row = row;
                entry.col = col;
                entry.value = value;
                sparse.entries.push_back(entry);
            }
        }
    }
    std::size_t first_column_entries = 0;
    for (const auto& entry : sparse.entries)
    {
        if (entry.col == 0)
        {
            ++first_column_entries;
        }
    }
    sparse.column_offsets = {0, first_column_entries, sparse.entries.size()};
    return sparse;
}

void expect_matrix_near(const Matrix& actual, const Matrix& expected)
{
    ASSERT_EQ(actual.size(), expected.size());
    for (std::size_t i = 0; i < actual.size(); ++i)
    {
        EXPECT_NEAR(actual[i].real(), expected[i].real(), 1.0e-12) << "matrix element " << i;
        EXPECT_NEAR(actual[i].imag(), expected[i].imag(), 1.0e-12) << "matrix element " << i;
    }
}

class TDkPointSymmetryCacheTest : public testing::Test
{
  protected:
    void SetUp() override
    {
        old_nspin_ = PARAM.inp.nspin;
        old_nlocal_ = PARAM.globalv.nlocal;
        TestParameters::set_nspin_and_nlocal(2, 2);

        pv_.init(2, 2, 1, MPI_COMM_WORLD);

        ucell_.lat0 = 1.0;
        ucell_.latvec = ModuleBase::Matrix3(1.0, 0.0, 0.0,
                                             0.0, 1.0, 0.0,
                                             0.0, 0.0, 1.0);
        ucell_.st.ntype = 1;
        ucell_.st.nat = 2;
        ucell_.st.iat2it = new int[2]{0, 0};
        ucell_.st.iat2ia = new int[2]{0, 1};
        atom_.na = 2;
        atom_.stapos_wf = 0;
        atom_.nw = 1;
        atom_.iw2l = {0};
        atom_.taud = {ModuleBase::Vector3<double>(0.0, 0.0, 0.0),
                      ModuleBase::Vector3<double>(0.25, 0.0, 0.0)};
        ucell_.atoms = &atom_;

        ucell_.symm.nrotk = 2;
        ucell_.symm.epsilon = 1.0e-6;
        ucell_.symm.isym_rotiat_ = {{0, 1}, {0, 1}};
        ucell_.symm.gmatrix[0] = ModuleBase::Matrix3(1.0, 0.0, 0.0,
                                                     0.0, 1.0, 0.0,
                                                     0.0, 0.0, 1.0);
        ucell_.symm.gmatrix[1] = ucell_.symm.gmatrix[0];

        kv_.set_nkstot(2); // one representative for each of two spins
        kv_.set_nkstot_full(2);
        kv_.set_nspin(2);
        kv_.ibz_index = {0, 0};
        kv_.kstar_operation = {0, 1};
        kv_.kvec_d = {ModuleBase::Vector3<double>(0.0, 0.0, 0.0)};

        static_ibz_index_ = {0, 0};
        static_kstar_operation_ = {0, 1};
        static_star_size_ = {2};
        service_.static_ibz_index_ = static_ibz_index_;
        service_.static_kstar_operation_ = static_kstar_operation_;
        service_.static_star_size_ = static_star_size_;
        service_.enabled_ = true;

        ordinary_m0_ = {Complex(1.0, 0.2), Complex(-0.3, 0.4),
                        Complex(0.5, -0.6), Complex(0.7, 0.1)};
        service_.symrot_.Ms_.assign(1, std::map<int, Matrix>());
        service_.symrot_.Ms_[0][1] = ordinary_m0_;

        // The forensic branch calls the original AO constructor.  A zero
        // return lattice and l=0 blocks make that constructor an identity
        // sewing matrix for this deliberately minimal fixture.
        service_.symrot_.irs_.return_lattice_.assign(
            2,
            std::vector<ModuleSymmetry::TCdouble>(2, ModuleSymmetry::TCdouble(0.0, 0.0, 0.0)));
        service_.symrot_.irs_.invmap_ = {0, 1};
        service_.symrot_.irs_.isymbvk_to_isym_ = {0, 1};
        service_.symrot_.irs_.bvk_nsym_ = 2;
        service_.symrot_.rotmat_Slm_.assign(2, std::vector<RI::Tensor<Complex>>(1));
        for (int isym = 0; isym < 2; ++isym)
        {
            service_.symrot_.rotmat_Slm_[isym][0] = RI::Tensor<Complex>({1, 1});
            service_.symrot_.rotmat_Slm_[isym][0](0, 0) = Complex(1.0, 0.0);
        }
        service_.ucell_ = &ucell_;
        service_.pv_ = &pv_;

        dm_k_ibz_ = {
            {Complex(1.0, 0.2), Complex(-0.3, 0.4), Complex(0.5, -0.6), Complex(0.7, 0.1)},
            {Complex(-0.8, 0.3), Complex(0.2, 0.9), Complex(0.4, -0.5), Complex(-0.1, -0.7)}};
    }

    void TearDown() override
    {
        TestParameters::set_nspin_and_nlocal(old_nspin_, old_nlocal_);
    }

    int old_nspin_ = 1;
    int old_nlocal_ = 0;
    UnitCell ucell_;
    Atom atom_;
    K_Vectors kv_;
    Parallel_Orbitals pv_;
    module_rt::TD_KPointSymmetry service_;
    Matrix ordinary_m0_;
    std::vector<Matrix> dm_k_ibz_;
    std::vector<int> static_ibz_index_;
    std::vector<int> static_kstar_operation_;
    std::vector<int> static_star_size_;
};

TEST_F(TDkPointSymmetryCacheTest, ReusesOrdinaryCacheAcrossSpinAndVectorPotential)
{
    ScopedEnvironment scale_guard("ABACUS_TD_SYMMETRY_SEWING_A");
    set_environment("ABACUS_TD_SYMMETRY_SEWING_A", "1");

    const ModuleBase::Vector3<double> A1(0.20, 0.0, 0.0);
    const ModuleBase::Vector3<double> A2(0.70, 0.0, 0.0);
    const auto expected_a1_sewing = expected_sewn_matrix(ordinary_m0_, A1, ucell_);
    const auto expected_a2_sewing = expected_sewn_matrix(ordinary_m0_, A2, ucell_);

    const auto first = service_.restore_sgh_ordered(kv_, dm_k_ibz_, pv_, ucell_, A1);
    const auto repeat = service_.restore_sgh_ordered(kv_, dm_k_ibz_, pv_, ucell_, A1);
    const auto second_a = service_.restore_sgh_ordered(kv_, dm_k_ibz_, pv_, ucell_, A2);

    ASSERT_EQ(first.size(), 4U);
    ASSERT_EQ(repeat.size(), first.size());
    ASSERT_EQ(second_a.size(), first.size());
    EXPECT_EQ(first, repeat);
    EXPECT_EQ(service_.symrot_.Ms_[0][1], ordinary_m0_);

    expect_matrix_near(first[0], [&]() {
        Matrix expected = dm_k_ibz_[0];
        for (auto& value : expected) { value /= 2.0; }
        return expected;
    }());
    expect_matrix_near(first[1], expected_rotated_density(dm_k_ibz_[0], expected_a1_sewing, 2));
    expect_matrix_near(first[2], [&]() {
        Matrix expected = dm_k_ibz_[1];
        for (auto& value : expected) { value /= 2.0; }
        return expected;
    }());
    expect_matrix_near(first[3], expected_rotated_density(dm_k_ibz_[1], expected_a1_sewing, 2));

    expect_matrix_near(second_a[1], expected_rotated_density(dm_k_ibz_[0], expected_a2_sewing, 2));
    double max_delta = 0.0;
    for (std::size_t i = 0; i < first[1].size(); ++i)
    {
        max_delta = std::max(max_delta, std::abs(second_a[1][i] - first[1][i]));
    }
    EXPECT_GT(max_delta, 1.0e-4);
}

TEST_F(TDkPointSymmetryCacheTest, PersistentGroupedSparseMatchesDenseManualReference)
{
    ScopedEnvironment scale_guard("ABACUS_TD_SYMMETRY_SEWING_A");
    set_environment("ABACUS_TD_SYMMETRY_SEWING_A", "1");

    service_.static_sparse_sewing_.assign(
        1, std::map<int, module_rt::detail::SparseSewingMatrix>());
    service_.static_sparse_sewing_[0][1] = grouped_sparse_matrix(ordinary_m0_);
    service_.static_sparse_sewing_valid_ = true;
    service_.pv_ = &pv_;
    service_.ucell_ = &ucell_;

    const ModuleBase::Vector3<double> A(0.20, 0.0, 0.0);
    const auto actual = service_.restore_sgh_ordered(kv_, dm_k_ibz_, pv_, ucell_, A);
    const auto sewn = expected_sewn_matrix(ordinary_m0_, A, ucell_);

    ASSERT_EQ(service_.static_sparse_sewing_[0][1].column_offsets,
              (std::vector<std::size_t>{0, 2, 4}));
    expect_matrix_near(actual[1], expected_rotated_density(dm_k_ibz_[0], sewn, 2));
    expect_matrix_near(actual[3], expected_rotated_density(dm_k_ibz_[1], sewn, 2));
}

TEST_F(TDkPointSymmetryCacheTest, ForensicScaleBypassesOrdinaryCache)
{
    ScopedEnvironment scale_guard("ABACUS_TD_SYMMETRY_SEWING_A");
    set_environment("ABACUS_TD_SYMMETRY_SEWING_A", "0.5");

    const ModuleBase::Vector3<double> A(0.20, 0.0, 0.0);
    const auto forensic = service_.restore_sgh_ordered(kv_, dm_k_ibz_, pv_, ucell_, A);
    ASSERT_EQ(forensic.size(), 4U);

    Matrix expected_spin0 = dm_k_ibz_[0];
    Matrix expected_spin1 = dm_k_ibz_[1];
    for (auto& value : expected_spin0) { value /= 2.0; }
    for (auto& value : expected_spin1) { value /= 2.0; }
    expect_matrix_near(forensic[0], expected_spin0);
    expect_matrix_near(forensic[1], expected_spin0);
    expect_matrix_near(forensic[2], expected_spin1);
    expect_matrix_near(forensic[3], expected_spin1);
    EXPECT_EQ(service_.symrot_.Ms_[0][1], ordinary_m0_);
}

TEST_F(TDkPointSymmetryCacheTest, DmkOnlyRefreshDoesNotRequireOrCreateDmr)
{
    ScopedEnvironment scale_guard("ABACUS_TD_SYMMETRY_SEWING_A");
    set_environment("ABACUS_TD_SYMMETRY_SEWING_A", "1");

    elecstate::DensityMatrix<Complex, double> dm(&pv_, 2, kv_.kvec_d, 1);
    dm.get_DMK_vector() = dm_k_ibz_;
    ASSERT_TRUE(dm.get_DMR_vector().empty());

    const ModuleBase::Vector3<double> A(0.20, 0.0, 0.0);
    service_.restore_dmk(dm, ucell_, kv_, A);

    const auto expected = service_.restore_sgh_ordered(kv_, dm_k_ibz_, pv_, ucell_, A);
    ASSERT_EQ(dm.DMK_full.size(), expected.size());
    for (std::size_t ik = 0; ik < expected.size(); ++ik)
    {
        expect_matrix_near(dm.DMK_full[ik], expected[ik]);
    }
    EXPECT_TRUE(dm.get_DMR_vector().empty());
}

TEST_F(TDkPointSymmetryCacheTest, InactiveInitializeClearsStaticState)
{
    kv_.field_symmetry_active = false;
    service_.initialize(ucell_, kv_, pv_);

    EXPECT_FALSE(service_.enabled_);
    EXPECT_TRUE(service_.static_ibz_index_.empty());
    EXPECT_TRUE(service_.static_kstar_operation_.empty());
    EXPECT_TRUE(service_.static_star_size_.empty());
    EXPECT_TRUE(service_.static_sparse_sewing_.empty());
    EXPECT_FALSE(service_.static_sparse_sewing_valid_);
    EXPECT_TRUE(service_.symrot_.Ms_.empty());
    EXPECT_TRUE(service_.symrot_.rotmat_Slm_.empty());
    EXPECT_TRUE(service_.symrot_.irs_.return_lattice_.empty());
    EXPECT_TRUE(service_.symrot_.irs_.invmap_.empty());
    EXPECT_TRUE(service_.symrot_.irs_.isymbvk_to_isym_.empty());
    EXPECT_EQ(service_.symrot_.irs_.bvk_nsym_, 0);
    EXPECT_EQ(service_.ucell_, nullptr);
    EXPECT_EQ(service_.pv_, nullptr);
}

} // namespace
