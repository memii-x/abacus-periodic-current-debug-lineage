#include "source_base/constants.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/ylm.h"
#include "source_basis/module_nao/two_center_bundle.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_estate/module_pot/h_tddft_pw.h"
#include "source_lcao/module_operator_lcao/td_pot_hybrid.h"
#include "source_lcao/module_rt/td_info.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

// Only the field publication storage is needed here. Field evaluation itself
// is tested elsewhere; all position/overlap integrals and the TD operator below
// are production implementations, not substitutes.
int elecstate::H_TDDFT_pw::stype = 0;
ModuleBase::Vector3<double> elecstate::H_TDDFT_pw::efield_ha;

namespace
{
using Complex = std::complex<double>;
using Translation = ModuleBase::Vector3<int>;
using Vector = ModuleBase::Vector3<double>;
using Container = hamilt::HContainer<double>;
using Hybrid = hamilt::TD_pot_hybrid<hamilt::OperatorLCAO<Complex, double>>;
constexpr double length = 12.0;

class PublishedFieldGuard
{
  public:
    PublishedFieldGuard()
        : previous_info_(TD_info::td_vel_op), previous_field_(elecstate::H_TDDFT_pw::efield_ha),
          previous_a_(TD_info::A_prop_ha), previous_stype_(elecstate::H_TDDFT_pw::stype),
          previous_current_(TD_info::out_current), previous_shift_(TD_info::estep_shift),
          previous_evolve_(TD_info::evolve_once)
    {
        // Use the real TD_info lifecycle, but initialize Position_op explicitly
        // with this fixture's actual layout, rather than global INPUT nlocal.
        elecstate::H_TDDFT_pw::stype = 0;
        TD_info::out_current = 0;
    }

    ~PublishedFieldGuard()
    {
        TD_info::td_vel_op = previous_info_;
        elecstate::H_TDDFT_pw::efield_ha = previous_field_;
        TD_info::A_prop_ha = previous_a_;
        elecstate::H_TDDFT_pw::stype = previous_stype_;
        TD_info::out_current = previous_current_;
        TD_info::estep_shift = previous_shift_;
        TD_info::evolve_once = previous_evolve_;
    }

  private:
    TD_info* previous_info_;
    Vector previous_field_;
    Vector previous_a_;
    int previous_stype_;
    int previous_current_;
    int previous_shift_;
    bool previous_evolve_;
};

std::vector<Translation> translations()
{
    return {{0, 0, 0}, {1, 0, 0}, {-1, 0, 0}, {0, 1, 0},
            {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
}

int magnetic_number(const int index)
{
    return index % 2 == 0 ? -index / 2 : (index + 1) / 2;
}

class RealFieldConnectionTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
        guard_.reset(new PublishedFieldGuard());
        Cblacs_pinfo(&rank_, &size_);
        ASSERT_GE(size_, 1);
        ASSERT_LE(size_, 2);
        ModuleBase::Ylm::set_coefficients();
        const std::string orbital_file = "H_gga_8au_60Ry_2s1p.orb";
        const std::string orbital_directory = ABACUS_CONNECTION_ORBITAL_DIR;
        bundle_.build_orb(1, &orbital_file, orbital_directory);
        bundle_.tabulate();
        // Orb11's radial interpolation uses the production 0.01-bohr mesh.
        // Position_op's Bessel table must use the same spacing.
        bundle_.to_LCAO_Orbitals(orbitals_, 60.0, 0.04, 0.01, 20.0, false, false);

        cell_.ntype = 1;
        cell_.nat = 1;
        cell_.lat0 = length;
        cell_.latvec.Identity();
        cell_.a1.set(1.0, 0.0, 0.0);
        cell_.a2.set(0.0, 1.0, 0.0);
        cell_.a3.set(0.0, 0.0, 1.0);
        cell_.omega = length * length * length;
        cell_.GT = cell_.latvec.Inverse();
        cell_.G = cell_.GT.Transpose();
        cell_.GGT = cell_.G * cell_.GT;
        cell_.invGGT = cell_.GGT.Inverse();
        cell_.atoms = new Atom[1];
        cell_.set_atom_flag = true;
        auto& atom = cell_.atoms[0];
        atom.label = "H";
        atom.type = 0;
        atom.na = 1;
        atom.nwl = orbitals_.Phi[0].getLmax();
        atom.nw = 0;
        atom.l_nchi.resize(atom.nwl + 1);
        for (int l = 0; l <= atom.nwl; ++l)
        {
            atom.l_nchi[l] = orbitals_.Phi[0].getNchi(l);
            atom.nw += (2 * l + 1) * atom.l_nchi[l];
        }
        ASSERT_EQ(atom.nw, 5);
        ASSERT_EQ(atom.nwl, 1);
        ASSERT_EQ(atom.l_nchi[0], 2);
        atom.Rcut = orbitals_.Phi[0].getRcut();
        atom.taud.emplace_back(0.17, 0.23, 0.31);
        atom.tau = atom.taud;
        atom.set_index();
        cell_.itia2iat.create(1, 1);
        cell_.itia2iat(0, 0) = 0;
        cell_.set_iat2itia();
        cell_.set_iat2iwt(1);
        basis_ = atom.nw;
        Cblacs_get(-1, 0, &context_);
        char order[] = "R";
        Cblacs_gridinit(&context_, order, 1, size_);
        layout_.set(basis_, basis_, 1, context_);
        set_trace();

        std::ofstream unused_log;
        const double search_radius = (2.0 * atom.Rcut + 0.01) / length;
        neighbors_.init(unused_log, cell_, search_radius, true);
        initialize_operator();
    }

    void TearDown() override
    {
        hybrid_.reset();
        info_.reset();
        hsk_.reset();
        hr_.reset();
        sr_.reset();
        guard_.reset();
        if (context_ >= 0) { Cblacs_gridexit(context_); }
    }

    void set_trace()
    {
        layout_.set_atomic_trace(cell_.get_iat2iwt(), cell_.nat, basis_);
    }

    void initialize_operator()
    {
        hybrid_.reset();
        info_.reset();
        hsk_.reset(new hamilt::HS_Matrix_K<Complex>(&layout_));
        sr_.reset(new Container(&layout_));
        hr_.reset(new Container(&layout_));
        for (const auto& r : translations())
        {
            if (!layout_.is_invalid_atom_pair(0, 0))
            {
                hamilt::AtomPair<double> pair(0, 0, r, &layout_);
                sr_->insert_pair(pair);
            }
        }
        sr_->allocate(nullptr, true);
        const auto rows = layout_.get_indexes_row(0);
        const auto cols = layout_.get_indexes_col(0);
        const auto& atom = cell_.atoms[0];
        for (const auto& r : translations())
        {
            auto* block = sr_->find_matrix(0, 0, r);
            if (block == nullptr) { continue; }
            const Vector displacement(length * r.x, length * r.y, length * r.z);
            for (std::size_t row = 0; row < rows.size(); ++row)
            {
                const int i = rows[row];
                for (std::size_t col = 0; col < cols.size(); ++col)
                {
                    const int j = cols[col];
                    const int mi = magnetic_number(atom.iw2m[i]);
                    const int mj = magnetic_number(atom.iw2m[j]);
                    double value = 0.0;
                    bundle_.overlap_orb->calculate(0, atom.iw2l[i], atom.iw2n[i], mi,
                        0, atom.iw2l[j], atom.iw2n[j], mj, displacement, &value);
                    block->get_pointer()[row * cols.size() + col] = value;
                }
            }
        }
        info_.reset(new TD_info(&cell_, layout_, orbitals_, 0));
        info_->r_calculator.init(cell_, layout_, orbitals_, false, basis_);
        TD_info::td_vel_op = info_.get();
        kpoints_.kvec_d.resize(1);
        const auto cutoffs = orbitals_.cutoffs();
        hybrid_.reset(new Hybrid(hsk_.get(), &kpoints_, hr_.get(), sr_.get(),
            orbitals_, &cell_, cutoffs, &neighbors_, bundle_.overlap_orb.get()));
        ASSERT_EQ(hr_->get_nnr(), sr_->get_nnr());
    }

    std::vector<double> global_values(const Container& source) const
    {
        const auto r_values = translations();
        std::vector<double> result(r_values.size() * basis_ * basis_);
        const auto rows = layout_.get_indexes_row(0);
        const auto cols = layout_.get_indexes_col(0);
        for (std::size_t slot = 0; slot < r_values.size(); ++slot)
        {
            const auto* block = source.find_matrix(0, 0, r_values[slot]);
            if (block == nullptr) { continue; }
            for (std::size_t row = 0; row < rows.size(); ++row)
            {
                for (std::size_t col = 0; col < cols.size(); ++col)
                {
                    const std::size_t global = (slot * basis_ + rows[row]) * basis_ + cols[col];
                    result[global] = block->get_pointer()[row * cols.size() + col];
                }
            }
        }
        const int count = static_cast<int>(result.size());
        Parallel_Reduce::reduce_all(result.data(), count);
        return result;
    }

    std::array<std::vector<double>, 3> independent_connection() const
    {
        const auto r_values = translations();
        std::array<std::vector<double>, 3> result;
        for (auto& direction : result) { direction.resize(r_values.size() * basis_ * basis_); }
        const auto overlap = global_values(*sr_);
        const auto& atom = cell_.atoms[0];
        const Vector origin = atom.tau[0] * length;
        const Position_op& position = info_->r_calculator;
        for (std::size_t slot = 0; slot < r_values.size(); ++slot)
        {
            const auto& r = r_values[slot];
            const Vector translation(length * r.x, length * r.y, length * r.z);
            const Vector translated_origin = origin + translation;
            for (int i = 0; i < basis_; ++i)
            {
                for (int j = 0; j < basis_; ++j)
                {
                    const Vector integral = position.get_psi_r_psi(origin, 0, atom.iw2l[i], atom.iw2m[i],
                        atom.iw2n[i], translated_origin, 0, atom.iw2l[j], atom.iw2m[j], atom.iw2n[j]);
                    const std::size_t index = (slot * basis_ + i) * basis_ + j;
                    for (int direction = 0; direction < 3; ++direction)
                    {
                        result[direction][index] = integral[direction] - translation[direction] * overlap[index];
                    }
                }
            }
        }
        return result;
    }

    void expect_close(const std::vector<double>& actual, const std::vector<double>& expected) const
    {
        ASSERT_EQ(actual.size(), expected.size());
        for (std::size_t i = 0; i < actual.size(); ++i)
        {
            EXPECT_NEAR(actual[i], expected[i], 2e-12) << "global index=" << i;
        }
    }

    std::unique_ptr<PublishedFieldGuard> guard_;
    TwoCenterBundle bundle_;
    LCAO_Orbitals orbitals_;
    UnitCell cell_;
    Parallel_Orbitals layout_;
    Grid_Driver neighbors_;
    K_Vectors kpoints_;
    std::unique_ptr<Container> sr_;
    std::unique_ptr<Container> hr_;
    std::unique_ptr<hamilt::HS_Matrix_K<Complex>> hsk_;
    std::unique_ptr<TD_info> info_;
    std::unique_ptr<Hybrid> hybrid_;
    int rank_ = 0;
    int size_ = 1;
    int context_ = -1;
    int basis_ = 0;
};

TEST_F(RealFieldConnectionTest, OwnsProductionPositionMatricesWithoutChangingLiveFieldOrCaches)
{
    const auto expected = independent_connection();
    const auto original_overlap = global_values(*sr_);
    const auto original_h = global_values(*hr_);
    const Vector field(0.013, -0.007, 0.021);
    const Vector a(0.12, -0.23, 0.31);
    elecstate::H_TDDFT_pw::efield_ha = field;
    TD_info::A_prop_ha = a;
    TD_info::evolve_once = true;
    auto connection = hybrid_->copy_field_connection();
    EXPECT_TRUE(TD_info::evolve_once);
    EXPECT_EQ(elecstate::H_TDDFT_pw::efield_ha, field);
    EXPECT_EQ(TD_info::A_prop_ha, a);
    EXPECT_EQ(global_values(*sr_), original_overlap);
    EXPECT_EQ(global_values(*hr_), original_h);
    for (int direction = 0; direction < 3; ++direction)
    {
        ASSERT_NE(connection[direction].get(), nullptr);
        EXPECT_EQ(connection[direction]->get_paraV(), &layout_);
        expect_close(global_values(*connection[direction]), expected[direction]);
    }
    EXPECT_NE(connection[0]->get_wrapper(), connection[1]->get_wrapper());
    EXPECT_NE(connection[1]->get_wrapper(), connection[2]->get_wrapper());
    EXPECT_NE(connection[0]->get_wrapper(), sr_->get_wrapper());
    EXPECT_NE(connection[0]->get_wrapper(), hr_->get_wrapper());

    hybrid_->contributeHR();
    std::vector<double> expected_field(original_overlap.size());
    for (std::size_t i = 0; i < expected_field.size(); ++i)
    {
        for (int direction = 0; direction < 3; ++direction)
        {
            expected_field[i] += 2.0 * field[direction] * expected[direction][i];
        }
    }
    const auto actual_field = global_values(*hr_);
    expect_close(actual_field, expected_field);
    EXPECT_FALSE(TD_info::evolve_once);
    connection[0]->set_zero();
    auto fresh = hybrid_->copy_field_connection();
    expect_close(global_values(*fresh[0]), expected[0]);
    expect_close(global_values(*fresh[1]), expected[1]);
    EXPECT_EQ(global_values(*hr_), actual_field);
    EXPECT_FALSE(TD_info::evolve_once);

    // A query must not reset/rebuild the production field cache. With no new
    // electronic step, contributeHR still adds the already cached field HR.
    const Vector changed_field(-0.19, 0.27, 0.33);
    elecstate::H_TDDFT_pw::efield_ha = changed_field;
    hr_->set_zero();
    hybrid_->contributeHR();
    expect_close(global_values(*hr_), actual_field);
    EXPECT_EQ(elecstate::H_TDDFT_pw::efield_ha, changed_field);
}

TEST_F(RealFieldConnectionTest, ReportsTruePairedBlockCompatibilityResidual)
{
    const auto retained_fft_overlap = global_values(*sr_);
    for (const double position_dk : {0.04, 0.01})
    {
        if (position_dk != orbitals_.get_dk())
        {
            // Destroy every old position-table consumer before rebuilding the
            // legacy orbital tables. The FFT TwoCenterBundle/SR source is retained.
            hybrid_.reset();
            info_.reset();
            TD_info::td_vel_op = nullptr;
            bundle_.to_LCAO_Orbitals(orbitals_, 60.0, position_dk, 0.01, 20.0, false, false);
            initialize_operator();
            EXPECT_EQ(global_values(*sr_), retained_fft_overlap);
        }
        auto connection = hybrid_->copy_field_connection();
        std::array<std::vector<double>, 3> values;
        for (int direction = 0; direction < 3; ++direction)
        {
            values[direction] = global_values(*connection[direction]);
        }
        const auto overlap = global_values(*sr_);
        const auto r_values = translations();
        double max_xi = 0.0;
        double squared_xi = 0.0;
        double signal = 0.0;
        std::array<double, 3> directional_max{};
        std::array<double, 3> directional_squared{};
        std::array<double, 3> directional_signal{};
        for (std::size_t slot = 0; slot < r_values.size(); ++slot)
        {
            const auto& r = r_values[slot];
            std::size_t reverse = r_values.size();
            for (std::size_t candidate = 0; candidate < r_values.size(); ++candidate)
            {
                const auto& other = r_values[candidate];
                if (other.x == -r.x && other.y == -r.y && other.z == -r.z) { reverse = candidate; }
            }
            ASSERT_LT(reverse, r_values.size());
            const Vector translation(length * r.x, length * r.y, length * r.z);
            for (int i = 0; i < basis_; ++i)
            {
                for (int j = 0; j < basis_; ++j)
                {
                    const std::size_t index = (slot * basis_ + i) * basis_ + j;
                    const std::size_t reverse_index = (reverse * basis_ + j) * basis_ + i;
                    EXPECT_NEAR(overlap[index], overlap[reverse_index], 2e-12);
                    for (int direction = 0; direction < 3; ++direction)
                    {
                        const double rs = translation[direction] * overlap[index];
                        const double xi = values[direction][reverse_index] - values[direction][index] - rs;
                        ASSERT_TRUE(std::isfinite(xi));
                        max_xi = std::max(max_xi, std::abs(xi));
                        squared_xi += xi * xi;
                        signal = std::max(signal, std::abs(rs));
                        directional_max[direction] = std::max(directional_max[direction], std::abs(xi));
                        directional_squared[direction] += xi * xi;
                        directional_signal[direction] = std::max(directional_signal[direction], std::abs(rs));
                    }
                }
            }
        }
        EXPECT_GT(signal, 1e-8);
        // Report the actual mismatch of the two production integral tables. This
        // test intentionally does not certify Xi=0 or loosen a provider gate.
        if (rank_ == 0)
        {
            std::cout << std::setprecision(17) << "SHG_CONNECTION_XI position_dk=" << position_dk << " max_abs=" << max_xi
                      << " frobenius=" << std::sqrt(squared_xi) << " max_R_S=" << signal << '\n';
            for (int direction = 0; direction < 3; ++direction)
            {
                const double direction_frobenius = std::sqrt(directional_squared[direction]);
                const double relative_max = directional_max[direction] / directional_signal[direction];
                std::cout << "SHG_CONNECTION_XI position_dk=" << position_dk << " direction=" << direction
                          << " max_abs_bohr=" << directional_max[direction]
                          << " frobenius_bohr=" << direction_frobenius
                          << " max_R_S_bohr=" << directional_signal[direction]
                          << " max_ratio_to_R_S=" << relative_max << '\n';
            }
        }
        std::ostringstream maximum_text;
        maximum_text << std::setprecision(17) << max_xi;
        const std::string dk_label = position_dk == 0.04 ? "dk004" : "dk001";
        RecordProperty("connection_xi_max_abs_bohr_" + dk_label, maximum_text.str());

        // Form the actual continuous compatibility residual independently in
        // k space. Do not infer it from Xi: only the final comparison uses Xi.
        const Vector k_direct(0.13, 0.17, 0.09);
        const Vector vector_potential(0.11, -0.07, 0.03);
        const double field_y_ha = 0.016 * ModuleBase::BOHR_TO_A / ModuleBase::Hartree_to_eV;
        const Vector electric_field(0.0, field_y_ha, 0.0);
        const std::size_t matrix_size = static_cast<std::size_t>(basis_) * basis_;
        std::vector<Complex> b(matrix_size);
        std::vector<Complex> sdot(matrix_size);
        std::vector<Complex> paired_prediction(matrix_size);
        for (std::size_t slot = 0; slot < r_values.size(); ++slot)
        {
            const auto& r = r_values[slot];
            const Vector translation(length * r.x, length * r.y, length * r.z);
            const double angle = ModuleBase::TWO_PI * (k_direct.x * r.x + k_direct.y * r.y + k_direct.z * r.z)
                + vector_potential * translation;
            const Complex phase(std::cos(angle), std::sin(angle));
            const double frequency = electric_field * translation;
            std::size_t reverse = r_values.size();
            for (std::size_t candidate = 0; candidate < r_values.size(); ++candidate)
            {
                const auto& other = r_values[candidate];
                if (other.x == -r.x && other.y == -r.y && other.z == -r.z) { reverse = candidate; }
            }
            ASSERT_LT(reverse, r_values.size());
            for (int row = 0; row < basis_; ++row)
            {
                for (int col = 0; col < basis_; ++col)
                {
                    const std::size_t dense = static_cast<std::size_t>(row) * basis_ + col;
                    const std::size_t index = slot * matrix_size + dense;
                    const std::size_t reverse_index = (reverse * basis_ + col) * basis_ + row;
                    double connection_value = 0.0;
                    double paired_error = 0.0;
                    for (int direction = 0; direction < 3; ++direction)
                    {
                        connection_value += electric_field[direction] * values[direction][index];
                        const double xi = values[direction][reverse_index] - values[direction][index]
                            - translation[direction] * overlap[index];
                        paired_error += electric_field[direction] * xi;
                    }
                    b[dense] += phase * connection_value;
                    sdot[dense] += Complex(0.0, -frequency) * phase * overlap[index];
                    paired_prediction[dense] += phase * paired_error;
                }
            }
        }
        double residual_squared = 0.0;
        double signal_squared = 0.0;
        double prediction_squared = 0.0;
        double agreement_squared = 0.0;
        for (int row = 0; row < basis_; ++row)
        {
            for (int col = 0; col < basis_; ++col)
            {
                const std::size_t index = static_cast<std::size_t>(row) * basis_ + col;
                const std::size_t transpose = static_cast<std::size_t>(col) * basis_ + row;
                const Complex antihermitian = std::conj(b[transpose]) - b[index];
                const Complex metric_derivative = Complex(0.0, 1.0) * sdot[index];
                const Complex residual = antihermitian - metric_derivative;
                ASSERT_TRUE(std::isfinite(residual.real()));
                ASSERT_TRUE(std::isfinite(residual.imag()));
                residual_squared += std::norm(residual);
                signal_squared += std::norm(metric_derivative);
                prediction_squared += std::norm(paired_prediction[index]);
                agreement_squared += std::norm(residual - paired_prediction[index]);
            }
        }
        const double residual_norm = std::sqrt(residual_squared);
        const double signal_norm = std::sqrt(signal_squared);
        const double prediction_norm = std::sqrt(prediction_squared);
        const double agreement_norm = std::sqrt(agreement_squared);
        ASSERT_GT(signal_norm, 0.0);
        EXPECT_LE(agreement_norm, 1e-14 * std::max(1.0, signal_norm));
        const double residual_ratio = residual_norm / signal_norm;
        if (rank_ == 0)
        {
            std::cout << std::setprecision(17) << "SHG_CONNECTION_FOLDED position_dk=" << position_dk
                      << " field_y_ha=" << field_y_ha << " residual_fro_ha=" << residual_norm
                      << " sdot_signal_fro_ha=" << signal_norm << " residual_ratio=" << residual_ratio
                      << " xi_prediction_fro_ha=" << prediction_norm
                      << " prediction_agreement_fro_ha=" << agreement_norm << '\n';
        }
    }
}

TEST_F(RealFieldConnectionTest, SupportsEmptyLocalConnectionAndRejectsNonfiniteOverlap)
{
    if (size_ > 1)
    {
        hybrid_.reset();
        info_.reset();
        layout_.set(basis_, basis_, basis_, context_);
        set_trace();
        initialize_operator();
        auto connection = hybrid_->copy_field_connection();
        const auto expected = independent_connection();
        for (int direction = 0; direction < 3; ++direction)
        {
            expect_close(global_values(*connection[direction]), expected[direction]);
            if (rank_ == 1) { EXPECT_EQ(connection[direction]->get_nnr(), 0u); }
        }
    }
    const auto overlap_before = global_values(*sr_);
    auto* origin = sr_->find_matrix(0, 0, Translation(0, 0, 0));
    if (origin != nullptr)
    {
        const double saved = origin->get_pointer()[0];
        origin->get_pointer()[0] = std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(hybrid_->copy_field_connection(), std::exception);
        origin->get_pointer()[0] = saved;
    }
    EXPECT_EQ(global_values(*sr_), overlap_before);
}

TEST(TDPositionConnectionTest, UninitializedConstPositionQueryRejects)
{
    const Position_op position;
    EXPECT_FALSE(position.is_initialized());
    const Vector first(0.1, 0.2, 0.3);
    const Vector second(0.4, 0.5, 0.6);
    EXPECT_THROW(position.get_psi_r_psi(first, 0, 0, 0, 0, second, 0, 0, 0, 0), std::exception);
}
}

TEST_F(RealFieldConnectionTest, CachedFieldObserverTracksConsumedCacheRatherThanLivePublication)
{
    EXPECT_FALSE(hybrid_->field_cache_snapshot().available);
    const Vector first(.013,-.007,.021);
    elecstate::H_TDDFT_pw::efield_ha = first;
    TD_info::evolve_once = true;
    hr_->set_zero();
    hybrid_->contributeHR();
    const auto initial = hybrid_->field_cache_snapshot();
    ASSERT_TRUE(initial.available);
    EXPECT_EQ(initial.electric_field_ha,first);
    EXPECT_EQ(initial.generation,1u);
    EXPECT_EQ(initial.assembled_hr_owner,hr_.get());
    ASSERT_NE(initial.cache_owner,nullptr);
    const auto values = global_values(*hr_);
    const Vector changed(-.19,.27,.33);
    elecstate::H_TDDFT_pw::efield_ha = changed;
    // A changed publication without rebuilding HR_fixed must not change the
    // field stamp of the reused cached values.
    hr_->set_zero();
    hybrid_->contributeHR();
    const auto reused = hybrid_->field_cache_snapshot();
    EXPECT_TRUE(reused.available);
    EXPECT_EQ(reused.electric_field_ha,first);
    EXPECT_EQ(reused.generation,initial.generation);
    EXPECT_EQ(reused.cache_owner,initial.cache_owner);
    expect_close(global_values(*hr_),values);
    TD_info::evolve_once = true;
    hr_->set_zero();
    hybrid_->contributeHR();
    const auto rebuilt = hybrid_->field_cache_snapshot();
    ASSERT_TRUE(rebuilt.available);
    EXPECT_EQ(rebuilt.electric_field_ha,changed);
    EXPECT_EQ(rebuilt.generation,initial.generation+1);
    // Detach the owned cache through the existing borrowed-cache interface;
    // ownership of that detached storage is explicitly reclaimed here.
    hybrid_->set_HR_fixed(nullptr);
    EXPECT_FALSE(hybrid_->field_cache_snapshot().available);
    const auto* detached = static_cast<const Container*>(rebuilt.cache_owner);
    delete detached;
    TD_info::evolve_once = true;
    hr_->set_zero();
    hybrid_->contributeHR();
    const auto recovered = hybrid_->field_cache_snapshot();
    EXPECT_TRUE(recovered.available);
    EXPECT_EQ(recovered.electric_field_ha,changed);
    EXPECT_EQ(recovered.generation,rebuilt.generation+1);
}
