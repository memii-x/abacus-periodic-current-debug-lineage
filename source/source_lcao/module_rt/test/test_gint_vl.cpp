#include "source_base/constants.h"
#include "source_base/matrix.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/orb_atomic.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_hamilt/module_gint/gint.h"
#include "source_hamilt/module_gint/gint_interface.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_lcao/module_rt/output_density_h_probe.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unistd.h>
#include <utility>
#include <vector>

namespace
{
using Translation = ModuleBase::Vector3<int>;
constexpr int mesh = 8;
constexpr int big_mesh = 2;
constexpr int orbitals = 2;
constexpr double length = 4.0;
constexpr double cutoff = 3.0;

int translation_slot(const Translation& r)
{
    return (r.x + 1) * 9 + (r.y + 1) * 3 + r.z + 1;
}

std::vector<Translation> translations()
{
    std::vector<Translation> result;
    for (int x = -1; x <= 1; ++x)
    {
        for (int y = -1; y <= 1; ++y)
        {
            for (int z = -1; z <= 1; ++z)
            {
                // 4*sqrt(2) < 2*rcut < 4*sqrt(3): 19 nonempty R blocks.
                if (x * x + y * y + z * z <= 2)
                {
                    result.emplace_back(x, y, z);
                }
            }
        }
    }
    return result;
}

double potential(const int x, const int y, const int z, const bool output)
{
    const double angle = ModuleBase::TWO_PI / mesh;
    double value = 0.4 + 0.1 * std::sin(angle * x) + 0.2 * std::cos(angle * z);
    if (output)
    {
        value += 0.07 + 0.03 * std::cos(angle * (y + z));
    }
    return value;
}

double norm(const std::vector<double>& values)
{
    double squared = 0.0;
    for (const double value : values) { squared += value * value; }
    return std::sqrt(squared);
}

class ProbeDirectory
{
  public:
    explicit ProbeDirectory(const bool writer) : writer_(writer)
    {
        char pattern[] = "/tmp/abacus-output-h-probe-XXXXXX";
        const char* created = mkdtemp(pattern);
        if (created != nullptr) { directory_ = created; }
        int failed = created == nullptr;
        Parallel_Reduce::reduce_all(failed);
        if (failed)
        {
            if (!directory_.empty()) { rmdir(directory_.c_str()); }
            throw std::runtime_error("Cannot create output-H probe test directory");
        }
    }

    ~ProbeDirectory()
    {
        // Each rank owns a fresh directory. Only the writer creates this one
        // named file; no recursive cleanup or shared working-directory files.
        if (writer_)
        {
            const std::string file = directory_ + "/td_output_h_closure.tsv";
            EXPECT_EQ(std::remove(file.c_str()), 0);
        }
        EXPECT_EQ(rmdir(directory_.c_str()), 0);
    }

    std::string output_path() const { return directory_ + "/"; }

  private:
    std::string directory_;
    bool writer_;
};

struct ProbeRow
{
    int step = -1;
    int iteration = -1;
    double difference = -1.0;
    double reference = -1.0;
    double residual = -1.0;
};

struct ProbeFile
{
    int headers = 0;
    std::vector<ProbeRow> rows;
};

ProbeFile read_probe_file(const std::string& directory)
{
    const std::string filename = directory + "td_output_h_closure.tsv";
    std::ifstream input(filename);
    EXPECT_TRUE(input.good());
    ProbeFile result;
    std::string line;
    while (std::getline(input, line))
    {
        EXPECT_EQ(line.find("# unsupported:"), std::string::npos);
        if (line.empty() || line[0] == '#') { continue; }
        if (line.compare(0, 5, "step\t") == 0)
        {
            EXPECT_EQ(line, "step\titer\tdelta_hr_fro_ry\ttrial_hr_fro_ry\tnormalized_residual");
            ++result.headers;
            continue;
        }
        std::istringstream fields(line);
        ProbeRow row;
        const bool parsed = static_cast<bool>(fields >> row.step >> row.iteration >> row.difference
            >> row.reference >> row.residual);
        EXPECT_TRUE(parsed);
        std::string extra;
        EXPECT_FALSE(static_cast<bool>(fields >> extra));
        if (parsed) { result.rows.push_back(row); }
    }
    return result;
}

ModuleBase::matrix potential_matrix(const std::vector<double>& values)
{
    const int points = static_cast<int>(values.size());
    ModuleBase::matrix result(1, points, false);
    for (int i = 0; i < points; ++i) { result.c[i] = values[i]; }
    return result;
}

void expect_probe_rows(const std::string& directory, const std::vector<int>& steps,
                       const std::vector<int>& iterations, const double difference, const double reference)
{
    const auto file = read_probe_file(directory);
    EXPECT_EQ(file.headers, 1);
    ASSERT_EQ(file.rows.size(), steps.size());
    ASSERT_EQ(file.rows.size(), iterations.size());
    const double denominator = std::max(1.0, reference);
    const double residual = difference / denominator;
    const double tolerance = 5e-11 * denominator;
    for (std::size_t i = 0; i < file.rows.size(); ++i)
    {
        EXPECT_EQ(file.rows[i].step, steps[i]);
        EXPECT_EQ(file.rows[i].iteration, iterations[i]);
        EXPECT_NEAR(file.rows[i].difference, difference, tolerance);
        EXPECT_NEAR(file.rows[i].reference, reference, tolerance);
        EXPECT_NEAR(file.rows[i].residual, residual, tolerance);
    }
}

class GintVlTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
        Cblacs_pinfo(&rank_, &size_);
        ASSERT_GE(size_, 1);
        ASSERT_LE(size_, 2);
        Cblacs_get(-1, 0, &context_);
        char order[] = "R";
        Cblacs_gridinit(&context_, order, 1, size_);
        layout_.set(orbitals, orbitals, 1, context_);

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
        atom.label = "test";
        atom.na = 1;
        atom.nw = orbitals;
        atom.nwl = 0;
        atom.l_nchi = {orbitals};
        atom.Rcut = cutoff;
        atom.taud.emplace_back(0.31, 0.43, 0.57);
        atom.tau = atom.taud;
        atom.set_index();
        cell_.itia2iat.create(1, 1);
        cell_.itia2iat(0, 0) = 0;
        cell_.set_iat2itia();
        cell_.set_iat2iwt(1);
        const int* atom_begin = cell_.get_iat2iwt();
        layout_.set_atomic_trace(atom_begin, cell_.nat, orbitals);

        initialize_orbitals();
        std::ofstream unused_log;
        const double search_radius = (2.0 * cutoff + 0.01) / length;
        neighbors_.init(unused_log, cell_, search_radius, true);
        translations_ = translations();
    }

    void TearDown() override
    {
        ModuleGint::Gint::set_gint_info(nullptr);
        grid_.reset();
        if (context_ >= 0) { Cblacs_gridexit(context_); }
    }

    void initialize_orbitals()
    {
        const int radial_points = 301;
        const double radial_step = cutoff / (radial_points - 1);
        const double uniform_step = 0.01;
        const int reciprocal_points = 101;
        const double reciprocal_step = 0.1;
        std::vector<double> radial(radial_points);
        std::vector<double> spacing(radial_points, radial_step);
        std::vector<double> values(radial_points);
        basis_.chi().resize(orbitals);
        for (int orbital = 0; orbital < orbitals; ++orbital)
        {
            for (int i = 0; i < radial_points; ++i)
            {
                radial[i] = i * radial_step;
                const double u = radial[i] / cutoff;
                const double envelope = 1.0 - u * u;
                values[i] = envelope * envelope * envelope * (1.0 + orbital * 0.3 * u * u);
            }
            const Numerical_Orbital_Lm::Psi_Type type = Numerical_Orbital_Lm::Psi_Type::Psi;
            basis_.chi()[orbital].set_orbital_info("test", 0, 0, orbital, radial_points,
                spacing.data(), radial.data(), type, values.data(), reciprocal_points,
                reciprocal_step, uniform_step, false, true, false);
        }
        const int nchi[] = {orbitals};
        basis_.set_orbital_info(0, "test", 0, nchi, orbitals);
    }

    void initialize_grid(const bool empty_rank)
    {
        // Only one complete GintInfo is alive: its constructor also installs
        // BigGrid's geometry context, not only Gint's pointer.
        ModuleGint::Gint::set_gint_info(nullptr);
        grid_.reset();
        local_big_z_ = big_mesh / size_;
        start_big_z_ = rank_ * local_big_z_;
        if (empty_rank)
        {
            local_big_z_ = rank_ == 0 ? big_mesh : 0;
            start_big_z_ = rank_ == 0 ? 0 : big_mesh;
        }
        grid_.reset(new ModuleGint::GintInfo(big_mesh, big_mesh, big_mesh, mesh, mesh, mesh,
            0, 0, start_big_z_, big_mesh, big_mesh, local_big_z_, &basis_, cell_, neighbors_,
            1, false, false, false, 1));
        ModuleGint::Gint::set_gint_info(grid_.get());
        EXPECT_EQ(grid_->get_exec_precision(), ModuleGint::GintPrecision::fp64);
        const int expected_points = mesh * mesh * local_big_z_ * (mesh / big_mesh);
        EXPECT_EQ(grid_->get_local_mgrid_num(), expected_points);
        if (empty_rank && rank_ != 0)
        {
            EXPECT_EQ(grid_->get_bgrids_num(), 0);
            EXPECT_EQ(grid_->get_lgd(), 0);
        }
    }

    Input_para probe_input()
    {
        // Resolve the production functional IDs rather than forging the
        // functional class. These tests integrate prescribed potentials, not
        // a density-to-PBE map or a material time trajectory.
        XC_Functional::set_xc_type("PBE");
        cell_.cell_parameter_updated = false;
        cell_.atoms[0].ncpp.tvanp = false;
        cell_.atoms[0].mbl = {ModuleBase::Vector3<int>(0, 0, 0)};
        Input_para input;
        input.device = "cpu";
        input.precision = "double";
        input.gint_precision = "double";
        input.dft_functional = "PBE";
        input.nspin = 1;
        input.td_stype = 2;
        input.kpar = 1;
        input.bndpar = 1;
        input.mdp.md_type = "nve";
        input.mdp.md_restart = false;
        input.td_h_closure_diagnostics = true;
        return input;
    }

    std::vector<double> local_potential(const bool output) const
    {
        const int local_z = local_big_z_ * (mesh / big_mesh);
        const int start_z = start_big_z_ * (mesh / big_mesh);
        std::vector<double> result;
        for (int x = 0; x < mesh; ++x)
        {
            for (int y = 0; y < mesh; ++y)
            {
                for (int z = 0; z < local_z; ++z)
                {
                    const int global_z = start_z + z;
                    result.push_back(potential(x, y, global_z, output));
                }
            }
        }
        return result;
    }

    std::unique_ptr<hamilt::HContainer<double>> integrate(const std::vector<double>& values)
    {
        std::unique_ptr<hamilt::HContainer<double>> result(new hamilt::HContainer<double>(&layout_));
        for (const auto& r : translations_)
        {
            const hamilt::AtomPair<double> pair(0, 0, r, &layout_);
            result->insert_pair(pair);
        }
        result->allocate(nullptr, true);
        // Zero local grid points do not exempt a rank from matrix transfer.
        const double empty_value = 0.0;
        const double* data = values.empty() ? &empty_value : values.data();
        ModuleGint::cal_gint_vl(data, result.get());
        return result;
    }

    std::vector<double> global_values(const hamilt::HContainer<double>& h) const
    {
        std::vector<double> result(27 * orbitals * orbitals, 0.0);
        for (int p = 0; p < h.size_atom_pairs(); ++p)
        {
            const auto& pair = h.get_atom_pair(p);
            for (int ir = 0; ir < pair.get_R_size(); ++ir)
            {
                const auto r = pair.get_R_index(ir);
                const int offset = translation_slot(r) * orbitals * orbitals;
                const auto& matrix = pair.get_HR_values(ir);
                for (int row = 0; row < layout_.nrow; ++row)
                {
                    const int global_row = layout_.local2global_row(row);
                    for (int col = 0; col < layout_.ncol; ++col)
                    {
                        const int global_col = layout_.local2global_col(col);
                        result[offset + global_row * orbitals + global_col] = matrix.get_value(row, col);
                    }
                }
            }
        }
        const int count = static_cast<int>(result.size());
        Parallel_Reduce::reduce_all(result.data(), count);
        return result;
    }

    double radial_value(const int orbital, const double radius) const
    {
        if (radius > cutoff) { return 0.0; }
        const auto& radial = basis_.PhiLN(0, orbital);
        const double position = radius / radial.dr_uniform;
        const int lower = static_cast<int>(position);
        const double x = position - lower;
        const double x2 = x * x;
        const double x3 = x2 * x;
        // Use the public radial tables and their prescribed Hermite
        // interpolant. The reference below does not use GintAtom, BigGrid,
        // PhiOperator, GEMM, HContainer assembly or matrix transfer.
        const double value = (1.0 - 3.0 * x2 + 2.0 * x3) * radial.psi_uniform[lower]
            + (x - 2.0 * x2 + x3) * radial.dr_uniform * radial.dpsi_uniform[lower]
            + (3.0 * x2 - 2.0 * x3) * radial.psi_uniform[lower + 1]
            + (x3 - x2) * radial.dr_uniform * radial.dpsi_uniform[lower + 1];
        return value * ModuleBase::SQRT_INVERSE_FOUR_PI;
    }

    std::vector<double> direct_periodic_sum(const bool output) const
    {
        std::vector<double> result(27 * orbitals * orbitals, 0.0);
        const double spacing = length / mesh;
        const double volume = spacing * spacing * spacing;
        const auto center = cell_.atoms[0].taud[0] * length;
        for (int x = 0; x < mesh; ++x)
        {
            for (int y = 0; y < mesh; ++y)
            {
                for (int z = 0; z < mesh; ++z)
                {
                    std::vector<Translation> images;
                    std::vector<std::array<double, orbitals>> phi;
                    for (int tx = -1; tx <= 1; ++tx)
                    {
                        for (int ty = -1; ty <= 1; ++ty)
                        {
                            for (int tz = -1; tz <= 1; ++tz)
                            {
                                const double dx = x * spacing - center.x - tx * length;
                                const double dy = y * spacing - center.y - ty * length;
                                const double dz = z * spacing - center.z - tz * length;
                                const double radius = std::sqrt(dx * dx + dy * dy + dz * dz);
                                if (radius > cutoff) { continue; }
                                images.emplace_back(tx, ty, tz);
                                std::array<double, orbitals> radial;
                                for (int orbital = 0; orbital < orbitals; ++orbital)
                                {
                                    radial[orbital] = radial_value(orbital, radius);
                                }
                                phi.push_back(radial);
                            }
                        }
                    }
                    const double weight = volume * potential(x, y, z, output);
                    for (std::size_t i = 0; i < images.size(); ++i)
                    {
                        for (std::size_t j = 0; j < images.size(); ++j)
                        {
                            const auto r = images[j] - images[i];
                            const int offset = translation_slot(r) * orbitals * orbitals;
                            for (int row = 0; row < orbitals; ++row)
                            {
                                for (int col = 0; col < orbitals; ++col)
                                {
                                    result[offset + row * orbitals + col] += weight * phi[i][row] * phi[j][col];
                                }
                            }
                        }
                    }
                }
            }
        }
        return result;
    }

    void expect_close(const std::vector<double>& actual, const std::vector<double>& expected) const
    {
        ASSERT_EQ(actual.size(), expected.size());
        const double tolerance = 5e-11 * std::max(1.0, norm(expected));
        for (std::size_t i = 0; i < actual.size(); ++i)
        {
            EXPECT_NEAR(actual[i], expected[i], tolerance) << "global R/matrix index " << i;
        }
        EXPECT_NEAR(norm(actual), norm(expected), tolerance);
    }

    UnitCell cell_;
    Numerical_Orbital basis_;
    Grid_Driver neighbors_;
    Parallel_Orbitals layout_;
    std::unique_ptr<ModuleGint::GintInfo> grid_;
    std::vector<Translation> translations_;
    int rank_ = 0;
    int size_ = 1;
    int context_ = -1;
    int start_big_z_ = 0;
    int local_big_z_ = 0;
};

TEST_F(GintVlTest, PotentialDifferenceIsLinearAndDoesNotMutateSources)
{
    initialize_grid(false);
    const auto trial = local_potential(false);
    const auto output = local_potential(true);
    const auto trial_before = trial;
    const auto output_before = output;
    const auto grid_layout = grid_->get_ijr_info();
    const auto grid_trace = grid_->get_trace_lo();
    const auto* context = &ModuleGint::Gint::get_gint_info();
    auto trial_h = integrate(trial);
    const auto trial_values = global_values(*trial_h);
    const auto trial_layout = trial_h->get_ijr_info();
    auto output_h = integrate(output);
    std::vector<double> delta(output.size());
    for (std::size_t i = 0; i < delta.size(); ++i) { delta[i] = output[i] - trial[i]; }
    const auto delta_before = delta;
    auto delta_h = integrate(delta);
    const auto output_values = global_values(*output_h);
    const auto delta_values = global_values(*delta_h);
    auto expected_delta = output_values;
    for (std::size_t i = 0; i < expected_delta.size(); ++i) { expected_delta[i] -= trial_values[i]; }
    expect_close(delta_values, expected_delta);
    const auto direct_trial = direct_periodic_sum(false);
    const auto direct_output = direct_periodic_sum(true);
    expect_close(trial_values, direct_trial);
    expect_close(output_values, direct_output);
    EXPECT_GT(norm(delta_values), 1e-5);
    const Translation nonzero_r(1, 0, 0);
    const int nonzero_offset = translation_slot(nonzero_r) * orbitals * orbitals;
    EXPECT_GT(std::abs(trial_values[nonzero_offset]), 1e-7);

    const std::vector<double> zero(delta.size(), 0.0);
    auto zero_h = integrate(zero);
    const auto zero_values = global_values(*zero_h);
    for (const double value : zero_values) { EXPECT_DOUBLE_EQ(value, 0.0); }
    auto repeat_h = integrate(trial);
    const auto repeat_values = global_values(*repeat_h);
    expect_close(repeat_values, trial_values);
    const auto preserved_trial = global_values(*trial_h);
    EXPECT_EQ(preserved_trial, trial_values);
    EXPECT_EQ(trial_h->get_ijr_info(), trial_layout);
    EXPECT_NE(trial_h->get_wrapper(), delta_h->get_wrapper());
    EXPECT_EQ(trial, trial_before);
    EXPECT_EQ(output, output_before);
    EXPECT_EQ(delta, delta_before);
    EXPECT_EQ(grid_->get_ijr_info(), grid_layout);
    EXPECT_EQ(grid_->get_trace_lo(), grid_trace);
    EXPECT_EQ(&ModuleGint::Gint::get_gint_info(), context);
    EXPECT_EQ(grid_->get_exec_precision(), ModuleGint::GintPrecision::fp64);
}

TEST_F(GintVlTest, EmptyGridRankPreservesGlobalPeriodicMatrixAndNorm)
{
    initialize_grid(false);
    const auto distributed_potential = local_potential(true);
    auto distributed_h = integrate(distributed_potential);
    const auto distributed_values = global_values(*distributed_h);
    const auto reference = direct_periodic_sum(true);
    expect_close(distributed_values, reference);

    initialize_grid(true);
    const auto concentrated_potential = local_potential(true);
    auto concentrated_h = integrate(concentrated_potential);
    const auto concentrated_values = global_values(*concentrated_h);
    expect_close(concentrated_values, reference);
    expect_close(concentrated_values, distributed_values);
    if (size_ == 2 && rank_ == 1)
    {
        EXPECT_TRUE(concentrated_potential.empty());
        EXPECT_EQ(grid_->get_local_mgrid_num(), 0);
        EXPECT_GT(concentrated_h->get_nnr(), 0);
    }
    std::ostringstream measured_norm;
    measured_norm << std::setprecision(17) << norm(concentrated_values);
    std::ostringstream reference_norm;
    reference_norm << std::setprecision(17) << norm(reference);
    RecordProperty("global_hr_frobenius", measured_norm.str());
    RecordProperty("direct_sum_frobenius", reference_norm.str());
    RecordProperty("mpi_ranks", size_);
}

TEST_F(GintVlTest, ProbeAcceptedOnlyRestartAndEmptyGridMatchIndependentIntegral)
{
    initialize_grid(true);
    auto input = probe_input();
    const bool writer = rank_ == 0;
    ProbeDirectory directory(writer);
    const std::string output_path = directory.output_path();
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    const auto preserved_h = global_values(*trial_h);
    const auto reference_trial = direct_periodic_sum(false);
    auto reference_delta = direct_periodic_sum(true);
    for (std::size_t i = 0; i < reference_delta.size(); ++i) { reference_delta[i] -= reference_trial[i]; }
    const double expected_difference = norm(reference_delta);
    const double expected_reference = norm(reference_trial);
    const auto functional_ids = XC_Functional::get_func_id();
    const auto* grid_context = &ModuleGint::Gint::get_gint_info();
    {
        module_rt::OutputDensityHProbe probe(input, cell_, false, writer, output_path);
        if (size_ == 2)
        {
            auto invalid_empty_grid = potential_matrix(trial_values);
            if (rank_ == 1) { invalid_empty_grid.create(1, 1, true); }
            EXPECT_THROW(probe.capture(invalid_empty_grid, grid_.get(), 4, 1), std::runtime_error);
        }
        auto alternative_values = trial_values;
        for (double& value : alternative_values) { value += 0.11; }
        const auto alternative_trial = potential_matrix(alternative_values);
        probe.capture(alternative_trial, grid_.get(), 4, 2);
        // Replacing the same chronological key is legal: only this last
        // capture must enter the later Vout-Vtrial integral.
        probe.capture(trial, grid_.get(), 4, 2);
        probe.record(output, *trial_h, grid_.get(), 4, 2, false);
        if (writer)
        {
            const std::vector<int> none;
            expect_probe_rows(output_path, none, none, expected_difference, expected_reference);
        }
        probe.record(output, *trial_h, grid_.get(), 4, 2, true);
        EXPECT_THROW(probe.record(output, *trial_h, grid_.get(), 4, 2, true), std::runtime_error);
        if (writer)
        {
            const std::vector<int> steps = {4};
            const std::vector<int> iterations = {2};
            expect_probe_rows(output_path, steps, iterations, expected_difference, expected_reference);
        }
    }
    input.mdp.md_restart = true;
    {
        module_rt::OutputDensityHProbe restarted(input, cell_, false, writer, output_path);
        restarted.capture(trial, grid_.get(), 5, 1);
        restarted.record(output, *trial_h, grid_.get(), 5, 1, true);
    }
    if (writer)
    {
        const std::vector<int> steps = {4, 5};
        const std::vector<int> iterations = {2, 1};
        expect_probe_rows(output_path, steps, iterations, expected_difference, expected_reference);
    }
    const auto after_h = global_values(*trial_h);
    EXPECT_EQ(after_h, preserved_h);
    for (int i = 0; i < trial.nc; ++i)
    {
        EXPECT_DOUBLE_EQ(trial.c[i], trial_values[i]);
        EXPECT_DOUBLE_EQ(output.c[i], output_values[i]);
    }
    EXPECT_EQ(XC_Functional::get_func_id(), functional_ids);
    EXPECT_EQ(&ModuleGint::Gint::get_gint_info(), grid_context);
    if (size_ == 2 && rank_ == 1)
    {
        EXPECT_EQ(trial.nc, 0);
        EXPECT_EQ(output.nc, 0);
        EXPECT_EQ(grid_->get_local_mgrid_num(), 0);
    }
}

TEST_F(GintVlTest, ProbeReturnsOwnedResidualMatchingIndependentIntegral)
{
    static_assert(!std::is_copy_constructible<module_rt::OutputDensityHResidual>::value,
                  "Residual matrices have one independent owner");
    initialize_grid(true);
    const auto input = probe_input();
    const bool writer = rank_ == 0;
    ProbeDirectory directory(writer);
    const std::string output_path = directory.output_path();
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    const auto preserved_h = global_values(*trial_h);
    const auto reference_trial = direct_periodic_sum(false);
    auto reference_delta = direct_periodic_sum(true);
    for (std::size_t i = 0; i < reference_delta.size(); ++i) { reference_delta[i] -= reference_trial[i]; }
    const double expected_difference = norm(reference_delta);
    const double expected_reference = norm(reference_trial);
    const double expected_residual = expected_difference / std::max(1.0, expected_reference);
    const double tolerance = 5e-11 * std::max(1.0, expected_reference);
    const auto grid_trace = grid_->get_trace_lo();
    const auto* grid_context = &ModuleGint::Gint::get_gint_info();
    module_rt::OutputDensityHResidual result;
    {
        module_rt::OutputDensityHProbe probe(input, cell_, false, writer, output_path);
        probe.capture(trial, grid_.get(), 30, 1);
        const auto pending = probe.record_with_result(output, *trial_h, grid_.get(), 30, 1, false);
        EXPECT_FALSE(pending.available);
        EXPECT_FALSE(pending.delta_hr_ry);
        EXPECT_EQ(pending.step, -1);
        result = probe.record_with_result(output, *trial_h, grid_.get(), 30, 1, true);
        ASSERT_TRUE(result.available);
        ASSERT_TRUE(result.delta_hr_ry);
        EXPECT_EQ(result.step, 30);
        EXPECT_EQ(result.iteration, 1);
        EXPECT_EQ(result.delta_hr_ry->get_paraV(), &layout_);
        EXPECT_NE(result.delta_hr_ry->get_wrapper(), trial_h->get_wrapper());
        EXPECT_EQ(result.delta_hr_ry->get_ijr_info(), trial_h->get_ijr_info());
        const auto measured_delta = global_values(*result.delta_hr_ry);
        expect_close(measured_delta, reference_delta);
        EXPECT_NEAR(result.delta_hr_fro_ry, expected_difference, tolerance);
        EXPECT_NEAR(result.trial_hr_fro_ry, expected_reference, tolerance);
        EXPECT_NEAR(result.normalized_residual, expected_residual, tolerance);
        EXPECT_THROW(probe.record_with_result(output, *trial_h, grid_.get(), 30, 1, true), std::runtime_error);

        // New captures/integrals cannot mutate the already returned matrix.
        probe.capture(trial, grid_.get(), 31, 1);
        const auto zero = probe.record_with_result(trial, *trial_h, grid_.get(), 31, 1, true);
        ASSERT_TRUE(zero.available);
        ASSERT_TRUE(zero.delta_hr_ry);
        EXPECT_NE(zero.delta_hr_ry->get_wrapper(), result.delta_hr_ry->get_wrapper());
        const auto zero_values = global_values(*zero.delta_hr_ry);
        for (const double value : zero_values) { EXPECT_DOUBLE_EQ(value, 0.0); }
        EXPECT_DOUBLE_EQ(zero.delta_hr_fro_ry, 0.0);
        EXPECT_DOUBLE_EQ(zero.normalized_residual, 0.0);
        const auto preserved_delta = global_values(*result.delta_hr_ry);
        EXPECT_EQ(preserved_delta, measured_delta);

        // A complex trial must retain its imaginary contribution to the
        // reference norm; the local scalar potential difference is still real.
        hamilt::HContainer<std::complex<double>> complex_trial(&layout_);
        for (const auto& r : translations_)
        {
            const hamilt::AtomPair<std::complex<double>> pair(0, 0, r, &layout_);
            complex_trial.insert_pair(pair);
        }
        complex_trial.allocate(nullptr, true);
        ASSERT_EQ(complex_trial.get_nnr(), trial_h->get_nnr());
        const double imaginary = 0.04;
        for (int i = 0; i < complex_trial.get_nnr(); ++i)
        {
            complex_trial.get_wrapper()[i] = std::complex<double>(trial_h->get_wrapper()[i], imaginary);
        }
        const auto* complex_data = complex_trial.get_wrapper();
        const std::vector<std::complex<double>> complex_before(complex_data, complex_data + complex_trial.get_nnr());
        probe.capture(trial, grid_.get(), 32, 2);
        const auto complex_result = probe.record_with_result(output, complex_trial, grid_.get(), 32, 2, true);
        ASSERT_TRUE(complex_result.available);
        ASSERT_TRUE(complex_result.delta_hr_ry);
        const auto complex_delta = global_values(*complex_result.delta_hr_ry);
        expect_close(complex_delta, reference_delta);
        const double global_elements = translations_.size() * orbitals * orbitals;
        const double expected_complex_reference = std::sqrt(expected_reference * expected_reference
            + global_elements * imaginary * imaginary);
        EXPECT_NEAR(complex_result.trial_hr_fro_ry, expected_complex_reference, tolerance);
        EXPECT_NEAR(complex_result.delta_hr_fro_ry, expected_difference, tolerance);
        for (int i = 0; i < complex_trial.get_nnr(); ++i)
        {
            EXPECT_EQ(complex_trial.get_wrapper()[i], complex_before[i]);
        }
        if (writer)
        {
            const auto rows = read_probe_file(output_path);
            ASSERT_EQ(rows.rows.size(), 3u);
            EXPECT_EQ(rows.headers, 1);
            EXPECT_EQ(rows.rows[0].step, 30);
            EXPECT_NEAR(rows.rows[0].difference, result.delta_hr_fro_ry, tolerance);
            EXPECT_DOUBLE_EQ(rows.rows[1].difference, 0.0);
        }
    }
    // Ownership also survives destruction of the probe and explicit moves.
    const auto* owner = result.delta_hr_ry.get();
    module_rt::OutputDensityHResidual moved(std::move(result));
    EXPECT_TRUE(moved.available);
    EXPECT_EQ(moved.delta_hr_ry.get(), owner);
    EXPECT_FALSE(result.available);
    EXPECT_FALSE(result.delta_hr_ry);
    EXPECT_EQ(result.step, -1);
    result = std::move(moved);
    EXPECT_TRUE(result.available);
    EXPECT_EQ(result.delta_hr_ry.get(), owner);
    EXPECT_FALSE(moved.available);
    EXPECT_FALSE(moved.delta_hr_ry);
    const auto after_move = global_values(*result.delta_hr_ry);
    expect_close(after_move, reference_delta);
    const auto after_h = global_values(*trial_h);
    EXPECT_EQ(after_h, preserved_h);
    for (int i = 0; i < trial.nc; ++i)
    {
        EXPECT_DOUBLE_EQ(trial.c[i], trial_values[i]);
        EXPECT_DOUBLE_EQ(output.c[i], output_values[i]);
    }
    EXPECT_EQ(grid_->get_trace_lo(), grid_trace);
    EXPECT_EQ(&ModuleGint::Gint::get_gint_info(), grid_context);
    if (size_ == 2 && rank_ == 1)
    {
        EXPECT_EQ(trial.nc, 0);
        EXPECT_GT(result.delta_hr_ry->get_nnr(), 0);
    }
}

TEST_F(GintVlTest, ExplicitProbeMeasuresWithoutDiagnosticInputOrWritableDirectory)
{
    initialize_grid(true);
    auto input = probe_input();
    input.td_h_closure_diagnostics = false;
    const bool writer = rank_ == 0;
    // No rank creates a file. The absent child also proves construction and
    // measurement have no dependency on a writable diagnostics destination.
    ProbeDirectory directory(false);
    const std::string path = directory.output_path() + "absent-child/";
    const std::string output_file = path + "td_output_h_closure.tsv";
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    const auto preserved_h = global_values(*trial_h);
    const auto grid_layout = grid_->get_ijr_info();
    const auto grid_trace = grid_->get_trace_lo();
    const auto* grid_context = &ModuleGint::Gint::get_gint_info();
    const auto reference_trial = direct_periodic_sum(false);
    auto reference_delta = direct_periodic_sum(true);
    for (std::size_t i = 0; i < reference_delta.size(); ++i) { reference_delta[i] -= reference_trial[i]; }
    const double expected_difference = norm(reference_delta);
    const double expected_reference = norm(reference_trial);
    const double expected_residual = expected_difference / std::max(1.0, expected_reference);
    const double tolerance = 5e-11 * std::max(1.0, expected_reference);
    module_rt::OutputDensityHProbeOptions options;
    options.measurement_enabled = true;
    options.require_supported = true;
    module_rt::OutputDensityHResidual result;
    {
        module_rt::OutputDensityHProbe probe(input, cell_, false, writer, path, options);
        // The constructor keeps immutable copies rather than borrowing mutable
        // caller options. This must neither disable measurement nor enable I/O.
        options.measurement_enabled = false;
        options.write_diagnostics = true;
        options.require_supported = false;
        probe.capture(trial, grid_.get(), 50, 1);
        const auto pending = probe.record_with_result(output, *trial_h, grid_.get(), 50, 1, false);
        EXPECT_FALSE(pending.available);
        result = probe.record_with_result(output, *trial_h, grid_.get(), 50, 1, true);
        EXPECT_THROW(probe.record_with_result(output, *trial_h, grid_.get(), 50, 1, true), std::runtime_error);
    }
    ASSERT_TRUE(result.available);
    ASSERT_TRUE(result.delta_hr_ry);
    EXPECT_EQ(result.step, 50);
    EXPECT_EQ(result.iteration, 1);
    const auto measured_delta = global_values(*result.delta_hr_ry);
    expect_close(measured_delta, reference_delta);
    EXPECT_NEAR(result.delta_hr_fro_ry, expected_difference, tolerance);
    EXPECT_NEAR(result.trial_hr_fro_ry, expected_reference, tolerance);
    EXPECT_NEAR(result.normalized_residual, expected_residual, tolerance);
    const auto after_h = global_values(*trial_h);
    EXPECT_EQ(after_h, preserved_h);
    EXPECT_EQ(grid_->get_ijr_info(), grid_layout);
    EXPECT_EQ(grid_->get_trace_lo(), grid_trace);
    EXPECT_EQ(&ModuleGint::Gint::get_gint_info(), grid_context);
    EXPECT_EQ(grid_->get_exec_precision(), ModuleGint::GintPrecision::fp64);
    EXPECT_FALSE(input.td_h_closure_diagnostics);
    EXPECT_NE(access(path.c_str(), F_OK), 0);
    std::ifstream file(output_file);
    EXPECT_FALSE(file.good());
    if (size_ == 2 && rank_ == 1)
    {
        EXPECT_EQ(grid_->get_local_mgrid_num(), 0);
        EXPECT_GT(result.delta_hr_ry->get_nnr(), 0);
    }
}

TEST_F(GintVlTest, ExplicitProbeCanWriteWithDiagnosticInputDisabled)
{
    initialize_grid(false);
    auto input = probe_input();
    input.td_h_closure_diagnostics = false;
    const bool writer = rank_ == 0;
    ProbeDirectory directory(writer);
    const std::string path = directory.output_path();
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    module_rt::OutputDensityHProbeOptions options;
    options.measurement_enabled = true;
    options.write_diagnostics = true;
    options.require_supported = true;
    module_rt::OutputDensityHProbe probe(input, cell_, false, writer, path, options);
    probe.capture(trial, grid_.get(), 51, 1);
    const auto result = probe.record_with_result(output, *trial_h, grid_.get(), 51, 1, true);
    ASSERT_TRUE(result.available);
    EXPECT_FALSE(input.td_h_closure_diagnostics);
    if (writer)
    {
        const std::vector<int> steps = {51};
        const std::vector<int> iterations = {1};
        expect_probe_rows(path, steps, iterations, result.delta_hr_fro_ry, result.trial_hr_fro_ry);
    }
}

TEST_F(GintVlTest, ExplicitProbeCanStaySilentOrRequireAvailableMeasurement)
{
    initialize_grid(false);
    const auto input = probe_input();
    const bool writer = rank_ == 0;
    ProbeDirectory directory(false);
    const std::string path = directory.output_path() + "absent-child/";
    const std::string output_file = path + "td_output_h_closure.tsv";
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    module_rt::OutputDensityHProbeOptions options;
    {
        module_rt::OutputDensityHProbe disabled(input, cell_, false, writer, path, options);
        disabled.capture(trial, nullptr, 0, 0);
        const auto unavailable = disabled.record_with_result(output, *trial_h, nullptr, 0, 0, true);
        EXPECT_FALSE(unavailable.available);
        EXPECT_FALSE(unavailable.delta_hr_ry);
    }
    options.measurement_enabled = true;
    {
        module_rt::OutputDensityHProbe unsupported(input, cell_, true, writer, path, options);
        unsupported.capture(trial, nullptr, 1, 1);
        const auto unavailable = unsupported.record_with_result(output, *trial_h, nullptr, 1, 1, true);
        EXPECT_FALSE(unavailable.available);
        EXPECT_FALSE(unavailable.delta_hr_ry);
    }
    options.require_supported = true;
    options.write_diagnostics = true;
    // Rejection precedes diagnostics I/O, including when a caller requested it.
    EXPECT_THROW({
        module_rt::OutputDensityHProbe required(input, cell_, true, writer, path, options);
    }, std::runtime_error);
    options.measurement_enabled = false;
    EXPECT_THROW({
        module_rt::OutputDensityHProbe required(input, cell_, false, writer, path, options);
    }, std::runtime_error);
    EXPECT_TRUE(input.td_h_closure_diagnostics);
    EXPECT_NE(access(path.c_str(), F_OK), 0);
    std::ifstream file(output_file);
    EXPECT_FALSE(file.good());
}

TEST_F(GintVlTest, ExplicitProbeRejectsRankLocalOptionsAndSupportCollectively)
{
    initialize_grid(false);
    const auto input = probe_input();
    const bool writer = rank_ == 0;
    ProbeDirectory directory(false);
    const std::string path = directory.output_path() + "absent-child/";
    if (size_ == 2)
    {
        for (int setting = 0; setting < 3; ++setting)
        {
            SCOPED_TRACE(setting);
            module_rt::OutputDensityHProbeOptions options;
            options.measurement_enabled = true;
            if (setting == 0) { options.measurement_enabled = rank_ == 0; }
            if (setting == 1) { options.write_diagnostics = rank_ == 0; }
            if (setting == 2) { options.require_supported = rank_ == 0; }
            EXPECT_THROW({
                module_rt::OutputDensityHProbe divergent(input, cell_, false, writer, path, options);
            }, std::runtime_error);
        }
    }
    module_rt::OutputDensityHProbeOptions options;
    options.measurement_enabled = true;
    options.require_supported = true;
    const bool local_exx = rank_ == size_ - 1;
    EXPECT_THROW({
        module_rt::OutputDensityHProbe unsupported(input, cell_, local_exx, writer, path, options);
    }, std::runtime_error);
    EXPECT_NE(access(path.c_str(), F_OK), 0);
}

TEST_F(GintVlTest, ProbeResidualDisabledUnsupportedAndFailedCallsDoNotPublish)
{
    initialize_grid(false);
    auto input = probe_input();
    const bool writer = rank_ == 0;
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    {
        ProbeDirectory disabled_directory(writer);
        const std::string path = disabled_directory.output_path();
        input.td_h_closure_diagnostics = false;
        module_rt::OutputDensityHProbe disabled(input, cell_, false, writer, path);
        // A disabled API must return before even consulting an invalid grid.
        disabled.capture(trial, nullptr, 0, 0);
        const auto unavailable = disabled.record_with_result(output, *trial_h, nullptr, 0, 0, true);
        EXPECT_FALSE(unavailable.available);
        EXPECT_FALSE(unavailable.delta_hr_ry);
        EXPECT_EQ(unavailable.step, -1);
        if (writer)
        {
            std::ifstream file(path + "td_output_h_closure.tsv");
            std::string line;
            ASSERT_TRUE(static_cast<bool>(std::getline(file, line)));
            EXPECT_EQ(line, "# unsupported: diagnostic disabled");
        }
    }
    input.td_h_closure_diagnostics = true;
    {
        ProbeDirectory unsupported_directory(writer);
        const std::string path = unsupported_directory.output_path();
        module_rt::OutputDensityHProbe unsupported(input, cell_, true, writer, path);
        unsupported.capture(trial, nullptr, 1, 1);
        const auto unavailable = unsupported.record_with_result(output, *trial_h, nullptr, 1, 1, true);
        EXPECT_FALSE(unavailable.available);
        EXPECT_FALSE(unavailable.delta_hr_ry);
    }
    {
        ProbeDirectory directory(writer);
        const std::string path = directory.output_path();
        module_rt::OutputDensityHProbe probe(input, cell_, false, writer, path);
        probe.capture(trial, grid_.get(), 40, 1);
        auto invalid_output = potential_matrix(output_values);
        if (rank_ == size_ - 1) { invalid_output.c[0] = std::numeric_limits<double>::quiet_NaN(); }
        module_rt::OutputDensityHResidual unpublished;
        EXPECT_THROW(unpublished = probe.record_with_result(invalid_output, *trial_h, grid_.get(), 40, 1, true),
                     std::runtime_error);
        EXPECT_FALSE(unpublished.available);
        EXPECT_FALSE(unpublished.delta_hr_ry);
        if (writer)
        {
            const std::vector<int> none;
            expect_probe_rows(path, none, none, 0.0, 0.0);
        }
        const auto recovered = probe.record_with_result(output, *trial_h, grid_.get(), 40, 1, true);
        EXPECT_TRUE(recovered.available);
        EXPECT_TRUE(recovered.delta_hr_ry);
    }
}

TEST_F(GintVlTest, ProbeRejectsRankLocalChronologyAcceptanceAndPotentialErrorsCollectively)
{
    initialize_grid(false);
    const auto input = probe_input();
    const bool writer = rank_ == 0;
    ProbeDirectory directory(writer);
    const std::string output_path = directory.output_path();
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    module_rt::OutputDensityHProbe probe(input, cell_, false, writer, output_path);
    if (size_ == 2)
    {
        const int divergent_step = 10 + rank_;
        EXPECT_THROW(probe.capture(trial, grid_.get(), divergent_step, 1), std::runtime_error);
    }
    probe.capture(trial, grid_.get(), 10, 1);
    if (size_ == 2)
    {
        const bool divergent_acceptance = rank_ == 0;
        EXPECT_THROW(probe.record(output, *trial_h, grid_.get(), 10, 1, divergent_acceptance), std::runtime_error);
        const int divergent_iteration = 1 + rank_;
        EXPECT_THROW(probe.record(output, *trial_h, grid_.get(), 10, divergent_iteration, true), std::runtime_error);
    }
    auto invalid_output = potential_matrix(output_values);
    auto invalid_trial = potential_matrix(trial_values);
    const int invalid_rank = size_ - 1;
    if (rank_ == invalid_rank)
    {
        invalid_output.c[0] = std::numeric_limits<double>::quiet_NaN();
        invalid_trial.c[0] = std::numeric_limits<double>::infinity();
    }
    EXPECT_THROW(probe.record(invalid_output, *trial_h, grid_.get(), 10, 1, true), std::runtime_error);
    EXPECT_THROW(probe.capture(invalid_trial, grid_.get(), 10, 2), std::runtime_error);
    if (writer)
    {
        const std::vector<int> none;
        expect_probe_rows(output_path, none, none, 0.0, 0.0);
    }
    // A fresh common capture recovers after a collectively failed capture.
    probe.capture(trial, grid_.get(), 10, 3);
    probe.record(output, *trial_h, grid_.get(), 10, 3, true);
    if (writer)
    {
        const auto reference_trial = direct_periodic_sum(false);
        auto reference_delta = direct_periodic_sum(true);
        for (std::size_t i = 0; i < reference_delta.size(); ++i) { reference_delta[i] -= reference_trial[i]; }
        const double expected_difference = norm(reference_delta);
        const double expected_reference = norm(reference_trial);
        const std::vector<int> steps = {10};
        const std::vector<int> iterations = {3};
        expect_probe_rows(output_path, steps, iterations, expected_difference, expected_reference);
    }
}

TEST_F(GintVlTest, ProbeFailedSameKeyReplacementInvalidatesEveryRankSnapshot)
{
    initialize_grid(false);
    const auto input = probe_input();
    const bool writer = rank_ == 0;
    ProbeDirectory directory(writer);
    const std::string output_path = directory.output_path();
    const auto trial_values = local_potential(false);
    const auto output_values = local_potential(true);
    const auto trial = potential_matrix(trial_values);
    const auto output = potential_matrix(output_values);
    auto trial_h = integrate(trial_values);
    module_rt::OutputDensityHProbe probe(input, cell_, false, writer, output_path);
    probe.capture(trial, grid_.get(), 20, 1);

    auto replacement_values = trial_values;
    for (double& value : replacement_values) { value += 0.13; }
    auto replacement = potential_matrix(replacement_values);
    const int invalid_rank = size_ - 1;
    if (rank_ == invalid_rank)
    {
        replacement.c[0] = std::numeric_limits<double>::quiet_NaN();
    }
    // The valid rank sees a genuinely different replacement, while the bad
    // rank still had a valid old snapshot. A failed collective capture must
    // invalidate both, not permit a mixed old/new or stale accepted integral.
    EXPECT_THROW(probe.capture(replacement, grid_.get(), 20, 1), std::runtime_error);
    EXPECT_THROW(probe.record(output, *trial_h, grid_.get(), 20, 1, true), std::runtime_error);
    if (writer)
    {
        const std::vector<int> none;
        expect_probe_rows(output_path, none, none, 0.0, 0.0);
    }

    probe.capture(trial, grid_.get(), 20, 1);
    probe.record(output, *trial_h, grid_.get(), 20, 1, true);
    if (writer)
    {
        const auto reference_trial = direct_periodic_sum(false);
        auto reference_delta = direct_periodic_sum(true);
        for (std::size_t i = 0; i < reference_delta.size(); ++i) { reference_delta[i] -= reference_trial[i]; }
        const double expected_difference = norm(reference_delta);
        const double expected_reference = norm(reference_trial);
        const std::vector<int> steps = {20};
        const std::vector<int> iterations = {1};
        expect_probe_rows(output_path, steps, iterations, expected_difference, expected_reference);
    }
}
} // namespace
