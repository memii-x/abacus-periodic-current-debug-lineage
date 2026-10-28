#include "shg_compensation_runtime.h"

#include "accepted_curvature_time_folding.h"
#include "evolve_psi.h"
#include "output_density_h_probe.h"
#include "td_folding.h"
#include "source_base/constants.h"
#include "source_base/matrix3.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#ifdef __MPI
#include "source_base/module_external/blacs_connector.h"
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <map>
#include <new>
#include <stdexcept>
#include <utility>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

struct AppendFailureDiagnostic
{
    int blacs_row;
    int blacs_col;
    int step;
    int iteration;
    unsigned long long source_version;
    unsigned long long frame_epoch;
    unsigned long long history;
    int available;
    int delta_ptr;
    double delta_hr_fro_ry;
    double trial_hr_fro_ry;
    double normalized_residual;
    double h_closure_limit;
    const char* reason;
    char what[256];
};

void copy_append_failure_text(char (&destination)[256], const char* source) noexcept
{
    const char* text = source;
    if (text == nullptr) { text = "(null)"; }
    std::size_t index = 0;
    while (index < 255 && text[index] != '\0')
    {
        const unsigned char value = static_cast<unsigned char>(text[index]);
        if (value < 32 || value == 127) { destination[index] = ' '; }
        else { destination[index] = text[index]; }
        ++index;
    }
    destination[index] = '\0';
}

void emit_append_failure(const AppendFailureDiagnostic& diagnostic) noexcept
{
    // Best effort only: no C++ allocation/stream and no extra collective. A
    // diagnostic I/O error must not prevent entry to the original failure gate.
    (void)std::fprintf(stderr,
        "RT_COMPENSATION_APPEND_REJECTED blacs_row=%d blacs_col=%d step=%d iter=%d "
        "source_version=%llu frame_epoch=%llu history=%llu available=%d delta_ptr=%d "
        "delta_hr_fro_ry=%.17g trial_hr_fro_ry=%.17g normalized_residual=%.17g "
        "h_closure_limit=%.17g reason=%s what=%s\n",
        diagnostic.blacs_row, diagnostic.blacs_col, diagnostic.step, diagnostic.iteration,
        diagnostic.source_version, diagnostic.frame_epoch, diagnostic.history,
        diagnostic.available, diagnostic.delta_ptr, diagnostic.delta_hr_fro_ry,
        diagnostic.trial_hr_fro_ry, diagnostic.normalized_residual,
        diagnostic.h_closure_limit, diagnostic.reason, diagnostic.what);
    (void)std::fflush(stderr);
}

bool finite_vector(const ModuleBase::Vector3<double>& value)
{
    return std::isfinite(value.x) && std::isfinite(value.y) && std::isfinite(value.z);
}

std::array<double, 25> iteration_values(const ShgCompensationRuntimeIteration& iteration)
{
    const auto& m = iteration.midpoint;
    return {{iteration.stamp.time, iteration.stamp.timestep, iteration.timestep_fs,
        iteration.endpoint_field_ha.x, iteration.endpoint_field_ha.y, iteration.endpoint_field_ha.z,
        iteration.a_left_ha.x, iteration.a_left_ha.y, iteration.a_left_ha.z,
        iteration.a_right_ha.x, iteration.a_right_ha.y, iteration.a_right_ha.z, m.time_ha,
        m.vector_potential.x, m.vector_potential.y, m.vector_potential.z,
        m.electric_field.x, m.electric_field.y, m.electric_field.z,
        m.field_derivative.x, m.field_derivative.y, m.field_derivative.z,
        m.field_second_derivative.x, m.field_second_derivative.y, m.field_second_derivative.z}};
}

bool close_clock(const double a, const double b, const double h)
{
    const double scale = std::max(std::max(std::abs(a), std::abs(b)), h);
    const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * scale;
    return std::isfinite(a) && std::isfinite(b) && std::isfinite(h) && h > 0.0
        && tolerance <= 1.0e-8 * h && std::abs(a - b) <= tolerance;
}

void append_extent(std::vector<int>& key, const long long value)
{
    const unsigned long long bits = static_cast<unsigned long long>(value);
    const unsigned long long mask = (1ULL << 30) - 1;
    key.push_back(static_cast<int>(bits & mask));
    key.push_back(static_cast<int>((bits >> 30) & mask));
    key.push_back(static_cast<int>(bits >> 60));
}

std::vector<int> layout_key(const Parallel_Orbitals& layout)
{
    std::vector<int> key{layout.nrow, layout.ncol, layout.nb, layout.dim0, layout.dim1,
        layout.get_coord_row(), layout.get_coord_col(), layout.get_global_row_size(),
        layout.get_global_col_size(), layout.nbands, layout.ncol_bands, layout.nrow_bands};
    append_extent(key, layout.nloc);
    append_extent(key, layout.nloc_wfc);
    key.insert(key.end(), layout.atom_begin_row.begin(), layout.atom_begin_row.end());
    key.push_back(-1);
    key.insert(key.end(), layout.atom_begin_col.begin(), layout.atom_begin_col.end());
#ifdef __MPI
    key.insert(key.end(), layout.desc, layout.desc + 9);
    key.insert(key.end(), layout.desc_wfc, layout.desc_wfc + 9);
#endif
    return key;
}

void validate_atomic_trace(const std::vector<int>& trace, const int local_size)
{
    int previous = -1;
    for (const int offset : trace)
    {
        // Parallel_Orbitals uses -1 when this rank owns no AO of an atom.
        // Only owned offsets (and the final local-size sentinel) are ordered.
        if (offset == -1) { continue; }
        if (offset < -1 || offset > local_size || offset < previous)
        {
            throw std::invalid_argument("Invalid sHG runtime atomic trace");
        }
        previous = offset;
    }
}

template <typename T>
void validate_native(const hamilt::HContainer<T>& matrix, const Parallel_Orbitals& layout)
{
    if (matrix.get_paraV() != &layout || matrix.is_gamma_only() || matrix.get_current_R() != -1
        || layout.atom_begin_row.empty() || layout.atom_begin_row.size() != layout.atom_begin_col.size()
        || layout.atom_begin_row.back() != layout.nrow || layout.atom_begin_col.back() != layout.ncol)
    {
        throw std::invalid_argument("Invalid sHG runtime real-space frame");
    }
    const std::size_t atoms = layout.atom_begin_row.size() - 1;
    validate_atomic_trace(layout.atom_begin_row, layout.nrow);
    validate_atomic_trace(layout.atom_begin_col, layout.ncol);
    for (int ip = 0; ip < matrix.size_atom_pairs(); ++ip)
    {
        const auto& pair = matrix.get_atom_pair(ip);
        const int i = pair.get_atom_i();
        const int j = pair.get_atom_j();
        if (i < 0 || j < 0 || static_cast<std::size_t>(i) >= atoms || static_cast<std::size_t>(j) >= atoms
            || layout.atom_begin_row[i] < 0 || layout.atom_begin_col[j] < 0
            || pair.get_paraV() != &layout || pair.get_R_size() == 0
            || pair.get_R_size() > static_cast<std::size_t>(std::numeric_limits<int>::max())
            || pair.get_row_size() != layout.get_nrow_atom(i)
            || pair.get_col_size() != layout.get_ncol_atom(j)
            || pair.get_begin_row() != layout.atom_begin_row[i]
            || pair.get_begin_col() != layout.atom_begin_col[j]
            || pair.get_row_size() < 0 || pair.get_col_size() < 0)
        {
            throw std::invalid_argument("Invalid sHG runtime block or borrowed layout");
        }
        const std::size_t count = static_cast<std::size_t>(pair.get_row_size()) * pair.get_col_size();
        for (int ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const auto& block = pair.get_HR_values(ir);
            const T* values = block.get_pointer();
            if (block.get_row_size() != pair.get_row_size() || block.get_col_size() != pair.get_col_size()
                || (count != 0 && values == nullptr))
            {
                throw std::invalid_argument("Unallocated sHG runtime block");
            }
            for (std::size_t index = 0; index < count; ++index)
            {
                if (!std::isfinite(std::real(values[index])) || !std::isfinite(std::imag(values[index])))
                {
                    throw std::invalid_argument("Nonfinite sHG runtime block");
                }
            }
        }
    }
}

template <typename T>
std::unique_ptr<hamilt::HContainer<T>> copy_native(
    const hamilt::HContainer<T>& source, const Parallel_Orbitals& layout)
{
    validate_native(source, layout);
    std::unique_ptr<hamilt::HContainer<T>> result(new hamilt::HContainer<T>(source));
    // The same-type constructor clones topology and allocates zero values.
    // Copy actual blocks explicitly, including sources without a wrapper.
    for (int ip = 0; ip < source.size_atom_pairs(); ++ip)
    {
        const auto& old = source.get_atom_pair(ip);
        auto& fresh = result->get_atom_pair(ip);
        const std::size_t count = static_cast<std::size_t>(old.get_row_size()) * old.get_col_size();
        for (int ir = 0; ir < old.get_R_size(); ++ir)
        {
            const T* values = old.get_HR_values(ir).get_pointer();
            T* output = fresh.get_HR_values(ir).get_pointer();
            for (std::size_t index = 0; index < count; ++index) { output[index] = values[index]; }
        }
    }
    return result;
}

template <typename T>
void require_fixed_overlap(const hamilt::HContainer<T>& expected,
                           const hamilt::HContainer<T>& actual, const Parallel_Orbitals& layout)
{
    validate_native(actual, layout);
    if (expected.size_atom_pairs() != actual.size_atom_pairs())
    {
        throw std::invalid_argument("sHG runtime overlap topology changed");
    }
    for (int ip = 0; ip < expected.size_atom_pairs(); ++ip)
    {
        const auto& old = expected.get_atom_pair(ip);
        const hamilt::AtomPair<T>* fresh = nullptr;
        for (int jp = 0; jp < actual.size_atom_pairs(); ++jp)
        {
            const auto& candidate = actual.get_atom_pair(jp);
            if (candidate.get_atom_i() == old.get_atom_i() && candidate.get_atom_j() == old.get_atom_j())
            {
                fresh = &candidate;
                break;
            }
        }
        if (fresh == nullptr || fresh->get_R_size() != old.get_R_size()
            || fresh->get_row_size() != old.get_row_size() || fresh->get_col_size() != old.get_col_size())
        {
            throw std::invalid_argument("sHG runtime overlap block changed");
        }
        const std::size_t count = static_cast<std::size_t>(old.get_row_size()) * old.get_col_size();
        for (int ir = 0; ir < old.get_R_size(); ++ir)
        {
            const int matching = fresh->find_R(old.get_R_index(ir));
            if (matching < 0) { throw std::invalid_argument("sHG runtime overlap R changed"); }
            const T* saved = old.get_HR_values(ir).get_pointer();
            const T* values = fresh->get_HR_values(matching).get_pointer();
            for (std::size_t index = 0; index < count; ++index)
            {
                if (saved[index] != values[index]) { throw std::invalid_argument("sHG runtime overlap values changed"); }
            }
        }
    }
}

template <typename T>
Matrix fold_metric(const hamilt::HContainer<T>& overlap, const ModuleBase::Vector3<double>& k,
                   const ModuleBase::Matrix3& lattice, const double scale,
                   const ModuleBase::Vector3<double>& a, const Parallel_Orbitals& layout)
{
    std::map<ModuleBase::Vector3<int>, Complex> phases;
    for (int ip = 0; ip < overlap.size_atom_pairs(); ++ip)
    {
        const auto& pair = overlap.get_atom_pair(ip);
        for (int ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const auto r = pair.get_R_index(ir);
            const ModuleBase::Vector3<double> direct(r.x, r.y, r.z);
            const auto cartesian = direct * lattice;
            const double angle = (a * cartesian) * scale;
            if (!std::isfinite(angle)) { throw std::invalid_argument("Invalid sHG runtime endpoint phase"); }
            phases[r] = std::polar(1.0, angle);
        }
    }
    Matrix result(layout.nloc, Complex(0.0, 0.0));
    const int column_major = 1;
    folding_HR_td(overlap, result.data(), k, a, phases, layout.nrow, column_major);
    for (const auto& value : result)
    {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
        {
            throw std::overflow_error("Nonfinite sHG runtime folded metric");
        }
    }
    return result;
}

#ifdef __MPI
void require_matching_block(const hamilt::MatrixBlock<Complex>& actual, const Matrix& expected,
                            const Parallel_Orbitals& layout, const double tolerance)
{
    const std::size_t rows = layout.nrow;
    const std::size_t columns = layout.ncol;
    bool valid = actual.p != nullptr && actual.desc != nullptr && actual.row == rows && actual.col == columns
        && expected.size() == static_cast<std::size_t>(layout.nloc);
    if (valid) { valid = std::equal(actual.desc, actual.desc + 9, layout.desc); }
    if (!valid) { throw std::invalid_argument("sHG runtime common-phase block layout mismatch"); }
    for (std::size_t index = 0; index < expected.size(); ++index)
    {
        const Complex value = actual.p[index];
        const double scale = std::max(1.0, std::abs(expected[index]));
        const double limit = tolerance * scale;
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag()) || !std::isfinite(limit)
            || std::abs(value - expected[index]) > limit)
        {
            throw std::invalid_argument("sHG runtime common-phase block is not its private Htrial/S source");
        }
    }
}

template <typename T, std::size_t N>
bool agreed(const Parallel_Orbitals& layout, const std::array<T, N>& local)
{
    auto root = local;
    const bool owner = layout.get_coord_row() == 0 && layout.get_coord_col() == 0;
    char scope[] = "All";
    char topology[] = " ";
    const int count = N;
    if (owner) { Cxgebs2d(layout.blacs_ctxt, scope, topology, count, 1, root.data(), count); }
    else { Cxgebr2d(layout.blacs_ctxt, scope, topology, count, 1, root.data(), count, 0, 0); }
    return root == local;
}

std::array<int, 3> split_version(const unsigned long long version)
{
    const unsigned long long mask = (1ULL << 30) - 1;
    return {{static_cast<int>(version & mask), static_cast<int>((version >> 30) & mask),
             static_cast<int>(version >> 60)}};
}

bool agreed_iteration(const Parallel_Orbitals& layout, const ShgCompensationRuntimeIteration& iteration)
{
    const auto source = split_version(iteration.stamp.source_version);
    const auto epoch = split_version(iteration.stamp.frame_epoch);
    const std::array<int, 8> controls{{iteration.stamp.electronic_step, iteration.scf_iteration,
        source[0], source[1], source[2], epoch[0], epoch[1], epoch[2]}};
    const auto values = iteration_values(iteration);
    const bool control_agreement = agreed(layout, controls);
    const bool value_agreement = agreed(layout, values);
    return control_agreement && value_agreement;
}
#endif
}

template <typename TR>
struct ShgCompensationRuntime<TR>::State
{
    std::unique_ptr<ShgCurvatureHistory> history;
    std::unique_ptr<hamilt::HContainer<TR>> overlap;
    std::unique_ptr<hamilt::HContainer<TR>> trial;
    std::vector<int> layout_identity;
    std::vector<int> frame_identity;
    std::vector<ModuleBase::Vector3<double>> k_direct;
    ModuleBase::Matrix3 lattice;
    double lattice_scale = 0.0;
    int bands = 0;
    int basis = 0;
    ShgCompensationRuntimeSettings settings;
    ShgCompensationRuntimeIteration iteration;
    std::vector<PreparedShgCompensationStep> prepared;
    std::vector<MidpointMatrices> midpoint_views;
    std::vector<ActualMapDefectCallerContext> context_views;
    std::size_t prepared_count = 0;
    bool captured = false;
    bool finished = false;
    bool views_bound = false;
    bool terminal = false;
    bool configuration_agreed = false;
};

template <typename TR>
void ShgCompensationRuntime<TR>::require_all(const bool valid, const char* message) const
{
    try
    {
#ifdef __MPI
        actual_map_defect_require_all(*layout_, valid, message);
#else
        if (!valid) { throw std::invalid_argument(message); }
#endif
    }
    catch (...)
    {
        if (state_) { state_->terminal = true; }
        throw;
    }
}

template <typename TR>
ShgCompensationRuntime<TR>::ShgCompensationRuntime(
    const std::array<const hamilt::HContainer<TR>*, 3>& connection,
    const hamilt::HContainer<TR>& fixed_overlap,
    const Parallel_Orbitals& layout,
    const int band_count,
    const int basis_size,
    const std::vector<ModuleBase::Vector3<double>>& k_direct,
    const ModuleBase::Matrix3& lattice,
    const double lattice_scale,
    const ShgCompensationRuntimeSettings& settings) : layout_(&layout)
{
    bool valid = false;
#ifdef __MPI
    int rows = 0;
    int columns = 0;
    int row = 0;
    int column = 0;
    Cblacs_gridinfo(layout.blacs_ctxt, &rows, &columns, &row, &column);
    // Ranks outside a valid common grid cannot participate in any recovery.
    if (rows <= 0 || columns <= 0 || row < 0 || column < 0)
    {
        throw std::invalid_argument("sHG runtime requires a valid common BLACS grid");
    }
    valid = rows == layout.dim0 && columns == layout.dim1
        && row == layout.get_coord_row() && column == layout.get_coord_col();
#endif
    if (!valid) { throw std::invalid_argument("sHG runtime requires the MPI/BLACS CPU layout"); }
    const int maximum = std::numeric_limits<int>::max();
    valid = band_count > 0 && basis_size >= band_count && basis_size <= maximum / 3
        && basis_size <= maximum / basis_size && !k_direct.empty()
        && k_direct.size() <= static_cast<std::size_t>(std::numeric_limits<int>::max())
        && layout.nrow > 0 && layout.ncol > 0
        && layout.nrow <= basis_size && layout.ncol <= basis_size
        && layout.get_global_row_size() == basis_size && layout.get_global_col_size() == basis_size
        && layout.nloc == static_cast<long long>(layout.nrow) * layout.ncol
        && std::isfinite(lattice_scale) && lattice_scale > 0.0
        && std::isfinite(settings.output_h_closure_limit) && settings.output_h_closure_limit > 0.0;
    if (!valid) { throw std::invalid_argument("Invalid sHG runtime dimensions or measured closure limit"); }
    bool allocated = true;
    try
    {
        state_.reset(new State);
        state_->overlap = copy_native(fixed_overlap, layout);
        state_->history.reset(new ShgCurvatureHistory(connection, fixed_overlap));
        state_->layout_identity = layout_key(layout);
        state_->k_direct = k_direct;
        state_->lattice = lattice;
        state_->lattice_scale = lattice_scale;
        state_->bands = band_count;
        state_->basis = basis_size;
        state_->settings = settings;
    }
    catch (...) { allocated = false; }
    if (!allocated) { throw std::runtime_error("sHG runtime fixed-frame construction failed"); }
}

template <typename TR>
ShgCompensationRuntime<TR>::~ShgCompensationRuntime() = default;

template <typename TR>
void ShgCompensationRuntime<TR>::agree_configuration()
{
    if (state_->configuration_agreed) { return; }
#ifdef __MPI
    const auto& layout = *layout_;
    const auto& settings = state_->settings;
    const auto& lattice = state_->lattice;
    const int k_count = state_->k_direct.size();
    const int solver = static_cast<int>(settings.preparation.solve.solver);
    const int inner_solver = static_cast<int>(settings.preparation.solve.inner_solver);
    const std::array<int, 6> controls{{state_->bands, state_->basis, k_count,
        settings.preparation.solve.max_iterations, solver, inner_solver}};
    const auto& p = settings.preparation;
    const std::array<double, 12> scalars{{state_->lattice_scale, settings.output_h_closure_limit,
        p.roots.eigenvalue_floor, p.roots.hermitian_tolerance, p.roots.residual_tolerance,
        p.jet_tolerance, p.solve.relative_tolerance, p.solve.relaxation,
        p.solve.gram_floor, p.solve.gram_tolerance, p.solve.frame_tolerance, p.solve.linear_tolerance}};
    const std::array<double, 9> cell{{lattice.e11, lattice.e12, lattice.e13,
        lattice.e21, lattice.e22, lattice.e23, lattice.e31, lattice.e32, lattice.e33}};
    const bool same_controls = agreed(layout, controls);
    const bool same_scalars = agreed(layout, scalars);
    const bool same_cell = agreed(layout, cell);
    bool valid = same_controls && same_scalars && same_cell;
    for (const auto value : scalars) { valid = valid && std::isfinite(value) && value > 0.0; }
    for (const auto value : cell) { valid = valid && std::isfinite(value); }
    valid = valid && p.solve.relaxation <= 1.0 && p.solve.max_iterations > 0
        && p.solve.max_iterations < std::numeric_limits<int>::max()
        && (p.solve.solver == ActualMapDefectSolver::DenseReference || p.solve.solver == ActualMapDefectSolver::LowRank)
        && (p.solve.inner_solver == ActualMapDefectInnerSolver::RelaxedPicard
            || p.solve.inner_solver == ActualMapDefectInnerSolver::SafeguardedAnderson);
    require_all(valid, "sHG runtime controls differ across the basis grid");
    // Do not touch unused AA values on the legacy path. Every rank has agreed
    // the valid inner enum before selecting the extra collective sequence.
    if (p.solve.inner_solver == ActualMapDefectInnerSolver::SafeguardedAnderson)
    {
        const auto& aa = p.solve.anderson;
        const std::array<int, 2> aa_controls{{aa.history_depth, aa.max_backtracks}};
        const std::array<double, 4> aa_scalars{{aa.svd_relative_cutoff, aa.coefficient_l1_limit,
                                             aa.step_limit, aa.sufficient_decrease}};
        const bool same_aa_controls = agreed(layout, aa_controls);
        const bool same_aa_scalars = agreed(layout, aa_scalars);
        valid = same_aa_controls && same_aa_scalars
            && aa.history_depth > 0 && aa.history_depth <= 8
            && aa.max_backtracks >= 0 && aa.max_backtracks <= 30
            && std::isfinite(aa.svd_relative_cutoff) && aa.svd_relative_cutoff > 0.0 && aa.svd_relative_cutoff < 1.0
            && std::isfinite(aa.coefficient_l1_limit) && aa.coefficient_l1_limit > 0.0
            && std::isfinite(aa.step_limit) && aa.step_limit >= 1.0
            && std::isfinite(aa.sufficient_decrease) && aa.sufficient_decrease > 0.0 && aa.sufficient_decrease < 1.0;
        require_all(valid, "sHG runtime Anderson controls differ across the basis grid");
    }
    // The k count is now agreed, so every rank enters the same loop.
    for (const auto& k : state_->k_direct)
    {
        const std::array<double, 3> value{{k.x, k.y, k.z}};
        const bool same_k = agreed(layout, value);
        valid = same_k && finite_vector(k);
        require_all(valid, "sHG runtime k points differ across the basis grid");
    }
#endif
    state_->configuration_agreed = true;
}

template <typename TR>
void ShgCompensationRuntime<TR>::capture_trial(
    const hamilt::HContainer<TR>& trial_hamiltonian_ry,
    const hamilt::HContainer<TR>& current_overlap,
    const ShgCompensationRuntimeIteration& iteration)
{
    const bool usable = state_ && !state_->terminal;
    require_all(usable, "Cannot reuse a failed sHG runtime owner");
    agree_configuration();
    bool valid = true;
    ShgCompensationRuntimeIteration candidate;
    std::unique_ptr<hamilt::HContainer<TR>> trial;
    try
    {
        if (state_->layout_identity != layout_key(*layout_)) { throw std::invalid_argument("sHG runtime layout changed"); }
        require_fixed_overlap(*state_->overlap, current_overlap, *layout_);
        const auto& stamp = iteration.stamp;
        const int step = stamp.electronic_step;
        const double converted_h = iteration.timestep_fs / ModuleBase::AU_to_FS;
        const double expected_time = step * stamp.timestep;
        if (step < 0 || stamp.source_version == 0 || stamp.frame_epoch == 0 || stamp.identity.empty()
            || iteration.scf_iteration <= 0 || !close_clock(converted_h, stamp.timestep, stamp.timestep)
            || !close_clock(stamp.time, expected_time, stamp.timestep)
            || !finite_vector(iteration.endpoint_field_ha) || !finite_vector(iteration.a_left_ha)
            || !finite_vector(iteration.a_right_ha))
        {
            throw std::invalid_argument("Invalid sHG runtime iteration clock or field");
        }
        const std::size_t needed = std::min(step, 3);
        if (state_->history->size() != needed) { throw std::invalid_argument("Missing sHG accepted startup history"); }
        if (step > 0)
        {
            const auto previous = state_->history->stamp(0);
            if (previous.electronic_step != step - 1
                || previous.source_version == std::numeric_limits<unsigned long long>::max()
                || stamp.source_version != previous.source_version + 1
                || previous.frame_epoch != stamp.frame_epoch || previous.identity != stamp.identity
                || previous.timestep != stamp.timestep)
            {
                throw std::invalid_argument("sHG runtime accepted source is not the physical left endpoint");
            }
        }
        if (state_->captured && !state_->finished)
        {
            throw std::logic_error("sHG trial cannot be replaced before finishing its iteration");
        }
        if (state_->captured && state_->iteration.stamp.electronic_step == step
            && iteration.scf_iteration <= state_->iteration.scf_iteration)
        {
            throw std::invalid_argument("sHG runtime SCF iteration did not advance");
        }
        if (state_->captured && state_->iteration.stamp.electronic_step == step)
        {
            const auto& previous = state_->iteration.stamp;
            if (previous.source_version != stamp.source_version || previous.frame_epoch != stamp.frame_epoch
                || previous.identity != stamp.identity || iteration_values(state_->iteration) != iteration_values(iteration))
            {
                throw std::invalid_argument("sHG runtime physical step changed inside SCF");
            }
        }
        if (!state_->frame_identity.empty() && state_->frame_identity != stamp.identity)
        {
            throw std::invalid_argument("sHG runtime physical frame identity changed");
        }
        if (step >= 3)
        {
            const double expected_midpoint = stamp.time - 0.5 * stamp.timestep;
            const auto& midpoint = iteration.midpoint;
            if (!close_clock(midpoint.time_ha, expected_midpoint, stamp.timestep)
                || !finite_vector(midpoint.vector_potential) || !finite_vector(midpoint.electric_field)
                || !finite_vector(midpoint.field_derivative) || !finite_vector(midpoint.field_second_derivative))
            {
                throw std::invalid_argument("Invalid sHG runtime physical midpoint sample");
            }
        }
        candidate = iteration;
        trial = copy_native(trial_hamiltonian_ry, *layout_);
        state_->prepared.clear();
        state_->prepared.resize(state_->k_direct.size());
        state_->midpoint_views.clear();
        state_->midpoint_views.reserve(state_->k_direct.size());
        state_->context_views.clear();
        state_->context_views.reserve(state_->k_direct.size());
        if (state_->frame_identity.empty()) { state_->frame_identity = stamp.identity; }
    }
    catch (...) { valid = false; }
    require_all(valid, "sHG runtime trial capture failed");
#ifdef __MPI
    valid = agreed_iteration(*layout_, candidate);
    require_all(valid, "sHG runtime iteration differs across the basis grid");
#endif
    state_->trial = std::move(trial);
    state_->iteration = std::move(candidate);
    state_->prepared_count = 0;
    state_->captured = true;
    state_->finished = false;
    state_->views_bound = false;
}

template <typename TR>
bool ShgCompensationRuntime<TR>::active() const
{
    const bool usable = state_ && !state_->terminal && state_->captured && !state_->finished;
    require_all(usable, "sHG runtime has no usable captured iteration");
    return state_->iteration.stamp.electronic_step >= 3;
}

template <typename TR>
void ShgCompensationRuntime<TR>::prepare_k(
    const int k_index,
    const EndpointMatrices& current_common_phase,
    const Complex* previous_h,
    const Complex* previous_s,
    const EndpointMatrices& physical_endpoint,
    std::ofstream& log)
{
    const bool enabled = active();
    const bool index_valid = enabled && k_index >= 0
        && static_cast<std::size_t>(k_index) == state_->prepared_count
        && state_->prepared_count < state_->prepared.size() && !state_->views_bound;
    require_all(index_valid, "sHG runtime k preparation is out of order or inactive");
    AcceptedCurvatureFoldedJets folded;
    Matrix left;
    Matrix right;
    bool valid = true;
    try
    {
        if (state_->layout_identity != layout_key(*layout_)) { throw std::invalid_argument("sHG runtime layout changed"); }
        const auto& iteration = state_->iteration;
        const auto& k = state_->k_direct[k_index];
#ifdef __MPI
        const auto common_a = 0.5 * (iteration.a_left_ha + iteration.a_right_ha);
        const auto current_h = fold_metric(*state_->trial, k, state_->lattice, state_->lattice_scale, common_a, *layout_);
        const auto current_s = fold_metric(*state_->overlap, k, state_->lattice, state_->lattice_scale, common_a, *layout_);
        const double frame_tolerance = state_->settings.preparation.solve.frame_tolerance;
        require_matching_block(current_common_phase.h, current_h, *layout_, frame_tolerance);
        require_matching_block(current_common_phase.s, current_s, *layout_, frame_tolerance);
#endif
        const int column_major = 1;
        folded = state_->history->fold_exploratory(*state_->trial, *state_->overlap,
            iteration.endpoint_field_ha, iteration.stamp, k, state_->lattice, state_->lattice_scale,
            iteration.midpoint, layout_->nrow, layout_->ncol, column_major);
        left = fold_metric(*state_->overlap, k, state_->lattice, state_->lattice_scale, iteration.a_left_ha, *layout_);
        right = fold_metric(*state_->overlap, k, state_->lattice, state_->lattice_scale, iteration.a_right_ha, *layout_);
    }
    catch (...) { valid = false; }
    require_all(valid, "sHG runtime physical jet or endpoint folding failed");
#ifdef __MPI
    const std::size_t rows = layout_->nrow;
    const std::size_t columns = layout_->ncol;
    const hamilt::MatrixBlock<Complex> left_block{left.data(), rows, columns, layout_->desc};
    const hamilt::MatrixBlock<Complex> right_block{right.data(), rows, columns, layout_->desc};
    // Validate the arriving coefficient metric before entering stageprep.
    valid = physical_endpoint.s.p != nullptr && physical_endpoint.s.desc != nullptr
        && physical_endpoint.s.row == rows && physical_endpoint.s.col == columns;
    if (valid)
    {
        valid = std::equal(physical_endpoint.s.desc, physical_endpoint.s.desc + 9, layout_->desc);
        for (std::size_t index = 0; index < right.size(); ++index)
        {
            const Complex actual = physical_endpoint.s.p[index];
            const double scale = std::max(1.0, std::abs(right[index]));
            const double tolerance = state_->settings.preparation.solve.frame_tolerance * scale;
            valid = valid && std::isfinite(actual.real()) && std::isfinite(actual.imag())
                && std::abs(actual - right[index]) <= tolerance;
        }
    }
    require_all(valid, "sHG runtime arrival metric differs from fixed SR at A_right");
    try
    {
        const double timestep_fs = state_->iteration.timestep_fs;
        auto prepared = prepare_shg_compensation_step(*layout_, state_->bands, state_->basis, folded,
            current_common_phase, previous_h, previous_s, left_block, right_block, timestep_fs,
            state_->settings.preparation, log);
        state_->prepared[k_index] = std::move(prepared);
    }
    catch (...)
    {
        state_->terminal = true;
        throw;
    }
#else
    require_all(false, "sHG runtime preparation requires MPI/BLACS");
#endif
    ++state_->prepared_count;
}

template <typename TR>
void ShgCompensationRuntime<TR>::bind_views()
{
    const bool enabled = active();
    const bool complete = enabled && state_->prepared_count == state_->prepared.size();
    require_all(complete, "sHG runtime views require every k owner to be prepared");
    if (state_->views_bound) { return; }
    bool valid = true;
    try
    {
#ifdef __MPI
        for (auto& prepared : state_->prepared)
        {
            state_->midpoint_views.push_back(prepared.midpoint(*layout_));
            state_->context_views.push_back(prepared.context(*layout_));
        }
#else
        valid = false;
#endif
    }
    catch (...) { valid = false; }
    require_all(valid, "sHG runtime view binding failed");
    state_->views_bound = true;
}

template <typename TR>
const std::vector<MidpointMatrices>& ShgCompensationRuntime<TR>::midpoints()
{
    bind_views();
    return state_->midpoint_views;
}

template <typename TR>
const std::vector<ActualMapDefectCallerContext>& ShgCompensationRuntime<TR>::contexts()
{
    bind_views();
    return state_->context_views;
}

template <typename TR>
bool ShgCompensationRuntime<TR>::finish_iteration(
    OutputDensityHProbe& probe,
    const ModuleBase::matrix& output_potential,
    const ModuleGint::GintInfo* grid,
    const int electronic_step,
    const int scf_iteration,
    const bool physical_converged)
{
    bool valid = state_ && !state_->terminal && state_->captured && !state_->finished && state_->trial;
    if (valid)
    {
        try
        {
            valid = electronic_step == state_->iteration.stamp.electronic_step
                && scf_iteration == state_->iteration.scf_iteration
                && state_->layout_identity == layout_key(*layout_);
            validate_native(*state_->trial, *layout_);
            validate_native(*state_->overlap, *layout_);
        }
        catch (...) { valid = false; }
    }
    require_all(valid, "sHG runtime output does not match its immutable trial");
#ifdef __MPI
    const int accepted = physical_converged;
    const std::array<int, 1> acceptance{{accepted}};
    valid = agreed(*layout_, acceptance);
    require_all(valid, "sHG runtime physical acceptance differs across ranks");
#endif
    if (!physical_converged)
    {
        state_->finished = true;
        return false;
    }
    const bool complete = electronic_step < 3 || (state_->views_bound && state_->prepared_count == state_->prepared.size());
    require_all(complete, "sHG runtime accepted an unprepared compensated trial");
    OutputDensityHResidual residual;
    try
    {
        residual = probe.record_with_result(output_potential, *state_->trial, grid,
                                            electronic_step, scf_iteration, physical_converged);
    }
    catch (...)
    {
        state_->terminal = true;
        throw;
    }
    // Snapshot only scalar/nonallocating metadata before append can fail. This
    // records the pre-append history even if another rank commits locally.
    AppendFailureDiagnostic diagnostic = {};
    diagnostic.blacs_row = layout_->get_coord_row();
    diagnostic.blacs_col = layout_->get_coord_col();
    diagnostic.step = electronic_step;
    diagnostic.iteration = scf_iteration;
    diagnostic.source_version = state_->iteration.stamp.source_version;
    diagnostic.frame_epoch = state_->iteration.stamp.frame_epoch;
    diagnostic.history = static_cast<unsigned long long>(state_->history->size());
    diagnostic.available = residual.available;
    diagnostic.delta_ptr = residual.delta_hr_ry != nullptr;
    diagnostic.delta_hr_fro_ry = residual.delta_hr_fro_ry;
    diagnostic.trial_hr_fro_ry = residual.trial_hr_fro_ry;
    diagnostic.normalized_residual = residual.normalized_residual;
    diagnostic.h_closure_limit = state_->settings.output_h_closure_limit;
    bool preflight_valid = true;
    bool closure_ready = false;
    try
    {
        if (state_->layout_identity != layout_key(*layout_)) { throw std::invalid_argument("sHG runtime layout changed"); }
        closure_ready = state_->history->measured_output_closure_ready(*state_->trial, *state_->overlap,
            residual, state_->iteration.stamp, scf_iteration, state_->settings.output_h_closure_limit);
    }
    catch (const std::bad_alloc&)
    {
        preflight_valid = false;
        diagnostic.reason = "bad_alloc";
        copy_append_failure_text(diagnostic.what, "std::bad_alloc");
    }
    catch (const std::exception& failure)
    {
        preflight_valid = false;
        diagnostic.reason = "std_exception";
        const char* text = failure.what();
        copy_append_failure_text(diagnostic.what, text);
    }
    catch (...)
    {
        preflight_valid = false;
        diagnostic.reason = "unknown_exception";
        copy_append_failure_text(diagnostic.what, "non-std exception");
    }
    if (!preflight_valid) { emit_append_failure(diagnostic); }
    require_all(preflight_valid, "sHG runtime accepted append failed; every owner is terminal");
#ifdef __MPI
    const int ready_value = closure_ready;
    const std::array<int, 1> readiness{{ready_value}};
    const bool same_readiness = agreed(*layout_, readiness);
    require_all(same_readiness, "sHG measured output closure readiness differs across ranks");
#endif
    if (!closure_ready)
    {
        // This is a valid measured candidate, not an accepted endpoint. Leave
        // history/source unchanged and permit the next SCF trial of this step.
        state_->finished = true;
        return false;
    }
    bool appended = true;
    try
    {
        MeasuredCurvatureAcceptance acceptance;
        acceptance.physical_scf_converged = physical_converged;
        acceptance.independent_output_h_measured = residual.available;
        acceptance.electronic_step = electronic_step;
        acceptance.scf_iteration = scf_iteration;
        acceptance.source_version = state_->iteration.stamp.source_version;
        acceptance.h_closure_residual = residual.normalized_residual;
        acceptance.h_closure_limit = state_->settings.output_h_closure_limit;
        state_->history->append_output_exploratory(*state_->trial, *state_->overlap, residual,
            state_->iteration.endpoint_field_ha, state_->iteration.stamp, scf_iteration, acceptance);
    }
    catch (const std::bad_alloc&)
    {
        appended = false;
        diagnostic.reason = "bad_alloc";
        copy_append_failure_text(diagnostic.what, "std::bad_alloc");
    }
    catch (const std::exception& failure)
    {
        appended = false;
        diagnostic.reason = "std_exception";
        const char* text = failure.what();
        copy_append_failure_text(diagnostic.what, text);
    }
    catch (...)
    {
        appended = false;
        diagnostic.reason = "unknown_exception";
        copy_append_failure_text(diagnostic.what, "non-std exception");
    }
    if (!appended) { emit_append_failure(diagnostic); }
    // Provider append is rank-local. A failed distributed commit has no rollback:
    // require_all marks every owner terminal before propagating the failure.
    require_all(appended, "sHG runtime accepted append failed; every owner is terminal");
    state_->finished = true;
    return true;
}

template <typename TR>
std::size_t ShgCompensationRuntime<TR>::history_size() const
{
    return state_ ? state_->history->size() : 0;
}

template <typename TR>
CurvatureHistoryStamp ShgCompensationRuntime<TR>::accepted_stamp() const
{
    const bool available = state_ && !state_->terminal && state_->history->size() > 0;
    require_all(available, "sHG runtime has no usable accepted stamp");
    CurvatureHistoryStamp stamp;
    bool copied = true;
    try { stamp = state_->history->stamp(0); }
    catch (...) { copied = false; }
    require_all(copied, "sHG runtime accepted stamp allocation failed");
    return stamp;
}

template <typename TR>
MeasuredCurvatureAcceptance ShgCompensationRuntime<TR>::accepted_evidence() const
{
    bool valid = state_ && !state_->terminal && state_->captured && state_->finished
        && state_->history->size() > 0;
    MeasuredCurvatureAcceptance evidence;
    if (valid)
    {
        try
        {
            const auto stamp = state_->history->stamp(0);
            valid = stamp.electronic_step == state_->iteration.stamp.electronic_step
                && stamp.source_version == state_->iteration.stamp.source_version;
            evidence = state_->history->measured_acceptance(0);
        }
        catch (...) { valid = false; }
    }
    require_all(valid, "sHG runtime measured evidence requires a successfully accepted iteration");
    return evidence;
}

template <typename TR>
bool ShgCompensationRuntime<TR>::failed() const { return state_ && state_->terminal; }

template class ShgCompensationRuntime<double>;
template class ShgCompensationRuntime<Complex>;
}
