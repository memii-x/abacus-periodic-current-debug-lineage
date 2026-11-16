#include "candidate_bs_generator.h"
#include "fixed_ion_folding_jet.h"
#include "time_dependent_folding_jet.h"
#include "td_folding.h"
#include "source_lcao/module_operator_lcao/td_pot_hybrid.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/libm/libm.h"
#include "source_base/constants.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <map>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
using Vector = ModuleBase::Vector3<double>;

void require(const bool valid, const char* message)
{
    if (!valid) { throw std::invalid_argument(message); }
}

bool finite_value(const Complex value)
{
    return std::isfinite(value.real()) && std::isfinite(value.imag());
}

void vector_valid(const Vector& v)
{
    const bool valid = std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
    require(valid, "Nonfinite candidate B/S field or wavevector");
}

void frame_valid(const CandidateBsFrame& frame)
{
    const bool valid = std::isfinite(frame.evaluation_time_ha)
        && std::isfinite(frame.lattice_scale) && frame.lattice_scale > 0.0
        && frame.local_rows >= 0 && frame.local_columns >= 0
        && (frame.hk_type == 0 || frame.hk_type == 1);
    require(valid, "Invalid candidate B/S time, scale or local layout");
    const std::size_t count = static_cast<std::size_t>(frame.local_rows) * frame.local_columns;
    require(count <= std::numeric_limits<int>::max() / 2, "Candidate B/S local extent overflow");
    vector_valid(frame.k_direct);
    vector_valid(frame.vector_potential);
    vector_valid(frame.electric_field);
    vector_valid(frame.field_first);
    vector_valid(frame.field_second);
    const double elements[] = {frame.lattice.e11, frame.lattice.e12, frame.lattice.e13,
        frame.lattice.e21, frame.lattice.e22, frame.lattice.e23,
        frame.lattice.e31, frame.lattice.e32, frame.lattice.e33};
    for (const double element : elements)
    {
        require(std::isfinite(element), "Nonfinite candidate B/S lattice");
    }
}

template <typename T, typename U>
void matching(const hamilt::HContainer<T>& reference, const hamilt::HContainer<U>& other,
              const CandidateBsFrame& frame, const bool exact_topology)
{
    const bool pair_count = exact_topology
        ? reference.size_atom_pairs() == other.size_atom_pairs()
        : reference.size_atom_pairs() <= other.size_atom_pairs();
    const bool valid = reference.get_current_R() < 0 && other.get_current_R() < 0
        && !reference.is_gamma_only() && !other.is_gamma_only()
        && reference.get_paraV() == other.get_paraV()
        && pair_count;
    require(valid, "Candidate B/S requires matching unfixed native topology/layout owners");
    for (int ip = 0; ip < reference.size_atom_pairs(); ++ip)
    {
        const auto& source = reference.get_atom_pair(ip);
        const bool translations = source.get_R_size() <= static_cast<std::size_t>(std::numeric_limits<int>::max());
        require(translations, "Candidate B/S translation count exceeds native integer indexing");
        const auto* pair = other.find_pair(source.get_atom_i(), source.get_atom_j());
        require(pair != nullptr, "Candidate B/S missing atom pair");
        const int rows = source.get_row_size();
        const int columns = source.get_col_size();
        const bool extent = source.get_begin_row() >= 0 && source.get_begin_col() >= 0
            && rows >= 0 && columns >= 0 && source.get_begin_row() <= frame.local_rows
            && source.get_begin_col() <= frame.local_columns
            && rows <= frame.local_rows - source.get_begin_row()
            && columns <= frame.local_columns - source.get_begin_col();
        require(extent, "Candidate B/S atom pair outside native local extent");
        const bool translation_count = exact_topology
            ? pair->get_R_size() == source.get_R_size()
            : pair->get_R_size() >= source.get_R_size();
        const bool same = translation_count
            && pair->get_begin_row() == source.get_begin_row() && pair->get_begin_col() == source.get_begin_col()
            && pair->get_row_size() == rows && pair->get_col_size() == columns
            && pair->get_paraV() == other.get_paraV() && source.get_paraV() == reference.get_paraV();
        require(same, "Candidate B/S atom pair layout mismatch");
        for (int ir = 0; ir < source.get_R_size(); ++ir)
        {
            const auto r = source.get_R_index(ir);
            const int index = pair->find_R(r);
            require(index >= 0, "Candidate B/S translation mismatch");
            const U* data = pair->get_pointer(index);
            const int size = rows * columns;
            require(size == 0 || data != nullptr, "Candidate B/S unallocated block");
            for (int i = 0; i < size; ++i)
            {
                require(finite_value(data[i]), "Nonfinite candidate B/S native block");
            }
        }
    }
}

void dense_valid(const int n, const Matrix& values)
{
    const int maximum = std::numeric_limits<int>::max();
    require(n > 0 && n <= maximum / n, "Invalid candidate physical dense size");
    const std::size_t count = static_cast<std::size_t>(n) * n;
    require(values.size() == count, "Candidate physical dense matrix shape mismatch");
    for (const Complex value : values) { require(finite_value(value), "Nonfinite candidate physical matrix"); }
}

double norm(const Matrix& values)
{
    double out = 0.0;
    for (const Complex value : values) { out = std::hypot(out, std::abs(value)); }
    require(std::isfinite(out), "Candidate physical norm overflow");
    return out;
}

double symmetry(const int n, const Matrix& values, const double sign, const double tolerance)
{
    Matrix defect(values);
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            defect[row + static_cast<std::size_t>(n) * col]
                -= sign * std::conj(values[col + static_cast<std::size_t>(n) * row]);
        }
    }
    const double scale = norm(values);
    const double residual = norm(defect) / std::max(1.0, scale);
    require(residual <= tolerance, "Candidate fixed-time Hermitian compatibility failed");
    return residual;
}

Matrix product(const int n, const Matrix& a, const Matrix& b)
{
    Matrix out(static_cast<std::size_t>(n) * n);
    const Complex one(1.0, 0.0);
    const Complex zero(0.0, 0.0);
    BlasConnector::gemm_cm('N', 'N', n, n, n, one, a.data(), n, b.data(), n, zero, out.data(), n);
    dense_valid(n, out);
    return out;
}
template <typename T>
std::array<std::unique_ptr<hamilt::HContainer<T>>, 3> assemble_blocks(
    const hamilt::HContainer<T>& reference, const hamilt::HContainer<T>& overlap,
    const std::array<const hamilt::HContainer<T>*, 3>& connection,
    const std::array<const hamilt::HContainer<double>*, 3>& hxc,
    const void* captured_hr_source, const hamilt::ShgFieldCacheSnapshot& cache,
    const CandidateBsFrame& frame, const int highest_order)
{
    frame_valid(frame);
    const bool identity = captured_hr_source != nullptr && cache.available && cache.generation > 0
        && cache.cache_owner != nullptr && cache.assembled_hr_owner == captured_hr_source;
    require(identity, "Candidate B/S reference field cache/source identity is unavailable or mismatched");
    vector_valid(cache.electric_field_ha);
    matching(reference, reference, frame, true);
    // Nonlocal projectors can connect disjoint NAO supports: H(R) then has
    // more translations than S(R). Fold the native S on its own support;
    // require every S block to belong to H, without discarding any H term.
    matching(overlap, overlap, frame, true);
    matching(overlap, reference, frame, false);
    for (int j = 0; j < 3; ++j)
    {
        require(connection[j] != nullptr, "Null candidate B/S connection");
        matching(reference, *connection[j], frame, true);
        if (j <= highest_order)
        {
            require(hxc[j] != nullptr, "Null candidate B/S response");
            matching(reference, *hxc[j], frame, true);
        }
    }
    std::array<std::unique_ptr<hamilt::HContainer<T>>, 3> blocks;
    for (int j = 0; j <= highest_order; ++j) { blocks[j].reset(new hamilt::HContainer<T>(reference)); }
    const Vector delta_field = frame.electric_field - cache.electric_field_ha;
    vector_valid(delta_field);
    const std::array<Vector, 3> field{{delta_field, frame.field_first, frame.field_second}};
    for (int ip = 0; ip < reference.size_atom_pairs(); ++ip)
    {
        const auto& source = reference.get_atom_pair(ip);
        for (int ir = 0; ir < source.get_R_size(); ++ir)
        {
            const auto r = source.get_R_index(ir);
            const int count = source.get_row_size() * source.get_col_size();
            const T* original = source.get_pointer(ir);
            for (int order = 0; order <= highest_order; ++order)
            {
                auto* destination_pair = blocks[order]->find_pair(source.get_atom_i(), source.get_atom_j());
                const int destination_index = destination_pair->find_R(r);
                T* destination = destination_pair->get_pointer(destination_index);
                const auto* hxc_pair = hxc[order]->find_pair(source.get_atom_i(), source.get_atom_j());
                const int hxc_index = hxc_pair->find_R(r);
                const double* delta = hxc_pair->get_pointer(hxc_index);
                for (int i = 0; i < count; ++i)
                {
                    T value = T(0.5 * delta[i]);
                    if (order == 0) { value += 0.5 * original[i]; }
                    for (int j = 0; j < 3; ++j)
                    {
                        const auto* d_pair = connection[j]->find_pair(source.get_atom_i(), source.get_atom_j());
                        const int d_index = d_pair->find_R(r);
                        const T* d = d_pair->get_pointer(d_index);
                        value += field[order][j] * d[i];
                    }
                    require(finite_value(value), "Candidate B/S native assembly overflow");
                    destination[i] = value;
                }
            }
        }
    }
    return blocks;
}

template <typename T>
std::unique_ptr<hamilt::HContainer<T>> nonempty_view(const hamilt::HContainer<T>& source)
{
    bool has_empty = false;
    int atoms = 0;
    for (int ip = 0; ip < source.size_atom_pairs(); ++ip)
    {
        const auto& pair = source.get_atom_pair(ip);
        has_empty = has_empty || pair.get_row_size() == 0 || pair.get_col_size() == 0;
        const int maximum = std::max(pair.get_atom_i(), pair.get_atom_j());
        require(maximum >= 0 && maximum < std::numeric_limits<int>::max(), "Invalid candidate native atom index");
        atoms = std::max(atoms, maximum + 1);
    }
    if (!has_empty) { return {}; }
    std::unique_ptr<hamilt::HContainer<T>> result(new hamilt::HContainer<T>(atoms));
    result->set_paraV(source.get_paraV());
    for (int ip = 0; ip < source.size_atom_pairs(); ++ip)
    {
        const auto& pair = source.get_atom_pair(ip);
        if (pair.get_row_size() == 0 || pair.get_col_size() == 0) { continue; }
        // A private read-only pair view; no allocate(), zeroing or source
        // mutation. BaseMatrix copy retains the original ownership contract.
        result->insert_pair(pair);
    }
    return result;
}

template <typename T>
std::array<Matrix, 4> fold_geometry(const hamilt::HContainer<T>& overlap, const CandidateBsFrame& frame)
{
    if (frame.local_rows == 0 || frame.local_columns == 0) { return {}; }
    const auto filtered = nonempty_view(overlap);
    const auto* active = filtered ? filtered.get() : &overlap;
    return fixed_ion_folding_jet(*active, frame.k_direct, frame.lattice, frame.lattice_scale,
        frame.vector_potential, frame.electric_field, frame.field_first, frame.field_second,
        frame.local_rows, frame.local_columns, frame.hk_type);
}

template <typename T>
Matrix fold_primal(const hamilt::HContainer<T>& source, const CandidateBsFrame& frame)
{
    if (frame.local_rows == 0 || frame.local_columns == 0) { return {}; }
    const auto filtered = nonempty_view(source);
    const auto* active = filtered ? filtered.get() : &source;
    std::map<ModuleBase::Vector3<int>, Complex> phases;
    for (int ip = 0; ip < active->size_atom_pairs(); ++ip)
    {
        const auto& pair = active->get_atom_pair(ip);
        for (int ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const auto r = pair.get_R_index(ir);
            if (phases.count(r) != 0) { continue; }
            const Vector direct(r.x, r.y, r.z);
            const Vector cartesian = direct * frame.lattice * frame.lattice_scale;
            vector_valid(cartesian);
            const double argument = frame.vector_potential * cartesian;
            const double k_argument = (frame.k_direct * direct) * ModuleBase::TWO_PI;
            require(std::isfinite(argument) && std::isfinite(k_argument), "Candidate primal phase contraction overflow");
            double sine = 0.0;
            double cosine = 0.0;
            ModuleBase::libm::sincos(argument, &sine, &cosine);
            const Complex phase(cosine, sine);
            require(finite_value(phase), "Nonfinite candidate primal phase");
            phases.emplace(r, phase);
        }
    }
    const std::size_t count = static_cast<std::size_t>(frame.local_rows) * frame.local_columns;
    Matrix result(count);
    const int leading = frame.hk_type == 0 ? frame.local_columns : frame.local_rows;
    folding_HR_td(*active, result.data(), frame.k_direct, frame.vector_potential, phases, leading, frame.hk_type);
    for (const Complex value : result) { require(finite_value(value), "Candidate primal fold overflow"); }
    return result;
}

void validate_batch_frames(const std::vector<CandidateBsFrame>& frames)
{
    require(!frames.empty(), "Candidate B/S batch requires at least one frame");
    const CandidateBsFrame& first = frames.front();
    for (const CandidateBsFrame& frame : frames)
    {
        frame_valid(frame);
        const double first_lattice[] = {first.lattice.e11, first.lattice.e12, first.lattice.e13,
            first.lattice.e21, first.lattice.e22, first.lattice.e23,
            first.lattice.e31, first.lattice.e32, first.lattice.e33};
        const double lattice[] = {frame.lattice.e11, frame.lattice.e12, frame.lattice.e13,
            frame.lattice.e21, frame.lattice.e22, frame.lattice.e23,
            frame.lattice.e31, frame.lattice.e32, frame.lattice.e33};
        const bool same = first.lattice_scale == frame.lattice_scale
            && first.evaluation_time_ha == frame.evaluation_time_ha
            && first.local_rows == frame.local_rows && first.local_columns == frame.local_columns
            && first.hk_type == frame.hk_type && first.vector_potential == frame.vector_potential
            && first.electric_field == frame.electric_field && first.field_first == frame.field_first
            && first.field_second == frame.field_second && std::equal(first_lattice, first_lattice + 9, lattice);
        require(same, "Candidate B/S batch frames must differ only in k");
    }
}

template <typename T>
CandidateBsNativeJet fold_native_jet(
    const hamilt::HContainer<T>& reference, const hamilt::HContainer<T>& overlap,
    const std::array<std::unique_ptr<hamilt::HContainer<T>>, 3>& blocks,
    const hamilt::ShgFieldCacheSnapshot& cache, const CandidateBsFrame& frame)
{
    const std::array<const hamilt::HContainer<T>*, 3> raw{{blocks[0].get(), blocks[1].get(), blocks[2].get()}};
    const auto folded = time_dependent_folding_jet(raw, frame.k_direct, frame.lattice, frame.lattice_scale,
        frame.vector_potential, frame.electric_field, frame.field_first,
        frame.local_rows, frame.local_columns, frame.hk_type);
    CandidateBsNativeJet result;
    result.frame = frame;
    result.layout_owner = reference.get_paraV();
    result.field_cache_generation = cache.generation;
    result.hamiltonian_ha = folded.total_derivatives;
    result.overlap = fold_geometry(overlap, frame);
    return result;
}

template <typename T>
CandidateBsNativeValue fold_native_value(
    const hamilt::HContainer<T>& reference, const hamilt::HContainer<T>& overlap,
    const hamilt::HContainer<T>& block, const hamilt::ShgFieldCacheSnapshot& cache,
    const CandidateBsFrame& frame)
{
    CandidateBsNativeValue result;
    result.frame = frame;
    result.layout_owner = reference.get_paraV();
    result.field_cache_generation = cache.generation;
    result.hamiltonian_ha = fold_primal(block, frame);
    result.overlap = fold_geometry(overlap, frame);
    return result;
}
}

template <typename T>
CandidateBsNativeJet candidate_bs_native_jet(
    const hamilt::HContainer<T>& reference, const hamilt::HContainer<T>& overlap,
    const std::array<const hamilt::HContainer<T>*, 3>& connection,
    const std::array<const hamilt::HContainer<double>*, 3>& hxc,
    const void* captured_hr_source, const hamilt::ShgFieldCacheSnapshot& cache,
    const CandidateBsFrame& frame)
{
    const auto blocks = assemble_blocks(reference, overlap, connection, hxc, captured_hr_source, cache, frame, 2);
    return fold_native_jet(reference, overlap, blocks, cache, frame);
}

template <typename T>
std::vector<CandidateBsNativeJet> candidate_bs_native_jet(
    const hamilt::HContainer<T>& reference, const hamilt::HContainer<T>& overlap,
    const std::array<const hamilt::HContainer<T>*, 3>& connection,
    const std::array<const hamilt::HContainer<double>*, 3>& hxc,
    const void* captured_hr_source, const hamilt::ShgFieldCacheSnapshot& cache,
    const std::vector<CandidateBsFrame>& frames)
{
    validate_batch_frames(frames);
    const CandidateBsFrame& first = frames.front();
    const auto blocks = assemble_blocks(reference, overlap, connection, hxc, captured_hr_source, cache, first, 2);
    std::vector<CandidateBsNativeJet> result(frames.size());
    for (std::size_t k = 0; k < frames.size(); ++k)
    {
        const CandidateBsFrame& frame = frames[k];
        result[k] = fold_native_jet(reference, overlap, blocks, cache, frame);
    }
    return result;
}

template <typename T>
CandidateBsNativeValue candidate_bs_native_value(
    const hamilt::HContainer<T>& reference, const hamilt::HContainer<T>& overlap,
    const std::array<const hamilt::HContainer<T>*, 3>& connection,
    const hamilt::HContainer<double>& delta_hxc0, const void* captured_hr_source,
    const hamilt::ShgFieldCacheSnapshot& cache, const CandidateBsFrame& frame)
{
    const std::array<const hamilt::HContainer<double>*, 3> hxc{{&delta_hxc0, nullptr, nullptr}};
    const auto blocks = assemble_blocks(reference, overlap, connection, hxc, captured_hr_source, cache, frame, 0);
    return fold_native_value(reference, overlap, *blocks[0], cache, frame);
}

template <typename T>
std::vector<CandidateBsNativeValue> candidate_bs_native_value(
    const hamilt::HContainer<T>& reference, const hamilt::HContainer<T>& overlap,
    const std::array<const hamilt::HContainer<T>*, 3>& connection,
    const hamilt::HContainer<double>& delta_hxc0, const void* captured_hr_source,
    const hamilt::ShgFieldCacheSnapshot& cache, const std::vector<CandidateBsFrame>& frames)
{
    validate_batch_frames(frames);
    const CandidateBsFrame& first = frames.front();
    const std::array<const hamilt::HContainer<double>*, 3> hxc{{&delta_hxc0, nullptr, nullptr}};
    const auto blocks = assemble_blocks(reference, overlap, connection, hxc, captured_hr_source, cache, first, 0);
    std::vector<CandidateBsNativeValue> result(frames.size());
    for (std::size_t k = 0; k < frames.size(); ++k)
    {
        const CandidateBsFrame& frame = frames[k];
        result[k] = fold_native_value(reference, overlap, *blocks[0], cache, frame);
    }
    return result;
}

CandidatePhysicalValue candidate_physical_value(const int n, const Matrix& b,
    const MetricRootJet& metric, const double tolerance)
{
    const bool valid = std::isfinite(tolerance) && tolerance > 0.0 && tolerance < 1.0;
    require(valid, "Invalid candidate current-value tolerance");
    dense_valid(n, b);
    dense_valid(n, metric.inverse_root);
    for (int j = 0; j < 3; ++j) { dense_valid(n, metric.derivatives[j]); }
    CandidatePhysicalValue result;
    result.inverse_metric = inverse_metric_root_jet(n, metric.derivatives[0],
        metric.derivatives[1], metric.derivatives[2], metric.inverse_root, tolerance);
    Matrix sdot = product(n, metric.derivatives[0], metric.derivatives[1]);
    const Matrix second = product(n, metric.derivatives[1], metric.derivatives[0]);
    for (std::size_t i = 0; i < sdot.size(); ++i) { sdot[i] += second[i]; }
    dense_valid(n, sdot);
    Matrix compatibility(sdot);
    const Complex plus_i(0.0, 1.0);
    const Complex minus_i(0.0, -1.0);
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            const std::size_t index = row + static_cast<std::size_t>(n) * col;
            const std::size_t transpose = col + static_cast<std::size_t>(n) * row;
            compatibility[index] += plus_i * std::conj(b[transpose]);
            compatibility[index] += minus_i * b[index];
        }
    }
    dense_valid(n, compatibility);
    const double scale = norm(sdot) + 2.0 * norm(b);
    require(std::isfinite(scale), "Candidate current-value compatibility scale overflow");
    result.compatibility_residual = norm(compatibility) / std::max(1.0, scale);
    require(result.compatibility_residual <= tolerance, "Candidate current-value clock compatibility failed");
    const Matrix left = product(n, metric.inverse_root, b);
    const Matrix physical_h = product(n, left, metric.inverse_root);
    const Matrix connection = product(n, metric.derivatives[1], metric.inverse_root);
    result.physical_value = Matrix(physical_h.size());
    for (std::size_t i = 0; i < physical_h.size(); ++i)
    {
        result.physical_value[i] += minus_i * physical_h[i];
        result.physical_value[i] += connection[i];
    }
    dense_valid(n, result.physical_value);
    result.antihermitian_residual = symmetry(n, result.physical_value, -1.0, tolerance);
    return result;
}

CandidatePhysicalGenerator finish_candidate_physical_generator(const int n,
    const std::array<Matrix, 3>& hamiltonian, const std::array<Matrix, 4>& overlap,
    const MetricRootJetSettings& settings, const double tolerance)
{
    for (const Matrix& matrix : hamiltonian) { dense_valid(n, matrix); }
    for (const Matrix& matrix : overlap) { dense_valid(n, matrix); }
    CandidatePhysicalGenerator result;
    result.metric = metric_root_jet(n, overlap, settings);
    result.generator = physical_generator_jet(n, result.metric.derivatives, result.metric.inverse_root,
        hamiltonian, tolerance);
    return result;
}

Matrix candidate_fixed_time_delta_b(const hamilt::HContainer<double>& delta, const CandidateBsFrame& frame)
{
    frame_valid(frame);
    matching(delta, delta, frame, true);
    Matrix result = fold_primal(delta, frame);
    for (Complex& value : result)
    {
        value *= 0.5;
        require(finite_value(value), "Candidate fixed-time B variation overflow");
    }
    return result;
}

Matrix candidate_fixed_time_delta_f(const int n, const CandidatePhysicalGenerator& baseline,
    const Matrix& delta_b, const double tolerance)
{
    const bool valid = std::isfinite(tolerance) && tolerance > 0.0 && tolerance < 1.0;
    require(valid, "Invalid candidate fixed-time tolerance");
    dense_valid(n, delta_b);
    dense_valid(n, baseline.metric.inverse_root);
    dense_valid(n, baseline.generator.physical_derivatives[0]);
    for (int j = 0; j < 3; ++j) { dense_valid(n, baseline.metric.derivatives[j]); }
    const auto checked = inverse_metric_root_jet(n, baseline.metric.derivatives[0],
        baseline.metric.derivatives[1], baseline.metric.derivatives[2], baseline.metric.inverse_root, tolerance);
    (void)checked;
    symmetry(n, baseline.generator.physical_derivatives[0], -1.0, tolerance);
    symmetry(n, delta_b, 1.0, tolerance);
    const Matrix left = product(n, baseline.metric.inverse_root, delta_b);
    Matrix result = product(n, left, baseline.metric.inverse_root);
    const Complex minus_i(0.0, -1.0);
    for (Complex& value : result) { value *= minus_i; }
    dense_valid(n, result);
    symmetry(n, result, -1.0, tolerance);
    return result;
}

template CandidateBsNativeJet candidate_bs_native_jet<double>(
    const hamilt::HContainer<double>&, const hamilt::HContainer<double>&,
    const std::array<const hamilt::HContainer<double>*, 3>&,
    const std::array<const hamilt::HContainer<double>*, 3>&,
    const void*, const hamilt::ShgFieldCacheSnapshot&, const CandidateBsFrame&);
template CandidateBsNativeJet candidate_bs_native_jet<Complex>(
    const hamilt::HContainer<Complex>&, const hamilt::HContainer<Complex>&,
    const std::array<const hamilt::HContainer<Complex>*, 3>&,
    const std::array<const hamilt::HContainer<double>*, 3>&,
    const void*, const hamilt::ShgFieldCacheSnapshot&, const CandidateBsFrame&);
template CandidateBsNativeValue candidate_bs_native_value<double>(
    const hamilt::HContainer<double>&, const hamilt::HContainer<double>&,
    const std::array<const hamilt::HContainer<double>*, 3>&,
    const hamilt::HContainer<double>&, const void*, const hamilt::ShgFieldCacheSnapshot&, const CandidateBsFrame&);
template CandidateBsNativeValue candidate_bs_native_value<Complex>(
    const hamilt::HContainer<Complex>&, const hamilt::HContainer<Complex>&,
    const std::array<const hamilt::HContainer<Complex>*, 3>&,
    const hamilt::HContainer<double>&, const void*, const hamilt::ShgFieldCacheSnapshot&, const CandidateBsFrame&);
template std::vector<CandidateBsNativeJet> candidate_bs_native_jet<double>(
    const hamilt::HContainer<double>&, const hamilt::HContainer<double>&,
    const std::array<const hamilt::HContainer<double>*, 3>&,
    const std::array<const hamilt::HContainer<double>*, 3>&,
    const void*, const hamilt::ShgFieldCacheSnapshot&, const std::vector<CandidateBsFrame>&);
template std::vector<CandidateBsNativeJet> candidate_bs_native_jet<Complex>(
    const hamilt::HContainer<Complex>&, const hamilt::HContainer<Complex>&,
    const std::array<const hamilt::HContainer<Complex>*, 3>&,
    const std::array<const hamilt::HContainer<double>*, 3>&,
    const void*, const hamilt::ShgFieldCacheSnapshot&, const std::vector<CandidateBsFrame>&);
template std::vector<CandidateBsNativeValue> candidate_bs_native_value<double>(
    const hamilt::HContainer<double>&, const hamilt::HContainer<double>&,
    const std::array<const hamilt::HContainer<double>*, 3>&,
    const hamilt::HContainer<double>&, const void*, const hamilt::ShgFieldCacheSnapshot&,
    const std::vector<CandidateBsFrame>&);
template std::vector<CandidateBsNativeValue> candidate_bs_native_value<Complex>(
    const hamilt::HContainer<Complex>&, const hamilt::HContainer<Complex>&,
    const std::array<const hamilt::HContainer<Complex>*, 3>&,
    const hamilt::HContainer<double>&, const void*, const hamilt::ShgFieldCacheSnapshot&,
    const std::vector<CandidateBsFrame>&);
}
