#include "response_k_branch.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

namespace ModuleRT
{
namespace
{
const double coordinate_tolerance = 1.e-12;
const double weight_tolerance = 1.e-12;

bool relative_equal(double first, double second)
{
    const double scale = std::max(std::abs(first), std::abs(second));
    return std::abs(first - second) <= weight_tolerance * scale;
}

bool point_equal(const std::array<double, 3>& first, const std::array<double, 3>& second)
{
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
        if (std::abs(first[axis] - second[axis]) > coordinate_tolerance)
        {
            return false;
        }
    }
    return true;
}

bool integer_reciprocal_shift(const std::array<double, 3>& source,
                              const std::array<double, 3>& target,
                              std::array<std::int64_t, 3>& shift, double& maximum_residual)
{
    std::array<std::int64_t, 3> candidate = {{0, 0, 0}};
    double residual = 0.0;
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
        if (!std::isfinite(source[axis]) || !std::isfinite(target[axis])) { return false; }
        const long double difference = static_cast<long double>(target[axis]) - source[axis];
        const long double rounded = std::round(difference);
        const long double lower = std::numeric_limits<std::int64_t>::min();
        const long double upper_exclusive = -lower;
        if (!std::isfinite(difference) || rounded < lower || rounded >= upper_exclusive) { return false; }
        const long double error = std::abs(difference - rounded);
        if (error > coordinate_tolerance) { return false; }
        candidate[axis] = static_cast<std::int64_t>(rounded);
        residual = std::max(residual, static_cast<double>(error));
    }
    shift = candidate;
    maximum_residual = residual;
    return true;
}

class PeriodicPointSet
{
  public:
    void insert(const std::array<double, 3>& point)
    {
        // Two-tolerance cells plus neighboring cells cover the periodic
        // 1e-12 equality ball without a quadratic all-point scan.
        const std::int64_t cell_count = 500000000000LL;
        std::array<std::int64_t, 3> key;
        std::array<double, 3> wrapped_point;
        for (std::size_t axis = 0; axis < 3; ++axis)
        {
            const long double value = point[axis];
            const long double wrapped = value - std::floor(value);
            wrapped_point[axis] = static_cast<double>(wrapped);
            const auto cell = static_cast<std::int64_t>(std::floor(wrapped * cell_count));
            key[axis] = cell == cell_count ? 0 : cell;
        }
        for (int dx = -1; dx <= 1; ++dx)
        {
            for (int dy = -1; dy <= 1; ++dy)
            {
                for (int dz = -1; dz <= 1; ++dz)
                {
                    const int offsets[3] = {dx, dy, dz};
                    auto neighbor = key;
                    for (std::size_t axis = 0; axis < 3; ++axis)
                    {
                        neighbor[axis] = (key[axis] + offsets[axis] + cell_count) % cell_count;
                    }
                    const auto found = buckets_.find(neighbor);
                    if (found == buckets_.end()) { continue; }
                    for (const auto& earlier : found->second)
                    {
                        std::array<std::int64_t, 3> shift;
                        double residual = 0.0;
                        if (integer_reciprocal_shift(earlier, wrapped_point, shift, residual))
                        {
                            throw std::invalid_argument("Periodic duplicate response K points are ambiguous");
                        }
                    }
                }
            }
        }
        buckets_[key].push_back(wrapped_point);
    }

  private:
    std::map<std::array<std::int64_t, 3>, std::vector<std::array<double, 3>>> buckets_;
};

void require_mesh(const ResponseKMeshDescriptor& mesh)
{
    const std::size_t count = mesh.points.size();
    if (count == 0 || count > static_cast<std::size_t>(std::numeric_limits<int>::max())
        || mesh.weights.size() != count || mesh.spins.size() != count || mesh.global_indices.size() != count)
    {
        throw std::invalid_argument("Incomplete response k-mesh descriptor");
    }
    PeriodicPointSet unique;
    for (std::size_t point = 0; point < count; ++point)
    {
        for (const double value : mesh.points[point])
        {
            if (!std::isfinite(value))
            {
                throw std::invalid_argument("Nonfinite response k coordinate");
            }
        }
        if (!std::isfinite(mesh.weights[point]) || mesh.weights[point] <= 0.0 || mesh.spins[point] != 0
            || mesh.global_indices[point] != static_cast<std::int64_t>(point))
        {
            throw std::invalid_argument("Response k image requires ordered nspin1 KPAR1 points with positive weights");
        }
        unique.insert(mesh.points[point]);
    }
}

void require_same_mesh(const ResponseKMeshDescriptor& first, const ResponseKMeshDescriptor& second)
{
    require_mesh(first);
    require_mesh(second);
    if (first.points.size() != second.points.size())
    {
        throw std::invalid_argument("Source response k-mesh count mismatch");
    }
    for (std::size_t point = 0; point < first.points.size(); ++point)
    {
        if (!point_equal(first.points[point], second.points[point])
            || !relative_equal(first.weights[point], second.weights[point])
            || first.spins[point] != second.spins[point]
            || first.global_indices[point] != second.global_indices[point])
        {
            throw std::invalid_argument("Source response ordered k-mesh mismatch");
        }
    }
}

void require_common_identity(const ResponseMemoryIdentity& source, const ResponseMemoryIdentity& target)
{
    if (source.backend_commit != target.backend_commit || source.backend_abi != target.backend_abi
        || source.material_fingerprint != target.material_fingerprint || source.mpi_size != target.mpi_size
        || source.mpi_rank != target.mpi_rank || source.pool_size != target.pool_size
        || source.pool_rank != target.pool_rank || target.layout_fingerprint.empty())
    {
        throw std::invalid_argument("Response k derivation backend/material/rank identity mismatch");
    }
}

std::vector<double> validate_mapping(const ResponseKBranchMapping& mapping)
{
    require_mesh(mapping.source);
    require_mesh(mapping.target);
    const std::size_t full = mapping.source.points.size();
    const std::size_t representatives = mapping.target.points.size();
    if (representatives > full || mapping.source_full_indices.size() != representatives
        || mapping.source_reciprocal_shifts.size() != representatives
        || mapping.full_to_representative.size() != full || mapping.star_sizes.size() != representatives
        || mapping.member_operations.size() != full || mapping.restoration_indices.size() != full
        || mapping.permitted_operations.empty())
    {
        throw std::invalid_argument("Incomplete response k-branch map");
    }
    std::set<int> operations;
    for (const int operation : mapping.permitted_operations)
    {
        if (operation < 0 || !operations.insert(operation).second)
        {
            throw std::invalid_argument("Duplicate or antiunitary response operation");
        }
    }
    if (operations.count(0) == 0)
    {
        throw std::invalid_argument("Response operations omit the identity");
    }
    std::vector<int> counts(representatives, 0);
    std::vector<int> identity_members(representatives, 0);
    std::vector<long double> weights(representatives, 0.0L);
    std::vector<bool> packed(full, false);
    std::vector<bool> selected(full, false);
    for (std::size_t member = 0; member < full; ++member)
    {
        const int representative = mapping.full_to_representative[member];
        const int output = mapping.restoration_indices[member];
        if (representative < 0 || static_cast<std::size_t>(representative) >= representatives
            || output < 0 || static_cast<std::size_t>(output) >= full || packed[output]
            || operations.count(mapping.member_operations[member]) == 0
            || !relative_equal(mapping.source.weights[member], mapping.source.weights.front()))
        {
            throw std::invalid_argument("Invalid response full-to-representative route or nonuniform source mesh");
        }
        packed[output] = true;
        ++counts[representative];
        if (mapping.member_operations[member] == 0) { ++identity_members[representative]; }
        weights[representative] += mapping.source.weights[member];
    }
    std::vector<double> scales(representatives);
    for (std::size_t representative = 0; representative < representatives; ++representative)
    {
        const int source = mapping.source_full_indices[representative];
        if (source < 0 || static_cast<std::size_t>(source) >= full || selected[source]
            || mapping.full_to_representative[source] != static_cast<int>(representative)
            || mapping.member_operations[source] != 0 || counts[representative] <= 0
            || mapping.star_sizes[representative] != counts[representative]
            || identity_members[representative] != 1)
        {
            throw std::invalid_argument("Response representative source/star size is invalid or identity routing is ambiguous");
        }
        std::array<std::int64_t, 3> shift;
        double residual = 0.0;
        const bool reciprocal_match = integer_reciprocal_shift(mapping.source.points[source],
            mapping.target.points[representative], shift, residual);
        if (!reciprocal_match || shift != mapping.source_reciprocal_shifts[representative])
        {
            throw std::invalid_argument("Response representative does not match its explicit integer reciprocal shift");
        }
        selected[source] = true;
        const double aggregate = static_cast<double>(weights[representative]);
        const double scale = mapping.target.weights[representative] / mapping.source.weights[source];
        const double star = static_cast<double>(mapping.star_sizes[representative]);
        if (!std::isfinite(aggregate) || !relative_equal(mapping.target.weights[representative], aggregate)
            || !std::isfinite(scale) || !relative_equal(scale, star))
        {
            throw std::invalid_argument("Response representative weight does not equal its complete star weight");
        }
        scales[representative] = scale;
    }
    return scales;
}

class FieldSchema
{
  public:
    explicit FieldSchema(const ResponseMemoryImage& image) : image_(image) {}

    const ResponseMemoryField& require(const std::string& name,
                                       ResponseMemoryScalar scalar,
                                       const std::vector<std::uint64_t>& shape)
    {
        const auto& field = image_.field(name);
        if (field.scalar() != scalar || field.shape() != shape)
        {
            throw std::invalid_argument("Response k derivation field type/shape mismatch: " + name);
        }
        seen_.insert(name);
        return field;
    }

    void complete() const
    {
        if (seen_.size() != image_.fields().size())
        {
            throw std::invalid_argument("Unknown or extra numerical field in response k derivation");
        }
    }

  private:
    const ResponseMemoryImage& image_;
    std::set<std::string> seen_;
};

std::size_t checked_extent(std::uint64_t first, std::uint64_t second)
{
    const auto maximum = std::numeric_limits<std::size_t>::max();
    if (first > maximum || second > maximum || (second != 0 && first > maximum / second))
    {
        throw std::overflow_error("Response k field extent overflow");
    }
    return static_cast<std::size_t>(first * second);
}

bool numeric_suffix(const std::string& text)
{
    if (text.empty() || (text.size() > 1 && text.front() == '0'))
    {
        return false;
    }
    std::uint64_t value = 0;
    const auto maximum = static_cast<std::uint64_t>(std::numeric_limits<int>::max());
    for (const char character : text)
    {
        if (character < '0' || character > '9')
        {
            return false;
        }
        value = value * 10 + static_cast<unsigned int>(character - '0');
        if (value > maximum)
        {
            return false;
        }
    }
    return true;
}

bool topology_suffix(const std::string& text)
{
    const std::string middle = ".image";
    const std::size_t separator = text.find(middle);
    if (text.compare(0, 4, "pair") != 0 || separator == std::string::npos)
    {
        return false;
    }
    const std::string pair = text.substr(4, separator - 4);
    const std::string image = text.substr(separator + middle.size());
    return numeric_suffix(pair) && numeric_suffix(image);
}

using Topology = std::map<std::string, std::vector<std::uint64_t>>;

void validate_topology(const ResponseMemoryImage& image, FieldSchema& schema)
{
    const std::vector<std::string> families = {
        "dmr.", "hamiltonian.live.", "overlap.live.", "hamiltonian.accepted.", "overlap.accepted."};
    std::vector<Topology> topology(families.size());
    for (const auto& field : image.fields())
    {
        for (std::size_t family = 0; family < families.size(); ++family)
        {
            const std::string& prefix = families[family];
            if (field.name().compare(0, prefix.size(), prefix) != 0)
            {
                continue;
            }
            const std::string suffix = field.name().substr(prefix.size());
            if (!topology_suffix(suffix) || field.shape().size() != 2)
            {
                throw std::invalid_argument("Invalid response R-space topology field name/shape");
            }
            schema.require(field.name(), ResponseMemoryScalar::real64, field.shape());
            topology[family].emplace(suffix, field.shape());
        }
    }
    if (topology[0] != topology[1] || topology[1] != topology[3] || topology[2] != topology[4])
    {
        throw std::invalid_argument("Response DMR/live/accepted R-space field topology differs");
    }
    // Exact native target-field enumeration is checked again by strict restore.
    // The pure image interface cannot infer a jointly omitted trailing R block.
}

void validate_fields(const ResponseMemoryImage& image, const ResponseKMeshDescriptor& mesh)
{
    const std::uint64_t count = mesh.points.size();
    FieldSchema schema(image);
    schema.require("kmesh.points", ResponseMemoryScalar::real64, {count, 3});
    schema.require("kmesh.weights", ResponseMemoryScalar::real64, {count});
    schema.require("kmesh.spins", ResponseMemoryScalar::int64, {count});
    schema.require("kmesh.global_indices", ResponseMemoryScalar::int64, {count});
    const auto& metadata_field = schema.require("accepted.metadata", ResponseMemoryScalar::int64, {7});
    std::vector<std::int64_t> metadata(7);
    metadata_field.copy_int64(metadata.data(), metadata.size());
    if (metadata[0] <= 0 || metadata[1] <= 0 || metadata[1] > std::numeric_limits<int>::max()
        || metadata[2] < 0 || metadata[2] > 1 || metadata[3] != 1 || metadata[4] < 0 || metadata[4] > 1
        || metadata[5] < 0 || static_cast<std::uint64_t>(metadata[5]) >= count
        || metadata[6] < 0 || static_cast<std::uint64_t>(metadata[6]) >= count)
    {
        throw std::invalid_argument("Invalid source response accepted metadata");
    }
    schema.require("field.t0", ResponseMemoryScalar::real64, {6});
    const auto& wg = image.field("wg");
    if (wg.shape().size() != 2 || wg.shape()[0] != count || wg.shape()[1] == 0)
    {
        throw std::invalid_argument("Invalid source response weights shape");
    }
    schema.require("wg", ResponseMemoryScalar::real64, wg.shape());
    schema.require("ekb", ResponseMemoryScalar::real64, wg.shape());
    std::vector<double> occupations(wg.count());
    wg.copy_real64(occupations.data(), occupations.size());
    const std::size_t bands = static_cast<std::size_t>(wg.shape()[1]);
    std::size_t occupied = 0;
    for (std::size_t point = 0; point < count; ++point)
    {
        std::size_t filled = 0;
        bool empty_seen = false;
        for (std::size_t band = 0; band < bands; ++band)
        {
            const double value = occupations[point * bands + band];
            if (value == 0.0)
            {
                empty_seen = true;
            }
            else if (empty_seen || value < 0.0 || !relative_equal(value, mesh.weights[point]))
            {
                throw std::invalid_argument("Response reduction requires a common leading insulating occupied set");
            }
            else
            {
                ++filled;
            }
        }
        if (filled == 0 || (point != 0 && filled != occupied))
        {
            throw std::invalid_argument("Response occupations differ across the full grid");
        }
        occupied = filled;
    }
    const auto psi_shape = image.field("psi.k0").shape();
    const auto dm_shape = image.field("dmk.k0").shape();
    if (psi_shape.size() != 2 || dm_shape.size() != 2)
    {
        throw std::invalid_argument("Invalid source response coefficient/density dimensions");
    }
    const std::size_t hs = checked_extent(dm_shape[0], dm_shape[1]);
    for (std::size_t point = 0; point < count; ++point)
    {
        const std::string suffix = std::to_string(point);
        schema.require("psi.k" + suffix, ResponseMemoryScalar::complex128, psi_shape);
        schema.require("psi_previous.k" + suffix, ResponseMemoryScalar::complex128, psi_shape);
        schema.require("dmk.k" + suffix, ResponseMemoryScalar::complex128, dm_shape);
    }
    schema.require("hamiltonian.previous", ResponseMemoryScalar::complex128, {count, hs});
    schema.require("overlap.previous", ResponseMemoryScalar::complex128, {count, hs});
    const auto rho_shape = image.field("rho").shape();
    const auto rhog_shape = image.field("rhog").shape();
    if (rho_shape.size() != 1 || rhog_shape.size() != 1)
    {
        throw std::invalid_argument("Invalid source response density-grid dimensions");
    }
    for (const std::string name : {"rho", "rho_saved", "rho_core", "potential.fixed"})
    {
        schema.require(name, ResponseMemoryScalar::real64, rho_shape);
    }
    for (const std::string name : {"rhog", "rhog_saved", "rhog_core"})
    {
        schema.require(name, ResponseMemoryScalar::complex128, rhog_shape);
    }
    schema.require("potential.effective", ResponseMemoryScalar::real64, {1, rho_shape[0]});
    schema.require("potential.vnew", ResponseMemoryScalar::real64, {1, rho_shape[0]});
    const auto smooth = image.field("potential.smooth").shape();
    if (smooth.size() != 2 || smooth[0] != 1)
    {
        throw std::invalid_argument("Invalid smooth response potential dimensions");
    }
    schema.require("potential.smooth", ResponseMemoryScalar::real64, smooth);
    for (const std::string name : {"potential.tau", "potential.tau_smooth"})
    {
        schema.require(name, ResponseMemoryScalar::real64, {0, 0});
    }
    for (std::int64_t spin = 0; spin < metadata[4]; ++spin)
    {
        const std::string name = "dmr_saved.spin" + std::to_string(spin);
        const auto shape = image.field(name).shape();
        if (shape.size() != 1)
        {
            throw std::invalid_argument("Invalid saved response DMR dimensions");
        }
        schema.require(name, ResponseMemoryScalar::real64, shape);
    }
    const std::vector<std::string> energies = {
        "etot", "etot_old", "etot_delta", "eband", "deband", "etxc", "etxcc", "vtxc", "ewald",
        "hartree", "demet", "descf", "exx", "ml_exx", "efield", "gatefield", "evdw", "correction_el",
        "etot_harris", "deband_harris", "esol_el", "esol_cav", "edftu", "edeepks_scf", "edeepks_delta",
        "escon", "ekinetic", "e_local_pp"};
    for (const auto& energy : energies)
    {
        schema.require("energy." + energy, ResponseMemoryScalar::real64, {1});
    }
    for (const std::string name : {"fermi.ef", "fermi.ef_up", "fermi.ef_dw", "bandgap"})
    {
        schema.require(name, ResponseMemoryScalar::real64, {1});
    }
    const auto electrons = image.field("nelec_spin").shape();
    if (electrons.size() != 1 || electrons[0] == 0 || electrons[0] > 2)
    {
        throw std::invalid_argument("Invalid response spin-electron dimensions");
    }
    schema.require("nelec_spin", ResponseMemoryScalar::real64, electrons);
    validate_topology(image, schema);
    schema.complete();
}

void copy_field(ResponseMemoryBuilder& builder, const ResponseMemoryField& field, const std::string& name,
                double scale)
{
    if (field.scalar() == ResponseMemoryScalar::real64)
    {
        std::vector<double> values(field.count());
        field.copy_real64(values.data(), values.size());
        if (scale != 1.0)
        {
            for (double& value : values) { value *= scale; }
        }
        builder.add_real64(name, field.shape(), values.data(), values.size());
    }
    else if (field.scalar() == ResponseMemoryScalar::complex128)
    {
        std::vector<std::complex<double>> values(field.count());
        field.copy_complex128(values.data(), values.size());
        if (scale != 1.0)
        {
            for (auto& value : values) { value *= scale; }
        }
        builder.add_complex128(name, field.shape(), values.data(), values.size());
    }
    else
    {
        std::vector<std::int64_t> values(field.count());
        field.copy_int64(values.data(), values.size());
        builder.add_int64(name, field.shape(), values.data(), values.size());
    }
}

void select_rows(ResponseMemoryBuilder& builder, const ResponseMemoryField& field,
                 const ResponseKBranchMapping& mapping, const std::vector<double>& scales, bool weighted)
{
    auto shape = field.shape();
    const std::size_t width = static_cast<std::size_t>(shape[1]);
    shape[0] = mapping.target.points.size();
    const std::size_t count = checked_extent(shape[0], shape[1]);
    if (field.scalar() == ResponseMemoryScalar::real64)
    {
        std::vector<double> source(field.count());
        field.copy_real64(source.data(), source.size());
        std::vector<double> values(count);
        for (std::size_t target = 0; target < shape[0]; ++target)
        {
            const std::size_t original = mapping.source_full_indices[target];
            const double scale = weighted ? scales[target] : 1.0;
            for (std::size_t column = 0; column < width; ++column)
            {
                values[target * width + column] = source[original * width + column] * scale;
            }
        }
        builder.add_real64(field.name(), shape, values.data(), values.size());
    }
    else
    {
        std::vector<std::complex<double>> source(field.count());
        field.copy_complex128(source.data(), source.size());
        std::vector<std::complex<double>> values(count);
        for (std::size_t target = 0; target < shape[0]; ++target)
        {
            const std::size_t original = mapping.source_full_indices[target];
            for (std::size_t column = 0; column < width; ++column)
            {
                values[target * width + column] = source[original * width + column];
            }
        }
        builder.add_complex128(field.name(), shape, values.data(), values.size());
    }
}

void append_mesh(ResponseMemoryBuilder& builder, const ResponseKMeshDescriptor& mesh)
{
    std::vector<double> points;
    const std::size_t coordinates = checked_extent(mesh.points.size(), 3);
    points.reserve(coordinates);
    for (const auto& point : mesh.points)
    {
        points.insert(points.end(), point.begin(), point.end());
    }
    const std::uint64_t count = mesh.points.size();
    builder.add_real64("kmesh.points", {count, 3}, points.data(), points.size());
    builder.add_real64("kmesh.weights", {count}, mesh.weights.data(), mesh.weights.size());
    builder.add_int64("kmesh.spins", {count}, mesh.spins.data(), mesh.spins.size());
    builder.add_int64("kmesh.global_indices", {count}, mesh.global_indices.data(), mesh.global_indices.size());
}
}

std::array<std::int64_t, 3> response_k_reciprocal_shift(
    const std::array<double, 3>& source, const std::array<double, 3>& target,
    double& maximum_residual)
{
    std::array<std::int64_t, 3> shift;
    if (!integer_reciprocal_shift(source, target, shift, maximum_residual))
    {
        throw std::invalid_argument("Response K coordinates do not differ by a supported integer reciprocal shift");
    }
    return shift;
}

ResponseKMeshDescriptor response_image_kmesh(const ResponseMemoryImage& image)
{
    const auto& coordinates = image.field("kmesh.points");
    if (coordinates.scalar() != ResponseMemoryScalar::real64 || coordinates.shape().size() != 2
        || coordinates.shape()[1] != 3 || coordinates.shape()[0] == 0
        || coordinates.shape()[0] > static_cast<std::uint64_t>(std::numeric_limits<int>::max()))
    {
        throw std::invalid_argument("Invalid response image k coordinates");
    }
    const std::size_t count = static_cast<std::size_t>(coordinates.shape()[0]);
    const std::vector<std::uint64_t> shape = {count};
    for (const std::string name : {"kmesh.weights", "kmesh.spins", "kmesh.global_indices"})
    {
        if (image.field(name).shape() != shape)
        {
            throw std::invalid_argument("Incomplete response image k descriptor");
        }
    }
    std::vector<double> flat(coordinates.count());
    coordinates.copy_real64(flat.data(), flat.size());
    ResponseKMeshDescriptor mesh;
    mesh.points.resize(count);
    mesh.weights.resize(count);
    mesh.spins.resize(count);
    mesh.global_indices.resize(count);
    for (std::size_t point = 0; point < count; ++point)
    {
        for (std::size_t axis = 0; axis < 3; ++axis) { mesh.points[point][axis] = flat[3 * point + axis]; }
    }
    image.field("kmesh.weights").copy_real64(mesh.weights.data(), count);
    image.field("kmesh.spins").copy_int64(mesh.spins.data(), count);
    image.field("kmesh.global_indices").copy_int64(mesh.global_indices.data(), count);
    require_mesh(mesh);
    return mesh;
}

ResponseMemoryImage derive_response_k_branch(
    const ResponseMemoryImage& source,
    const ResponseMemoryIdentity& strict_expected_source_identity,
    const ResponseMemoryIdentity& actual_target_identity,
    const ResponseKBranchMapping& mapping)
{
    source.validate_identity(strict_expected_source_identity);
    require_common_identity(source.identity(), actual_target_identity);
    const auto& state = source.state();
    if (!state.accepted_scf || state.ionic_step != 0 || state.electronic_step != 0 || state.time_au != 0.0)
    {
        throw std::invalid_argument("Response k derivation requires accepted t=0 state");
    }
    const auto source_mesh = response_image_kmesh(source);
    require_same_mesh(source_mesh, mapping.source);
    const auto scales = validate_mapping(mapping);
    validate_fields(source, source_mesh);
    std::vector<int> selected(source_mesh.points.size(), -1);
    for (std::size_t target = 0; target < mapping.source_full_indices.size(); ++target)
    {
        selected[mapping.source_full_indices[target]] = static_cast<int>(target);
    }
    ResponseMemoryBuilder builder(actual_target_identity, state);
    const std::vector<std::string> k_families = {"psi.k", "psi_previous.k", "dmk.k"};
    for (const auto& field : source.fields())
    {
        const std::string& name = field.name();
        if (name.compare(0, 6, "kmesh.") == 0)
        {
            continue;
        }
        if (name == "accepted.metadata")
        {
            std::vector<std::int64_t> metadata(7);
            field.copy_int64(metadata.data(), metadata.size());
            metadata[5] = 0;
            metadata[6] = 0;
            builder.add_int64(name, {7}, metadata.data(), metadata.size());
            continue;
        }
        if (name == "wg" || name == "ekb" || name == "hamiltonian.previous" || name == "overlap.previous")
        {
            const bool weighted = name == "wg";
            select_rows(builder, field, mapping, scales, weighted);
            continue;
        }
        bool k_field = false;
        for (const auto& prefix : k_families)
        {
            if (name.compare(0, prefix.size(), prefix) != 0)
            {
                continue;
            }
            k_field = true;
            // validate_fields has already required the exact canonical names.
            const std::size_t original = static_cast<std::size_t>(std::stoul(name.substr(prefix.size())));
            const int target = selected[original];
            if (target >= 0)
            {
                const std::string target_name = prefix + std::to_string(target);
                const double scale = prefix == "dmk.k" ? scales[target] : 1.0;
                copy_field(builder, field, target_name, scale);
            }
            break;
        }
        if (!k_field)
        {
            copy_field(builder, field, name, 1.0);
        }
    }
    append_mesh(builder, mapping.target);
    return builder.finish();
}
}
