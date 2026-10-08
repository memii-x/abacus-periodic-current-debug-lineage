#include "unitary_covariance_diagnostics.h"
#include "source_base/parallel_2d.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_cell/module_symmetry/symmetry.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

namespace ModuleRT
{
namespace
{
void require_common(const bool valid, const Parallel_2D& layout, const char* message)
{
    int invalid = !valid;
#ifdef __MPI
    int reduced = 0;
    Parallel_Reduce::reduce_comm(&invalid, &reduced, 1, MPI_MAX, layout.comm());
    invalid = reduced;
#endif
    if (invalid) { throw std::invalid_argument(message); }
}

template <typename T>
void require_equal(const std::vector<T>& values, const Parallel_2D& layout)
{
    bool equal = true;
#ifdef __MPI
    unsigned long long count = values.size();
    unsigned long long minimum_count = 0;
    unsigned long long maximum_count = 0;
    Parallel_Reduce::reduce_comm(&count, &minimum_count, 1, MPI_MIN, layout.comm());
    Parallel_Reduce::reduce_comm(&count, &maximum_count, 1, MPI_MAX, layout.comm());
    require_common(minimum_count == maximum_count && count <= std::numeric_limits<int>::max(),
        layout, "Covariance diagnostic metadata lengths differ");
    std::vector<T> minimum(values.size());
    std::vector<T> maximum(values.size());
    if (!values.empty())
    {
        const int size = static_cast<int>(values.size());
        Parallel_Reduce::reduce_comm(values.data(), minimum.data(), size, MPI_MIN, layout.comm());
        Parallel_Reduce::reduce_comm(values.data(), maximum.data(), size, MPI_MAX, layout.comm());
        equal = minimum == maximum;
    }
#endif
    require_common(equal, layout, "Covariance diagnostic metadata differs across ranks");
}

bool equivalent(const ModuleBase::Vector3<double>& left,
    const ModuleBase::Vector3<double>& right, const double tolerance)
{
    const auto delta = left - right;
    const double values[] = {delta.x, delta.y, delta.z};
    for (const double value : values)
    {
        if (!std::isfinite(value) || std::abs(value - std::round(value)) >= tolerance) { return false; }
    }
    return true;
}

bool contains(const std::vector<int>& values, const int value)
{
    return std::find(values.begin(), values.end(), value) != values.end();
}

void finish_coverage(UnitaryCovarianceRecord& record)
{
    if (record.legal_count == 0) { record.status = "no_eligible_operation"; }
    else if (record.cached_count == 0) { record.status = "missing_cached_operation"; }
    else if (record.cached_count < record.legal_count) { record.status = "measured_partial_cache"; }
    else { record.status = "measured"; }
}

void require_writer(std::ostream* output, const Parallel_2D& layout)
{
    int count = output != nullptr;
#ifdef __MPI
    int reduced = 0;
    Parallel_Reduce::reduce_comm(&count, &reduced, 1, MPI_SUM, layout.comm());
    count = reduced;
#endif
    require_common(count == 1, layout, "Covariance diagnostics require exactly one communicator writer");
}
}

bool sample_unitary_covariance(const int step, const int iteration,
    const UnitaryStateLayer layer, const int stride)
{
    if (stride <= 0) { throw std::invalid_argument("Covariance diagnostic stride must be positive"); }
    const bool sampled_step = step == 0 || step == 1 || (step > 0 && step % stride == 0);
    const bool sampled_layer = layer == UnitaryStateLayer::Accepted
        || (layer == UnitaryStateLayer::Trial && iteration == 1);
    return sampled_step && sampled_layer;
}

std::vector<UnitaryCovarianceRecord> plan_unitary_covariance(
    const K_Vectors::UnitaryStarMap& mapping,
    const std::vector<ModuleBase::Matrix3>& operations, const double tolerance,
    const std::vector<std::vector<int>>& little_groups,
    const std::vector<std::vector<int>>& cached_operations)
{
    const std::size_t reps = mapping.representative_points.size();
    const std::size_t members = mapping.full_points.size();
    bool valid = reps > 0 && members > 0 && std::isfinite(tolerance) && tolerance > 0.0
        && mapping.representative_indices.size() == members && mapping.member_operations.size() == members
        && mapping.star_sizes.size() == reps && little_groups.size() == reps && cached_operations.size() == reps
        && !operations.empty() && operations[0] == ModuleBase::Matrix3()
        && contains(mapping.permitted_operations, 0);
    std::vector<int> allowed = mapping.permitted_operations;
    std::sort(allowed.begin(), allowed.end());
    valid = valid && std::adjacent_find(allowed.begin(), allowed.end()) == allowed.end();
    for (const int operation : allowed)
    { valid = valid && operation >= 0 && operation < static_cast<int>(operations.size()); }
    if (!valid) { throw std::invalid_argument("Invalid covariance diagnostic star mapping"); }
    std::vector<int> sizes(reps, 0);
    for (std::size_t member = 0; member < members; ++member)
    {
        const int rep = mapping.representative_indices[member];
        const int base = mapping.member_operations[member];
        if (rep < 0 || rep >= static_cast<int>(reps) || !contains(allowed, base))
        { throw std::invalid_argument("Invalid covariance member route"); }
        const auto rotated = mapping.full_points[member] * operations[base];
        if (!equivalent(rotated, mapping.representative_points[rep], tolerance))
        { throw std::invalid_argument("Covariance member operation has wrong mapping direction"); }
        ++sizes[rep];
    }
    if (sizes != mapping.star_sizes) { throw std::invalid_argument("Invalid covariance star sizes"); }
    if (std::find(sizes.begin(), sizes.end(), 0) != sizes.end())
    { throw std::invalid_argument("Empty covariance representative star"); }
    std::vector<UnitaryCovarianceRecord> records;
    int sampled = 0;
    for (std::size_t rep = 0; rep < reps; ++rep)
    {
        UnitaryCovarianceRecord stabilizer;
        stabilizer.kind = "stabilizer";
        stabilizer.representative = rep;
        stabilizer.star_size = sizes[rep];
        stabilizer.operation_a = 0;
        std::vector<int> little = little_groups[rep];
        std::sort(little.begin(), little.end());
        if (std::adjacent_find(little.begin(), little.end()) != little.end())
        { throw std::invalid_argument("Duplicate covariance little-group operation"); }
        for (const int operation : little)
        {
            if (!contains(allowed, operation)) { throw std::invalid_argument("Forbidden covariance little-group operation"); }
            const auto rotated = mapping.representative_points[rep] * operations[operation];
            if (!equivalent(rotated, mapping.representative_points[rep], tolerance))
            { throw std::invalid_argument("Invalid covariance little-group membership"); }
            if (operation == 0) { continue; }
            ++stabilizer.legal_count;
            if (contains(cached_operations[rep], operation))
            {
                ++stabilizer.cached_count;
                if (stabilizer.operation_b < 0) { stabilizer.operation_b = operation; }
            }
        }
        UnitaryCovarianceRecord alternate;
        alternate.kind = "alternate";
        alternate.representative = rep;
        alternate.star_size = sizes[rep];
        // Prefer a nonidentity-base cached member, then a base-0 cached member,
        // then an uncached legal member. Counts remain chosen-member-local.
        int chosen_priority = -1;
        for (std::size_t member = 0; member < members; ++member)
        {
            if (mapping.representative_indices[member] != static_cast<int>(rep)) { continue; }
            UnitaryCovarianceRecord candidate;
            candidate.member = member;
            candidate.operation_a = mapping.member_operations[member];
            for (const int operation : allowed)
            {
                if (operation == candidate.operation_a) { continue; }
                const auto rotated = mapping.full_points[member] * operations[operation];
                if (!equivalent(rotated, mapping.representative_points[rep], tolerance)) { continue; }
                ++candidate.legal_count;
                if (contains(cached_operations[rep], operation)
                    && contains(cached_operations[rep], candidate.operation_a))
                {
                    ++candidate.cached_count;
                    if (candidate.operation_b < 0) { candidate.operation_b = operation; }
                }
            }
            if (candidate.legal_count == 0) { continue; }
            ++alternate.eligible_members;
            const bool cached = candidate.cached_count > 0;
            const int priority = cached ? (candidate.operation_a != 0 ? 3 : 2) : 1;
            if (priority > chosen_priority)
            {
                alternate.member = candidate.member;
                alternate.operation_a = candidate.operation_a;
                alternate.operation_b = candidate.operation_b;
                alternate.legal_count = candidate.legal_count;
                alternate.cached_count = candidate.cached_count;
                chosen_priority = priority;
            }
        }
        if (stabilizer.legal_count == 0 && alternate.eligible_members == 0) { continue; }
        if (sampled == 2) { continue; }
        ++sampled;
        finish_coverage(stabilizer);
        finish_coverage(alternate);
        records.push_back(stabilizer);
        records.push_back(alternate);
    }
    if (records.empty())
    {
        UnitaryCovarianceRecord empty;
        empty.kind = "coverage";
        empty.status = "no_eligible_representative";
        records.push_back(empty);
    }
    for (auto& record : records)
    {
        record.total_representatives = reps;
        record.sampled_representatives = sampled;
    }
    return records;
}

std::vector<UnitaryCovarianceRecord> collect_unitary_covariance(
    const UnitaryCovarianceFrame& frame,
    const std::vector<std::vector<std::complex<double>>>& density, const int nspin,
    const K_Vectors::UnitaryStarMap& mapping, const ModuleSymmetry::Symmetry& symmetry,
    const ModuleSymmetry::Symmetry_rotation_k& sewing, const Parallel_2D& layout)
{
    const auto& identity = frame.source;
    const std::size_t reps = mapping.representative_points.size();
    const int channels = nspin == 2 ? 2 : 1;
    const auto& ms = sewing.get_Ms();
    bool valid = (nspin == 1 || nspin == 2) && reps > 0 && density.size() == channels * reps
        && ms.size() == reps && sewing.get_little_groups().size() == reps
        && identity.source_version > 0 && identity.sewing_generation == sewing.get_sewing_generation()
        && identity.electronic_step >= 0 && identity.scf_iteration >= 1
        && (identity.layer == UnitaryStateLayer::Trial || identity.layer == UnitaryStateLayer::Accepted)
        && std::isfinite(frame.time_fs) && frame.time_fs >= 0.0
        && std::isfinite(identity.a_ha.x) && std::isfinite(identity.a_ha.y) && std::isfinite(identity.a_ha.z)
        && symmetry.nrotk > 0 && symmetry.nrotk <= 48 && layout.get_local_size() >= 0;
    for (const auto& block : density)
    {
        valid = valid && block.size() == static_cast<std::size_t>(layout.get_local_size());
        for (const auto& value : block)
        { valid = valid && std::isfinite(value.real()) && std::isfinite(value.imag()); }
    }
    require_common(valid, layout, "Invalid covariance diagnostic source or frame");
    std::vector<unsigned long long> integers;
    integers.push_back(identity.source_version);
    integers.push_back(identity.sewing_generation);
    integers.push_back(identity.electronic_step);
    integers.push_back(identity.scf_iteration);
    integers.push_back(static_cast<int>(identity.layer));
    integers.push_back(nspin);
    std::vector<double> coordinates = {frame.time_fs, identity.a_ha.x, identity.a_ha.y, identity.a_ha.z};
    std::vector<std::vector<int>> cached(reps);
    for (std::size_t rep = 0; rep < reps; ++rep)
    {
        for (const auto& operation : ms[rep]) { cached[rep].push_back(operation.first); }
    }
    const std::vector<ModuleBase::Matrix3> operations(symmetry.kgmatrix, symmetry.kgmatrix + symmetry.nrotk);
    std::vector<UnitaryCovarianceRecord> routes;
    bool planned = true;
    try { routes = plan_unitary_covariance(mapping, operations, symmetry.epsilon, sewing.get_little_groups(), cached); }
    catch (...) { planned = false; }
    require_common(planned, layout, "Invalid covariance diagnostic geometry or route");
    // Synchronize the full geometry and cache coverage, not just selected ids.
    integers.push_back(reps);
    integers.push_back(mapping.full_points.size());
    for (const int value : mapping.representative_indices) { integers.push_back(value); }
    for (const int value : mapping.member_operations) { integers.push_back(value); }
    for (const int value : mapping.star_sizes) { integers.push_back(value); }
    integers.push_back(mapping.permitted_operations.size());
    for (const int value : mapping.permitted_operations) { integers.push_back(value); }
    for (std::size_t rep = 0; rep < reps; ++rep)
    {
        integers.push_back(cached[rep].size());
        for (const int operation : cached[rep]) { integers.push_back(operation); }
        const auto& little = sewing.get_little_groups()[rep];
        integers.push_back(little.size());
        for (const int operation : little) { integers.push_back(operation); }
    }
    for (const auto& point : mapping.full_points)
    { coordinates.insert(coordinates.end(), {point.x, point.y, point.z}); }
    for (const auto& point : mapping.representative_points)
    { coordinates.insert(coordinates.end(), {point.x, point.y, point.z}); }
    coordinates.push_back(symmetry.epsilon);
    for (const auto& operation : operations)
    {
        const double elements[] = {operation.e11, operation.e12, operation.e13,
            operation.e21, operation.e22, operation.e23, operation.e31, operation.e32, operation.e33};
        coordinates.insert(coordinates.end(), elements, elements + 9);
    }
    bool finite = true;
    for (const double value : coordinates) { finite = finite && std::isfinite(value); }
    require_common(finite, layout, "Nonfinite covariance diagnostic geometry");
    require_equal(integers, layout);
    require_equal(coordinates, layout);
    std::vector<UnitaryCovarianceRecord> result;
    for (const auto& route : routes)
    {
        if (route.cached_count == 0)
        {
            auto record = route;
            record.channel = "coverage";
            result.push_back(record);
            continue;
        }
        const int count = nspin == 2 ? 4 : 1;
        for (int channel = 0; channel < count; ++channel)
        {
            auto record = route;
            const std::vector<std::complex<double>>* source = &density[route.representative];
            std::vector<std::complex<double>> scratch;
            if (channel == 1) { source = &density[reps + route.representative]; }
            if (channel >= 2)
            {
                scratch = *source;
                const auto& down = density[reps + route.representative];
                for (std::size_t element = 0; element < scratch.size(); ++element)
                {
                    if (channel == 2) { scratch[element] += down[element]; }
                    else { scratch[element] -= down[element]; }
                }
                source = &scratch;
            }
            const char* names[] = {"spin0", "spin1", "charge", "magnetic"};
            record.channel = names[channel];
            ModuleSymmetry::Symmetry_rotation_k::UnitaryDensityResidual residual;
            if (route.kind == "stabilizer")
            {
                residual = sewing.measure_unitary_stabilizer_residual(*source, route.representative,
                    route.operation_b, route.star_size, layout);
            }
            else
            {
                residual = sewing.measure_unitary_operation_difference(*source, route.representative,
                    route.operation_a, route.operation_b, route.star_size, layout);
            }
            record.measured = true;
            record.max_abs = residual.max_abs;
            record.frobenius = residual.frobenius;
            record.reference_frobenius = residual.reference_frobenius;
            record.relative_frobenius = residual.relative_frobenius;
            result.push_back(record);
        }
    }
    return result;
}

void prepare_unitary_covariance_output(std::ofstream& output, const std::string& path,
    const bool writer, const Parallel_2D& layout)
{
    std::ostream* stream = nullptr;
    if (writer) { stream = &output; }
    require_writer(stream, layout);
    bool success = true;
    if (writer)
    {
        try
        {
            output.open(path, std::ios::out | std::ios::trunc);
            output << "# Read-only coefficient-space covariance; basis-dependent; bounded cached-operation coverage.\n"
                << "step\titer\tlayer\tsource_version\tsewing_generation\ttime_fs\tA_x_ha\tA_y_ha\tA_z_ha"
                << "\tkind\trepresentative\tmember\top_a\top_b\tstar_size\tchannel\tstatus"
                << "\tlegal_nonbase_count\tcached_count\teligible_members\ttotal_representatives\tsampled_representatives"
                << "\tmax_abs\tfrobenius\treference_frobenius\trelative_frobenius\n";
            output.flush();
            success = output.good();
        }
        catch (...) { success = false; }
    }
    require_common(success, layout, "Cannot prepare covariance diagnostic output");
}

void write_unitary_covariance(std::ostream* output, const UnitaryCovarianceFrame& frame,
    const std::vector<UnitaryCovarianceRecord>& records, const Parallel_2D& layout)
{
    require_writer(output, layout);
    bool success = true;
    if (output != nullptr)
    {
        try
        {
            const auto& identity = frame.source;
            const char* layer = identity.layer == UnitaryStateLayer::Trial ? "trial" : "accepted";
            *output << std::setprecision(17);
            for (const auto& record : records)
            {
                *output << identity.electronic_step << '\t' << identity.scf_iteration << '\t' << layer
                    << '\t' << identity.source_version << '\t' << identity.sewing_generation << '\t' << frame.time_fs
                    << '\t' << identity.a_ha.x << '\t' << identity.a_ha.y << '\t' << identity.a_ha.z
                    << '\t' << record.kind << '\t' << record.representative << '\t' << record.member
                    << '\t' << record.operation_a << '\t' << record.operation_b << '\t' << record.star_size
                    << '\t' << record.channel << '\t' << record.status << '\t' << record.legal_count
                    << '\t' << record.cached_count << '\t' << record.eligible_members
                    << '\t' << record.total_representatives << '\t' << record.sampled_representatives;
                if (record.measured)
                { *output << '\t' << record.max_abs << '\t' << record.frobenius << '\t' << record.reference_frobenius << '\t' << record.relative_frobenius; }
                else { *output << "\tNA\tNA\tNA\tNA"; }
                *output << '\n';
            }
            output->flush();
            success = output->good();
        }
        catch (...) { success = false; }
    }
    require_common(success, layout, "Cannot write covariance diagnostic output");
}
}
