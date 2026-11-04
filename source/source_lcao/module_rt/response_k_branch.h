#ifndef MODULE_RT_RESPONSE_K_BRANCH_H
#define MODULE_RT_RESPONSE_K_BRANCH_H

#include "response_memory_image.h"
#include <array>
#include <cstdint>
#include <vector>

namespace ModuleRT
{
struct ResponseKMeshDescriptor
{
    std::vector<std::array<double, 3>> points;
    std::vector<double> weights;
    std::vector<std::int64_t> spins;
    std::vector<std::int64_t> global_indices;
};

struct ResponseKBranchMapping
{
    ResponseKMeshDescriptor source;
    ResponseKMeshDescriptor target;
    // Target representative -> source full-grid storage index.
    std::vector<int> source_full_indices;
    // One explicit integer G per representative: target_k = source_k + G.
    // Native cell-periodic LCAO blocks are selected without a weight/phase
    // factor for this reciprocal-periodic coordinate relabeling.
    std::vector<std::array<std::int64_t, 3>> source_reciprocal_shifts;
    // Source full-grid storage index -> target representative.
    std::vector<int> full_to_representative;
    std::vector<int> star_sizes;
    std::vector<int> member_operations;
    std::vector<int> restoration_indices;
    std::vector<int> permitted_operations;
};

ResponseKMeshDescriptor response_image_kmesh(const ResponseMemoryImage& image);

// Validate componentwise integer reciprocal equivalence at absolute 1e-12.
// The residual excludes G; nonfinite, noninteger or unrepresentable G fails.
std::array<std::int64_t, 3> response_k_reciprocal_shift(
    const std::array<double, 3>& source, const std::array<double, 3>& target,
    double& maximum_residual);

// Caller independently constructs strict_expected_source_identity from native
// target AO/FFT/topology owners plus its proven full-grid descriptor. This
// function does not relax identity checks or perform MPI redistribution.
// The target native map must already prove operations and complete field
// history are compatible; operation numbers alone cannot prove crystal sewing.
ResponseMemoryImage derive_response_k_branch(
    const ResponseMemoryImage& source,
    const ResponseMemoryIdentity& strict_expected_source_identity,
    const ResponseMemoryIdentity& actual_target_identity,
    const ResponseKBranchMapping& mapping);
}
#endif
