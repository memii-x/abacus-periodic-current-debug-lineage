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
    // Source full-grid storage index -> target representative.
    std::vector<int> full_to_representative;
    std::vector<int> star_sizes;
    std::vector<int> member_operations;
    std::vector<int> restoration_indices;
    std::vector<int> permitted_operations;
};

ResponseKMeshDescriptor response_image_kmesh(const ResponseMemoryImage& image);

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
