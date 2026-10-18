#ifndef ABACUS_RESPONSE_WORKER_REQUEST_H
#define ABACUS_RESPONSE_WORKER_REQUEST_H

#include <cstdint>
#include <string>

namespace ModuleRT
{
// This control record contains no physical state or numerical matrix payload.
struct ResponseWorkerRequest
{
    std::string role;
    std::string snapshot_prefix;
    std::string source_id;
    std::string ready_path;
    std::string release_path;
    std::string branch_id;
    std::string kpoint_mode;
    int propagation_steps = 0;
    int mpi_ranks = 0;
    int timeout_seconds = 0;
    std::string output_path;
    std::uint64_t max_snapshot_bytes = 0;
};

ResponseWorkerRequest read_response_worker_request(const std::string& path);
std::string response_rank_segment_name(const std::string& prefix, int rank);
std::string response_json_string(const std::string& value);
} // namespace ModuleRT
#endif
