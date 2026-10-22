#ifndef ABACUS_RESPONSE_WORKER_REQUEST_H
#define ABACUS_RESPONSE_WORKER_REQUEST_H

#include <cstdint>
#include <string>
#include <vector>

struct Input_para;

namespace ModuleRT
{
// This control record contains no physical state or numerical matrix payload.
struct ResponseWorkerRequest
{
    ResponseWorkerRequest() = default;
    explicit ResponseWorkerRequest(const std::vector<int>& force_sample_steps);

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
    std::uint64_t max_snapshot_bytes = 0; // Zero: no application-level capacity limit.
    bool detach_snapshot = false;
    bool berry_sample_on_force_steps = false;
    std::string native_restart_dir;
    std::string resume_native_restart_dir;
    int resume_step = 0;

    // An empty selection retains the legacy every-endpoint force observation.
    const std::vector<int>& force_sample_steps() const { return force_sample_steps_; }
    bool samples_force_at(int electronic_step) const;

private:
    std::vector<int> force_sample_steps_;
};

ResponseWorkerRequest read_response_worker_request(const std::string& path);
void require_response_restart_input(const ResponseWorkerRequest& request, const Input_para& input);
std::string response_rank_segment_name(const std::string& prefix, int rank);
std::string response_json_string(const std::string& value);
std::string response_periodic_restart_path(const ResponseWorkerRequest& request,
                                         int electronic_step,
                                         int output_interval);
} // namespace ModuleRT
#endif
