#ifndef MODULE_RT_SEWING_TIMING_H
#define MODULE_RT_SEWING_TIMING_H

#include <chrono>
#include <cstddef>
#include <iosfwd>
#include <string>
#include <vector>

class Parallel_2D;

namespace ModuleRT
{
// Optional read-only profiler. Phase boundaries take local timestamps only;
// finish() reduces the completed samples together on the matrix communicator.
// Root-only begin records are flushed before work so a stalled first SCF is
// diagnosable without per-k logging. No collectives run during destruction.
class SewingTiming
{
public:
    SewingTiming(bool enabled, std::ostream& output, const Parallel_2D& layout,
                 bool writer, const char* scope, int step, int iteration);
    SewingTiming(const SewingTiming&) = delete;
    SewingTiming& operator=(const SewingTiming&) = delete;
    static void write_header(std::ostream& output);
    void set_workload(std::size_t representatives, std::size_t full_points,
                      int channels, std::size_t operations, bool identity_map);
    void set_source(unsigned long long version, std::size_t generation);
    void phase(const char* name);
    void phase(const char* name, std::size_t dm_gemm_calls, std::size_t wfc_gemm_calls);
    void finish();

private:
    using Clock = std::chrono::steady_clock;
    struct Sample
    {
        std::string name;
        double milliseconds = 0.0;
        std::size_t dm_gemm_calls = 0;
        std::size_t wfc_gemm_calls = 0;
    };
    void stop_phase();
    void write_sample(const char* event, const Sample& sample, double milliseconds);
    const bool enabled_;
    std::ostream& output_;
    const Parallel_2D& layout_;
    const bool writer_;
    std::string scope_;
    int step_ = 0;
    int iteration_ = 0;
    unsigned long long source_version_ = 0;
    std::size_t sewing_generation_ = 0;
    std::size_t representatives_ = 0;
    std::size_t full_points_ = 0;
    int channels_ = 0;
    std::size_t operations_ = 0;
    bool identity_map_ = false;
    bool finished_ = false;
    Clock::time_point total_start_;
    Clock::time_point phase_start_;
    std::vector<Sample> samples_;
};
}
#endif
