#ifndef MODULE_RT_SEWING_TIMING_H
#define MODULE_RT_SEWING_TIMING_H

#include <chrono>
#include <array>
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
    enum class PropagationPhase
    {
        Validation,
        SelectedTransfer,
        HamiltonianFold,
        FrameTransform,
        Solve,
        Gram,
        Eigensystem,
        WeightedSvd,
        Orthogonalize,
        BandEnergy,
        HistoryFold,
        EndpointPhaseTable,
        EndpointFold,
        FixedFrameValidation,
        PropagationBuffers,
        FrameSetup,
        FrameCurrentOperators,
        FrameHistoryOperators,
        FrameEndpointOperators,
        FrameToFixed,
        FrameToPhysical,
        WorkspaceAgreement,
        EigenWorkspace,
        EigenDecomposition,
        EigenChecks,
        EigenInverseHalf,
        WeightedSvdBuild,
        WeightedSvdWorkspace,
        WeightedSvdDecomposition,
        WeightedSvdChecks,
        WeightedSvdRotation,
        Count
    };

    // Local timestamps only. Destruction never communicates or writes output.
    // Null/disabled profiling does not read the clock. stop() permits disjoint
    // subphases without changing numerical calls or their order.
    class PropagationScope
    {
    public:
        PropagationScope(SewingTiming* timing, PropagationPhase phase);
        ~PropagationScope();
        PropagationScope(const PropagationScope&) = delete;
        PropagationScope& operator=(const PropagationScope&) = delete;
        void stop();

    private:
        SewingTiming* timing_ = nullptr;
        PropagationPhase phase_;
        std::chrono::steady_clock::time_point start_;
    };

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
    // Attach the executed workload after restoration decides its exact-copy
    // branches. The begin row remains an estimate; the end row is corrected.
    void set_phase_gemm_calls(std::size_t dm_gemm_calls, std::size_t wfc_gemm_calls);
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
    // The hamilt2rho scope always reduces this fixed-length suffix, including
    // zero samples. Rank-local branching must never alter collective counts.
    std::array<double, static_cast<std::size_t>(PropagationPhase::Count)> propagation_ms_{};
};
}
#endif
