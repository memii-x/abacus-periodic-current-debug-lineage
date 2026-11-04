#include "sewing_timing.h"
#include "source_base/parallel_2d.h"
#include "source_base/parallel_reduce.h"
#include <iomanip>
#include <ostream>
#include <stdexcept>

namespace ModuleRT
{
SewingTiming::PropagationScope::PropagationScope(SewingTiming* timing, const PropagationPhase phase)
    : phase_(phase)
{
    if (timing != nullptr && timing->enabled_ && timing->scope_ == "hamilt2rho")
    {
        const std::size_t index = static_cast<std::size_t>(phase);
        if (index >= timing->propagation_ms_.size() || timing->finished_)
        {
            throw std::logic_error("Invalid RT propagation profiling scope");
        }
        timing_ = timing;
        start_ = Clock::now();
    }
}

SewingTiming::PropagationScope::~PropagationScope()
{
    stop();
}

void SewingTiming::PropagationScope::stop()
{
    if (timing_ == nullptr)
    {
        return;
    }
    const auto elapsed = Clock::now() - start_;
    const double milliseconds = std::chrono::duration<double, std::milli>(elapsed).count();
    const std::size_t index = static_cast<std::size_t>(phase_);
    timing_->propagation_ms_[index] += milliseconds;
    timing_ = nullptr;
}

SewingTiming::SewingTiming(const bool enabled, std::ostream& output, const Parallel_2D& layout,
                         const bool writer, const char* scope, const int step, const int iteration)
    : enabled_(enabled), output_(output), layout_(layout), writer_(writer)
{
    if (!enabled_) { return; }
    scope_ = scope;
    step_ = step;
    iteration_ = iteration;
    total_start_ = Clock::now();
}

void SewingTiming::write_header(std::ostream& output)
{
    output << "# end rows: componentwise MPI-maximum wall milliseconds on the AO communicator\n"
           << "# begin rows: root progress markers only; total includes local logging overhead; phase maxima need not sum to total\n"
           << "# dotted subphases are included in their parent: do not add parent and child timings\n"
           << "event\tscope\tphase\tstep\titer\tsource_version\tsewing_generation\tidentity_map"
           << "\tnrep\tnfull\tchannels\toperations\telapsed_ms\tdm_gemm_calls_est\twfc_gemm_calls_est\n";
    output.flush();
}

void SewingTiming::set_workload(const std::size_t representatives, const std::size_t full_points,
                               const int channels, const std::size_t operations, const bool identity_map)
{
    if (!enabled_) { return; }
    representatives_ = representatives;
    full_points_ = full_points;
    channels_ = channels;
    operations_ = operations;
    identity_map_ = identity_map;
}

void SewingTiming::set_source(const unsigned long long version, const std::size_t generation)
{
    if (!enabled_) { return; }
    source_version_ = version;
    sewing_generation_ = generation;
}

void SewingTiming::write_sample(const char* event, const Sample& sample, const double milliseconds)
{
    if (!writer_) { return; }
    output_ << event << '\t' << scope_ << '\t' << sample.name << '\t' << step_ << '\t' << iteration_
            << '\t' << source_version_ << '\t' << sewing_generation_ << '\t' << identity_map_
            << '\t' << representatives_ << '\t' << full_points_ << '\t' << channels_ << '\t' << operations_
            << '\t' << std::setprecision(12) << milliseconds << '\t' << sample.dm_gemm_calls
            << '\t' << sample.wfc_gemm_calls << '\n';
}

void SewingTiming::stop_phase()
{
    if (samples_.empty()) { return; }
    samples_.back().milliseconds = std::chrono::duration<double, std::milli>(Clock::now() - phase_start_).count();
}

void SewingTiming::phase(const char* name)
{
    const std::size_t no_gemm = 0;
    phase(name, no_gemm, no_gemm);
}

void SewingTiming::phase(const char* name, const std::size_t dm_gemm_calls, const std::size_t wfc_gemm_calls)
{
    if (!enabled_) { return; }
    if (finished_) { throw std::logic_error("RT timing phase after finish"); }
    stop_phase();
    Sample sample;
    sample.name = name;
    sample.dm_gemm_calls = dm_gemm_calls;
    sample.wfc_gemm_calls = wfc_gemm_calls;
    samples_.push_back(sample);
    const double progress_marker = 0.0;
    write_sample("begin", sample, progress_marker);
    if (writer_) { output_.flush(); }
    phase_start_ = Clock::now();
}

void SewingTiming::set_phase_gemm_calls(const std::size_t dm_gemm_calls,
                                      const std::size_t wfc_gemm_calls)
{
    if (!enabled_) { return; }
    if (finished_ || samples_.empty())
    {
        throw std::logic_error("RT timing workload requires an active phase");
    }
    samples_.back().dm_gemm_calls = dm_gemm_calls;
    samples_.back().wfc_gemm_calls = wfc_gemm_calls;
}

void SewingTiming::finish()
{
    if (!enabled_) { return; }
    if (finished_) { throw std::logic_error("RT timing already finished"); }
    stop_phase();
    if (scope_ == "hamilt2rho")
    {
        static const char* names[] = {
            "propagation.validation", "propagation.selected_transfer", "propagation.hamiltonian_fold",
            "propagation.frame_transform", "propagation.solve", "propagation.gram",
            "propagation.eigensystem", "propagation.weighted_svd", "propagation.orthogonalize",
            "propagation.band_energy", "propagation.history_fold",
            "propagation.endpoint_phase_table", "propagation.endpoint_fold",
            "propagation.validation.fixed_frame", "propagation.buffers",
            "propagation.frame_transform.setup", "propagation.frame_transform.current_operators",
            "propagation.frame_transform.history_operators", "propagation.frame_transform.endpoint_operators",
            "propagation.frame_transform.to_fixed", "propagation.frame_transform.to_physical",
            "propagation.eigensystem.workspace_agreement", "propagation.eigensystem.workspace",
            "propagation.eigensystem.decomposition", "propagation.eigensystem.checks",
            "propagation.eigensystem.inverse_half", "propagation.weighted_svd.build",
            "propagation.weighted_svd.workspace", "propagation.weighted_svd.decomposition",
            "propagation.weighted_svd.checks", "propagation.weighted_svd.rotation"};
        static_assert(sizeof(names) / sizeof(names[0]) == static_cast<std::size_t>(PropagationPhase::Count),
                      "Propagation phase names must match the fixed profile length");
        for (std::size_t index = 0; index < propagation_ms_.size(); ++index)
        {
            Sample sample;
            sample.name = names[index];
            sample.milliseconds = propagation_ms_[index];
            samples_.push_back(sample);
        }
    }
    Sample total;
    total.name = "total";
    total.milliseconds = std::chrono::duration<double, std::milli>(Clock::now() - total_start_).count();
    samples_.push_back(total);
    std::vector<double> local;
    for (const auto& sample : samples_) { local.push_back(sample.milliseconds); }
    std::vector<double> maximum = local;
#ifdef __MPI
    const int count = local.size();
    Parallel_Reduce::reduce_comm(local.data(), maximum.data(), count, MPI_MAX, layout_.comm());
#endif
    for (std::size_t index = 0; index < samples_.size(); ++index)
    {
        write_sample("end", samples_[index], maximum[index]);
    }
    if (writer_) { output_.flush(); }
    int failed = writer_ && !output_;
#ifdef __MPI
    int collective_failed = 0;
    Parallel_Reduce::reduce_comm(&failed, &collective_failed, 1, MPI_MAX, layout_.comm());
    failed = collective_failed;
#endif
    finished_ = true;
    if (failed) { throw std::runtime_error("Cannot write RT sewing timing diagnostics"); }
}
}
