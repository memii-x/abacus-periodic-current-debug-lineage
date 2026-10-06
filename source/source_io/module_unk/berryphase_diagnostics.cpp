#include "berryphase_diagnostics.h"
#include "source_base/parallel_reduce.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <ostream>

#ifdef __MPI
#include "source_base/parallel_comm.h"
#include "mpi.h"
#endif

BerryPhaseDiagnostics::BerryPhaseDiagnostics()
{
    stage_active_.fill(false);
}

std::size_t BerryPhaseDiagnostics::stage_index(const Stage stage)
{
    return static_cast<std::size_t>(stage);
}

const char* BerryPhaseDiagnostics::stage_name(const Stage stage)
{
    switch (stage)
    {
        case Stage::AllocationZero:
            return "allocation_zero";
        case Stage::Prepare:
            return "prepare";
        case Stage::Gemm1:
            return "gemm1";
        case Stage::Gemm2:
            return "gemm2";
        case Stage::Lu:
            return "lu";
        case Stage::PivotDeterminant:
            return "pivot_determinant";
        case Stage::Allreduce:
            return "allreduce";
    }
    return "unknown";
}

void BerryPhaseDiagnostics::begin_sample()
{
    ++sample_index_;
    sample_active_ = true;
    current_direction_ = -1;
    sample_start_ = Clock::now();
    stage_active_.fill(false);
    for (auto& direction : directions_)
    {
        direction = DirectionStats();
    }
}

void BerryPhaseDiagnostics::begin_direction(const int direction,
                                            const std::size_t expected_strings,
                                            const std::size_t expected_links,
                                            const int occupied_bands,
                                            const std::size_t global_basis,
                                            const std::size_t local_workspace,
                                            const std::size_t local_pivot,
                                            const std::size_t local_rows,
                                            const std::size_t local_columns,
                                            const char* route)
{
    const int index = direction - 1;
    if (!sample_active_ || index < 0 || index >= 3)
    {
        current_direction_ = -1;
        return;
    }

    current_direction_ = index;
    DirectionStats& stats = directions_[index];
    stats = DirectionStats();
    stats.direction = direction;
    stats.route = route;
    stats.expected_strings = expected_strings;
    stats.expected_links = expected_links;
    stats.occupied_bands = occupied_bands;
    stats.global_basis = global_basis;
    stats.local_workspace = local_workspace;
    stats.local_pivot = local_pivot;
    stats.local_rows = local_rows;
    stats.local_columns = local_columns;
}

void BerryPhaseDiagnostics::begin_string()
{
    if (current_direction_ >= 0)
    {
        ++directions_[current_direction_].strings;
    }
}

void BerryPhaseDiagnostics::record_link()
{
    if (current_direction_ >= 0)
    {
        ++directions_[current_direction_].links;
    }
}

void BerryPhaseDiagnostics::start_stage(const Stage stage)
{
    const std::size_t index = stage_index(stage);
    if (sample_active_ && current_direction_ >= 0 && index < stage_count)
    {
        stage_start_[index] = Clock::now();
        stage_active_[index] = true;
    }
}

void BerryPhaseDiagnostics::stop_stage(const Stage stage)
{
    const std::size_t index = stage_index(stage);
    if (sample_active_ && current_direction_ >= 0 && index < stage_count && stage_active_[index])
    {
        const double seconds = std::chrono::duration<double>(Clock::now() - stage_start_[index]).count();
        record_stage(stage, seconds);
        stage_active_[index] = false;
    }
}

void BerryPhaseDiagnostics::record_stage(const Stage stage, const double seconds)
{
    const std::size_t index = stage_index(stage);
    if (current_direction_ >= 0 && index < stage_count)
    {
        directions_[current_direction_].stage_seconds[index] += seconds;
        ++directions_[current_direction_].stage_calls[index];
    }
}

void BerryPhaseDiagnostics::record_lu_info(const int info)
{
    if (current_direction_ >= 0)
    {
        DirectionStats& stats = directions_[current_direction_];
        stats.lu_info_max = std::max(stats.lu_info_max, info);
        if (info != 0)
        {
            ++stats.lu_info_nonzero;
        }
    }
}

void BerryPhaseDiagnostics::record_determinant(const double abs_value, const bool finite)
{
    if (current_direction_ < 0)
    {
        return;
    }

    DirectionStats& stats = directions_[current_direction_];
    if (!finite)
    {
        ++stats.determinant_nonfinite;
        return;
    }

    if (!stats.has_determinant)
    {
        stats.determinant_abs_min = abs_value;
        stats.determinant_abs_max = abs_value;
        stats.has_determinant = true;
    }
    else
    {
        stats.determinant_abs_min = std::min(stats.determinant_abs_min, abs_value);
        stats.determinant_abs_max = std::max(stats.determinant_abs_max, abs_value);
    }
}

void BerryPhaseDiagnostics::finish_sample(std::ostream& output)
{
    if (!sample_active_)
    {
        return;
    }

    const double local_wall = std::chrono::duration<double>(Clock::now() - sample_start_).count();

#ifdef __MPI
    int comm_size = 1;
    int comm_rank = 0;
    Parallel_Reduce::communicator_info(DIAG_WORLD, comm_size, comm_rank);
#else
    const int comm_size = 1;
    const int comm_rank = 0;
#endif

    const std::ios::fmtflags old_flags = output.flags();
    const std::streamsize old_precision = output.precision();
    output << std::scientific << std::setprecision(9);

    for (const DirectionStats& stats : directions_)
    {
        std::array<double, stage_count> stage_max{};
        std::array<double, stage_count> stage_sum{};
        double local_min_abs = stats.has_determinant ? stats.determinant_abs_min
                                                      : std::numeric_limits<double>::infinity();
        double local_max_abs = stats.has_determinant ? stats.determinant_abs_max : 0.0;
        double max_abs = 0.0;
        double min_abs = 0.0;
        int lu_info_max = 0;
        unsigned long long local_lu_nonzero = static_cast<unsigned long long>(stats.lu_info_nonzero);
        unsigned long long lu_nonzero = 0;
        unsigned long long local_strings = static_cast<unsigned long long>(stats.strings);
        unsigned long long local_links = static_cast<unsigned long long>(stats.links);
        unsigned long long strings_max = 0;
        unsigned long long links_max = 0;
        unsigned long long local_nonfinite = static_cast<unsigned long long>(stats.determinant_nonfinite);
        unsigned long long nonfinite = 0;

#ifdef __MPI
        Parallel_Reduce::reduce_root(stats.stage_seconds.data(), stage_max.data(), stage_count, MPI_MAX, 0, DIAG_WORLD);
        Parallel_Reduce::reduce_root(stats.stage_seconds.data(), stage_sum.data(), stage_count, MPI_SUM, 0, DIAG_WORLD);
        Parallel_Reduce::reduce_root(&local_min_abs, &min_abs, 1, MPI_MIN, 0, DIAG_WORLD);
        Parallel_Reduce::reduce_root(&local_max_abs, &max_abs, 1, MPI_MAX, 0, DIAG_WORLD);
        Parallel_Reduce::reduce_root(&stats.lu_info_max, &lu_info_max, 1, MPI_MAX, 0, DIAG_WORLD);
        Parallel_Reduce::reduce_root(&local_lu_nonzero, &lu_nonzero, 1, MPI_SUM, 0, DIAG_WORLD);
        Parallel_Reduce::reduce_root(&local_strings, &strings_max, 1, MPI_MAX, 0, DIAG_WORLD);
        Parallel_Reduce::reduce_root(&local_links, &links_max, 1, MPI_MAX, 0, DIAG_WORLD);
        Parallel_Reduce::reduce_root(&local_nonfinite, &nonfinite, 1, MPI_SUM, 0, DIAG_WORLD);
#else
        stage_max = stats.stage_seconds;
        stage_sum = stats.stage_seconds;
        min_abs = local_min_abs;
        max_abs = local_max_abs;
        lu_info_max = stats.lu_info_max;
        lu_nonzero = local_lu_nonzero;
        strings_max = local_strings;
        links_max = local_links;
        nonfinite = local_nonfinite;
#endif

        if (comm_rank == 0)
        {
            output << " BERRY_DIAGNOSTICS sample=" << sample_index_ << " direction=" << stats.direction
                   << " route=" << stats.route << " strings=" << strings_max << "/" << stats.expected_strings
                   << " links=" << links_max << "/" << stats.expected_links
                   << " occ_bands=" << stats.occupied_bands << " global_basis=" << stats.global_basis
                   << " local_workspace_complex=" << (3 * stats.local_workspace)
                   << " local_pivot_integer=" << stats.local_pivot << " local_rows=" << stats.local_rows
                   << " local_columns=" << stats.local_columns << " lu_info_max=" << lu_info_max
                   << " lu_info_nonzero_rank_calls=" << lu_nonzero << " det_abs_min=" << min_abs
                   << " det_abs_max=" << max_abs << " det_nonfinite_rank_calls=" << nonfinite;
            for (std::size_t i = 0; i < stage_count; ++i)
            {
                const Stage stage = static_cast<Stage>(i);
                output << " " << stage_name(stage) << "_max_s=" << stage_max[i]
                       << " " << stage_name(stage) << "_mean_s=" << stage_sum[i] / comm_size;
            }
            output << "\n";
        }
    }

    double wall_max = 0.0;
    double wall_sum = 0.0;
#ifdef __MPI
    Parallel_Reduce::reduce_root(&local_wall, &wall_max, 1, MPI_MAX, 0, DIAG_WORLD);
    Parallel_Reduce::reduce_root(&local_wall, &wall_sum, 1, MPI_SUM, 0, DIAG_WORLD);
#else
    wall_max = local_wall;
    wall_sum = local_wall;
#endif
    if (comm_rank == 0)
    {
        output << " BERRY_DIAGNOSTICS sample=" << sample_index_ << " berry_wall_max_s=" << wall_max
               << " berry_wall_mean_s=" << wall_sum / comm_size << "\n";
    }

    output.flags(old_flags);
    output.precision(old_precision);
    sample_active_ = false;
    current_direction_ = -1;
}
