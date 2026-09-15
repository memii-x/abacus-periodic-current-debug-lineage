#ifndef MODULE_IO_BERRYPHASE_DIAGNOSTICS_H
#define MODULE_IO_BERRYPHASE_DIAGNOSTICS_H

#include <array>
#include <chrono>
#include <complex>
#include <cstddef>
#include <iosfwd>

class BerryPhaseDiagnostics
{
  public:
    enum class Stage
    {
        AllocationZero = 0,
        Prepare,
        Gemm1,
        Gemm2,
        Lu,
        PivotDeterminant,
        Allreduce
    };

    enum
    {
        stage_count = 7
    };

    BerryPhaseDiagnostics();

    void begin_sample();
    void begin_direction(int direction,
                         std::size_t expected_strings,
                         std::size_t expected_links,
                         int occupied_bands,
                         std::size_t global_basis,
                         std::size_t local_workspace,
                         std::size_t local_pivot,
                         std::size_t local_rows,
                         std::size_t local_columns,
                         const char* route);
    void begin_string();
    void record_link();
    void start_stage(Stage stage);
    void stop_stage(Stage stage);
    void record_lu_info(int info);
    void record_determinant(double abs_value, bool finite);
    void finish_sample(std::ostream& output);

  private:
    using Clock = std::chrono::steady_clock;

    struct DirectionStats
    {
        int direction = 0;
        const char* route = "unknown";
        std::size_t expected_strings = 0;
        std::size_t expected_links = 0;
        std::size_t strings = 0;
        std::size_t links = 0;
        int occupied_bands = 0;
        std::size_t global_basis = 0;
        std::size_t local_workspace = 0;
        std::size_t local_pivot = 0;
        std::size_t local_rows = 0;
        std::size_t local_columns = 0;
        std::array<double, stage_count> stage_seconds{};
        std::array<std::size_t, stage_count> stage_calls{};
        int lu_info_max = 0;
        std::size_t lu_info_nonzero = 0;
        double determinant_abs_min = 0.0;
        double determinant_abs_max = 0.0;
        std::size_t determinant_nonfinite = 0;
        bool has_determinant = false;
    };

    static std::size_t stage_index(Stage stage);
    static const char* stage_name(Stage stage);

    void record_stage(Stage stage, double seconds);

    DirectionStats directions_[3];
    int current_direction_ = -1;
    int sample_index_ = 0;
    bool sample_active_ = false;
    Clock::time_point sample_start_;
    std::array<Clock::time_point, stage_count> stage_start_;
    std::array<bool, stage_count> stage_active_{};
};

#endif
