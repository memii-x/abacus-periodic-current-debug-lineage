#include "density_predictor.h"
#include "source_base/parallel_reduce.h"

#include <algorithm>
#include <cstdlib>
#include <string>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace module_rt
{
std::unique_ptr<DensityPredictor> DensityPredictor::request(bool compatible)
{
    return request_auto(compatible, false);
}

std::unique_ptr<DensityPredictor> DensityPredictor::request_auto(bool compatible, bool automatic)
{
    const char* option = std::getenv("ABACUS_RT_PREDICT");
    const char* zone = std::getenv("ABACUS_RT_ZONE");
    const bool feedback_zone = zone != nullptr && std::string(zone) == "feedback";
    const bool enabled = compatible && (feedback_zone || automatic);
    const std::string mode = option != nullptr ? option : "";
    const bool trace = enabled && mode == "trace";
    const bool predict = enabled && (mode == "joint" || (option == nullptr && automatic));
    int flags[] = {trace, predict, !trace && !predict};
    Parallel_Reduce::reduce_all(flags, 3);
    if (flags[2] || (flags[0] && flags[1]))
    {
        return {};
    }
    const bool use_prediction = flags[1] != 0;
    return std::unique_ptr<DensityPredictor>(new DensityPredictor(use_prediction));
}

DensityPredictor::DensityPredictor(bool predict) : predict_(predict) {}

void DensityPredictor::first_trial(const View& trial, double* const* initial, double scale,
                                   std::vector<double> occupation)
{
    first_occupation_.swap(occupation);
    for (int s = 0; s < 4; ++s)
    {
        double sum = 0.0;
        for (int i = 0; i < trial.points; ++i)
        {
            sum += std::abs(trial.rho[s][i] - initial[s][i]);
        }
        residual_[s] = scale * sum;
    }
    Parallel_Reduce::reduce_pool(residual_, 4);
}

void DensityPredictor::report(int step, bool used, const std::vector<double>& occupation) const
{
    double sum = 0.0;
    for (std::size_t i = 0; i < occupation.size(); ++i)
    {
        const double d = occupation[i] - first_occupation_.at(i);
        sum += d * d;
    }
    std::ostringstream row;
    row << std::scientific << std::setprecision(16)
        << "RT_PREDICT step=" << step << " used=" << used << " entries=" << occupation.size()
        << " U=" << std::sqrt(sum) << " rho=" << residual_[0]
        << " x=" << residual_[1] << " y=" << residual_[2] << " z=" << residual_[3] << '\n';
    std::cout << row.str();
}

void DensityPredictor::accept(int step, const View& state)
{
    if (!predict_)
    {
        return;
    }
    if (step != last_ + 1)
    {
        count_ = 0;
    }
    last_ = step;
    auto& frame = frames_[step % 3];
    frame.resize(state.elements + 4 * state.points);
    std::copy_n(state.dmr, state.elements, frame.data());
    for (int s = 0; s < 4; ++s)
    {
        const std::size_t offset = state.elements + s * state.points;
        std::copy_n(state.rho[s], state.points, frame.data() + offset);
    }
    count_ = std::min(count_ + 1, 3);
}

bool DensityPredictor::apply(int step, const View& guess) const
{
    if (count_ != 3 || step != last_ + 1)
    {
        return false;
    }
    // Each DMR already contains its own arrival phase. Predict normalized
    // grid values separately. The host renormalizes before rebuilding V.
    const auto& a = frames_[last_ % 3];
    const auto& b = frames_[(last_ - 1) % 3];
    const auto& c = frames_[(last_ - 2) % 3];
    const std::size_t total = guess.elements + 4 * guess.points;
    if (a.size() != total || b.size() != total || c.size() != total)
    {
        return false;
    }
    const auto extrapolate = [&](double* out, std::size_t first, std::size_t n)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (std::size_t j = 0; j < n; ++j)
        {
            const std::size_t i = first + j;
            out[j] = c[i] + 3.0 * (a[i] - b[i]);
        }
    };
    extrapolate(guess.dmr, 0, guess.elements);
    for (int s = 0; s < 4; ++s)
    {
        const std::size_t offset = guess.elements + s * guess.points;
        extrapolate(guess.rho[s], offset, guess.points);
    }
    return true;
}
} // namespace module_rt
