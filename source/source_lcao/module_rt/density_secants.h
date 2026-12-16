#ifndef MODULE_RT_DENSITY_SECANTS_H
#define MODULE_RT_DENSITY_SECANTS_H

#include "source_base/parallel_reduce.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace module_rt
{
// A short inverse-response fit on the distributed, real, one-spin density.
// Each column is measured WITHIN one electronic step. Only fitted directions,
// never a residual difference spanning two fields, may survive a step.
class DensitySecants
{
    using Grid = std::vector<double>;
    struct Column
    {
        Grid v;
        Grid w;
    };

  public:
    void begin(int step, int points, int depth, bool fixed)
    {
        if (!fixed || step != last_step_ + 1 || points != points_ || depth != depth_)
        {
            columns_.clear();
        }
        points_ = points;
        depth_ = depth;
        last_step_ = step;
        first_ = true;
        uncovered_ = 1.0;
    }

    int rank() const { return static_cast<int>(columns_.size()); }
    double uncovered() const { return uncovered_; }

    // x is exactly rho_save as seen by cal_drho. y is its full trial F(x).
    // Reconstruct only a suggestion for the NEXT input, never a test residual.
    void observe(const double* x, const double* y, bool propose, Grid& delta, bool spectral)
    {
        observe_impl(x, y, propose, delta, spectral, false);
    }

    void observe_channels(const double* x, const double* y, bool propose, Grid& delta)
    {
        if (first_)
        {
            // Keep one partition for all observations at this geometry and field.
            channels_.resize(points_);
            for (int i = 0; i < points_; ++i)
            {
                int exponent = -digits;
                if (y[i] > 0.0 && std::isfinite(y[i])) { std::frexp(y[i], &exponent); }
                channels_[i] = std::max(0, std::min(groups - 1, exponent + digits));
            }
        }
        observe_impl(x, y, propose, delta, true, true);
    }

  private:
    static constexpr int digits = std::numeric_limits<double>::digits;
    static constexpr int groups = 2 * digits + 1;

    void observe_impl(const double* x, const double* y, bool propose, Grid& delta, bool spectral, bool channels)
    {
        delta.clear();
        uncovered_ = 1.0;
        if (depth_ <= 0) { return; }
        Grid r(points_);
        for (int i = 0; i < points_; ++i) { r[i] = y[i] - x[i]; }
        if (!first_)
        {
            Column fresh;
            fresh.v.swap(previous_r_);
            fresh.w.swap(previous_y_);
            for (int i = 0; i < points_; ++i)
            {
                fresh.v[i] -= r[i];
                fresh.w[i] = y[i] - fresh.w[i];
            }
            append(fresh);
        }
        first_ = false;
        previous_r_.swap(r);
        previous_y_.assign(y, y + points_);
        if (!propose || columns_.empty()) { return; }

        // Orthogonal least squares: min ||r - V a||, delta = W a.
        // For F(x) = Jx + b, V = (I-J) dx and W = J dx.
        const Grid coefficients = project(previous_r_);
        double missing = coefficients.back();
        delta.assign(points_, 0.0);
        for (int j = 0; j < rank(); ++j)
        {
            add(delta, coefficients[j], columns_[j].w);
            missing -= coefficients[j] * coefficients[j];
        }
        if (channels)
        {
            correct_channels(coefficients, delta);
        }
        else if (spectral)
        {
            // On the orthogonal complement only, estimate the inverse
            // response from the most recent measured unit direction.
            const auto& last = columns_.back();
            double scale = dot(last.v, last.w);
            global_sum(&scale, 1);
            add(delta, scale, previous_r_);
            for (int j = 0; j < rank(); ++j) { add(delta, -scale * coefficients[j], columns_[j].v); }
        }
        const double norm = coefficients.back();
        double change = dot(delta, delta);
        global_sum(&change, 1);
        if (!(norm > 0.0 && std::isfinite(norm) && change < norm))
        {
            delta.clear();
            return;
        }
        uncovered_ = std::sqrt(std::max(0.0, missing / norm));
    }

    // Fit J (I-J)^-1 separately on density ranges. The measured directions
    // keep W V^T r exactly. Only the complement u = (I - V V^T) r is modeled.
    void correct_channels(const Grid& coefficients, Grid& delta) const
    {
        Grid u = previous_r_;
        Grid stats(3 * groups + 2, 0.0);
        const auto& last = columns_.back();
        for (int j = 0; j < rank(); ++j)
        {
            const auto& col = columns_[j];
            for (int i = 0; i < points_; ++i)
            {
                const int b = channels_[i];
                const double v = col.v[i];
                stats[b] += v * v;
                stats[groups + b] += v * col.w[i];
                u[i] -= coefficients[j] * v;
            }
        }
        for (int i = 0; i < points_; ++i)
        {
            stats[2 * groups + channels_[i]] += u[i];
            stats[3 * groups] += previous_y_[i];
        }
        stats.back() = dot(last.v, last.w);
        const int count = stats.size();
        global_sum(stats.data(), count);

        const double scalar = stats.back();
        const double charge = stats[3 * groups];
        const double floor = std::numeric_limits<double>::epsilon() * rank();
        double extra = 0.0;
        for (int b = 0; b < groups; ++b)
        {
            const double vv = stats[b];
            const double vw = stats[groups + b];
            const bool resolved = vv > floor && std::abs(vw) < vv;
            const double scale = resolved ? vw / vv : scalar;
            extra += (scale - scalar) * stats[2 * groups + b];
            stats[b] = scale;
        }
        // Project only the new component to zero integrated charge, with no
        // uniform offset in vacuum. The solver still performs its usual normalization.
        const bool usable = charge > 0.0 && std::isfinite(charge) && std::isfinite(extra);
        const double shift = usable ? extra / charge : 0.0;
        for (int i = 0; i < points_; ++i)
        {
            const double scale = usable ? stats[channels_[i]] : scalar;
            delta[i] += scale * u[i] - shift * previous_y_[i];
        }
    }

    static void global_sum(double* values, int size)
    {
#ifdef __MPI
        Parallel_Reduce::reduce_pool(values, size);
#else
        (void)values;
        (void)size;
#endif
    }
    double dot(const Grid& a, const Grid& b) const
    {
        double value = 0.0;
        for (int i = 0; i < points_; ++i) { value += a[i] * b[i]; }
        return value;
    }
    void add(Grid& a, double factor, const Grid& b) const
    {
        for (int i = 0; i < points_; ++i) { a[i] += factor * b[i]; }
    }
    Grid project(const Grid& vector) const
    {
        const int size = rank() + 1;
        Grid results(size);
        for (int j = 0; j < rank(); ++j) { results[j] = dot(vector, columns_[j].v); }
        results.back() = dot(vector, vector);
        global_sum(results.data(), size);
        return results;
    }
    void append(Column& next)
    {
        // Two-pass classical Gram-Schmidt. Transform the response columns in
        // lockstep, and reject dependent or noncontractive directions.
        double before = 0.0;
        for (int pass = 0; pass < 2; ++pass)
        {
            const Grid weights = project(next.v);
            if (pass == 0) { before = weights.back(); }
            for (int j = 0; j < rank(); ++j)
            {
                add(next.v, -weights[j], columns_[j].v);
                add(next.w, -weights[j], columns_[j].w);
            }
        }
        double norms[2] = {dot(next.v, next.v), dot(next.w, next.w)};
        global_sum(norms, 2);
        if (!(norms[0] > std::numeric_limits<double>::epsilon() * before && norms[1] < norms[0]))
        {
            return;
        }
        const double scale = 1.0 / std::sqrt(norms[0]);
        for (int i = 0; i < points_; ++i)
        {
            next.v[i] *= scale;
            next.w[i] *= scale;
        }
        if (rank() == depth_) { columns_.erase(columns_.begin()); }
        columns_.push_back(std::move(next));
    }

    int last_step_ = -1;
    int points_ = 0;
    int depth_ = 0;
    bool first_ = true;
    double uncovered_ = 1.0;
    std::vector<unsigned char> channels_;
    Grid previous_r_;
    Grid previous_y_;
    std::vector<Column> columns_;
};
} // namespace module_rt
#endif
