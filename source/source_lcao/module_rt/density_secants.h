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
        if (spectral)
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

  private:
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
    Grid previous_r_;
    Grid previous_y_;
    std::vector<Column> columns_;
};
} // namespace module_rt
#endif
