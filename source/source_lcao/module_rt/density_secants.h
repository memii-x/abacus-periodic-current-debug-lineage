#ifndef MODULE_RT_DENSITY_SECANTS_H
#define MODULE_RT_DENSITY_SECANTS_H

#include "source_base/parallel_reduce.h"
#include "response_stencil.h"
#include "response_field.h"
#include <memory>
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace module_rt
{
// One accepted step of scheduling statistics, independent of the SCF fit.
// Index i stores the residual and cost of iteration i+1. This is never
// consulted by the convergence check or by a checkpoint reader.
struct ScfCheckHistory
{
    int step = -1;
    double residual[4] = {};
    double trial_seconds[4] = {};
    double full_seconds = 0.0;

    void record(int iter, double d, bool proposal, double seconds)
    {
        if (iter > 0 && iter <= 4)
        {
            residual[iter-1] = d;
            if (proposal) { trial_seconds[iter-1] = seconds; }
        }
        if (!proposal && iter > 1) { full_seconds = seconds; }
    }

    // Decide after iteration i, before building H for i+1. A missed
    // estimate costs an earlier full iteration, never a relaxed check.
    // The current sample is speculative until every rank has voted.
    bool check_next(int i, double d, double threshold, const ScfCheckHistory* prior, bool price) const
    {
        if (i < 1 || i >= 4 || !(threshold > 0.0)) { return false; }
        if (!(d > threshold)) { return false; }
        const bool adjacent = prior && prior->step >= 0 && prior->step + 1 == step;
        double factor = 1.0;
        if (adjacent && prior->residual[i-1] > 0 && prior->residual[i] > 0)
        {
            factor = prior->residual[i] / prior->residual[i-1];
        }
        else if (i > 1 && residual[i-2] > 0)
        {
            factor = d / residual[i-2];
        }
        double margin = 1.0;
        if (price && adjacent && prior->full_seconds > 0.0)
        {
            // At most one extra factor of two when the trial itself
            // costs as much as the full map. No timing enters the fit.
            margin += std::min(1.0, prior->trial_seconds[i] / prior->full_seconds);
        }
        return factor > 0.0 && factor < 1.0 && d * factor < threshold * margin;
    }
};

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
        // Per-column density-bin moments. New steps start with an empty basis.
        Grid moments;
        Grid cross;
    };

  public:
    enum class GridMap { Full, Sampled };

    // A sampled increment starts at the full anchor. The return to a
    // fresh full map can include quadrature error unrelated to the input.
    bool rebases(GridMap current) const
    {
        return previous_map_ == GridMap::Sampled && current == GridMap::Full;
    }

    void begin(int step, int points, int depth, bool fixed)
    {
        if (!fixed || step != last_step_ + 1 || points != points_ || depth != depth_)
        {
            columns_.clear();
        }
        recycled_.clear();
        stencil_.clear();
        weighted_ = false;
        field_.reset();
        reuse_ = false;
        ready_ = false;
        recovered_ = 0;
        points_ = points;
        depth_ = depth;
        last_step_ = step;
        first_ = true;
        previous_map_ = GridMap::Full;
        uncovered_ = 1.0;
    }

    ScfCheckHistory checks;
    void reuse_field() { reuse_ = true; }
    int field_recoveries() const { return recovered_; }
    int rank() const { return static_cast<int>(columns_.size()); }
    double uncovered() const { return uncovered_; }
    int recycled_rank() const { return static_cast<int>(recycled_.size()); }

    // Move out only the measured pairs from THIS step. No older pairs, raw
    // iterates, charge ranges or inter-step differences enter the next fit.
    void publish(DensitySecants& saved, unsigned long long version, std::vector<int> layout)
    {
        saved.begin(last_step_, points_, depth_, false);
        saved.columns_ = std::move(columns_);
        saved.version_ = version;
        saved.layout_ = std::move(layout);
    }

    void recycle(DensitySecants* saved, unsigned long long version, const std::vector<int>& layout)
    {
        int available = saved && first_ && columns_.empty() && saved->last_step_ == last_step_ - 1
            && saved->version_ == version && version != 0 && saved->layout_ == layout
            && saved->points_ == points_ && saved->depth_ == depth_ ? saved->rank() : 0;
#ifdef __MPI
        int largest = available;
        Parallel_Reduce::reduce_min(available);
        Parallel_Reduce::reduce_max(largest);
        if (available != largest) { return; }
#endif
        if (available > 0) { recycled_ = std::move(saved->columns_); }
    }

    // x is exactly rho_save as seen by cal_drho. y is its full trial F(x).
    // Reconstruct only a suggestion for the NEXT input, never a test residual.
    void observe(const double* x, const double* y, bool propose, Grid& delta, bool spectral)
    {
        observe_impl(x, y, propose, delta, spectral, false);
    }

    // One residual vector and one least-squares fit for all spin components.
    // Independent fits would miss their common Hartree response. Neither
    // the original mixer nor the stopping criterion sees packed storage.
    void observe_spin(const double* const* x, const double* const* y, int components, bool propose, Grid& delta)
    {
        if ((components != 2 && components != 4) || points_ % components)
        {
            delta.clear();
            return;
        }
        const int n = points_ / components;
        Grid input(points_);
        Grid output(points_);
        for (int s = 0; s < components; ++s)
        {
            std::copy_n(x[s], n, input.data() + s * n);
            std::copy_n(y[s], n, output.data() + s * n);
        }
        observe_impl(input.data(), output.data(), propose, delta, true, false);
        if (delta.empty()) { return; }

        // Collinear fixed occupations conserve both spin populations. With
        // SOC, only the charge row is conserved. Do not remove a physical
        // change of the integrated magnetization, or normalize each MPI slab.
        const int populations = components == 2 ? 2 : 1;
        double sums[4] = {};
        for (int i = 0; i < populations * n; ++i)
        {
            const int s = i < n ? 0 : 1;
            sums[s] += output[i];
            sums[2 + s] += delta[i];
        }
        global_sum(sums, 4);
        for (int s = 0; s < populations; ++s)
        {
            if (!(sums[s] > 0.0) || !std::isfinite(sums[s]))
            {
                delta.clear();
                return;
            }
            const double ratio = sums[2 + s] / sums[s];
            for (int i = 0; i < n; ++i) { delta[s * n + i] -= ratio * y[s][i]; }
        }
        double norms[] = {dot(delta, delta), dot(previous_r_, previous_r_)};
        global_sum(norms, 2);
        if (!(norms[0] < norms[1])) { delta.clear(); }
    }

    // This independent sequence is only for the next step. A skipped
    // trial must not become either endpoint of a published direction.
    void record_full(const double* x, const double* y)
    {
        Grid unused;
        observe_impl(x, y, false, unused, false, false);
    }

    void observe_channels(const double* x, const double* y, bool propose, Grid& delta)
    {
        observe_channels(x, y, propose, delta, GridMap::Full);
    }

    void observe_channels(const double* x, const double* y, bool propose, Grid& delta, GridMap current)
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
        const bool same_map = !rebases(current);
        observe_impl(x, y, propose, delta, true, true, same_map);
        previous_map_ = current;
    }

    template<class Layout>
    bool use_stencil(const Layout& layout, int gap)
    {
        return stencil_.configure(layout, points_, gap);
    }

    template<class Layout>
    bool use_weighted_stencil(const Layout& layout)
    {
        weighted_ = stencil_.configure(layout, points_, 4);
        return weighted_;
    }

    template<class Layout>
    bool enable_field(const Layout& layout)
    {
        if (!weighted_) { return false; }
        std::unique_ptr<ResponseField> field(new ResponseField);
        if (!field->init(layout)) { return false; }
        nz_ = layout.nz;
        field_ = std::move(field);
        return true;
    }

    // Mobile scalar steps only. Fit the same density-bin response in blocks
    // and optionally apply its transpose on unmeasured directions.
    void observe_blocks(const double* x, const double* y, bool propose, Grid& delta, bool reciprocal)
    {
        observe_blocks(x, y, propose, delta, reciprocal, GridMap::Full);
    }

    // A change of integration rule can contribute more to the difference
    // than a change of input. Rebase the vector pair without fitting this
    // jump. Keep the previously learned directions for the next proposal.
    void observe_blocks(const double* x, const double* y, bool propose, Grid& delta, bool reciprocal,
                        GridMap current)
    {
        delta.clear();
        uncovered_ = 1.0;
        if (depth_ <= 0 || !propose) { return; }
        const bool same_map = !rebases(current);
        previous_map_ = current;
        if (stencil_.enabled()) { reciprocal = false; }
        if (first_)
        {
            columns_.clear();
            channels_.resize(points_);
            previous_r_.resize(points_);
            previous_y_.resize(points_);
            if (weighted_) { amplitude_.resize(points_); }
#pragma omp parallel for schedule(static)
            for (int i = 0; i < points_; ++i)
            {
                if (weighted_) { amplitude_[i] = std::sqrt(std::max(0.0, y[i])); }
                int exponent = -digits;
                if (y[i] > 0.0 && std::isfinite(y[i])) { std::frexp(y[i], &exponent); }
                channels_[i] = std::max(0, std::min(groups - 1, exponent + digits));
                previous_r_[i] = y[i] - x[i];
                previous_y_[i] = y[i];
            }
            if (field_)
            {
                Grid rho(points_);
                for (int i = 0; i < points_; ++i) { rho[i] = std::max(0.0,y[i]); }
                stencil_.reference_gradient(rho, nz_, gradient_);
            }
            first_ = false;
            return;
        }

        Column fresh;
        fresh.v.resize(points_);
        fresh.w.resize(points_);
#pragma omp parallel for schedule(static)
        for (int i = 0; i < points_; ++i)
        {
            const double r = y[i] - x[i];
            fresh.v[i] = previous_r_[i] - r;
            fresh.w[i] = y[i] - previous_y_[i];
            previous_r_[i] = r;
            previous_y_[i] = y[i];
        }
        const int old_rank = rank();
        const double length_v = same_map ? append_blocks(fresh) : 0.0;
        if (!rank()) { return; }
        const auto weights = project_blocks(previous_r_);
        const double norm = weights.back();
        const bool cached = ready_;
        ready_ = false;
        if (!(norm > 0.0 && std::isfinite(norm)))
        {
            if (field_ && length_v > 0.0) { learn_field(columns_.back(), 0.0); }
            return;
        }
        double missing = norm;
        for (int j = 0; j < rank(); ++j) { missing -= weights[j] * weights[j]; }

        // Apply W a and r - V a together. Bin moments of a normalized
        // column are constant until that column leaves the basis.
        Grid stats(2 * groups + 1, 0.0);
        for (const auto& column : columns_)
        {
            for (int b = 0; b < 2 * groups; ++b) { stats[b] += column.moments[b]; }
        }
        stats.back() = columns_.back().moments.back();
        global_sum(stats.data(), stats.size());
        const double scalar = stats.back();
        const double floor = std::numeric_limits<double>::epsilon() * rank();
        for (int b = 0; b < groups; ++b)
        {
            const double vv = stats[b];
            const double vw = stats[groups + b];
            stats[b] = vv > floor && std::abs(vw) < vv ? vw / vv : scalar;
        }
        if (stencil_.enabled()) { remainder_.resize(points_); }
        delta.resize(points_);
        const int width = reciprocal ? rank() + 2 : 2;
        Grid parts(blocks() * width, 0.0);
#pragma omp parallel for schedule(static)
        for (int k = 0; k < blocks(); ++k)
        {
            const int begin = k * chunk;
            const int end = std::min(points_, begin + chunk);
            double* sums = parts.data() + k * width;
            double u[chunk];
            std::copy(previous_r_.begin() + begin, previous_r_.begin() + end, u);
            for (int j = 0; j < rank(); ++j)
            {
                const auto& col = columns_[j];
                const double a = weights[j];
                for (int i = begin; i < end; ++i)
                {
                    u[i-begin] -= a * col.v[i];
                    delta[i] += a * col.w[i];
                }
            }
            for (int i = begin; i < end; ++i)
            {
                const double scale = stats[channels_[i]];
                const double v = u[i-begin];
                if (stencil_.enabled()) { remainder_[i] = v; }
                else
                {
                    sums[0] += (scale - scalar) * v;
                    delta[i] += scale * v;
                }
                sums[1] += previous_y_[i];
            }
            // B = W V^T + D(I - VV^T). Add V(W-DV)^T u only on
            // the orthogonal complement. This is a predictor, not a
            // symmetry assumption imposed on the Hamiltonian or density.
            if (reciprocal)
            {
                for (int j = 0; j < rank(); ++j)
                {
                    const auto& col = columns_[j];
                    double dot = 0.0;
                    for (int i = begin; i < end; ++i)
                    {
                        dot += u[i-begin] * (col.w[i] - stats[channels_[i]] * col.v[i]);
                    }
                    sums[j+2] = dot;
                }
            }
        }
        if (field_)
        {
            // With the previous basis retained, the two projected residuals
            // satisfy u_old - u_new = (length_v + v^T r_new) v. All four
            // feature maps are linear at fixed first-iteration density.
            const double c = length_v + weights[rank()-1];
            const bool recover = cached && rank() == old_rank+1
                && std::abs(c) > 1.e-3*(length_v + std::sqrt(norm));
            if (recover)
            {
                saved_[0].swap(near_);
                saved_[1].swap(twice_);
                saved_[2].swap(direction_);
                saved_[3].swap(filtered_);
                field_features(remainder_);
                learn_field(columns_.back(), 1.0/c);
                ++recovered_;
            }
            else
            {
                if (length_v > 0.0) { learn_field(columns_.back(), 0.0); }
                field_features(remainder_);
            }
            ready_ = reuse_;
        }
        if (stencil_.enabled()) { apply_stencil(stats, scalar, delta, parts); }
        const Grid factors = merge_blocks(parts, width);
        if (!(factors[1] > 0.0 && std::isfinite(factors[0]))) { delta.clear(); return; }
        const double shift = factors[0] / factors[1];
        Grid changes(blocks(), 0.0);
#pragma omp parallel for schedule(static)
        for (int k = 0; k < blocks(); ++k)
        {
            const int begin = k * chunk;
            const int end = std::min(points_, begin + chunk);
            if (reciprocal)
            {
                for (int j = 0; j < rank(); ++j)
                {
                    const double scale = factors[j+2];
                    const auto& col = columns_[j];
                    for (int i = begin; i < end; ++i) { delta[i] += scale * col.v[i]; }
                }
            }
            double square = 0.0;
            for (int i = begin; i < end; ++i)
            {
                delta[i] -= shift * previous_y_[i];
                square += delta[i] * delta[i];
            }
            changes[k] = square;
        }
        const auto length = merge_blocks(changes, 1);
        if (!(length[0] < norm)) { delta.clear(); return; }
        uncovered_ = std::sqrt(std::max(0.0, missing / norm));
    }

  private:
    static constexpr int chunk = 2048;
    int blocks() const { return (points_ + chunk - 1) / chunk; }

    // Fold partial sums in grid order, independently of the OpenMP team.
    Grid merge_blocks(const Grid& parts, int width) const
    {
        Grid sum(width, 0.0);
        for (int k = 0; k < blocks(); ++k)
        {
            for (int i = 0; i < width; ++i) { sum[i] += parts[k * width + i]; }
        }
        global_sum(sum.data(), width);
        return sum;
    }

    Grid project_blocks(const Grid& data) const
    {
        const int width = rank() + 1;
        Grid partial(blocks() * width, 0.0);
#pragma omp parallel for schedule(static)
        for (int k = 0; k < blocks(); ++k)
        {
            const int begin = k * chunk;
            const int end = std::min(points_, begin + chunk);
            for (int j = 0; j < width; ++j)
            {
                const auto& v = j == rank() ? data : columns_[j].v;
                double sum = 0.0;
                for (int i = begin; i < end; ++i) { sum += v[i] * data[i]; }
                partial[k * width + j] = sum;
            }
        }
        return merge_blocks(partial, width);
    }

    // The three original weighted features, one additional density
    // weight, and the field projected onto grad rho before/after smoothing.
    static constexpr int features = 6;
    static constexpr int moments = 27;

    void field_features(const Grid& v)
    {
        stencil_.smooth(v, near_);
        stencil_.smooth(near_, twice_);
        field_->contract(near_, gradient_, direction_);
        stencil_.smooth(direction_, filtered_);
    }

    void learn_field(Column& col, double inverse)
    {
        if (!inverse) { field_features(col.v); }
        Grid partial(blocks()*moments, 0.0);
#pragma omp parallel for schedule(static)
        for (int k = 0; k < blocks(); ++k)
        {
            const int end = std::min(points_, (k+1)*chunk);
            double* data = partial.data()+k*moments;
            for (int i = k*chunk; i < end; ++i)
            {
                const double s = amplitude_[i];
                const double a = inverse ? (saved_[0][i]-near_[i])*inverse : near_[i];
                const double b = inverse ? (saved_[1][i]-twice_[i])*inverse : twice_[i];
                const double d = inverse ? (saved_[2][i]-direction_[i])*inverse : direction_[i];
                const double f = inverse ? (saved_[3][i]-filtered_[i])*inverse : filtered_[i];
                const double t[] = {a,s*a,s*b,s*s*a,d,f};
                int pos = 0;
                for (int r = 0; r < features; ++r)
                {
                    for (int j = 0; j <= r; ++j) { data[pos++] += t[r]*t[j]; }
                    data[pos++] += t[r]*col.w[i];
                }
            }
        }
        col.cross = merge_blocks(partial, moments);
    }

    void apply_field(double scalar, Grid& delta, Grid& parts)
    {
        double m[features][features+1] = {};
        for (const auto& col : columns_)
        {
            int pos = 0;
            for (int i = 0; i < features; ++i)
            {
                for (int j = 0; j <= i; ++j) { m[i][j] += col.cross[pos++]; }
                m[i][features] += col.cross[pos++];
            }
        }
        double trace = 0.0;
        for (int i = 0; i < features; ++i) { trace += m[i][i]; }
        // Cholesky of the regularized normal equations.
        double b[features] = {};
        for (int i = 0; i < features; ++i)
        {
            m[i][i] += 1.e-8*trace;
            for (int j = 0; j < i; ++j)
            {
                for (int h = 0; h < j; ++h) { m[i][j] -= m[i][h]*m[j][h]; }
                m[i][j] /= m[j][j];
                m[i][i] -= m[i][j]*m[i][j];
                m[i][features] -= m[i][j]*b[j];
            }
            if (!(m[i][i] > 0.0)) { return; }
            m[i][i] = std::sqrt(m[i][i]);
            b[i] = m[i][features]/m[i][i];
        }
        for (int i = features-1; i >= 0; --i)
        {
            for (int j = i+1; j < features; ++j) { b[i] -= m[j][i]*b[j]; }
            b[i] /= m[i][i];
        }
#pragma omp parallel for schedule(static)
        for (int k = 0; k < blocks(); ++k)
        {
            const int end = std::min(points_, (k+1)*chunk);
            double sum = 0.0;
            for (int i = k*chunk; i < end; ++i)
            {
                const double s = amplitude_[i];
                const double h = (b[0]+s*(b[1]+s*b[3]))*near_[i] + b[2]*s*twice_[i]
                                 + b[4]*direction_[i] + b[5]*filtered_[i];
                delta[i] += h;
                sum += h-scalar*remainder_[i];
            }
            parts[2*k] = sum;
        }
    }

    // Learn a single smooth map on the orthogonal complement. The three
    // features are A v, sqrt(rho) A v and sqrt(rho) A^2 v. Freeze rho
    // at this step's first output, including during proposal iterations.
    void learn_weighted(Column& col)
    {
        stencil_.smooth(col.v, near_);
        stencil_.smooth(near_, twice_);
        Grid partial(9 * blocks(), 0.0);
#pragma omp parallel for schedule(static)
        for (int k = 0; k < blocks(); ++k)
        {
            const int end = std::min(points_, (k+1) * chunk);
            double* m = partial.data() + 9*k;
            for (int i = k*chunk; i < end; ++i)
            {
                const double a = near_[i];
                const double b = amplitude_[i] * a;
                const double c = amplitude_[i] * twice_[i];
                m[0] += a*a;
                m[1] += a*b;
                m[2] += a*c;
                m[3] += b*b;
                m[4] += b*c;
                m[5] += c*c;
                m[6] += a*col.w[i];
                m[7] += b*col.w[i];
                m[8] += c*col.w[i];
            }
        }
        col.cross = merge_blocks(partial, 9);
    }

    void apply_weighted(double scalar, Grid& delta, Grid& parts)
    {
        double m[9] = {};
        for (const auto& col : columns_)
        {
            for (int j = 0; j < 9; ++j) { m[j] += col.cross[j]; }
        }
        const double ridge = 1.e-8 * (m[0] + m[3] + m[5]);
        m[0] += ridge;
        m[3] += ridge;
        m[5] += ridge;
        double beta[3] = {};
        ResponseStencil::solve(m, beta);
        stencil_.smooth(remainder_, near_);
        stencil_.smooth(near_, twice_);
#pragma omp parallel for schedule(static)
        for (int k = 0; k < blocks(); ++k)
        {
            const int end = std::min(points_, (k+1) * chunk);
            double sum = 0.0;
            for (int i = k*chunk; i < end; ++i)
            {
                const double value = beta[0]*near_[i] + amplitude_[i]*(beta[1]*near_[i] + beta[2]*twice_[i]);
                delta[i] += value;
                sum += value - scalar*remainder_[i];
            }
            parts[2*k] = sum;
        }
    }

    void learn_stencil(Column& col)
    {
        if (weighted_) { learn_weighted(col); return; }
        stencil_.average(col.v, near_);
        stencil_.average(near_, twice_);
        const int width = 9 * groups;
        Grid partial(width * blocks(), 0.0);
#pragma omp parallel for schedule(static)
        for (int k = 0; k < blocks(); ++k)
        {
            const int begin = k * chunk;
            const int end = std::min(points_, begin + chunk);
            for (int i = begin; i < end; ++i)
            {
                double* s = partial.data() + k * width + 9 * channels_[i];
                const double a = col.v[i];
                const double b = near_[i];
                const double c = twice_[i];
                s[0] += a*a;
                s[1] += a*b;
                s[2] += a*c;
                s[3] += b*b;
                s[4] += b*c;
                s[5] += c*c;
                s[6] += a*col.w[i];
                s[7] += b*col.w[i];
                s[8] += c*col.w[i];
            }
        }
        col.cross = merge_blocks(partial, width);
    }

    void apply_stencil(const Grid& diagonal, double scalar, Grid& delta, Grid& parts)
    {
        if (field_) { apply_field(scalar, delta, parts); return; }
        if (weighted_) { apply_weighted(scalar, delta, parts); return; }
        Grid total(9 * groups, 0.0);
        for (const auto& col : columns_)
        {
            for (int k = 0; k < 9 * groups; ++k) { total[k] += col.cross[k]; }
        }
        Grid beta(3 * groups, 0.0);
        for (int j = 0; j < groups; ++j)
        {
            beta[3*j] = diagonal[j];
            ResponseStencil::solve(total.data() + 9*j, beta.data() + 3*j);
        }
        stencil_.average(remainder_, near_);
        stencil_.average(near_, twice_);
#pragma omp parallel for schedule(static)
        for (int k = 0; k < blocks(); ++k)
        {
            const int begin = k * chunk;
            const int end = std::min(points_, begin + chunk);
            double sum = 0.0;
            for (int i = begin; i < end; ++i)
            {
                const double* coeff = beta.data() + 3 * channels_[i];
                const double value = coeff[0]*remainder_[i] + coeff[1]*near_[i] + coeff[2]*twice_[i];
                delta[i] += value;
                sum += value - scalar*remainder_[i];
            }
            parts[2*k] = sum;
        }
    }

    double append_blocks(Column& next)
    {
        double before = 0.0;
        Grid partial(blocks() * 2);
        for (int pass = 0; pass < 2; ++pass)
        {
            const auto weights = project_blocks(next.v);
            if (pass == 0) { before = weights.back(); }
#pragma omp parallel for schedule(static)
            for (int k = 0; k < blocks(); ++k)
            {
                const int begin = k * chunk;
                const int end = std::min(points_, begin + chunk);
                for (int j = 0; j < rank(); ++j)
                {
                    const auto& col = columns_[j];
                    const double a = weights[j];
                    for (int i = begin; i < end; ++i)
                    {
                        next.v[i] -= a * col.v[i];
                        next.w[i] -= a * col.w[i];
                    }
                }
                if (pass == 1)
                {
                    double v2 = 0.0;
                    double w2 = 0.0;
                    for (int i = begin; i < end; ++i)
                    {
                        v2 += next.v[i] * next.v[i];
                        w2 += next.w[i] * next.w[i];
                    }
                    partial[2*k] = v2;
                    partial[2*k+1] = w2;
                }
            }
        }
        const auto norms = merge_blocks(partial, 2);
        if (!(norms[0] > std::numeric_limits<double>::epsilon() * before && norms[1] < norms[0])) { return 0.0; }
        const double scale = 1.0 / std::sqrt(norms[0]);
        const int width = 2 * groups + 1;
        Grid parts(blocks() * width, 0.0);
#pragma omp parallel for schedule(static)
        for (int k = 0; k < blocks(); ++k)
        {
            const int begin = k * chunk;
            const int end = std::min(points_, begin + chunk);
            double* local = parts.data() + k * width;
            for (int i = begin; i < end; ++i)
            {
                next.v[i] *= scale;
                next.w[i] *= scale;
                const double v = next.v[i];
                const double w = next.w[i];
                const int b = channels_[i];
                local[b] += v * v;
                local[groups + b] += v * w;
                local[2 * groups] += v * w;
            }
        }
        next.moments.assign(width, 0.0);
        for (int k = 0; k < blocks(); ++k)
        {
            for (int j = 0; j < width; ++j) { next.moments[j] += parts[k * width + j]; }
        }
        if (stencil_.enabled() && !field_) { learn_stencil(next); }
        if (rank() == depth_) { columns_.erase(columns_.begin()); }
        columns_.push_back(std::move(next));
        return std::sqrt(norms[0]);
    }

    bool reuse_ = false;
    bool ready_ = false;
    int recovered_ = 0;
    Grid saved_[4];
    std::unique_ptr<ResponseField> field_;
    int nz_ = 0;
    Grid gradient_[3];
    Grid direction_;
    Grid filtered_;
    bool weighted_ = false;
    Grid amplitude_;
    ResponseStencil stencil_;
    Grid near_;
    Grid twice_;
    Grid remainder_;
    static constexpr int digits = std::numeric_limits<double>::digits;
    static constexpr int groups = 2 * digits + 1;

    void observe_impl(const double* x, const double* y, bool propose, Grid& delta, bool spectral, bool channels,
                      bool same_map = true)
    {
        delta.clear();
        uncovered_ = 1.0;
        if (depth_ <= 0) { return; }
        Grid r(points_);
        for (int i = 0; i < points_; ++i) { r[i] = y[i] - x[i]; }
        if (!first_ && same_map)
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
        if (!propose || (columns_.empty() && recycled_.empty())) { return; }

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
        // The new secants have priority. Apply the previous inverse fit
        // only to u = r - Va, then model u - V_old b with the local fit.
        // The old directions need not be orthogonal to the new ones.
        Grid shifted;
        if (!recycled_.empty())
        {
            shifted = previous_r_;
            for (int j = 0; j < rank(); ++j) { add(shifted, -coefficients[j], columns_[j].v); }
            Grid b(recycled_rank());
            for (int j = 0; j < recycled_rank(); ++j) { b[j] = dot(shifted, recycled_[j].v); }
            global_sum(b.data(), recycled_rank());
            shifted = previous_r_;
            for (int j = 0; j < recycled_rank(); ++j)
            {
                add(delta, b[j], recycled_[j].w);
                add(shifted, -b[j], recycled_[j].v);
                missing -= b[j] * b[j];
            }
        }
        const auto& rhs = recycled_.empty() ? previous_r_ : shifted;
        if (channels && !columns_.empty())
        {
            correct_channels(coefficients, delta, rhs);
        }
        else if (spectral && !columns_.empty())
        {
            // On the orthogonal complement only, estimate the inverse
            // response from the most recent measured unit direction.
            const auto& last = columns_.back();
            double scale = dot(last.v, last.w);
            global_sum(&scale, 1);
            add(delta, scale, rhs);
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
    void correct_channels(const Grid& coefficients, Grid& delta, const Grid& rhs) const
    {
        Grid u = rhs;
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
    GridMap previous_map_ = GridMap::Full;
    double uncovered_ = 1.0;
    std::vector<unsigned char> channels_;
    Grid previous_r_;
    Grid previous_y_;
    std::vector<Column> columns_;
    std::vector<Column> recycled_;
    std::vector<int> layout_;
    unsigned long long version_ = 0;
};
} // namespace module_rt
#endif
