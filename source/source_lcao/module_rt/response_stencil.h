#ifndef MODULE_RT_RESPONSE_STENCIL_H
#define MODULE_RT_RESPONSE_STENCIL_H

#include "source_base/parallel_reduce.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace module_rt
{
// Six periodic neighbors at a fixed mesh offset. Real-space FFT ownership
// is by z plane. Only the outer bands of each slab are exchanged.
class ResponseStencil
{
    using Grid = std::vector<double>;

  public:
    template<class Layout>
    bool configure(const Layout& pw, int points, int gap)
    {
        active_ = false;
        int invalid = gap < 1 || pw.nx <= 2 * gap || pw.ny <= 2 * gap || pw.nz <= 2 * gap
            || pw.nplane < gap || pw.nx * pw.ny * pw.nplane != points;
#ifdef __MPI
        Parallel_Reduce::reduce_all(invalid);
#endif
        if (invalid) { return false; }
        nx_ = pw.nx;
        ny_ = pw.ny;
        z_ = pw.nplane;
        gap_ = gap;
        previous_ = 0;
        next_ = 0;
#ifdef __MPI
        comm_ = pw.pool_world;
        const std::vector<int> local{pw.startz_current, z_};
        const auto owners = Parallel_Reduce::allgather_comm(local, comm_);
        int start = 0;
        const int ranks = static_cast<int>(owners.size()) / 2;
        for (int r = 0; r < ranks; ++r)
        {
            if (owners[2*r] != start) { return false; }
            start += owners[2*r+1];
        }
        if (start != pw.nz) { return false; }
        previous_ = (pw.poolrank + ranks - 1) % ranks;
        next_ = (pw.poolrank + 1) % ranks;
#endif
        active_ = true;
        return true;
    }
    bool enabled() const { return active_; }
    void clear() { active_ = false; }

    void average(const Grid& input, Grid& result)
    {
        const int xy = nx_ * ny_;
        const int count = xy * gap_;
        result.resize(input.size());
        const auto faces = exchange(input);
        const double* low = faces.data() + (2 * previous_ + 1) * count;
        const double* high = faces.data() + 2 * next_ * count;
#pragma omp parallel for schedule(static)
        for (int line = 0; line < xy; ++line)
        {
            const int x = line / ny_;
            const int y = line % ny_;
            const int xp = ((x + gap_) % nx_ * ny_ + y) * z_;
            const int xm = ((x - gap_ + nx_) % nx_ * ny_ + y) * z_;
            const int yp = (x * ny_ + (y + gap_) % ny_) * z_;
            const int ym = (x * ny_ + (y - gap_ + ny_) % ny_) * z_;
            const double* row = input.data() + line * z_;
            for (int i = 0; i < z_; ++i)
            {
                const double above = i + gap_ < z_ ? row[i+gap_] : high[line*gap_ + i + gap_ - z_];
                const double below = i >= gap_ ? row[i-gap_] : low[line*gap_ + i];
                result[line*z_ + i] = (input[xp+i] + input[xm+i] + input[yp+i] + input[ym+i]
                                       + above + below) / 6.0;
            }
        }
    }

    // Fractional derivatives of the reference charge. Use the same
    // periodic neighbors and halo width as the smoother.
    void reference_gradient(const Grid& rho, int nz, Grid* gradient)
    {
        const int count = nx_*ny_*gap_;
        const auto faces = exchange(rho);
        const double* low = faces.data() + (2*previous_+1)*count;
        const double* high = faces.data() + 2*next_*count;
        for (int k = 0; k < 3; ++k) { gradient[k].resize(rho.size()); }
        const double scale = 0.5/gap_;
#pragma omp parallel for schedule(static)
        for (int line = 0; line < nx_*ny_; ++line)
        {
            const int x = line/ny_;
            const int y = line%ny_;
            const int xp = ((x+gap_)%nx_*ny_+y)*z_;
            const int xm = ((x+nx_-gap_)%nx_*ny_+y)*z_;
            const int yp = (x*ny_+(y+gap_)%ny_)*z_;
            const int ym = (x*ny_+(y+ny_-gap_)%ny_)*z_;
            for (int i = 0; i < z_; ++i)
            {
                const int t = line*z_+i;
                const double upper = i+gap_ < z_ ? rho[t+gap_] : high[line*gap_+i+gap_-z_];
                const double lower = i >= gap_ ? rho[t-gap_] : low[line*gap_+i];
                gradient[0][t] = (rho[xp+i]-rho[xm+i])*scale*nx_;
                gradient[1][t] = (rho[yp+i]-rho[ym+i])*scale*ny_;
                gradient[2][t] = (upper-lower)*scale*nz;
            }
        }
    }

    // Normalized tent on each axis, including every intervening point.
    // Apply x and y before the only exchange, so edges and corners of
    // each z slab already include the transverse weights.
    void smooth(const Grid& input, Grid& result)
    {
        const int xy = nx_ * ny_;
        const int count = xy * gap_;
        result.resize(input.size());
        plane_.resize(input.size());
        const int center = gap_ + 1;
        const double scale = 1.0 / (center * center);
        for (int axis = 0; axis < 2; ++axis)
        {
            const double* src = axis == 0 ? input.data() : result.data();
            double* dst = axis == 0 ? result.data() : plane_.data();
            const int span = axis == 0 ? nx_ : ny_;
            const int width = axis == 0 ? ny_ * z_ : z_;
            const int lines = axis == 0 ? nx_ : xy;
#pragma omp parallel for schedule(static)
            for (int line = 0; line < lines; ++line)
            {
                const int row = line % span;
                const double* base = src + (line - row) * width;
                double* out = dst + line * width;
                for (int i = 0; i < width; ++i) { out[i] = center * src[line * width + i]; }
                for (int h = 1; h <= gap_; ++h)
                {
                    const double* plus = base + (row + h) % span * width;
                    const double* minus = base + (row - h + span) % span * width;
                    for (int i = 0; i < width; ++i) { out[i] += (center - h) * (plus[i] + minus[i]); }
                }
                for (int i = 0; i < width; ++i) { out[i] *= scale; }
            }
        }
        const auto faces = exchange(plane_);
        const double* low = faces.data() + (2 * previous_ + 1) * count;
        const double* high = faces.data() + 2 * next_ * count;
#pragma omp parallel for schedule(static)
        for (int line = 0; line < xy; ++line)
        {
            const double* row = plane_.data() + line * z_;
            double* out = result.data() + line * z_;
            for (int i = 0; i < z_; ++i) { out[i] = center * row[i]; }
            for (int h = 1; h <= gap_; ++h)
            {
                const double weight = center - h;
                for (int i = 0; i < h; ++i)
                {
                    out[i] += weight * low[line * gap_ + gap_ - h + i];
                    out[z_ - h + i] += weight * high[line * gap_ + i];
                }
                for (int i = h; i < z_; ++i) { out[i] += weight * row[i-h]; }
                for (int i = 0; i < z_-h; ++i) { out[i] += weight * row[i+h]; }
            }
            for (int i = 0; i < z_; ++i) { out[i] *= scale; }
        }
    }

    // Normal equations for w = a v + b A v + c A^2 v in one density band.
    // A singular feature set retains the old diagonal coefficient.
    static void solve(const double* m, double* out)
    {
        const double tolerance = std::numeric_limits<double>::epsilon() * std::max(m[0], std::max(m[3],m[5]));
        if (!(m[0] > tolerance)) { return; }
        const double f = m[1] / m[0];
        const double g = m[2] / m[0];
        const double p = m[3] - f * m[1];
        const double q = m[4] - f * m[2];
        const double t = m[7] - f * m[6];
        if (!(p > tolerance)) { return; }
        const double r = m[5] - g * m[2] - q * q / p;
        if (!(r > tolerance)) { return; }
        const double c = (m[8] - g * m[6] - q * t / p) / r;
        const double b = (t - q * c) / p;
        const double a = m[6] / m[0] - f*b - g*c;
        if (std::isfinite(a) && std::isfinite(b) && std::isfinite(c))
        {
            out[0] = a;
            out[1] = b;
            out[2] = c;
        }
    }

  private:
    Grid exchange(const Grid& input)
    {
        const int xy = nx_ * ny_;
        const int count = xy * gap_;
        edge_.resize(2 * count);
#pragma omp parallel for schedule(static)
        for (int line = 0; line < xy; ++line)
        {
            const auto* row = input.data() + line * z_;
            std::copy_n(row, gap_, edge_.data() + line * gap_);
            std::copy_n(row + z_ - gap_, gap_, edge_.data() + count + line * gap_);
        }
#ifdef __MPI
        return Parallel_Reduce::allgather_comm(edge_, comm_);
#else
        return edge_;
#endif
    }

    Grid plane_;
    bool active_ = false;
    int nx_ = 0;
    int ny_ = 0;
    int z_ = 0;
    int gap_ = 0;
    int previous_ = 0;
    int next_ = 0;
    Grid edge_;
#ifdef __MPI
    MPI_Comm comm_ = MPI_COMM_NULL;
#endif
};
}
#endif
