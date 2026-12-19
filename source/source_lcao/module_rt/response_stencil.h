#ifndef MODULE_RT_RESPONSE_STENCIL_H
#define MODULE_RT_RESPONSE_STENCIL_H

#include "source_base/parallel_reduce.h"
#ifdef __MPI
#include "source_base/module_parallel/para_mpi_func.h"
#include <complex>
#endif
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
        const int limit = std::numeric_limits<int>::max();
        int invalid = gap < 1 || gap > limit / 2 || pw.nx <= 2 * gap || pw.ny <= 2 * gap || pw.nz <= 2 * gap
            || pw.nplane < 0 || pw.nplane > pw.nz || pw.nx > limit / pw.ny / (2 * gap)
            || 1LL * pw.nx * pw.ny * pw.nplane != points;
#ifdef __MPI
        Parallel_Reduce::reduce_all(invalid);
#else
        if (pw.nplane < gap) { return false; }
#endif
        if (invalid) { return false; }
        nx_ = pw.nx;
        ny_ = pw.ny;
        z_ = pw.nplane;
        gap_ = gap;
        low_face_ = 1;
        high_face_ = 0;
        thin_ = false;
#ifdef __MPI
        comm_ = pw.pool_world;
        const std::vector<int> local{pw.startz_current, z_, nx_, ny_, pw.nz, gap_, pw.poolrank};
        const auto owners = Parallel_Reduce::allgather_comm(local, comm_);
        const int width = static_cast<int>(local.size());
        const int ranks = static_cast<int>(owners.size()) / width;
        std::vector<int> starts(ranks + 1, 0);
        for (int r = 0; r < ranks; ++r)
        {
            const int* item = owners.data() + width * r;
            if (item[0] != starts[r] || item[1] > pw.nz - starts[r] || item[2] != nx_
                || item[3] != ny_ || item[4] != pw.nz || item[5] != gap_ || item[6] != r)
            {
                return false;
            }
            starts[r + 1] = starts[r] + item[1];
            thin_ = thin_ || item[1] < gap_;
        }
        if (starts.back() != pw.nz) { return false; }
        if (thin_)
        {
            low_face_ = 0;
            high_face_ = 1;
            first_z_ = pw.startz_current;
            total_z_ = pw.nz;
            if (!plan_faces(starts, pw.poolrank)) { return false; }
        }
        else
        {
            const int previous = (pw.poolrank + ranks - 1) % ranks;
            const int next = (pw.poolrank + 1) % ranks;
            low_face_ = 2 * previous + 1;
            high_face_ = 2 * next;
        }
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
        if (z_ == 0) { return; }
        const double* low = faces.data() + low_face_ * count;
        const double* high = faces.data() + high_face_ * count;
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
        for (int k = 0; k < 3; ++k) { gradient[k].resize(rho.size()); }
        if (z_ == 0) { return; }
        const double* low = faces.data() + low_face_*count;
        const double* high = faces.data() + high_face_*count;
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
        if (z_ == 0)
        {
            exchange(input);
            return;
        }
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
        const double* low = faces.data() + low_face_ * count;
        const double* high = faces.data() + high_face_ * count;
#pragma omp parallel for schedule(static)
        for (int line = 0; line < xy; ++line)
        {
            const double* row = plane_.data() + line * z_;
            double* out = result.data() + line * z_;
            for (int i = 0; i < z_; ++i) { out[i] = center * row[i]; }
            for (int h = 1; h <= gap_; ++h)
            {
                const double weight = center - h;
                if (thin_)
                {
                    // Both neighbors can be remote at once. Match the serial
                    // accumulation order, including the global upper wrap.
                    const int base = line * gap_;
                    for (int i = 0; i < z_; ++i)
                    {
                        const double a = i < h ? low[base + gap_ - h + i] : row[i - h];
                        const double b = i + h < z_ ? row[i + h] : high[base + i + h - z_];
                        const bool wrap = first_z_ + i >= total_z_ - h;
                        out[i] += weight * (wrap ? b : a);
                        out[i] += weight * (wrap ? a : b);
                    }
                    continue;
                }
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
#ifdef __MPI
    // Each complex transport element contains two real xy lines of one
    // z plane. Odd planes use a single padding value, never a type cast.
    struct Route
    {
        std::vector<int> planes;
        std::vector<int> counts;
        std::vector<int> offsets;
        std::vector<std::complex<double>> buffer;

        void reset(int ranks)
        {
            planes.clear();
            counts.assign(ranks, 0);
            offsets.resize(ranks);
        }

        void allocate(int stride)
        {
            int position = 0;
            for (std::size_t i = 0; i < counts.size(); ++i)
            {
                offsets[i] = position;
                counts[i] *= stride;
                position += counts[i];
            }
            const int capacity = std::max(1, position);
            buffer.resize(capacity);
        }
    };

    // Both peers enumerate the receiver's low then high face in ascending
    // order. With thin slabs one peer may contribute to both faces.
    bool plan_faces(const std::vector<int>& starts, int rank)
    {
        const int ranks = static_cast<int>(starts.size()) - 1;
        const int stride = (nx_ * ny_ + 1) / 2;
        send_.reset(ranks);
        receive_.reset(ranks);
        const auto plane = [&](int r, int slot)
        {
            const int edge = slot < gap_ ? starts[r] : starts[r + 1];
            const long long index = 1LL * edge + slot - gap_ + total_z_;
            return static_cast<int>(index % total_z_);
        };
        for (int peer = 0; peer < ranks; ++peer)
        {
            if (starts[peer] == starts[peer + 1]) { continue; }
            for (int slot = 0; z_ && slot < 2 * gap_; ++slot)
            {
                const int source = plane(peer, slot);
                if (source >= first_z_ && source < starts[rank + 1])
                {
                    send_.planes.push_back(source - first_z_);
                    ++send_.counts[peer];
                }
                const int needed = plane(rank, slot);
                if (needed >= starts[peer] && needed < starts[peer + 1])
                {
                    receive_.planes.push_back(slot);
                    ++receive_.counts[peer];
                }
            }
        }
        const std::size_t maximum = std::numeric_limits<int>::max() / stride;
        const std::size_t wanted = z_ ? 2 * gap_ : 0;
        int invalid = send_.planes.size() > maximum || receive_.planes.size() != wanted;
        Parallel_Reduce::reduce_comm_in_place(&invalid, 1, MPI_MAX, comm_);
        if (invalid) { return false; }
        send_.allocate(stride);
        receive_.allocate(stride);
        return true;
    }

    Grid exchange_faces(const Grid& input)
    {
        const int xy = nx_ * ny_;
        const int stride = (xy + 1) / 2;
        const int source_count = static_cast<int>(send_.planes.size());
#pragma omp parallel for schedule(static)
        for (int i = 0; i < stride; ++i)
        {
            for (int p = 0; p < source_count; ++p)
            {
                const int t = 2 * i * z_ + send_.planes[p];
                const double second = 2 * i + 1 < xy ? input[t + z_] : 0.;
                send_.buffer[p * stride + i] = std::complex<double>(input[t], second);
            }
        }
        const auto pool = Parallel::ParaWorld::make_mpi("rt_stencil", comm_);
        Parallel::alltoallv_complex(send_.buffer.data(), send_.counts.data(), send_.offsets.data(),
                                   receive_.buffer.data(), receive_.counts.data(), receive_.offsets.data(), pool);
        if (z_ == 0) { return {}; }
        Grid faces(2 * xy * gap_);
#pragma omp parallel for schedule(static)
        for (int i = 0; i < stride; ++i)
        {
            for (int p = 0; p < 2 * gap_; ++p)
            {
                const int slot = receive_.planes[p];
                const int at = ((slot / gap_) * xy + 2 * i) * gap_ + slot % gap_;
                const auto value = receive_.buffer[p * stride + i];
                faces[at] = value.real();
                if (2 * i + 1 < xy) { faces[at + gap_] = value.imag(); }
            }
        }
        return faces;
    }

    Route send_;
    Route receive_;
#endif
    Grid exchange(const Grid& input)
    {
#ifdef __MPI
        if (thin_) { return exchange_faces(input); }
#endif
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
    int low_face_ = 1;
    int high_face_ = 0;
    bool thin_ = false;
    int first_z_ = 0;
    int total_z_ = 0;
    Grid edge_;
#ifdef __MPI
    MPI_Comm comm_ = MPI_COMM_NULL;
#endif
};
}
#endif
