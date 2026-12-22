#pragma once

#include "pauli_panel.h"
#include <algorithm>
#include <cmath>
#include <chrono>
#include <complex>
#include <cstring>
#include <functional>
#include <stdexcept>

namespace ModuleGint
{
// Map every second node of each selected direction to a periodic FFT slab.
// A stripe keeps the entire odd axis. No point is padded or discarded there.
// Odd rows are evaluated with the real trigonometric cardinal functions.
// At an even coarse length the Nyquist cosine is zero at every midpoint.
class PeriodicTrial
{
  public:
    // Recovered FFT slabs already cover the grid without a second
    // redistribution. An explicit slab selection still takes precedence.
    static bool use_native_slab(const char* mode, int recovered_ranks)
    {
        return mode ? std::strcmp(mode, "split") == 0 : recovered_ranks > 0;
    }

    // Sampling all-even and all-odd sites identifies frequencies
    // differing by a half period on any two axes. Keep the closest
    // image in normalized mesh frequency and share exact ties.
    static double filter(int x, int y, int z, int nx, int ny, int nz)
    {
        const long long a = 2LL*std::abs(x)*ny + 2LL*std::abs(y)*nx - 1LL*nx*ny;
        const long long b = 2LL*std::abs(x)*nz + 2LL*std::abs(z)*nx - 1LL*nx*nz;
        const long long c = 2LL*std::abs(y)*nz + 2LL*std::abs(z)*ny - 1LL*ny*nz;
        if (a > 0 || b > 0 || c > 0) { return 0.0; }
        return 4.0 / (1 + (a == 0) + (b == 0) + (c == 0));
    }

    template<class Basis>
    void interlace(const Basis& basis)
    {
        weight_.resize(basis.npw);
        spectrum_.resize(basis.npw);
        for (int i = 0; i < basis.npw; ++i)
        {
            const auto& g = basis.gdirect[i];
            weight_[i] = filter(int(g.x), int(g.y), int(g.z), basis.nx, basis.ny, basis.nz);
        }
        const Basis* pw = &basis;
        project_ = [pw](double* values, std::complex<double>* spectrum, const double* factors)
        {
            pw->real2recip(values, spectrum);
#pragma omp parallel for schedule(static)
            for (int i = 0; i < pw->npw; ++i) { spectrum[i] *= factors[i]; }
            pw->recip2real(spectrum, values);
        };
    }

    static bool thin_axes(int nx, int ny)
    {
        return nx >= 4 && ny >= 4 && (nx % 2 == 0 || ny % 2 == 0);
    }
    void allow_stripes() { stripes_ = true; }
    bool interlaced() const { return bool(project_); }
    double projection_seconds() const { return seconds_; }
    bool selected(int x, int y, int z) const
    {
        const int parity = interlaced() ? z%2 : 0;
        return (!thin_x_ || x%2 == parity) && (!thin_y_ || y%2 == parity);
    }

    bool init(int nx, int ny, int planes)
    {
        // A new geometry, including a failed reinitialization, owns no
        // potential or density from the preceding map.
        work_.clear();
        density_.clear();
        potential_.clear();
        x_.clear();
        y_.clear();
        nx_ = ny_ = nz_ = 0;
        thin_x_ = thin_y_ = true;
        refresh_ = false;
        if (!thin_axes(nx, ny) || planes <= 0) { return false; }
        const bool odd = nx % 2 || ny % 2;
        if (odd && (!stripes_ || interlaced())) { return false; }
        thin_x_ = nx % 2 == 0;
        thin_y_ = ny % 2 == 0;
        nx_ = nx;
        ny_ = ny;
        nz_ = planes;
        if (thin_x_) { x_ = weights(nx / 2); }
        if (thin_y_) { y_ = weights(ny / 2); }
        work_.resize(std::size_t(nx) * ny * planes);
        return true;
    }

    // A full-resolution delta can re-anchor a later proposal. The actual
    // convergence check never reads these transient values.
    void refresh(bool on) { refresh_ = on; }
    bool refreshing() const { return refresh_; }
    const double* field(const double* in, bool predict)
    {
        if (!predict)
        {
            potential_.assign(in, in + work_.size());
            return in;
        }
        if (work_.empty() || potential_.size() != work_.size())
        {
            throw std::logic_error("Missing full potential for a periodic trial");
        }
        for (std::size_t k = 0; k < work_.size(); ++k) { work_[k] = in[k] - potential_[k]; }
        if (refresh_) { std::copy_n(in, work_.size(), potential_.begin()); }
        else { transform(work_.data(), true); }
        return work_.data();
    }

    double* increment()
    {
        std::fill(work_.begin(), work_.end(), 0.0);
        return work_.data();
    }

    void add_density(double* rho, bool predict)
    {
        if (predict && (work_.empty() || density_.size() != work_.size()))
        {
            throw std::logic_error("Missing full density for a periodic trial");
        }
        if (!predict) { density_ = work_; }
        else if (!refresh_) { transform(work_.data(), false); }
        for (std::size_t k = 0; k < work_.size(); ++k)
        {
            const double value = predict ? density_[k] + work_[k] : work_[k];
            rho[k] += value;
            if (refresh_) { density_[k] = value; }
        }
    }

    // The sampled output and the SCF input use the same FFT slab.
    // Interpolate only the residual. Unselected samples are never read
    // by the periodic interpolation and are overwritten on both passes.
    void add_prediction(const double* input, double* rho)
    {
        const int n = static_cast<int>(work_.size());
#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) { work_[i] -= input[i]; }
        transform(work_.data(), false);
#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) { rho[i] += input[i] + work_[i]; }
    }

    // Interpolate along y on retained x first, then along x on every y.
    // Potential increments must see the transpose in reverse order.
    void transform(double* values, bool transpose) const
    {
        if (project_)
        {
            const auto begin = std::chrono::steady_clock::now();
            project_(values, spectrum_.data(), weight_.data());
            seconds_ += std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
            return;
        }
        // Preserve untouched rows when no thinning is possible in x.
        const int pitch = thin_x_ ? 2 : 1;
        if (transpose && thin_x_) { pass(values, x_, 1, ny_ * nz_, true, 1); }
        if (thin_y_) { pass(values, y_, nx_ / pitch, nz_, transpose, pitch); }
        if (!transpose && thin_x_) { pass(values, x_, 1, ny_ * nz_, false, 1); }
    }

  private:
    std::function<void(double*, std::complex<double>*, const double*)> project_;
    std::vector<double> weight_;
    mutable std::vector<std::complex<double>> spectrum_;
    mutable double seconds_ = 0.0;
    bool refresh_ = false;
    bool stripes_ = false;
    bool thin_x_ = true;
    bool thin_y_ = true;
    int nx_ = 0;
    int ny_ = 0;
    int nz_ = 0;
    std::vector<double> x_, y_, work_, potential_, density_;

    static std::vector<double> weights(int n)
    {
        std::vector<double> w(n);
        const double step = 2.0 * std::acos(-1.0) / n;
        for (int i = 0; i < n; ++i)
        {
            double value = 1.0;
            for (int k = 1; k <= (n - 1) / 2; ++k) { value += 2.0 * std::cos(step * k * (i + 0.5)); }
            w[i] = value / n;
        }
        return w;
    }

    static void pass(double* v, const std::vector<double>& w, int batches, int width, bool transpose, int pitch)
    {
        const int n = static_cast<int>(w.size());
#pragma omp parallel for schedule(static)
        for (int row = 0; row < batches * n; ++row)
        {
            const int i = row % n;
            double* base = v + std::size_t(row / n) * pitch * 2 * n * width;
            double* out = base + (2 * i + int(!transpose)) * width;
            if (!transpose) { std::fill_n(out, width, 0.0); }
            for (int j = 0; j < n; ++j)
            {
                const double a = w[(n + (transpose ? j - i : i - j)) % n];
                const double* in = base + (2 * j + int(transpose)) * width;
#pragma omp simd
                for (int z = 0; z < width; ++z) { out[z] += a * in[z]; }
            }
        }
    }
};

// Copy selected rows once per geometry. Local addresses are kept for
// scattering, but parity must come from the global mesh coordinates.
template <class Selected, class Real>
void compact_panel(const PanelTile& src, PanelTile& dst, bool points, Selected selected,
                   std::vector<Real>& columns)
{
    if (src.orbitals.empty()) { return; }
    // Prefix counts project any half-open support interval directly
    // into the selected row order, including an empty intersection.
    std::vector<int> rows;
    const int boundaries = src.rows + 1;
    std::vector<int> prefix(boundaries, 0);
    for (int i = 0; i < src.rows; ++i)
    {
        const bool keep = selected(src.index[i]);
        prefix[i + 1] = prefix[i] + int(keep);
        if (keep)
        {
            rows.push_back(i);
            dst.index.push_back(src.index[i]);
        }
    }
    if (rows.empty()) { return; }
    dst.rows = static_cast<int>(rows.size());
    dst.cols = src.cols;
    dst.atoms = src.atoms;
    const std::size_t count = std::size_t(dst.rows) * dst.cols;
    columns.resize(count);
    for (const auto& a : src.atoms)
    {
        Real* out = columns.data() + a.start * dst.rows;
        for (int i : rows)
        {
            for (int u = 0; u < a.width; ++u)
            {
                const int offset = points ? (a.start + u) * src.rows + i
                                          : a.start * src.rows + i * a.width + u;
                *out++ = static_cast<Real>(src.orbitals[offset]);
            }
        }
    }
    const auto copy_pairs = [&](const std::vector<PanelPair>& pairs, std::vector<PanelPair>& dest) {
        dest.reserve(pairs.size());
        for (auto pair : pairs)
        {
            const int first = prefix[pair.first];
            const int last = prefix[pair.first + pair.rows];
            if (first == last) { continue; }
            pair.first = first;
            pair.rows = last - first;
            dest.push_back(pair);
        }
    };
    copy_pairs(src.density, dst.density);
    copy_pairs(src.potential, dst.potential);
}

template <class Selected>
void compact_panel(const PanelTile& src, PanelTile& dst, bool points, Selected selected)
{
    compact_panel(src, dst, points, selected, dst.orbitals);
}
} // namespace ModuleGint
