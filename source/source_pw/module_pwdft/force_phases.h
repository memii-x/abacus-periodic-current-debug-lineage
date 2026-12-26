#ifndef MODULE_PW_FORCE_PHASES_H
#define MODULE_PW_FORCE_PHASES_H

#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <vector>

namespace ModulePW
{
// A borrowed view of the structure factor of a single force evaluation.
// The three tables contain exp(-i angle). The force wants +sin and +cos.
struct ForcePhases
{
    struct Index
    {
        int x;
        int y;
        int z;
    };
    const std::complex<double>* axes[3] = {};
    int stride[3] = {};
    std::vector<Index> indices;

    // All channels share the same ionic phase. Compare the number of
    // trigonometric evaluations with the G scan and the three axis scans.
    // This local estimate never selects a different density or force term.
    static bool worthwhile(int atoms, int core_atoms, bool scc, int npw, int nx, int ny, int nz)
    {
        if (atoms <= 0 || npw <= 0 || nx <= 0 || ny <= 0 || nz <= 0) { return false; }
        const double rows = (scc ? 3.0 : 2.0) * atoms + core_atoms;
        const double checks = npw + atoms * (2.0 * (double(nx) + ny + nz) + 3.0);
        return rows * npw > checks;
    }

    static bool matches_axis(const std::complex<double>* row, int extent, double angle)
    {
        if (!row || extent < 1 || !std::isfinite(angle)) { return false; }
        for (std::size_t i = 0; i <= 2 * std::size_t(extent); ++i)
        {
            if (!std::isfinite(row[i].real()) || !std::isfinite(row[i].imag())) { return false; }
        }
        const auto unit = row[std::size_t(extent) + 1];
        return std::abs(unit.real() - std::cos(angle)) < 1.e-13
            && std::abs(unit.imag() + std::sin(angle)) < 1.e-13;
    }

    static bool valid_index(double h, int extent)
    {
        return std::isfinite(h) && std::abs(h) <= extent && std::trunc(h) == h;
    }

    // Compare two evaluations of the same three-term dot product. Each
    // rounded product and its two additions contribute at most gamma_3
    // times the absolute sum. Allow both evaluations (including FMA)
    // and rounding of that sum. No absolute floor for small cells or G=0.
    static bool matches_component(double a, double b, double c, double stored)
    {
        const double scale = std::abs(a) + std::abs(b) + std::abs(c);
        return std::isfinite(scale) && std::isfinite(stored)
            && std::abs((a+b+c) - stored) <= 8.0 * std::numeric_limits<double>::epsilon() * scale;
    }

    void evaluate(int atom, int ig, double& sine, double& cosine) const
    {
        const Index h = indices[ig];
        const auto a = axes[0][static_cast<std::size_t>(atom) * stride[0] + h.x];
        const auto b = axes[1][static_cast<std::size_t>(atom) * stride[1] + h.y];
        const auto c = axes[2][static_cast<std::size_t>(atom) * stride[2] + h.z];
        const double re = a.real() * b.real() - a.imag() * b.imag();
        const double im = a.imag() * b.real() + a.real() * b.imag();
        cosine = re * c.real() - im * c.imag();
        sine = -(re * c.imag() + im * c.real());
    }
};
} // namespace ModulePW
#endif
