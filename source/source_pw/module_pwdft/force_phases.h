#pragma once

#include <complex>
#include <vector>

namespace ModulePW
{
// A borrowed view of the structure factor of a single force evaluation.
// The three tables contain exp(-i angle). The force wants +sin and +cos.
struct ForcePhases
{
    struct Index
    {
        int x, y, z;
    };
    const std::complex<double>* axes[3] = {};
    int stride[3] = {};
    std::vector<Index> indices;

    void evaluate(int atom, int ig, double& sine, double& cosine) const
    {
        const Index h = indices[ig];
        const auto a = axes[0][atom * stride[0] + h.x];
        const auto b = axes[1][atom * stride[1] + h.y];
        const auto c = axes[2][atom * stride[2] + h.z];
        const double re = a.real() * b.real() - a.imag() * b.imag();
        const double im = a.imag() * b.real() + a.real() * b.imag();
        cosine = re * c.real() - im * c.imag();
        sine = -(re * c.imag() + im * c.real());
    }
};
} // namespace ModulePW
