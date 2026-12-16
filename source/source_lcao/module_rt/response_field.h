#pragma once
#include "source_base/parallel_reduce.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>
#ifdef __FFTW3
#include <fftw3.h>
#endif

namespace module_rt
{
// Auxiliary inverse-Laplacian gradient for a preconditioner only.
// Restrict a tent-filtered residual to a small replicated periodic mesh.
// Interpolate the resulting contravariant field onto this rank's slab.
class ResponseField
{
    using Grid = std::vector<double>;
    using Complex = std::complex<double>;

  public:
    ResponseField() = default;
    ResponseField(const ResponseField&) = delete;
    ResponseField& operator=(const ResponseField&) = delete;
    ~ResponseField()
    {
#ifdef __FFTW3
        if (forward_) { fftw_destroy_plan(forward_); }
        if (inverse_) { fftw_destroy_plan(inverse_); }
#endif
    }

    template<class Layout>
    bool init(const Layout& pw)
    {
#ifndef __FFTW3
        return false;
#else
        const int size[] = {pw.nx, pw.ny, pw.nz};
        for (int j = 0; j < 3; ++j)
        {
            step_[j] = size[j] % 4 == 0 ? 4 : 5;
            if (size[j] % step_[j] || size[j] / step_[j] < 3) { return false; }
            n_[j] = size[j] / step_[j];
        }
        z0_ = pw.startz_current;
        rows_ = pw.nplane;
#ifdef __MPI
        comm_ = pw.pool_world;
#endif
        const int count = n_[0] * n_[1] * n_[2];
        source_.resize(count);
        temp_.resize(count);
        auto* src = reinterpret_cast<fftw_complex*>(source_.data());
        auto* dst = reinterpret_cast<fftw_complex*>(temp_.data());
        forward_ = fftw_plan_dft_3d(n_[0], n_[1], n_[2], src, src, FFTW_FORWARD, FFTW_ESTIMATE);
        inverse_ = fftw_plan_dft_3d(n_[0], n_[1], n_[2], dst, dst, FFTW_BACKWARD, FFTW_ESTIMATE);
        int invalid = !forward_ || !inverse_;
#ifdef __MPI
        Parallel_Reduce::reduce_all(invalid);
#endif
        if (invalid) { return false; }
        const auto& g = pw.GGT;
        const double metric[3][3] = {{g.e11,g.e12,g.e13},{g.e21,g.e22,g.e23},{g.e31,g.e32,g.e33}};
        for (int j = 0; j < 3; ++j) { mult_[j].resize(count); }
#pragma omp parallel for schedule(static)
        for (int t = 0; t < count; ++t)
        {
            int h[] = {t / (n_[1] * n_[2]), t / n_[2] % n_[1], t % n_[2]};
            bool nyquist = false;
            for (int j = 0; j < 3; ++j)
            {
                if (2*h[j] == n_[j]) { nyquist = true; }
                if (2*h[j] > n_[j]) { h[j] -= n_[j]; }
            }
            // Omit Nyquist faces, where an odd derivative is not unique.
            if (!t || nyquist) { continue; }
            double d[3] = {};
            double norm = 0.0;
            for (int j = 0; j < 3; ++j)
            {
                for (int k = 0; k < 3; ++k) { d[j] += metric[j][k]*h[k]; }
                norm += h[j]*d[j];
            }
            // sigma = 0.8 bohr before the linear interpolation. The
            // physical scale common to all axes is learned by the fit.
            const double factor = std::exp(-0.32*pw.tpiba*pw.tpiba*norm)/(norm*count);
            for (int j = 0; j < 3; ++j) { mult_[j][t] = d[j]*factor; }
        }
        return true;
#endif
    }

    void contract(const Grid& smooth, const Grid* gradient, Grid& out)
    {
#ifdef __FFTW3
        const int ny = n_[1] * step_[1];
        const int nx = n_[0] * step_[0];
        const int count = static_cast<int>(source_.size());
#pragma omp parallel for schedule(static)
        for (int line = 0; line < n_[0]*n_[1]; ++line)
        {
            const int src = ((line/n_[1])*step_[0]*ny + (line%n_[1])*step_[1])*rows_;
            for (int z = 0; z < n_[2]; ++z)
            {
                const int k = z * step_[2] - z0_;
                source_[line*n_[2]+z] = k >= 0 && k < rows_ ? smooth[src+k] : 0.0;
            }
        }
#ifdef __MPI
        Parallel_Reduce::reduce_comm_in_place(source_.data(), count, MPI_SUM, comm_);
#endif
        fftw_execute(forward_);
        out.resize(smooth.size());
        for (int axis = 0; axis < 3; ++axis)
        {
#pragma omp parallel for schedule(static)
            for (int t = 0; t < count; ++t)
            {
                const double w = mult_[axis][t];
                temp_[t] = Complex(-source_[t].imag()*w, source_[t].real()*w);
            }
            fftw_execute(inverse_);
#pragma omp parallel for schedule(static)
            for (int line = 0; line < nx*ny; ++line)
            {
                const int x = line/ny;
                const int y = line%ny;
                const int i = x/step_[0];
                const int j = y/step_[1];
                const int ii = (i+1)%n_[0];
                const int jj = (j+1)%n_[1];
                const double u = double(x%step_[0])/step_[0];
                const double v = double(y%step_[1])/step_[1];
                const auto value = [&](int z)
                {
                    return (1-u)*((1-v)*at(i,j,z)+v*at(i,jj,z)) + u*((1-v)*at(ii,j,z)+v*at(ii,jj,z));
                };
                int k = z0_/step_[2];
                double low = value(k);
                for (int m = 0; m < rows_; ++k)
                {
                    const double high = value((k+1)%n_[2]);
                    const int end = std::min(rows_, (k+1)*step_[2]-z0_);
                    for (; m < end; ++m)
                    {
                        const double f = double(z0_+m-k*step_[2])/step_[2];
                        const int index = line*rows_+m;
                        const double piece = gradient[axis][index]*((1-f)*low + f*high);
                        out[index] = axis ? out[index]+piece : piece;
                    }
                    low = high;
                }
            }
        }
#endif
    }

  private:
    double at(int i, int j, int k) const { return temp_[(i*n_[1]+j)*n_[2]+k].real(); }
    int step_[3] = {};
    int n_[3] = {};
    int rows_ = 0;
    int z0_ = 0;
    Grid mult_[3];
    std::vector<Complex> source_;
    std::vector<Complex> temp_;
#ifdef __MPI
    MPI_Comm comm_ = MPI_COMM_NULL;
#endif
#ifdef __FFTW3
    fftw_plan forward_ = nullptr;
    fftw_plan inverse_ = nullptr;
#endif
};
}
