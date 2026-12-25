#if defined(__MPI) && defined(__MKL)
#include "source_base/parallel_reduce.h"
#include "source_base/parallel_common.h"
#include "source_base/tool_quit.h"
#include "hg_fft_it.h"

#include <mkl_cblas.h>
#include <mkl_dfti.h>
#include <mkl_lapacke.h>
#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace hg_fft
{
using Matrix = std::vector<Z>;
static const Z one(1., 0.);
static const Z zero(0., 0.);

static void fail(const std::string &message) { ModuleBase::WARNING_QUIT("HG_FFT", message); }

Options options(const std::string &init_chg, const std::string &init_wfc)
{
    Options o;
    // Only an unambiguous single native file request selects the new path.
    Restart restart = Restart::none;
    if (init_chg == "file" && init_wfc != "file")
    {
        restart = Restart::charge;
    }
    if (init_chg == "atomic" && init_wfc == "file")
    {
        restart = Restart::wavefunction;
    }
    int rank = 0;
    int present = 0;
    int start = static_cast<int>(restart == Restart::none ? Start::scf : Start::direct);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (rank == 0)
    {
        std::ifstream in("HG_FFT");
        if (in)
        {
            present = 1;
            std::string extra;
            if (!(in >> o.field_va >> o.step >> o.tolerance >> o.limit) || (in >> extra) ||
                !std::isfinite(o.field_va) || !(o.step > 0 && o.step <= 1) || !(o.tolerance > 0 && o.tolerance < 1) ||
                o.limit < 1)
            {
                fail("HG_FFT expects Fz[V/Angstrom] step residual_tol[Ry] max_iterations");
            }
        }
        std::ifstream mode("HG_INIT");
        if (mode)
        {
            std::string word;
            std::string extra;
            if (!present || !(mode >> word))
            {
                fail("HG_INIT expects a mode and an HG_FFT input");
            }
            if (word == "direct")
            {
                start = static_cast<int>(Start::direct);
            }
            else if (word == "zero_charge")
            {
                start = static_cast<int>(Start::zero_charge);
            }
            else if (word == "zero_it")
            {
                start = static_cast<int>(Start::zero_it);
            }
            else if (word == "scf_only")
            {
                start = static_cast<int>(Start::scf_only);
            }
            else if (word == "reuse_zero")
            {
                start = static_cast<int>(Start::reuse_zero);
                if (!(mode >> o.zero_directory >> o.system_key) || o.system_key.size() != 64 ||
                    o.system_key.find_first_not_of("0123456789abcdef") != std::string::npos)
                {
                    fail("reuse_zero expects the native WFC directory and the input SHA256");
                }
            }
            else if (word != "scf")
            {
                fail("unknown HG_INIT mode");
            }
            if (mode >> extra)
            {
                fail("unexpected trailing HG_INIT data");
            }
        }
    }
    Parallel_Common::bcast_int(present);
    o.enabled = present != 0;
    if (o.enabled)
    {
        Parallel_Common::bcast_double(o.field_va);
        Parallel_Common::bcast_double(o.step);
        Parallel_Common::bcast_double(o.tolerance);
        Parallel_Common::bcast_int(o.limit);
        Parallel_Common::bcast_int(start);
        o.start = static_cast<Start>(start);
        if (o.start == Start::direct || o.start == Start::zero_charge)
        {
            o.restart = restart;
        }
        if (o.start == Start::reuse_zero)
        {
            // All processes participate in the same validated archive read.
            for (std::string *s : {&o.zero_directory, &o.system_key})
            {
                int size = static_cast<int>(s->size());
                Parallel_Common::bcast_int(size);
                s->resize(size);
                Parallel_Common::bcast_char(&(*s)[0], size);
            }
        }
    }
    return o;
}

// op(A) [m,k] times op(B) [k,n]. All dense operations use the configured MKL integer ABI.
static Matrix product(
    int m,
    int n,
    int k,
    const Z *a,
    const Z *b,
    bool adj_a = false,
    bool adj_b = false)
{
    Matrix c(static_cast<size_t>(m) * n);
    cblas_zgemm(
        CblasColMajor, adj_a ? CblasConjTrans : CblasNoTrans, adj_b ? CblasConjTrans : CblasNoTrans, m, n, k, &one, a,
        adj_a ? k : m, b, adj_b ? n : k, &zero, c.data(), m);
    return c;
}

static void horizontal(
    int n,
    int o,
    const Z *c,
    const Z *sc,
    Matrix &x)
{
    Matrix overlap = product(o, o, n, sc, x.data(), true);
    Matrix component = product(n, o, o, c, overlap.data());
    for (size_t i = 0; i < x.size(); ++i)
    {
        x[i] -= component[i];
    }
}

static bool try_retract(
    int n,
    int bands,
    Z *c,
    const Z *s,
    double &err)
{
    Matrix sc = product(n, bands, n, s, c);
    Matrix gram = product(bands, bands, n, c, sc.data(), true);
    if (LAPACKE_zpotrf(LAPACK_COL_MAJOR, 'U', bands, reinterpret_cast<lapack_complex_double *>(gram.data()), bands))
    {
        return false;
    }
    // The occupied columns come first. Upper-triangular QR preserves their span.
    cblas_ztrsm(
        CblasColMajor, CblasRight, CblasUpper, CblasNoTrans, CblasNonUnit, n, bands, &one, gram.data(), bands, c, n);
    sc = product(n, bands, n, s, c);
    gram = product(bands, bands, n, c, sc.data(), true);
    err = 0.;
    for (int j = 0; j < bands; ++j)
    {
        for (int i = 0; i < bands; ++i)
        {
            const double diff = std::abs(gram[i + j * bands] - double(i == j));
            if (!std::isfinite(diff))
            {
                return false;
            }
            err = std::max(err, diff);
        }
    }
    return err <= 1e-7;
}

static double retract(
    int n,
    int bands,
    Z *c,
    const Z *s)
{
    double err = 0.;
    if (!try_retract(n, bands, c, s, err))
    {
        fail("S-orthogonality lost during retraction");
    }
    return err;
}

struct Reference
{
    Matrix v;
    std::vector<double> e;
    void initialize(int n, const Z *h, const Z *s)
    {
        // The Hermitian part is ONLY a frozen preconditioner. The residual
        // below always uses the full H_HG, including its anti-Hermitian part.
        v.resize(static_cast<size_t>(n) * n);
        e.resize(n);
        for (int j = 0; j < n; ++j)
        {
            for (int i = 0; i < n; ++i)
            {
                v[i + static_cast<size_t>(j) * n] = 0.5 * (h[i + static_cast<size_t>(j) * n] + std::conj(h[j + static_cast<size_t>(i) * n]));
            }
        }
        Matrix metric(s, s + static_cast<size_t>(n) * n);
        if (LAPACKE_zhegv(
                LAPACK_COL_MAJOR, 1, 'V', 'U', n, reinterpret_cast<lapack_complex_double *>(v.data()), n,
                reinterpret_cast<lapack_complex_double *>(metric.data()), n, e.data()))
        {
            fail("generalized eigensystem for the reference metric failed");
        }
    }
};

void seed_orbitals(
    int n,
    int bands,
    int nk,
    const Pull &pull,
    const Push &push,
    bool reuse)
{
    int rank = 0;
    int ranks = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    const size_t nn = static_cast<size_t>(n) * n;
    const size_t nb = static_cast<size_t>(n) * bands;
    const size_t length = 2 * nn + (reuse ? nb : 0);
    if (bands < 1 || bands > n || length > static_cast<size_t>(std::numeric_limits<int>::max()))
    {
        fail("invalid cold seed matrix dimensions");
    }
    Matrix local(length);
    Matrix global(length);
    Matrix c(nb);
    std::vector<double> eigenvalues(bands);
    Reference eig;
    for (int k = 0; k < nk; ++k)
    {
        const int owner = k % ranks;
        std::fill(local.begin(), local.end(), zero);
        pull(k, local.data(), local.data() + nn, reuse ? local.data() + 2 * nn : nullptr);
        MPI_Reduce(
            local.data(), global.data(), static_cast<int>(local.size()), MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, owner, MPI_COMM_WORLD);
        if (rank == owner)
        {
            if (reuse)
            {
                std::copy_n(global.data() + 2 * nn, nb, c.data());
                retract(n, bands, c.data(), global.data() + nn);
                const Matrix hc = product(n, bands, n, global.data(), c.data());
                for (int j = 0; j < bands; ++j)
                {
                    eigenvalues[j] = 0.;
                    for (int i = 0; i < n; ++i)
                    {
                        eigenvalues[j] += std::real(std::conj(c[i + static_cast<size_t>(n) * j]) * hc[i + static_cast<size_t>(n) * j]);
                    }
                }
            }
            else
            {
                eig.initialize(n, global.data(), global.data() + nn);
                std::copy_n(eig.v.data(), nb, c.data());
                std::copy_n(eig.e.data(), bands, eigenvalues.data());
            }
        }
        MPI_Bcast(c.data(), static_cast<int>(nb), MPI_CXX_DOUBLE_COMPLEX, owner, MPI_COMM_WORLD);
        MPI_Bcast(eigenvalues.data(), bands, MPI_DOUBLE, owner, MPI_COMM_WORLD);
        push(k, c.data(), eigenvalues.data());
    }
}

void finalize_orbitals(
    int n,
    int bands,
    const std::vector<int> &occupied_per_k,
    const Pull &pull,
    const Push &push,
    bool canonicalize_occ)
{
    int rank = 0;
    int ranks = 1;
    Parallel_Reduce::communicator_info(MPI_COMM_WORLD, ranks, rank);
    const int nk = static_cast<int>(occupied_per_k.size());
    const size_t nn = static_cast<size_t>(n) * n;
    const size_t nb = static_cast<size_t>(n) * bands;
    const size_t length = 2 * nn + nb;
    if (bands < 1 || bands > n || length > static_cast<size_t>(std::numeric_limits<int>::max()))
    {
        fail("invalid finalize_orbitals matrix dimensions");
    }
    Matrix full(length);
    Matrix c(nb);
    std::vector<double> energies(bands, 0.0);
    for (int k = 0; k < nk; ++k)
    {
        const int o = occupied_per_k[k];
        if (o < 0 || o > bands)
        {
            fail("invalid occupied band count in finalize_orbitals");
        }
        const int owner = k % ranks;
        std::fill(full.begin(), full.end(), zero);
        pull(k, full.data(), full.data() + nn, full.data() + 2 * nn);
        Parallel_Reduce::reduce_all(full.data(), static_cast<int>(full.size()));
        std::fill(c.begin(), c.end(), zero);
        std::fill(energies.begin(), energies.end(), 0.0);
        if (rank == owner)
        {
            const Z *h = full.data();
            const Z *s = full.data() + nn;
            std::copy_n(full.data() + 2 * nn, nb, c.data());
            if (o > 0)
            {
                retract(n, o, c.data(), s);
                if (canonicalize_occ)
                {
                    Matrix hc = product(n, o, n, h, c.data());
                    Matrix h_occ = product(o, o, n, c.data(), hc.data(), true);
                    for (int j = 0; j < o; ++j)
                    {
                        for (int i = 0; i <= j; ++i)
                        {
                            const Z avg = 0.5 * (h_occ[i + static_cast<size_t>(j) * o]
                                                 + std::conj(h_occ[j + static_cast<size_t>(i) * o]));
                            h_occ[i + static_cast<size_t>(j) * o] = avg;
                            h_occ[j + static_cast<size_t>(i) * o] = std::conj(avg);
                        }
                    }
                    std::vector<double> evals(o, 0.0);
                    if (LAPACKE_zheev(
                            LAPACK_COL_MAJOR, 'V', 'U', o,
                            reinterpret_cast<lapack_complex_double *>(h_occ.data()), o, evals.data())
                        != 0)
                    {
                        fail("occupied subspace diagonalization failed in finalize_orbitals");
                    }
                    Matrix c_rot = product(n, o, o, c.data(), h_occ.data());
                    std::copy_n(c_rot.data(), static_cast<size_t>(n) * o, c.data());
                    std::copy_n(evals.data(), o, energies.data());
                }
            }
            const int nv = bands - o;
            if (nv > 0)
            {
                Z *c_virt = c.data() + static_cast<size_t>(n) * o;
                Matrix sc_occ;
                if (o > 0)
                {
                    sc_occ = product(n, o, n, s, c.data());
                    for (int pass = 0; pass < 2; ++pass)
                    {
                        Matrix ov = product(o, nv, n, sc_occ.data(), c_virt, true);
                        Matrix proj = product(n, nv, o, c.data(), ov.data());
                        for (size_t i = 0; i < proj.size(); ++i)
                        {
                            c_virt[i] -= proj[i];
                        }
                    }
                }
                bool virt_ok = true;
                {
                    Matrix sc_virt = product(n, nv, n, s, c_virt);
                    for (int j = 0; j < nv; ++j)
                    {
                        double norm2 = 0.0;
                        for (int i = 0; i < n; ++i)
                        {
                            norm2 += std::real(std::conj(c_virt[i + static_cast<size_t>(n) * j])
                                               * sc_virt[i + static_cast<size_t>(n) * j]);
                        }
                        if (!std::isfinite(norm2) || norm2 <= 1.0e-12)
                        {
                            virt_ok = false;
                            break;
                        }
                    }
                }
                double v_err = 0.0;
                if (virt_ok && !try_retract(n, nv, c_virt, s, v_err))
                {
                    virt_ok = false;
                }
                if (virt_ok && o > 0)
                {
                    Matrix cross = product(o, nv, n, sc_occ.data(), c_virt, true);
                    for (size_t i = 0; i < cross.size(); ++i)
                    {
                        const double a = std::abs(cross[i]);
                        if (!std::isfinite(a) || a > 1.0e-7)
                        {
                            virt_ok = false;
                            break;
                        }
                    }
                }
                if (!virt_ok)
                {
                    // Rebuild S-orthogonal virtual complement from the generalized eigenbasis of Hermitian(H).
                    Reference eig;
                    eig.initialize(n, h, s);
                    std::vector<int> order;
                    order.reserve(n);
                    for (int m = o; m < n; ++m)
                    {
                        order.push_back(m);
                    }
                    for (int m = 0; m < o; ++m)
                    {
                        order.push_back(m);
                    }
                    int filled = 0;
                    for (int idx = 0; idx < n && filled < nv; ++idx)
                    {
                        const int m = order[idx];
                        Matrix cand(eig.v.data() + static_cast<size_t>(n) * m,
                                    eig.v.data() + static_cast<size_t>(n) * (m + 1));
                        for (int pass = 0; pass < 2; ++pass)
                        {
                            if (o > 0)
                            {
                                Matrix ov_o = product(o, 1, n, sc_occ.data(), cand.data(), true);
                                Matrix p_o = product(n, 1, o, c.data(), ov_o.data());
                                for (int i = 0; i < n; ++i)
                                {
                                    cand[i] -= p_o[i];
                                }
                            }
                            if (filled > 0)
                            {
                                Matrix sc_v = product(n, filled, n, s, c_virt);
                                Matrix ov_v = product(filled, 1, n, sc_v.data(), cand.data(), true);
                                Matrix p_v = product(n, 1, filled, c_virt, ov_v.data());
                                for (int i = 0; i < n; ++i)
                                {
                                    cand[i] -= p_v[i];
                                }
                            }
                        }
                        Matrix s_cand = product(n, 1, n, s, cand.data());
                        double norm2 = 0.0;
                        for (int i = 0; i < n; ++i)
                        {
                            norm2 += std::real(std::conj(cand[i]) * s_cand[i]);
                        }
                        if (std::isfinite(norm2) && norm2 > 1.0e-12)
                        {
                            const double inv_norm = 1.0 / std::sqrt(norm2);
                            for (int i = 0; i < n; ++i)
                            {
                                c_virt[i + static_cast<size_t>(n) * filled] = cand[i] * inv_norm;
                            }
                            ++filled;
                        }
                    }
                    if (filled != nv)
                    {
                        fail("cannot construct S-orthogonal virtual complement in finalize_orbitals");
                    }
                    retract(n, nv, c_virt, s);
                }
                if (canonicalize_occ)
                {
                    Matrix hv = product(n, nv, n, h, c_virt);
                    for (int j = 0; j < nv; ++j)
                    {
                        double e_val = 0.0;
                        for (int i = 0; i < n; ++i)
                        {
                            e_val += std::real(std::conj(c_virt[i + static_cast<size_t>(n) * j])
                                               * hv[i + static_cast<size_t>(n) * j]);
                        }
                        energies[o + j] = e_val;
                    }
                }
            }
        }
        Parallel_Reduce::reduce_all(c.data(), static_cast<int>(nb));
        if (canonicalize_occ)
        {
            Parallel_Reduce::reduce_all(energies.data(), bands);
        }
        push(k, c.data(), canonicalize_occ ? energies.data() : nullptr);
    }
}

class StringFFT
{
    DFTI_DESCRIPTOR_HANDLE handle = nullptr;
    int nz;
    size_t block;
    std::vector<double> modes;
    static void check(MKL_LONG status)
    {
        if (status)
        {
            fail(DftiErrorMessage(status));
        }
    }

  public:
    StringFFT(int length, int n, const std::vector<double> &centers = {})
        : nz(length), block(static_cast<size_t>(n) * n)
    {
        if (!centers.empty())
        {
            if (centers.size() != static_cast<size_t>(n))
            {
                fail("AO center and projector dimensions differ");
            }
            modes.resize(static_cast<size_t>(nz) * block);
            for (int z = 0; z < nz; ++z)
            {
                for (int j = 0; j < n; ++j)
                {
                    for (int i = 0; i < n; ++i)
                    {
                        const double m = std::remainder(z - (centers[i] - centers[j]), double(nz));
                        modes[z * block + i + static_cast<size_t>(n) * j] = std::abs(2 * std::abs(m) - nz) < 1e-10 ? 0. : m;
                    }
                }
            }
        }
        MKL_LONG strides[2] = {0, static_cast<MKL_LONG>(block)};
        check(DftiCreateDescriptor(&handle, DFTI_DOUBLE, DFTI_COMPLEX, 1, static_cast<MKL_LONG>(nz)));
        check(DftiSetValue(handle, DFTI_NUMBER_OF_TRANSFORMS, static_cast<MKL_LONG>(block)));
        check(DftiSetValue(handle, DFTI_INPUT_STRIDES, strides));
        check(DftiSetValue(handle, DFTI_OUTPUT_STRIDES, strides));
        check(DftiSetValue(handle, DFTI_INPUT_DISTANCE, static_cast<MKL_LONG>(1)));
        check(DftiSetValue(handle, DFTI_OUTPUT_DISTANCE, static_cast<MKL_LONG>(1)));
        check(DftiSetValue(handle, DFTI_BACKWARD_SCALE, 1. / nz));
        check(DftiCommitDescriptor(handle));
    }
    ~StringFFT() { DftiFreeDescriptor(&handle); }
    void differentiate(Matrix &p, double az)
    {
        check(DftiComputeForward(handle, p.data()));
        for (int z = 0; z < nz; ++z)
        {
            int mode = z <= nz / 2 ? z : z - nz;
            if (2 * z == nz)
            {
                mode = 0; // symmetric Nyquist convention on an even grid
            }
            const Z multiplier(0., mode * az);
            if (modes.empty())
            {
                for (size_t a = 0; a < block; ++a)
                {
                    p[z * block + a] *= multiplier;
                }
            }
            else
            {
                for (size_t a = 0; a < block; ++a)
                {
                    p[z * block + a] *= Z(0., az * modes[z * block + a]);
                }
            }
        }
        check(DftiComputeBackward(handle, p.data()));
    }
};

// One simultaneous update of the occupied block at k. The sampled projector is
// C(C^dag S), not the Hermitian density kernel CC^dag.
static double advance(
    const Options &opt,
    int n,
    int o,
    int b,
    const Z *h,
    const Z *s,
    Z *c,
    const Z *derivative,
    double field,
    Reference &ref,
    double *ek,
    double &ortho,
    bool update)
{
    if (ref.e.empty())
    {
        ref.initialize(n, h, s);
    }
    const Z *v = ref.v.data();
    const auto &eigen = ref.e;
    Matrix sc = product(n, o, n, s, c);
    if (!update)
    {
        // A small projected gradient alone cannot detect a zero or rescaled occupied block.
        const Matrix all_sc = product(n, b, n, s, c);
        const Matrix gram = product(b, b, n, c, all_sc.data(), true);
        for (int j = 0; j < b; ++j)
        {
            for (int i = 0; i < b; ++i)
            {
                const double err = std::abs(gram[i + j * b] - Z(i == j ? 1. : 0., 0.));
                if (!(err < 1.e-7))
                {
                    fail("Invalid band S metric at the stationary endpoint");
                }
            }
        }
    }
    Matrix hc = product(n, o, n, h, c);
    Matrix rhs = product(n, o, n, v, hc.data(), true);
    Matrix r = product(n, o, n, v, rhs.data()); // VV^dag = S^-1
    if (derivative)
    {
        const Matrix transport = product(n, o, n, derivative, c);
        for (size_t i = 0; i < r.size(); ++i)
        {
            r[i] += Z(0., field) * transport[i];
        }
    }
    horizontal(n, o, c, sc.data(), r);
    Matrix sr = product(n, o, n, s, r.data());
    double norm2 = 0.;
    for (size_t i = 0; i < r.size(); ++i)
    {
        norm2 += std::real(std::conj(r[i]) * sr[i]);
    }
    if (!std::isfinite(norm2) || norm2 < -1e-18)
    {
        fail("non-finite or negative residual norm");
    }
    const double residual = std::sqrt(std::max(0., norm2) / o);
    if (!update)
    {
        return residual;
    }
    if (residual > opt.tolerance)
    {
        Matrix direction = product(n, o, n, v, sr.data(), true);
        for (int col = 0; col < o; ++col)
        {
            for (int a = 0; a < n; ++a)
            {
                direction[a + static_cast<size_t>(col) * n] /= std::max(0.08, std::abs(eigen[a] - ref.e[col]));
            }
        }
        Matrix delta = product(n, o, n, v, direction.data());
        horizontal(n, o, c, sc.data(), delta);
        Matrix sdelta = product(n, o, n, s, delta.data());
        double dnorm2 = 0.;
        for (size_t i = 0; i < delta.size(); ++i)
        {
            dnorm2 += std::real(std::conj(delta[i]) * sdelta[i]);
        }
        if (!std::isfinite(dnorm2) || dnorm2 < -1e-18)
        {
            fail("non-finite orbital step norm");
        }
        const double dnorm = std::sqrt(std::max(0., dnorm2) / o);
        constexpr double max_orbital_step = 0.35;
        double eff_step = opt.step;
        if (dnorm > 0. && eff_step * dnorm > max_orbital_step)
        {
            eff_step = max_orbital_step / dnorm;
        }
        const Matrix c_base(c, c + static_cast<size_t>(n) * b);
        Matrix c_trial(static_cast<size_t>(n) * b);
        double trial_err = 0.;
        bool retracted = false;
        for (int attempt = 0; attempt < 8; ++attempt)
        {
            c_trial = c_base;
            for (size_t i = 0; i < delta.size(); ++i)
            {
                c_trial[i] -= eff_step * delta[i];
            }
            if (try_retract(n, b, c_trial.data(), s, trial_err))
            {
                std::copy(c_trial.begin(), c_trial.end(), c);
                ortho = std::max(ortho, trial_err);
                retracted = true;
                break;
            }
            eff_step *= 0.5;
        }
        if (!retracted)
        {
            fail("S-orthogonality lost after adaptive retraction halving");
        }
    }
    else
    {
        ortho = std::max(ortho, retract(n, b, c, s));
    }
    Matrix energies = product(n, b, n, h, c);
    for (int j = 0; j < b; ++j)
    {
        ek[j] = 0.;
        for (int i = 0; i < n; ++i)
        {
            ek[j] += std::real(std::conj(c[i + static_cast<size_t>(n) * j]) * energies[i + static_cast<size_t>(n) * j]);
        }
    }
    return residual;
}

// Collect the other directional derivatives from the same occupied projector,
// before any primary string changes its orbitals. Keep only locally needed blocks.
static void add_direction(
    const Direction &axis,
    int n,
    int o,
    int b,
    const Pull &pull,
    int rank,
    int ranks,
    std::vector<Matrix> &extra)
{
    const int m = static_cast<int>(axis.lines.at(0).size());
    const size_t nn = static_cast<size_t>(n) * n;
    const size_t nb = static_cast<size_t>(n) * b;
    const size_t block = nn + nb;
    if (static_cast<size_t>(m) * block > static_cast<size_t>(std::numeric_limits<int>::max()))
    {
        fail("transverse string exceeds MPI count");
    }
    Matrix local(static_cast<size_t>(m) * block);
    Matrix gathered(static_cast<size_t>(m) * block);
    Matrix derivative(static_cast<size_t>(m) * nn);
    StringFFT fft(m, n, axis.ao_centers);
    for (size_t row = 0; row < axis.lines.size(); ++row)
    {
        const int owner = static_cast<int>(row % ranks);
        std::fill(local.begin(), local.end(), zero);
        for (int j = 0; j < m; ++j)
        {
            Z *buf = local.data() + j * block;
            pull(axis.lines[row][j], nullptr, buf, buf + nn);
        }
        MPI_Reduce(
            local.data(), gathered.data(), static_cast<int>(local.size()), MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, owner, MPI_COMM_WORLD);
        if (rank == owner)
        {
            for (int j = 0; j < m; ++j)
            {
                const Z *s = gathered.data() + j * block;
                const Z *c = s + nn;
                Matrix sc = product(n, o, n, s, c);
                Matrix p = product(n, n, o, c, sc.data(), false, true);
                std::copy(p.begin(), p.end(), derivative.begin() + j * nn);
            }
            fft.differentiate(derivative, axis.projected_length);
        }
        MPI_Bcast(derivative.data(), static_cast<int>(derivative.size()), MPI_CXX_DOUBLE_COMPLEX, owner, MPI_COMM_WORLD);
        for (int j = 0; j < m; ++j)
        {
            auto &out = extra.at(axis.lines[row][j]);
            for (size_t i = 0; i < out.size(); ++i)
            {
                out[i] += derivative[j * nn + i];
            }
        }
    }
}

struct Sweep::Data
{
    Options opt;
    int n = 0;
    int o = 0;
    int b = 0;
    int rank = 0;
    int ranks = 1;
    int nz = 0;
    size_t nn = 0;
    size_t nb = 0;
    size_t stride = 0;
    size_t work_count = 0;
    Strings strings;
    std::vector<Direction> other;
    double az = 0.;
    double field = 0.;
    std::vector<Reference> reference;
    Matrix local;
    Matrix global;
    Matrix derivative;
    Matrix coeff;
    std::vector<double> energies;
    std::unique_ptr<StringFFT> fft;
    std::vector<Matrix> extra;
    std::vector<Matrix> trial_c;
    std::vector<Matrix> trial_r;
    std::vector<Matrix> trial_d;
    std::vector<Matrix> cached_s;
    std::vector<Matrix> accepted_c;
    std::vector<Matrix> accepted_r;
    std::vector<Matrix> accepted_d;
    std::vector<Matrix> search_p;
    std::vector<Matrix> last_s;
    std::vector<Matrix> last_y;
    std::vector<Matrix> work_q;
    std::vector<std::vector<Matrix>> hist_s;
    std::vector<std::vector<Matrix>> hist_y;

    Matrix apply_precond_slot(size_t slot, const Z *c_base, const Matrix &vec) const;
    SweepResult step(const Pull &pull, const Push &push, bool update);
    GradientInfo evaluate_gradient(const Pull &pull, const std::vector<double> &weights, std::vector<double> &ekb_out);
    void commit_initial();
    bool try_propose(double step_size, const Push &push, double &max_ortho);
    void commit_accepted_lbfgs(
        const std::vector<double> &weights,
        double &s_dot_s,
        double &s_dot_y,
        double &y_dot_y,
        double &y_dot_my);
    void push_lbfgs_pair(int max_history);
    void lbfgs_clear();
    void lbfgs_init_q();
    double lbfgs_dot_s_q(int idx, const std::vector<double> &weights) const;
    double lbfgs_dot_y_q(int idx, const std::vector<double> &weights) const;
    void lbfgs_axpy_q_y(int idx, double coeff);
    void lbfgs_axpy_q_s(int idx, double coeff);
    void lbfgs_apply_precond(double gamma);
    void lbfgs_finalize_p(
        const std::vector<double> &weights,
        double &slope,
        double &step_norm,
        double &r_norm2,
        double &p_norm2);
    void lbfgs_use_steepest(const std::vector<double> &weights, double &slope, double &step_norm);
    void restore_accepted();
};

Sweep::Sweep(
    const Options &opt,
    int n,
    int o,
    int b,
    const Strings &strings,
    double az,
    double field,
    const std::vector<Direction> &other,
    std::ostream &log)
    : data_(new Data{})
{
    (void)log;
    auto &d = *data_;
    d.opt = opt;
    d.n = n;
    d.o = o;
    d.b = b;
    d.strings = strings;
    d.az = az;
    d.field = field;
    d.other = other;
    MPI_Comm_rank(MPI_COMM_WORLD, &d.rank);
    MPI_Comm_size(MPI_COMM_WORLD, &d.ranks);
    d.nz = static_cast<int>(strings.at(0).size());
    d.nn = static_cast<size_t>(n) * n;
    d.nb = static_cast<size_t>(n) * b;
    d.stride = 2 * d.nn + d.nb;
    if (d.stride * d.nz > static_cast<size_t>(std::numeric_limits<int>::max()))
    {
        fail("string exceeds MPI vector count");
    }
    d.work_count = strings.size();
    d.reference.resize(d.work_count * d.nz);
    d.local.resize(d.stride * d.nz);
    d.global.resize(d.local.size());
    d.coeff.resize(d.nb * d.nz);
    d.energies.resize(static_cast<size_t>(b) * d.nz);
    if (field != 0.)
    {
        d.fft.reset(new StringFFT(d.nz, n, opt.fft_centers));
        d.derivative.resize(d.nn * d.nz);
    }
    if (!other.empty())
    {
        d.extra.resize(strings.size() * d.nz);
        for (size_t work = static_cast<size_t>(d.rank); work < d.work_count; work += static_cast<size_t>(d.ranks))
        {
            for (int k : strings[work])
            {
                d.extra.at(k).resize(d.nn);
            }
        }
    }
}

Sweep::~Sweep() = default;
void Sweep::set_step(double step)
{
    if (step > 0. && std::isfinite(step))
    {
        data_->opt.step = step;
    }
}
SweepResult Sweep::step(const Pull &pull, const Push &push, bool update) { return data_->step(pull, push, update); }
GradientInfo Sweep::evaluate_gradient(
    const Pull &pull,
    const std::vector<double> &weights,
    std::vector<double> &ekb_out)
{
    return data_->evaluate_gradient(pull, weights, ekb_out);
}
void Sweep::commit_initial() { data_->commit_initial(); }
bool Sweep::try_propose(double step_size, const Push &push, double &max_ortho)
{
    return data_->try_propose(step_size, push, max_ortho);
}
void Sweep::commit_accepted_lbfgs(
    const std::vector<double> &weights,
    double &s_dot_s,
    double &s_dot_y,
    double &y_dot_y,
    double &y_dot_my)
{
    data_->commit_accepted_lbfgs(weights, s_dot_s, s_dot_y, y_dot_y, y_dot_my);
}
void Sweep::push_lbfgs_pair(int max_history) { data_->push_lbfgs_pair(max_history); }
void Sweep::lbfgs_clear() { data_->lbfgs_clear(); }
void Sweep::lbfgs_init_q() { data_->lbfgs_init_q(); }
double Sweep::lbfgs_dot_s_q(int idx, const std::vector<double> &weights) const
{
    return data_->lbfgs_dot_s_q(idx, weights);
}
double Sweep::lbfgs_dot_y_q(int idx, const std::vector<double> &weights) const
{
    return data_->lbfgs_dot_y_q(idx, weights);
}
void Sweep::lbfgs_axpy_q_y(int idx, double coeff) { data_->lbfgs_axpy_q_y(idx, coeff); }
void Sweep::lbfgs_axpy_q_s(int idx, double coeff) { data_->lbfgs_axpy_q_s(idx, coeff); }
void Sweep::lbfgs_apply_precond(double gamma) { data_->lbfgs_apply_precond(gamma); }
void Sweep::lbfgs_finalize_p(
    const std::vector<double> &weights,
    double &slope,
    double &step_norm,
    double &r_norm2,
    double &p_norm2)
{
    data_->lbfgs_finalize_p(weights, slope, step_norm, r_norm2, p_norm2);
}
void Sweep::lbfgs_use_steepest(const std::vector<double> &weights, double &slope, double &step_norm)
{
    data_->lbfgs_use_steepest(weights, slope, step_norm);
}
void Sweep::restore_accepted() { data_->restore_accepted(); }

Matrix Sweep::Data::apply_precond_slot(size_t slot, const Z *c_base, const Matrix &vec) const
{
    const Reference &ref = reference[slot];
    const Z *v = ref.v.data();
    const Z *s = cached_s[slot].data();
    const Matrix sc = product(n, o, n, s, c_base);
    Matrix proj = vec;
    horizontal(n, o, c_base, sc.data(), proj);
    const Matrix svec = product(n, o, n, s, proj.data());
    Matrix precond = product(n, o, n, v, svec.data(), true);
    for (int col = 0; col < o; ++col)
    {
        for (int a = 0; a < n; ++a)
        {
            precond[a + static_cast<size_t>(col) * n] /= std::max(0.08, std::abs(ref.e[a] - ref.e[col]));
        }
    }
    Matrix out = product(n, o, n, v, precond.data());
    horizontal(n, o, c_base, sc.data(), out);
    return out;
}

GradientInfo Sweep::Data::evaluate_gradient(
    const Pull &pull,
    const std::vector<double> &weights,
    std::vector<double> &ekb_out)
{
    const size_t total_slots = work_count * static_cast<size_t>(nz);
    const size_t no = static_cast<size_t>(n) * o;
    if (trial_c.size() != total_slots)
    {
        trial_c.resize(total_slots);
        trial_r.resize(total_slots);
        trial_d.resize(total_slots);
        cached_s.resize(total_slots);
        accepted_c.resize(total_slots);
        accepted_r.resize(total_slots);
        accepted_d.resize(total_slots);
        search_p.resize(total_slots);
        last_s.resize(total_slots);
        last_y.resize(total_slots);
        work_q.resize(total_slots);
    }
    ekb_out.assign(total_slots * static_cast<size_t>(b), 0.);
    double max_residual = 0.;
    double max_step_norm = 0.;
    double local_slope = 0.;
    double local_band = 0.;
    int local_invalid = 0;

    for (size_t work = 0; work < work_count; ++work)
    {
        const int owner = static_cast<int>(work % ranks);
        const size_t packed_size = static_cast<size_t>(nz) * stride;
        std::fill_n(local.data(), packed_size, zero);
        for (int j = 0; j < nz; ++j)
        {
            Z *buf = local.data() + j * stride;
            pull(strings[work][j], buf, buf + nn, buf + 2 * nn);
        }
        Parallel_Reduce::reduce_root(
            local.data(), global.data(), static_cast<int>(packed_size), MPI_SUM, owner, MPI_COMM_WORLD);
        if (rank != owner)
        {
            continue;
        }
        for (int j = 0; j < nz; ++j)
        {
            const int k = strings[work][j];
            const size_t slot = work * static_cast<size_t>(nz) + j;
            const Z *h = global.data() + j * stride;
            const Z *s = h + nn;
            const Z *c = s + nn;
            Reference &ref = reference[slot];
            if (ref.e.empty())
            {
                ref.initialize(n, h, s);
            }
            const Z *v = ref.v.data();
            const Matrix sc = product(n, o, n, s, c);
            const Matrix hc_all = product(n, b, n, h, c);
            double *ek = ekb_out.data() + static_cast<size_t>(k) * b;
            for (int col = 0; col < b; ++col)
            {
                double e_col = 0.;
                for (int i = 0; i < n; ++i)
                {
                    e_col += std::real(std::conj(c[i + static_cast<size_t>(n) * col]) * hc_all[i + static_cast<size_t>(n) * col]);
                }
                ek[col] = e_col;
                if (col < o)
                {
                    local_band += weights[k] * e_col;
                }
            }
            Matrix rhs = product(n, o, n, v, hc_all.data(), true);
            Matrix r = product(n, o, n, v, rhs.data());
            horizontal(n, o, c, sc.data(), r);
            Matrix sr = product(n, o, n, s, r.data());
            double norm2 = 0.;
            for (size_t i = 0; i < no; ++i)
            {
                norm2 += std::real(std::conj(r[i]) * sr[i]);
            }
            if (!std::isfinite(norm2) || norm2 < -1e-18)
            {
                local_invalid = 1;
                continue;
            }
            const double res = std::sqrt(std::max(0., norm2) / o);
            max_residual = std::max(max_residual, res);

            Matrix precond = product(n, o, n, v, sr.data(), true);
            for (int col = 0; col < o; ++col)
            {
                for (int a = 0; a < n; ++a)
                {
                    precond[a + static_cast<size_t>(col) * n] /= std::max(0.08, std::abs(ref.e[a] - ref.e[col]));
                }
            }
            Matrix delta = product(n, o, n, v, precond.data());
            horizontal(n, o, c, sc.data(), delta);
            Matrix sdelta = product(n, o, n, s, delta.data());
            double dnorm2 = 0.;
            double r_dot_sd = 0.;
            for (size_t i = 0; i < no; ++i)
            {
                dnorm2 += std::real(std::conj(delta[i]) * sdelta[i]);
                r_dot_sd += std::real(std::conj(r[i]) * sdelta[i]);
            }
            if (!std::isfinite(dnorm2) || dnorm2 < -1e-18 || !std::isfinite(r_dot_sd))
            {
                local_invalid = 1;
                continue;
            }
            max_step_norm = std::max(max_step_norm, std::sqrt(std::max(0., dnorm2) / o));
            local_slope += -2. * weights[k] * r_dot_sd;

            trial_c[slot].assign(c, c + nb);
            trial_r[slot].swap(r);
            trial_d[slot].swap(delta);
            cached_s[slot].assign(s, s + nn);
        }
    }
    Parallel_Reduce::reduce_max(local_invalid);
    if (local_invalid != 0)
    {
        fail("non-finite residual or search direction in HG variational evaluation");
    }
    Parallel_Reduce::reduce_max(max_residual);
    Parallel_Reduce::reduce_max(max_step_norm);
    double sums[2] = {local_slope, local_band};
    Parallel_Reduce::reduce_all(sums, 2);
    Parallel_Reduce::reduce_all(ekb_out.data(), static_cast<int>(ekb_out.size()));
    GradientInfo info;
    info.residual = max_residual;
    info.slope = sums[0];
    info.band_energy = sums[1];
    info.step_norm = max_step_norm;
    return info;
}

void Sweep::Data::commit_initial()
{
    hist_s.clear();
    hist_y.clear();
    for (size_t work = 0; work < work_count; ++work)
    {
        if (rank != static_cast<int>(work % ranks))
        {
            continue;
        }
        for (int j = 0; j < nz; ++j)
        {
            const size_t slot = work * static_cast<size_t>(nz) + j;
            accepted_c[slot] = trial_c[slot];
            accepted_r[slot] = trial_r[slot];
            accepted_d[slot] = trial_d[slot];
            search_p[slot] = trial_d[slot];
        }
    }
}

bool Sweep::Data::try_propose(double step_size, const Push &push, double &max_ortho)
{
    const size_t no = static_cast<size_t>(n) * o;
    std::vector<Matrix> proposed(work_count * static_cast<size_t>(nz));
    int local_fail = 0;
    double local_ortho = 0.;
    for (size_t work = 0; work < work_count && !local_fail; ++work)
    {
        if (rank != static_cast<int>(work % ranks))
        {
            continue;
        }
        for (int j = 0; j < nz; ++j)
        {
            const size_t slot = work * static_cast<size_t>(nz) + j;
            Matrix c_trial = accepted_c[slot];
            const Matrix &p_acc = search_p[slot];
            for (size_t i = 0; i < no; ++i)
            {
                c_trial[i] -= step_size * p_acc[i];
            }
            double err = 0.;
            if (!try_retract(n, o, c_trial.data(), cached_s[slot].data(), err))
            {
                local_fail = 1;
                break;
            }
            local_ortho = std::max(local_ortho, err);
            proposed[slot].swap(c_trial);
        }
    }
    Parallel_Reduce::reduce_all(local_fail);
    if (local_fail != 0)
    {
        return false;
    }
    Parallel_Reduce::reduce_max(local_ortho);
    max_ortho = std::max(max_ortho, local_ortho);
    for (size_t work = 0; work < work_count; ++work)
    {
        const int owner = static_cast<int>(work % ranks);
        std::fill_n(coeff.data(), static_cast<size_t>(nz) * nb, zero);
        if (rank == owner)
        {
            for (int j = 0; j < nz; ++j)
            {
                const size_t slot = work * static_cast<size_t>(nz) + j;
                std::copy_n(proposed[slot].data(), nb, coeff.data() + j * nb);
            }
        }
        Parallel_Reduce::reduce_all(coeff.data(), static_cast<int>(static_cast<size_t>(nz) * nb));
        for (int j = 0; j < nz; ++j)
        {
            push(strings[work][j], coeff.data() + j * nb, nullptr);
        }
    }
    return true;
}

void Sweep::Data::commit_accepted_lbfgs(
    const std::vector<double> &weights,
    double &s_dot_s,
    double &s_dot_y,
    double &y_dot_y,
    double &y_dot_my)
{
    const size_t no = static_cast<size_t>(n) * o;
    double local_dots[4] = {0., 0., 0., 0.};
    for (size_t work = 0; work < work_count; ++work)
    {
        if (rank != static_cast<int>(work % ranks))
        {
            continue;
        }
        for (int j = 0; j < nz; ++j)
        {
            const int k = strings[work][j];
            const size_t slot = work * static_cast<size_t>(nz) + j;
            Matrix disp(no);
            Matrix diff(no);
            for (size_t i = 0; i < no; ++i)
            {
                disp[i] = trial_c[slot][i] - accepted_c[slot][i];
                diff[i] = trial_r[slot][i] - accepted_r[slot][i];
            }
            const Matrix s_disp = product(n, o, n, cached_s[slot].data(), disp.data());
            const Matrix s_diff = product(n, o, n, cached_s[slot].data(), diff.data());
            const Matrix m_diff = apply_precond_slot(slot, trial_c[slot].data(), diff);
            const Matrix s_mdiff = product(n, o, n, cached_s[slot].data(), m_diff.data());
            double ss = 0.;
            double sy = 0.;
            double yy = 0.;
            double ymy = 0.;
            for (size_t i = 0; i < no; ++i)
            {
                ss += std::real(std::conj(disp[i]) * s_disp[i]);
                sy += std::real(std::conj(disp[i]) * s_diff[i]);
                yy += std::real(std::conj(diff[i]) * s_diff[i]);
                ymy += std::real(std::conj(diff[i]) * s_mdiff[i]);
            }
            const double w = weights[k];
            local_dots[0] += w * ss;
            local_dots[1] += w * sy;
            local_dots[2] += w * yy;
            local_dots[3] += w * ymy;
            last_s[slot].swap(disp);
            last_y[slot].swap(diff);
            accepted_c[slot] = trial_c[slot];
            accepted_r[slot] = trial_r[slot];
            accepted_d[slot] = trial_d[slot];
            search_p[slot] = trial_d[slot];
        }
    }
    Parallel_Reduce::reduce_all(local_dots, 4);
    s_dot_s += local_dots[0];
    s_dot_y += local_dots[1];
    y_dot_y += local_dots[2];
    y_dot_my += local_dots[3];
}

void Sweep::Data::push_lbfgs_pair(int max_history)
{
    if (max_history <= 0)
    {
        return;
    }
    if (static_cast<int>(hist_s.size()) >= max_history)
    {
        hist_s.erase(hist_s.begin());
        hist_y.erase(hist_y.begin());
    }
    hist_s.push_back(last_s);
    hist_y.push_back(last_y);
}

void Sweep::Data::lbfgs_clear()
{
    hist_s.clear();
    hist_y.clear();
}

void Sweep::Data::lbfgs_init_q()
{
    for (size_t work = 0; work < work_count; ++work)
    {
        if (rank != static_cast<int>(work % ranks))
        {
            continue;
        }
        for (int j = 0; j < nz; ++j)
        {
            const size_t slot = work * static_cast<size_t>(nz) + j;
            work_q[slot] = accepted_r[slot];
        }
    }
}

double Sweep::Data::lbfgs_dot_s_q(int idx, const std::vector<double> &weights) const
{
    const size_t no = static_cast<size_t>(n) * o;
    double local_dot = 0.;
    for (size_t work = 0; work < work_count; ++work)
    {
        if (rank != static_cast<int>(work % ranks))
        {
            continue;
        }
        for (int j = 0; j < nz; ++j)
        {
            const int k = strings[work][j];
            const size_t slot = work * static_cast<size_t>(nz) + j;
            const Matrix &sv = hist_s[idx][slot];
            const Matrix sq = product(n, o, n, cached_s[slot].data(), work_q[slot].data());
            double val = 0.;
            for (size_t i = 0; i < no; ++i)
            {
                val += std::real(std::conj(sv[i]) * sq[i]);
            }
            local_dot += weights[k] * val;
        }
    }
    Parallel_Reduce::reduce_all(local_dot);
    return local_dot;
}

double Sweep::Data::lbfgs_dot_y_q(int idx, const std::vector<double> &weights) const
{
    const size_t no = static_cast<size_t>(n) * o;
    double local_dot = 0.;
    for (size_t work = 0; work < work_count; ++work)
    {
        if (rank != static_cast<int>(work % ranks))
        {
            continue;
        }
        for (int j = 0; j < nz; ++j)
        {
            const int k = strings[work][j];
            const size_t slot = work * static_cast<size_t>(nz) + j;
            const Matrix &yv = hist_y[idx][slot];
            const Matrix sq = product(n, o, n, cached_s[slot].data(), work_q[slot].data());
            double val = 0.;
            for (size_t i = 0; i < no; ++i)
            {
                val += std::real(std::conj(yv[i]) * sq[i]);
            }
            local_dot += weights[k] * val;
        }
    }
    Parallel_Reduce::reduce_all(local_dot);
    return local_dot;
}

void Sweep::Data::lbfgs_axpy_q_y(int idx, double coeff)
{
    const size_t no = static_cast<size_t>(n) * o;
    for (size_t work = 0; work < work_count; ++work)
    {
        if (rank != static_cast<int>(work % ranks))
        {
            continue;
        }
        for (int j = 0; j < nz; ++j)
        {
            const size_t slot = work * static_cast<size_t>(nz) + j;
            const Matrix &yv = hist_y[idx][slot];
            Matrix &qv = work_q[slot];
            for (size_t i = 0; i < no; ++i)
            {
                qv[i] += coeff * yv[i];
            }
        }
    }
}

void Sweep::Data::lbfgs_axpy_q_s(int idx, double coeff)
{
    const size_t no = static_cast<size_t>(n) * o;
    for (size_t work = 0; work < work_count; ++work)
    {
        if (rank != static_cast<int>(work % ranks))
        {
            continue;
        }
        for (int j = 0; j < nz; ++j)
        {
            const size_t slot = work * static_cast<size_t>(nz) + j;
            const Matrix &sv = hist_s[idx][slot];
            Matrix &qv = work_q[slot];
            for (size_t i = 0; i < no; ++i)
            {
                qv[i] += coeff * sv[i];
            }
        }
    }
}

void Sweep::Data::lbfgs_apply_precond(double gamma)
{
    const size_t no = static_cast<size_t>(n) * o;
    for (size_t work = 0; work < work_count; ++work)
    {
        if (rank != static_cast<int>(work % ranks))
        {
            continue;
        }
        for (int j = 0; j < nz; ++j)
        {
            const size_t slot = work * static_cast<size_t>(nz) + j;
            Matrix z = apply_precond_slot(slot, accepted_c[slot].data(), work_q[slot]);
            for (size_t i = 0; i < no; ++i)
            {
                z[i] *= gamma;
            }
            work_q[slot].swap(z);
        }
    }
}

void Sweep::Data::lbfgs_finalize_p(
    const std::vector<double> &weights,
    double &slope,
    double &step_norm,
    double &r_norm2,
    double &p_norm2)
{
    const size_t no = static_cast<size_t>(n) * o;
    double local_sums[3] = {0., 0., 0.};
    double local_max_norm = 0.;
    for (size_t work = 0; work < work_count; ++work)
    {
        if (rank != static_cast<int>(work % ranks))
        {
            continue;
        }
        for (int j = 0; j < nz; ++j)
        {
            const int k = strings[work][j];
            const size_t slot = work * static_cast<size_t>(nz) + j;
            const Matrix sc = product(n, o, n, cached_s[slot].data(), accepted_c[slot].data());
            Matrix p = work_q[slot];
            horizontal(n, o, accepted_c[slot].data(), sc.data(), p);
            const Matrix sp = product(n, o, n, cached_s[slot].data(), p.data());
            const Matrix sr = product(n, o, n, cached_s[slot].data(), accepted_r[slot].data());
            double r_sp = 0.;
            double r_sr = 0.;
            double p_sp = 0.;
            for (size_t i = 0; i < no; ++i)
            {
                r_sp += std::real(std::conj(accepted_r[slot][i]) * sp[i]);
                r_sr += std::real(std::conj(accepted_r[slot][i]) * sr[i]);
                p_sp += std::real(std::conj(p[i]) * sp[i]);
            }
            const double w = weights[k];
            local_sums[0] += -2. * w * r_sp;
            local_sums[1] += w * std::max(0., r_sr);
            local_sums[2] += w * std::max(0., p_sp);
            local_max_norm = std::max(local_max_norm, std::sqrt(std::max(0., p_sp) / o));
            search_p[slot].swap(p);
        }
    }
    Parallel_Reduce::reduce_all(local_sums, 3);
    Parallel_Reduce::reduce_max(local_max_norm);
    slope += local_sums[0];
    r_norm2 += local_sums[1];
    p_norm2 += local_sums[2];
    step_norm = std::max(step_norm, local_max_norm);
}

void Sweep::Data::lbfgs_use_steepest(const std::vector<double> &weights, double &slope, double &step_norm)
{
    const size_t no = static_cast<size_t>(n) * o;
    double local_slope = 0.;
    double local_max_norm = 0.;
    for (size_t work = 0; work < work_count; ++work)
    {
        if (rank != static_cast<int>(work % ranks))
        {
            continue;
        }
        for (int j = 0; j < nz; ++j)
        {
            const int k = strings[work][j];
            const size_t slot = work * static_cast<size_t>(nz) + j;
            search_p[slot] = accepted_d[slot];
            const Matrix sp = product(n, o, n, cached_s[slot].data(), search_p[slot].data());
            double r_sp = 0.;
            double p_sp = 0.;
            for (size_t i = 0; i < no; ++i)
            {
                r_sp += std::real(std::conj(accepted_r[slot][i]) * sp[i]);
                p_sp += std::real(std::conj(search_p[slot][i]) * sp[i]);
            }
            local_slope += -2. * weights[k] * r_sp;
            local_max_norm = std::max(local_max_norm, std::sqrt(std::max(0., p_sp) / o));
        }
    }
    Parallel_Reduce::reduce_all(local_slope);
    Parallel_Reduce::reduce_max(local_max_norm);
    slope += local_slope;
    step_norm = std::max(step_norm, local_max_norm);
}

void Sweep::Data::restore_accepted()
{
    // accepted_c, accepted_r, accepted_d and search_p remain untouched during rejected proposals.
}

SweepResult Sweep::Data::step(const Pull &pull, const Push &push, bool update)
{
    double errors[2] = {0., 0.};
    for (auto &block : extra)
    {
        std::fill(block.begin(), block.end(), zero);
    }
    for (const auto &direction : other)
    {
        add_direction(direction, n, o, b, pull, rank, ranks, extra);
    }
    for (size_t work = 0; work < work_count; ++work)
    {
        const size_t line = work;
        const int count = nz;
        const int owner = static_cast<int>(work % ranks);
        const size_t packed_size = static_cast<size_t>(count) * stride;
        std::fill_n(local.data(), packed_size, zero);
        for (int j = 0; j < count; ++j)
        {
            Z *buf = local.data() + j * stride;
            pull(strings[line][j], buf, buf + nn, buf + 2 * nn);
        }
        MPI_Reduce(
            local.data(), global.data(), static_cast<int>(packed_size), MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, owner, MPI_COMM_WORLD);
        if (rank == owner)
        {
            if (fft)
            {
                for (int j = 0; j < count; ++j)
                {
                    const Z *s = global.data() + j * stride + nn;
                    const Z *c = s + nn;
                    const Matrix sc = product(n, o, n, s, c);
                    cblas_zgemm(
                        CblasColMajor, CblasNoTrans, CblasConjTrans, n, n, o, &one, c, n, sc.data(), n, &zero,
                        derivative.data() + j * nn, n);
                }
                fft->differentiate(derivative, az);
            }
            for (int j = 0; j < count; ++j)
            {
                if (!other.empty())
                {
                    const auto &transverse = extra.at(strings[line][j]);
                    for (size_t i = 0; i < nn; ++i)
                    {
                        derivative[j * nn + i] += transverse[i];
                    }
                }
                Z *h = global.data() + j * stride;
                Z *c = h + 2 * nn;
                errors[0] = std::max(
                    errors[0], advance(
                                   opt, n, o, b, h, h + nn, c, fft ? derivative.data() + j * nn : nullptr, field,
                                   reference[work * nz + j], energies.data() + j * b, errors[1], update));
                if (update)
                {
                    std::copy_n(c, nb, coeff.data() + j * nb);
                }
            }
        }
        if (!update)
        {
            continue;
        }
        MPI_Bcast(coeff.data(), static_cast<int>(count * nb), MPI_CXX_DOUBLE_COMPLEX, owner, MPI_COMM_WORLD);
        MPI_Bcast(energies.data(), count * b, MPI_DOUBLE, owner, MPI_COMM_WORLD);
        for (int j = 0; j < count; ++j)
        {
            const auto *c = coeff.data() + j * nb;
            const auto *ek = energies.data() + j * b;
            push(strings[line][j], c, ek);
        }
    }
    Parallel_Reduce::reduce_max(errors[0]);
    Parallel_Reduce::reduce_max(errors[1]);
    return {errors[0], errors[1]};
}

void relax(
    const Options &opt,
    int n,
    int o,
    int b,
    const Strings &strings,
    double az,
    double field,
    double density_tol,
    const Pull &pull,
    const Push &push,
    const UpdateDensity &update_density,
    std::ostream &log,
    const std::vector<Direction> &other,
    bool recertify)
{
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    Sweep sweep(opt, n, o, b, strings, az, field, other, log);
    bool previous_pass = false;
    const double start = MPI_Wtime();
    for (int iter = 1; iter <= opt.limit; ++iter)
    {
        const SweepResult result = sweep.step(pull, push, true);
        const double drho = update_density();
        if (!std::isfinite(drho))
        {
            fail("non-finite charge residual");
        }
        if (rank == 0)
        {
            log << std::scientific << std::setprecision(10) << "HG_FFT_ITER " << iter << " max_rms_R_Ry "
                << result.residual << " drho " << drho << " max_orth " << result.orthogonality << " seconds "
                << MPI_Wtime() - start << std::endl;
        }
        const bool pass = result.residual <= opt.tolerance && drho <= density_tol;
        if (pass && (!recertify || previous_pass))
        {
            if (rank == 0)
            {
                log << "HG_FFT_CONVERGED " << iter << " seconds " << MPI_Wtime() - start << std::endl;
            }
            return;
        }
        previous_pass = pass;
    }
    fail("iteration limit reached before both orbital and density tolerances");
}
} // namespace hg_fft

#endif
