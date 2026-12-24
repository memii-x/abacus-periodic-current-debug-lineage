#ifndef ABACUS_SPINOR_HUBBARD_H
#define ABACUS_SPINOR_HUBBARD_H
#include <array>
#include <complex>
#include <vector>

namespace hamilt
{
namespace spinor_hubbard
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

inline int index(
    int s,
    int t,
    int m,
    int n,
    int width)
{
    return ((2 * s + t) * width + m) * width + n;
}

// TD10 DM(R) stores D_ij = sum f conj(C_i) C_j = conj(P_ij) in row-major atom-pair blocks.
// Conjugate when projecting into the physical occupation matrix n = <alpha|rho|alpha>.
template <class Integrals>
void project(
    int width,
    const std::vector<int> &rows,
    const std::vector<int> &cols,
    const Integrals &left,
    const Integrals &right,
    const Complex *density,
    Matrix &occupation)
{
    for (size_t i = 0; i < rows.size(); ++i)
    {
        const auto &a = left.at(rows[i] - rows[i] % 2);
        for (size_t j = 0; j < cols.size(); ++j)
        {
            const auto &b = right.at(cols[j] - cols[j] % 2);
            const Complex d = std::conj(density[i * cols.size() + j]);
            for (int m = 0; m < width; ++m)
            {
                for (int n = 0; n < width; ++n)
                {
                    occupation[index(rows[i] % 2, cols[j] % 2, m, n, width)] += a[m] * b[n] * d;
                }
            }
        }
    }
}

// Return E_U - Tr(n V_U), the correction added to the occupied band sum.
inline double potential(
    const Matrix &occupation,
    int width,
    double U,
    Matrix &v)
{
    double correction = 0.;
    v.resize(occupation.size());
    for (int s = 0; s < 2; ++s)
    {
        for (int t = 0; t < 2; ++t)
        {
            for (int m = 0; m < width; ++m)
            {
                for (int n = 0; n < width; ++n)
                {
                    const int i = index(s, t, m, n, width);
                    const Complex h = 0.5 * (occupation[i] + std::conj(occupation[index(t, s, n, m, width)]));
                    correction += 0.5 * U * std::norm(h);
                    v[i] = U * ((s == t && m == n ? 0.5 : 0.) - h);
                }
            }
        }
    }
    return correction;
}

// snap() stores the projector overlap followed by its x, y and z derivatives.
// The calling force routine supplies the Hermitian partner through its final factor two.
template <class Integrals, class Vec>
void derivative(
    int width,
    const std::vector<int> &rows,
    const std::vector<int> &cols,
    const Integrals &left,
    const Integrals &right,
    const Complex *density,
    const Matrix &v,
    const Vec &dr1,
    const Vec &dr2,
    double *orbital_force,
    double *projector_force,
    double *stress)
{
    for (size_t i = 0; i < rows.size(); ++i)
    {
        const auto &a = left.at(rows[i] - rows[i] % 2);
        for (size_t j = 0; j < cols.size(); ++j)
        {
            const auto &b = right.at(cols[j] - cols[j] % 2);
            for (int m = 0; m < width; ++m)
            {
                for (int n = 0; n < width; ++n)
                {
                    // density stores D_ij = conj(P_ij), so Re(D_ij * V_ij) = Re(conj(P_ij) * V_ij).
                    const double w = std::real(
                        density[i * cols.size() + j] * v[index(rows[i] % 2, cols[j] % 2, m, n, width)]);
                    int ij = 0;
                    for (int u = 0; u < 3; ++u)
                    {
                        const double g1 = w * a[(u + 1) * width + m] * b[n];
                        if (orbital_force)
                        {
                            orbital_force[u] += g1;
                            projector_force[u] -= g1;
                        }
                        if (stress)
                        {
                            const double g2 = w * a[m] * b[(u + 1) * width + n];
                            for (int t = u; t < 3; ++t)
                            {
                                stress[ij++] += g1 * dr1[t] + g2 * dr2[t];
                            }
                        }
                    }
                }
            }
        }
    }
}
} // namespace spinor_hubbard
} // namespace hamilt
#endif
