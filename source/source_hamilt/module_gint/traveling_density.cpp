#include "traveling_density.h"
#include "source_base/module_external/blas_connector.h"

namespace ModuleGint
{
void traveling_density_increment(int bra, int ket, int points,
    const std::complex<double>* left, const std::complex<double>* delta_left,
    const std::complex<double>* right, const std::complex<double>* delta_right,
    const std::complex<double>* matrix, std::vector<std::complex<double>>& scratch,
    double* increment)
{
    using Complex = std::complex<double>;
    if (bra == 0 || ket == 0 || points == 0) { return; }
    const std::size_t size = static_cast<std::size_t>(bra) * points;
    scratch.resize(2 * size);
    Complex* base_product = scratch.data();
    Complex* delta_product = scratch.data() + size;
    const Complex one(1.0, 0.0);
    const Complex zero;
    // Transpose the row-major DMR storage, without conjugating its values.
    BlasConnector::gemm_cm('T', 'N', bra, points, ket, one, matrix, ket,
                           right, ket, zero, base_product, bra);
    BlasConnector::gemm_cm('T', 'N', bra, points, ket, one, matrix, ket,
                           delta_right, ket, zero, delta_product, bra);
    for (int g = 0; g < points; ++g)
    {
        double value = 0.0;
        for (int i = 0; i < bra; ++i)
        {
            const std::size_t index = static_cast<std::size_t>(g) * bra + i;
            const Complex first = std::conj(delta_left[index]) * base_product[index];
            const Complex second = std::conj(left[index]) * delta_product[index];
            const Complex last = std::conj(delta_left[index]) * delta_product[index];
            value += (first + second + last).real();
        }
        increment[g] += value;
    }
}
}
