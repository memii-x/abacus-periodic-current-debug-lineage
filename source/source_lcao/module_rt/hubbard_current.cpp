#include "hubbard_current.h"

#include <stdexcept>

namespace ModuleRT
{
std::array<std::complex<double>, 3> hubbard_commutator(
    const HubbardProjectorMoments& left,
    const HubbardProjectorMoments& right,
    const std::vector<std::complex<double>>& potential_ry,
    const int npol,
    const int spin_row,
    const int spin_col)
{
    const std::size_t count = left[0].size();
    if ((npol != 1 && npol != 2) || spin_row < 0 || spin_row >= npol
        || spin_col < 0 || spin_col >= npol
        || potential_ry.size() != count * count * npol * npol)
    {
        throw std::invalid_argument("Invalid Hubbard commutator potential/spin layout");
    }
    for (int component = 0; component < 4; ++component)
    {
        if (left[component].size() != count || right[component].size() != count)
        {
            throw std::invalid_argument("Inconsistent Hubbard projector moments");
        }
    }
    std::array<std::complex<double>, 3> velocity{};
    const std::size_t offset = (spin_row * npol + spin_col) * count * count;
    // i[V_U,r] = i (B V_U X^T - X V_U B^T). The projectors and
    // orbitals are real; complex spin blocks belong to V_U, not to B/X.
    // V_U is stored in Ry whereas the velocity consumer uses Ha atomic units.
    const std::complex<double> i_ry_to_ha(0.0, 0.5);
    for (std::size_t m = 0; m < count; ++m)
    {
        for (std::size_t n = 0; n < count; ++n)
        {
            const std::complex<double> potential = potential_ry[offset + m * count + n];
            for (int direction = 0; direction < 3; ++direction)
            {
                const double commutator = left[0][m] * right[direction + 1][n]
                    - left[direction + 1][m] * right[0][n];
                velocity[direction] += i_ry_to_ha * potential * commutator;
            }
        }
    }
    return velocity;
}
}
