#ifndef CURRENT_COMPONENT_LEDGER_H
#define CURRENT_COMPONENT_LEDGER_H

#include <array>
#include <vector>

namespace ModuleIO
{
namespace CurrentComponentLedger
{
using CurrentVector = std::array<double, 3>;

inline CurrentVector zero()
{
    return {{0.0, 0.0, 0.0}};
}

inline void add(CurrentVector& target, const int direction, const double value)
{
    target[direction] += value;
}

inline bool is_origin_cell(const double rx, const double ry, const double rz)
{
    return rx == 0.0 && ry == 0.0 && rz == 0.0;
}

inline CurrentVector sum(const std::vector<CurrentVector>& components)
{
    CurrentVector result = zero();
    for (const CurrentVector& component : components)
    {
        for (int direction = 0; direction < 3; ++direction)
        {
            result[direction] += component[direction];
        }
    }
    return result;
}

inline CurrentVector difference(const CurrentVector& lhs, const CurrentVector& rhs)
{
    CurrentVector result = zero();
    for (int direction = 0; direction < 3; ++direction)
    {
        result[direction] = lhs[direction] - rhs[direction];
    }
    return result;
}
} // namespace CurrentComponentLedger
} // namespace ModuleIO

#endif
