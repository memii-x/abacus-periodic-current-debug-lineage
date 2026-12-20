#ifndef MODULE_RT_WEIGHTED_COLUMNS_H
#define MODULE_RT_WEIGHTED_COLUMNS_H

#include <algorithm>
#include <cmath>
#include <vector>

namespace module_rt
{
// The maximum length sets the transfer stride only. Neither a small
// occupation nor a positive tail at a single k point may be rounded away.
template<class Weights>
int weighted_columns(const Weights& weights, std::vector<int>* widths)
{
    if (weights.nr <= 0 || weights.nc <= 0) { return 0; }
    if (widths) { widths->assign(weights.nr, 0); }
    int maximum = 0;
    for (int k = 0; k < weights.nr; ++k)
    {
        int active = 0;
        for (int b = 0; b < weights.nc; ++b)
        {
            const double w = weights(k, b);
            if (!std::isfinite(w) || w < 0.0) { return 0; }
            if (w > 0.0)
            {
                if (active != b) { return 0; }
                ++active;
            }
        }
        if (active == 0) { return 0; }
        if (widths) { (*widths)[k] = active; }
        maximum = std::max(maximum, active);
    }
    return maximum;
}
} // namespace module_rt
#endif
