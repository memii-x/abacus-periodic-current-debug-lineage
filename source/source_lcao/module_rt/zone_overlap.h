#ifndef MODULE_RT_ZONE_OVERLAP_H
#define MODULE_RT_ZONE_OVERLAP_H

#include "zone_current.h"

namespace module_rt
{
// The five real-space banks hold H, S and the three raw overlap gradients.
// Return [local k][atom][Cartesian direction] in the original force units.
std::vector<double> local_overlap(const CurrentFrame& frame, const ZoneVector& electric_ry,
                                  const std::vector<int>& starts, CurrentTimes& timing);
} // namespace module_rt
#endif
