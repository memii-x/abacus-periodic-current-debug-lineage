#ifndef MODULE_RT_ZONE_OVERLAP_H
#define MODULE_RT_ZONE_OVERLAP_H

#include "zone_current.h"

namespace module_rt
{
// The five real-space banks hold H, S and the three raw overlap gradients.
// Return [local k][atom][Cartesian direction] in the original force units.
std::vector<double> local_overlap(const CurrentFrame& frame, const ZoneVector& electric_ry,
                                  const std::vector<int>& starts, CurrentTimes& timing);
// A scalar or collinear channel has no interleaved spin rows, even for even n.
std::vector<double> scalar_overlap(const CurrentFrame& frame, const ZoneVector& electric_ry,
                                   const std::vector<int>& starts, CurrentTimes& timing);

// Already folded physical endpoint operators ordered [local k][column][row].
// Only banks 2 through 4 (the raw gradients) need a Fourier transform.
std::vector<double> scalar_overlap_folded(const CurrentFrame& frame, const ZoneVector& electric_ry,
                                          const std::vector<int>& starts, CurrentTimes& timing,
                                          const std::vector<ZoneScalar>& h, const std::vector<ZoneScalar>& s);
} // namespace module_rt
#endif
