#ifndef MODULE_RT_STARTUP_H
#define MODULE_RT_STARTUP_H

#include "zone_math.h"
#include <vector>

namespace module_rt
{
namespace startup
{
bool same(const ZoneMap& left, const ZoneMap& right);

// The moving connection and the new overlap share a spatial graph, but
// the previous Hamiltonian has its own transported images and field phase.
bool bind(const ZoneBlocks& connection,
          const ZoneDimensions& shape,
          const ZoneGeometry& graph,
          const ZoneBlocks& overlap,
          const ZoneBlocks& previous_s,
          const ZoneBlocks& previous_h,
          const std::vector<ZoneBlocks>& stage,
          const std::vector<ZoneBlocks>& arrival,
          const std::vector<ZoneBlocks>& prior_s,
          const std::vector<ZoneBlocks>& prior_h,
          ZonePlane* plane,
          int threads,
          std::vector<DenseInterval>& out);
} // namespace startup
} // namespace module_rt

#endif
