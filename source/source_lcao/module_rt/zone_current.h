#ifndef MODULE_RT_ZONE_CURRENT_H
#define MODULE_RT_ZONE_CURRENT_H

#include "zone_map.h"

#include <array>

namespace module_rt
{
// Each bank owns its image graph. H and S include k derivatives when folded,
// whereas the three position components only use the arrival phase.
struct CurrentBank
{
    std::vector<ZonePair> pairs;
    std::vector<ZoneScalar> values;
};

// Physical columns after host export. The solver owns them through readout.
struct EndpointColumns
{
    unsigned long long source = 0;
    int step = -1;
    int nk = 0;
    int offset = 0;
    int rows = 0;
    std::vector<int> widths;
    int first = 0;
    int bands = 0;
    const Parallel_Orbitals* layout = nullptr;
    ZoneVector arrival;
    std::vector<ZoneVector> points;
    std::vector<ZoneScalar> values;
};

struct CurrentFrame
{
    int n;
    int bands;
    ZoneVector field;
    std::array<ZoneVector, 3> lattice;
    double lat0;
    std::array<CurrentBank, 5> banks;
    std::vector<ZoneVector> points;
    std::vector<double> weights;
    std::vector<ZoneScalar> coefficients;
};

struct CurrentTimes
{
    int spin = 1;
    double fold = 0.0;
    double trace = 0.0;
};

// Local k order, before division by the cell volume.
std::vector<ZoneVector> local_current(const CurrentFrame& frame, CurrentTimes& elapsed);
std::vector<ZoneVector> dual_current(const CurrentFrame& frame, CurrentTimes& elapsed);
// One scalar AO channel. Its weights already include occupations and k weights.
std::vector<ZoneVector> scalar_current(const CurrentFrame& frame, CurrentTimes& elapsed);
std::vector<ZoneVector> scalar_current(const CurrentFrame& frame, CurrentTimes& elapsed,
                                       const std::vector<ZoneScalar>& columns);
} // namespace module_rt
#endif
