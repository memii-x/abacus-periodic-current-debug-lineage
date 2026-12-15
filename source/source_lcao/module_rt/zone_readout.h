#ifndef MODULE_RT_ZONE_READOUT_H
#define MODULE_RT_ZONE_READOUT_H

#if defined(__MPI) && !defined(MKL_ILP64)
#include "zone_wave.h"
#include <string>

class UnitCell;
namespace ModuleBase { class matrix; }

namespace module_rt
{
struct ZoneReadout
{
    const Parallel_Orbitals& layout;
    const ZoneWave::Wave& wave;
    const std::vector<ZoneVector>& points;
    const ModuleBase::matrix& weights;
    const hamilt::HContainer<ZoneScalar>& h;
    const hamilt::HContainer<ZoneScalar>& s;
    const ModuleBase::Vector3<hamilt::HContainer<double>*>& axes;
    const UnitCell& cell;
    ZoneVector field;
};

struct CurrentFrame;
int zone_occupied_count(const ModuleBase::matrix& weights, const Parallel_Orbitals& layout);
void gather_zone_frame(const ZoneReadout& endpoint, const ZoneWave& wave, CurrentFrame& frame);

// An optional reference requests a one-time diagnostic snapshot in the
// isolated working directory. The host retains ownership of the output.
std::string zone_readout(const ZoneReadout& endpoint, std::vector<ZoneVector>& result,
                         const std::vector<ZoneVector>* snapshot_reference);
} // namespace module_rt
#endif
#endif
