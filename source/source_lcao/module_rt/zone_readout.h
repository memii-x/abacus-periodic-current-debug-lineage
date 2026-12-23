#ifndef MODULE_RT_ZONE_READOUT_H
#define MODULE_RT_ZONE_READOUT_H

#ifdef __MPI
#include "zone_wave.h"
#include <string>

class UnitCell;
namespace ac { struct Result; }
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
    ac::Result* handoff;
    ZoneVector electric_field_ry = ZoneVector(0.0, 0.0, 0.0);
};

struct EndpointColumns;
// Collinear spin is a channel on the k list, not an AO index. H is the
// complete operator of each channel, with S and r shared by both channels.
template<class T> struct CollinearReadout
{
    const Parallel_Orbitals& layout;
    const ZoneWave::Wave& wave;
    const std::vector<ZoneVector>& points;
    const ModuleBase::matrix& weights;
    const std::vector<int>& spin;
    const std::vector<const hamilt::HContainer<ZoneScalar>*>& h;
    const hamilt::HContainer<T>& s;
    const ModuleBase::Vector3<hamilt::HContainer<double>*>& axes;
    const UnitCell& cell;
    ZoneVector field;
    const EndpointColumns* accepted;
    ZoneVector electric_field_ry = ZoneVector(0.0, 0.0, 0.0);
};

template<class T>
std::string collinear_readout(const CollinearReadout<T>& endpoint, std::vector<ZoneVector>& result);

struct CurrentBank;
void gather_scalar_bank(const hamilt::HContainer<double>& local, const Parallel_Orbitals& layout, CurrentBank& bank);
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
