#ifndef MODULE_RT_OVERLAP_FORCE_SNAPSHOT_H
#define MODULE_RT_OVERLAP_FORCE_SNAPSHOT_H

#include <iosfwd>
namespace ModuleRT { struct UnitaryStateIdentity; }
namespace module_rt
{
struct OverlapForceView;
// Writes one self-describing local record; never gathers or changes matrices.
void write_overlap_force_snapshot(std::ostream& output,
    const ModuleRT::UnitaryStateIdentity& identity, int atom_count,
    const OverlapForceView& view);
}
#endif
