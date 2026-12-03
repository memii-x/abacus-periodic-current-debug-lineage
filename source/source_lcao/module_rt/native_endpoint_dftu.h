#ifndef MODULE_RT_NATIVE_ENDPOINT_DFTU_H
#define MODULE_RT_NATIVE_ENDPOINT_DFTU_H

class K_Vectors;
class Plus_U_Base;
class UnitCell;

namespace elecstate
{
class TDFieldManager;
struct fenergy;
}

namespace module_rt
{
struct NativeEndpointDftu;

NativeEndpointDftu capture_native_endpoint_dftu(const UnitCell& cell, const K_Vectors& representatives,
    const K_Vectors& full_grid, const elecstate::TDFieldManager& field, const Plus_U_Base& dftu,
    double onsite_radius, double total_energy);

void apply_native_endpoint_dftu(const NativeEndpointDftu& saved, const UnitCell& cell,
    Plus_U_Base& dftu, elecstate::fenergy& energy);
}
#endif
