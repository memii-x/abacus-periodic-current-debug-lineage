#ifndef ELECTRIC_FIELD_UNITS_H
#define ELECTRIC_FIELD_UNITS_H

#include "constants.h"

namespace ModuleBase
{
// Electric field input shared by static sHG and the real-time field manager.
inline double electric_field_vangstrom_to_ha(const double value)
{
    return value * BOHR_TO_A / Hartree_to_eV;
}
}

#endif
