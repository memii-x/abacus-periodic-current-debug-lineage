#ifndef MODULE_SYMMETRY_RT_FIELD_OPERATIONS_H
#define MODULE_SYMMETRY_RT_FIELD_OPERATIONS_H

#include <vector>

class UnitCell;
struct Input_para;

namespace ModuleSymmetry
{
// One field/subgroup selector for propagation, grid initialization and preflight.
std::vector<int> select_rt_field_operations(const UnitCell& cell, const Input_para& input);
}

#endif
