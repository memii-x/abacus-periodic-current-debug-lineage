#ifndef IMAG_TIME_NATIVE_SEED_H
#define IMAG_TIME_NATIVE_SEED_H

#include <array>

#include "source_base/vector3.h"

#include <string>

class K_Vectors;
class UnitCell;
struct Input_para;

namespace module_rt
{
std::array<double, 3> imaginary_time_field_ha(const Input_para& input);
void write_imag_time_structure(const std::string& path, const UnitCell& cell);

// This records the representation of a stationary WFC seed. The real-time
// solver rebuilds and accepts q=0 before writing its own native H/S history.
void write_imag_time_seed(const std::string& directory, const UnitCell& cell,
                          const K_Vectors& points, const Input_para& input, int ao_count);

void validate_imag_time_seed(const std::string& directory, const UnitCell& cell,
                             const K_Vectors& points, const Input_para& input, int ao_count,
                             const ModuleBase::Vector3<double>& field_ha);
} // namespace module_rt

#endif
