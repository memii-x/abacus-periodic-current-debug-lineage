#ifndef IMAG_TIME_NATIVE_SEED_H
#define IMAG_TIME_NATIVE_SEED_H

#include <array>

#include "source_base/vector3.h"

#include <string>
#include <vector>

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

void write_imag_time_seed(const std::string& directory, const UnitCell& cell,
                          const K_Vectors& points, const Input_para& input, int ao_count,
                          const std::vector<double>& phases);

// Intermediate relax states refer to their numbered WFC. Only strict
// endpoints have SHG_IMAG_SEED and are eligible for a real-time cold start.
void write_imag_time_restart(const std::string& directory, const UnitCell& cell,
                             const K_Vectors& points, const Input_para& input, int ao_count,
                             const std::vector<double>& phases, int step);
int imag_time_wfc_step(const std::string& directory);

// A static restart can move ions at fixed cell. The real-time validator below
// instead checks the exact seed geometry before accepting its initial state.
std::vector<double> read_imag_time_phases(const std::string& directory, const UnitCell& cell,
                                          const K_Vectors& points, const Input_para& input, int ao_count);

void validate_imag_time_seed(const std::string& directory, const UnitCell& cell,
                             const K_Vectors& points, const Input_para& input, int ao_count,
                             const ModuleBase::Vector3<double>& field_ha);
} // namespace module_rt

#endif
