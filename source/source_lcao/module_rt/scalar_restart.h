#ifndef MODULE_RT_SCALAR_RESTART_H
#define MODULE_RT_SCALAR_RESTART_H

#include <string>

class Parallel_Grid;
class UnitCell;
namespace ModuleBase { template<class T> class Vector3; }
namespace ModulePW { class PW_Basis; }
namespace module_charge { class Charge_Extra; }

namespace module_rt
{
#ifdef __MPI
struct ScalarEndpoint
{
    int step;
    int stride;
    double dt;
    const UnitCell& cell;
    const ModuleBase::Vector3<double>& field;
};

// Store the last SCF input and the history needed by the next charge
// extrapolation. Old checkpoints do not have this optional companion.
void save_scalar_input(const std::string& directory, const ScalarEndpoint& endpoint,
                       const ModulePW::PW_Basis& mesh, const Parallel_Grid& grid,
                       const double* input_density, module_charge::Charge_Extra& history);
bool load_scalar_input(const std::string& directory, const ScalarEndpoint& endpoint,
                       const ModulePW::PW_Basis& mesh,
                       double* input_density, module_charge::Charge_Extra& history);
#endif
}
#endif
