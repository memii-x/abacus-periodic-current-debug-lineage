#ifndef MODULE_RT_SCALAR_RESTART_H
#define MODULE_RT_SCALAR_RESTART_H

#include <string>

class Parallel_Grid;
namespace ModuleIO { namespace wfc_tar { class FrameOutput; } }
class UnitCell;
namespace ModuleBase { class matrix; template<class T> class Vector3; }
namespace ModulePW { class PW_Basis; }
namespace module_charge { class Charge_Extra; }

namespace module_rt
{
#ifdef __MPI
// Only the ground-state solve computes the Gaussian correction and Fermi
// level. The binary WFC supplies the frozen occupations on replay.
struct GaussianSeed
{
    const ModuleBase::matrix& weights;
    double sigma;
    double& demet;
    double& ef;
};

struct ScalarEndpoint
{
    int step;
    int stride;
    double dt;
    const UnitCell& cell;
    const ModuleBase::Vector3<double>& field;
    const GaussianSeed* gaussian;
};

// Store the last SCF input and the history needed by the next charge
// extrapolation. Old checkpoints do not have this optional companion.
void save_scalar_input(const std::string& directory, const ScalarEndpoint& endpoint,
                       const ModulePW::PW_Basis& mesh, const Parallel_Grid& grid,
                       const double* const* input_density, module_charge::Charge_Extra& history,
                       ModuleIO::wfc_tar::FrameOutput* publication);
bool load_scalar_input(const std::string& directory, const ScalarEndpoint& endpoint,
                       const ModulePW::PW_Basis& mesh,
                       double* const* input_density, module_charge::Charge_Extra& history);
#endif
}
#endif
