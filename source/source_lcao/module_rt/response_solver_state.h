#ifndef MODULE_RT_RESPONSE_SOLVER_STATE_H
#define MODULE_RT_RESPONSE_SOLVER_STATE_H

#include <complex>
#include <functional>
#include <string>

class UnitCell;
class Input_para;
class K_Vectors;
class Parallel_Orbitals;
class Charge;
struct LCAOForceParts;
namespace ModuleBase { class matrix; }
namespace container { class Tensor; }
namespace psi { template <typename T, typename Device> class Psi; }
namespace base_device { struct DEVICE_CPU; }
namespace elecstate { class ElecState; class TDFieldManager; }
namespace ModulePW { class PW_Basis; }
namespace hamilt { template <typename T> class HContainer; }
namespace module_dm { template <typename TK, typename TR> class DensityMatrix; }
namespace module_rt { template <typename TR> class RealSpaceHSHistory; }

namespace ModuleRT
{
class ResponseMemoryImage;
struct ResponseMemoryIdentity;

// Explicit, borrowed assembly context. It is never sent to another worker.
// Only the named numerical fields behind these owners enter an image.
template <typename TR>
struct ResponseSolverStateView
{
    const UnitCell* cell = nullptr;
    const Input_para* input = nullptr;
    const K_Vectors* kpoints = nullptr;
    const Parallel_Orbitals* layout = nullptr;
    const ModulePW::PW_Basis* rho_basis = nullptr;
    Charge* charge = nullptr;
    elecstate::ElecState* electronic = nullptr;
    elecstate::TDFieldManager* field = nullptr;
    psi::Psi<std::complex<double>, base_device::DEVICE_CPU>* coefficients = nullptr;
    psi::Psi<std::complex<double>, base_device::DEVICE_CPU>* previous_coefficients = nullptr;
    container::Tensor* previous_h = nullptr;
    container::Tensor* previous_s = nullptr;
    module_dm::DensityMatrix<std::complex<double>, double>* density = nullptr;
    hamilt::HContainer<TR>* hamiltonian_r = nullptr;
    hamilt::HContainer<TR>* overlap_r = nullptr;
    module_rt::RealSpaceHSHistory<TR>* history = nullptr;
};

struct ResponseGroundStateMetadata
{
    unsigned long long source_version = 0;
    int scf_iteration = 0;
};

std::function<void(const LCAOForceParts&, const ModuleBase::matrix&)> response_force_observer(
    ModuleBase::matrix* raw_force,
    const std::function<void(const LCAOForceParts&, const ModuleBase::matrix&)>& diagnostics);

// All workers finish local validation/restoration before any accepted-state
// reconstruction or observation collective is entered.
void require_response_import_stage(int local_failure, const std::string& local_error);

void require_response_memory_input(const Input_para& input, const UnitCell& cell,
                                   bool exact_exchange, bool full_bz,
                                   bool tensor_backend);

template <typename TR>
ResponseMemoryIdentity response_solver_identity(const ResponseSolverStateView<TR>& view,
                                                const ResponseMemoryIdentity& supplied);

template <typename TR>
ResponseMemoryImage capture_response_solver_state(const ResponseSolverStateView<TR>& view,
                                                 const ResponseMemoryIdentity& identity,
                                                 const ResponseGroundStateMetadata& metadata);

template <typename TR>
ResponseGroundStateMetadata restore_response_solver_state(const ResponseSolverStateView<TR>& view,
                                                          const ResponseMemoryImage& image,
                                                          const ResponseMemoryIdentity& identity);
}
#endif
