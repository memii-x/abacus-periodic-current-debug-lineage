#ifndef MODULE_RT_RESPONSE_SOLVER_STATE_H
#define MODULE_RT_RESPONSE_SOLVER_STATE_H

#include <complex>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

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
struct ResponseKMeshDescriptor;
class UnitaryFullState;
class UnitaryEndpointHamilt;

struct ResponseCompatibilityCheck
{
    std::string name;
    bool performed = false;
    double measured = 0.0;
    double tolerance = 0.0;
};

// Numerical import evidence. These values never select a solver workflow.
struct ResponseBranchLayout
{
    bool reduced = false;
    bool identity_map = false;
    bool common_layout_verified = false;
    std::size_t full_kpoints = 0;
    std::size_t representative_kpoints = 0;
    std::vector<int> permitted_operations;
    std::vector<int> representative_full_indices;
    // target representative k = selected full mother k + G.
    std::vector<std::array<std::int64_t, 3>> representative_reciprocal_shifts;
    std::vector<int> full_to_representative;
    std::vector<int> member_operations;
    std::vector<int> restoration_indices;
    std::vector<int> star_sizes;
    std::string source_layout_id;
    std::string target_layout_id;
    std::vector<ResponseCompatibilityCheck> compatibility;
};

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

// Native disk IO reconstructs EXX from the saved WFC and integrated field.
// It does not imply that EXX owners are serialized in a ResponseMemoryImage.
void require_native_fixed_frame_io_input(const Input_para& input, const UnitCell& cell,
                                        bool exact_exchange, bool full_bz, bool tensor_backend);

ResponseKMeshDescriptor response_native_kmesh(const K_Vectors& kpoints);
void set_response_identity_full_indices(ResponseBranchLayout& evidence);
void set_response_native_representatives(ResponseBranchLayout& evidence,
    const K_Vectors& full_grid, const K_Vectors& representatives);

template <typename TR>
ResponseMemoryImage derive_response_solver_branch(const ResponseSolverStateView<TR>& view,
    const K_Vectors& full_grid, const ResponseMemoryImage& source,
    const ResponseMemoryIdentity& supplied, ResponseBranchLayout& evidence);

template <typename TR>
void validate_response_branch_density(const ResponseSolverStateView<TR>& view,
    const ResponseMemoryImage& source, const UnitaryFullState& accepted,
    double tolerance, ResponseBranchLayout& evidence);

template <typename TR>
void validate_response_branch_operators(const ResponseSolverStateView<TR>& view,
    const K_Vectors& full_grid, UnitaryEndpointHamilt& endpoint,
    double tolerance, ResponseBranchLayout& evidence);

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
