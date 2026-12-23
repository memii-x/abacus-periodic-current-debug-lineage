#ifndef ESOLVER_KS_LCAO_TDDFT_H
#define ESOLVER_KS_LCAO_TDDFT_H
#include "esolver_ks.h"
#include "esolver_ks_lcao.h"
#include "source_base/module_container/ATen/core/tensor.h" // ct::Tensor
#include "source_lcao/module_rt/kernels/cublasmp_context.h"
#include "source_lcao/module_rt/td_info.h"
#include "source_lcao/module_rt/td_moving_gauge.h"
#include "source_lcao/module_rt/velocity_op.h"
#include "source_lcao/module_ri/exx_density_state.h"
#include "source_lcao/module_rt/real_space_hs_history.h"
#include "source_lcao/module_rt/fixed_occupied_set.h"

#include <fstream>
#include <memory>

class berryphase;
namespace ModuleGint { class LocalFieldWindow; }
namespace ac { struct Result; }
namespace module_rt { struct ElectronicStep; struct NativeEndpointSccView; struct ExecutionOptions; struct EndpointReaders; }
namespace module_rt { struct FixedSewingStep; class ResidentK; class ZoneStep; class DensityPredictor; class DensitySecants; namespace zone_sampling { struct Policy; } }
namespace ModuleIO { class AcceptedCurrentDensity; }
namespace ModuleSymmetry { class Symmetry_rotation_k; }
namespace ModuleRT
{
template <typename TR> class UnitaryDmrWorkspace;
class UnitaryFullState;
class UnitaryDensitySourceValidator;
class UnitaryEndpointHamilt;
class ResponseMemoryImage;
struct ResponseMemoryIdentity;
struct ResponseBranchLayout;
template <typename TR> struct ResponseSolverStateView;
}

namespace elecstate
{
class TDFieldManager;
}

namespace ModuleESolver
{

template <typename TR, typename Device = base_device::DEVICE_CPU>
class ESolver_KS_LCAO_TDDFT : public ESolver_KS_LCAO<std::complex<double>, TR>
{
  public:
    ESolver_KS_LCAO_TDDFT();

    ~ESolver_KS_LCAO_TDDFT();

    void before_all_runners(BaseCell& basecell, const Input_para& inp) override;
    void cal_force(BaseCell& basecell, ModuleBase::matrix& force) override;

    // Native-memory workers initialize once, then explicitly prepare and step.
    // No file restart, diagonalization, or hidden SCF is performed on import.
    void prepare_response_memory_worker(BaseCell& basecell, const std::vector<int>& berry_sample_steps);
    // Reuse native binary WFC + Restart_td readers already run by before_all.
    // Reconstruct the joining endpoint at fixed saved coefficients before q+1.
    void prepare_response_native_restart(BaseCell& basecell,
        const std::vector<int>& berry_sample_steps, int expected_electronic_step);
    void write_response_native_restart(BaseCell& basecell, const std::string& directory, bool is_world_root);
    void advance_response_memory(BaseCell& basecell, int step_count);
    ModuleRT::ResponseMemoryIdentity response_memory_identity(
        BaseCell& basecell, const ModuleRT::ResponseMemoryIdentity& supplied);
    ModuleRT::ResponseMemoryImage capture_response_ground_state(
        BaseCell& basecell, const ModuleRT::ResponseMemoryIdentity& identity);
    void import_response_ground_state(BaseCell& basecell,
        const ModuleRT::ResponseMemoryImage& image,
        const ModuleRT::ResponseMemoryIdentity& identity);
    void import_response_ground_state(BaseCell& basecell,
        const ModuleRT::ResponseMemoryImage& image,
        const ModuleRT::ResponseMemoryIdentity& identity, double symmetry_tolerance);
    const ModuleRT::ResponseBranchLayout& response_branch_layout() const;
    void response_cal_force(BaseCell& basecell, ModuleBase::matrix& force);
    void response_cal_force(BaseCell& basecell, ModuleBase::matrix& raw_force,
                            ModuleBase::matrix& native_corrected_force);
    void finish_response_memory_worker();
    int response_electronic_step() const { return this->totstep; }
    ModuleBase::Vector3<double> response_electric_field_ha() const;
    ModuleBase::Vector3<double> response_vector_potential_ha() const;
    unsigned long long response_accepted_source_version() const { return this->accepted_source_version_; }

  protected:
    void setup_k_points(UnitCell& ucell, const Input_para& inp,
                        const std::string& global_out_dir) override;
    ExxDensityFrame exx_density_frame() const override;
    void prepare_restart_exx_density(UnitCell& ucell);
    virtual void runner(BaseCell& basecell, const int istep) override;

    virtual void hamilt2rho_single(UnitCell& ucell, const int istep, const int iter, const double ethr) override;

    void store_h_s_psi(bool real_history);

    struct StepIO;
    void finish_rt_trial(UnitCell& ucell, int istep, const module_rt::EndpointReaders& readers,
                         int& iter, bool& conv_esolver, const StepIO& io, module_charge::DirectDensity* direct);

    virtual void after_scf(UnitCell& ucell, const int istep, const bool conv_esolver) override;

    void print_step();

    //! Wave function for all k-points of last time step
    psi::Psi<std::complex<double>>* psi_laststep = nullptr;

    //! Hamiltonian for all k-points of last time step
    ct::Tensor Hk_laststep = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);

    //! Overlap matrix for all k-points of last time step
    ct::Tensor Sk_laststep = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);

    //! Control heterogeneous computing of the TDDFT solver
    bool use_tensor = false;
    bool use_lapack = false;
    CublasMpResources cublas_res;

    // Control the device type for Hk_laststep and Sk_laststep
    // Set to CPU temporarily, should wait for further GPU development
    static constexpr ct::DeviceType ct_device_type_hs = ct::DeviceType::CpuDevice;

    //! Total steps for evolving the wave function
    int totstep = -1;

    //! Velocity matrix for calculating current
    Velocity_op<TR>* velocity_mat = nullptr;

    TD_info* td_p = nullptr;

    //! Moving spatial gauge for Ehrenfest dynamics, to calculate the correction term arising from the movement of basis
    bool use_td_moving_gauge = false;
    module_rt::TD_MovingGauge* td_mg_ = nullptr;

    //! Restart flag
    bool restart_done = false;

    std::shared_ptr<elecstate::TDFieldManager> td_field_manager_;

  private:
    // Explicit worker lifecycle, written only by the response entry points.
    // The response path always retains the dense previous H/S image.
    enum class ResponseWorkerPhase { Unprepared, Prepared, Accepted, Failed, Finished };
    ResponseWorkerPhase response_phase_ = ResponseWorkerPhase::Unprepared;
    // Initialized once when preparing a response worker; empty preserves dense Berry.
    std::vector<int> response_berry_sample_steps_;
    int response_sequence_step_ = 0;
    std::unique_ptr<ModuleRT::ResponseBranchLayout> response_branch_layout_;
    void prepare_rt_runner(UnitCell& ucell, int ionic_step, bool force_frame);
    struct ElectronicInterval;
    void select_rt_interval(int ionic, int count, bool split, ElectronicInterval& state);
    bool defer_rt_endpoint() const;
    using ElectronicStep = module_rt::ElectronicStep;
    bool advance_rt_electronic_step(UnitCell& cell, const ElectronicStep& step,
                                    const module_rt::zone_sampling::Policy& interval,
                                    module_rt::DensityPredictor* predictor, module_rt::DensitySecants* history);
    struct TrialWorkspace;
    bool solve_rt_trials(UnitCell& cell, int ionic, TrialWorkspace& work, module_rt::EndpointReaders& readers,
                         const module_rt::zone_sampling::Policy& interval, module_rt::DensityPredictor* predictor);
    void deliver_rt_endpoint(UnitCell& cell, const module_rt::EndpointReaders& readers, TrialWorkspace& work,
                             module_rt::DensityPredictor* predictor);
    void commit_rt_endpoint(UnitCell& cell, int step, int iter, const module_rt::EndpointReaders& readers,
                            module_rt::NativeEndpointSccView& before, double accepted_at, const StepIO& io,
                            bool host_psi_ready, bool host_dmk_ready);
    const psi::Psi<std::complex<double>>* accepted_ordinary_psi(int electronic_step) const;
    void prepare_trial_input(UnitCell& ucell, int ionic_step, int sequence_step, TrialWorkspace& work,
                             module_rt::DensityPredictor* predictor, std::ostream& scf_log);
    void configure_trials(UnitCell& ucell, TrialWorkspace& work, std::ostream& scf_log);
    void observe_trial(TrialWorkspace& work, int iteration, bool proposal, std::ostream& scf_log);
#ifdef __MPI
    ModuleGint::LocalFieldWindow* prepare_local_field(const UnitCell& cell, const TrialWorkspace& work,
                                                      bool restored, bool end_drift);
    void sample_response(UnitCell& ucell, TrialWorkspace& work, int iteration,
                         const module_rt::zone_sampling::Policy& interval, bool interior);
#endif
    ModuleRT::ResponseSolverStateView<TR> response_state_view(UnitCell& ucell);
    void observe_rt_accepted_state(UnitCell& ucell, int electronic_step, bool converged);
    void cal_force_accepted(BaseCell& basecell, ModuleBase::matrix& force,
                            ModuleBase::matrix* raw_force);
    ExxDensityFrame current_density_frame_;
    module_rt::FixedOccupiedSet fixed_occupied_set_;
    // Raw normalized output of the first file-seeded density evaluation.
    // Empty outside the initial scalar mixing loop.
    std::vector<double> initial_file_density_;
    std::ofstream occupied_orth_diagnostics_;
    std::ofstream sewing_operator_diagnostics_;
    std::ofstream accepted_snapshot_diagnostics_;
    std::ofstream accepted_force_diagnostics_;
    // Diagnostics-only capture of the naturally generated SCF potential
    // increment consumed later by the SCC force term.  This stream is opened
    // only when td_sewing_diagnostics is enabled and never changes the
    // production path.
    std::ofstream scc_vnew_diagnostics_;
    // Lightweight per-phase wall-clock records.  Unlike the snapshot streams,
    // this is opt-in independently of td_sewing_diagnostics and remains small
    // enough for queue-constrained profiling runs.
    std::ofstream sewing_timing_diagnostics_;
    std::ofstream overlap_force_diagnostics_;
    // Reuse only while the explicit geometry, basis and layout checks pass.
    std::unique_ptr<berryphase> rt_berry_;
    std::ofstream rt_berry_output_;
    module_rt::RealSpaceHSHistory<TR> real_space_hs_history_;
    // Instance-local provenance, not an electronic-step or workflow switch.
    // Advance only after successful accepted H/S capture; never per MD block.
    unsigned long long accepted_source_version_ = 0;
    K_Vectors::UnitaryStarMap rt_unitary_map_;
    // Full-k fixed-frame references use an identity map.  Keep this explicit
    // so they bypass reduced-k sewing matrix construction and restoration.
    bool rt_identity_full_bz_ = false;
    std::unique_ptr<ModuleSymmetry::Symmetry_rotation_k> rt_sewing_;
    std::unique_ptr<ModuleRT::UnitaryDmrWorkspace<double>> rt_trial_density_;
    std::unique_ptr<ModuleRT::UnitaryDensitySourceValidator> rt_density_source_validator_;
    unsigned long long trial_source_version_ = 0;
    std::unique_ptr<K_Vectors> rt_full_grid_;
    std::unique_ptr<ModuleRT::UnitaryFullState> rt_accepted_state_;
    std::unique_ptr<psi::Psi<std::complex<double>>> rt_full_psi_;
    std::unique_ptr<ModuleRT::UnitaryDmrWorkspace<double>> rt_accepted_density_;
    std::unique_ptr<ModuleIO::AcceptedCurrentDensity> rt_accepted_current_density_;
    std::unique_ptr<ModuleRT::UnitaryEndpointHamilt> rt_endpoint_hamilt_;
    std::unique_ptr<const module_rt::ExecutionOptions> execution_;
    std::unique_ptr<ac::Result> handoff_;
    std::unique_ptr<module_rt::ResidentK> resident_k_;
#ifdef __MPI
    std::unique_ptr<module_rt::ZoneStep> zone_;
    std::unique_ptr<ModuleGint::LocalFieldWindow> local_field_;
    std::string last_zone_route_;
    void propose_zone(const UnitCell& cell, int step, int iteration,
                      const module_rt::FixedSewingStep* frame);
#endif
    ct::Tensor common_phase_h_history_ = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
    ct::Tensor common_phase_s_history_ = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
    void prepare_common_phase_history(const UnitCell& ucell, const int electronic_step);
    void transport_image_state(const UnitCell& ucell);
    void weight_dm_rho(const UnitCell& ucell, const int electronic_step, const int iteration);
    bool retain_trial_dmk() const;
    void restore_trial_density(const UnitCell& ucell, const int electronic_step, const int iteration);
    void capture_accepted_state(const UnitCell& ucell, int electronic_step, int iteration,
                                bool accept_trial_dmr, bool defer_endpoint);
    const psi::Psi<std::complex<double>>& accepted_full_psi(const UnitCell& ucell);
    void audit_accepted_sewing_operators(const UnitCell& ucell);
    void write_scc_grid_metadata(const UnitCell& ucell);
    void validate_unitary_field_state(const UnitCell& ucell) const;
    // Optional one-step SCF preconditioner. Never part of the physical restart state.
    std::unique_ptr<module_rt::DensitySecants> accepted_response_;
};

} // namespace ModuleESolver
#endif // ESV_KS_LCAO_TDDFT_H
