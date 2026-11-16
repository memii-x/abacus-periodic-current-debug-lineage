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
#include "source_lcao/module_rt/accepted_curvature_trial.h"
#include "source_lcao/module_rt/fixed_occupied_set.h"

#include <fstream>
#include <memory>

class berryphase;
namespace module_rt
{
class OutputDensityHProbe;
#ifdef __MPI
class PtCompensationRuntime;
#endif
template <typename TR> class ShgCompensationRuntime;
}
namespace ModuleSymmetry { class Symmetry_rotation_k; }
namespace ModuleRT
{
template <typename TR> class UnitaryDmrWorkspace;
class UnitaryFullState;
class UnitaryEndpointHamilt;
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

  protected:
    void setup_k_points(UnitCell& ucell, const Input_para& inp,
                        const std::string& global_out_dir) override;
    ExxDensityFrame exx_density_frame() const override;
    ESolver_KS::DensityStage density_stage(const int istep, const int iter) const override;
    virtual void runner(BaseCell& basecell, const int istep) override;

    virtual void hamilt2rho_single(UnitCell& ucell, const int istep, const int iter, const double ethr) override;

    void store_h_s_psi(UnitCell& ucell, const int istep, const int iter, const bool conv_esolver);

    void iter_finish(UnitCell& ucell, const int istep, const int estep, const int estep_max, int& iter, bool& conv_esolver);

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
    ExxDensityFrame current_density_frame_;
    module_rt::FixedOccupiedSet fixed_occupied_set_;
    std::ofstream occupied_orth_diagnostics_;
    std::ofstream h_closure_diagnostics_;
    std::unique_ptr<module_rt::OutputDensityHProbe> output_h_probe_;
#ifdef __MPI
    std::unique_ptr<module_rt::PtCompensationRuntime> pt_compensation_;
#endif
    std::unique_ptr<module_rt::ShgCompensationRuntime<TR>> shg_compensation_;
    std::ofstream shg_compensation_output_;
    // Provenance of the fixed frame, assigned only at solver initialization.
    unsigned long long shg_compensation_frame_epoch_ = 0;
    // Reuse only while the explicit geometry, basis and layout checks pass.
    std::unique_ptr<berryphase> rt_berry_;
    std::ofstream rt_berry_output_;
    module_rt::RealSpaceHSHistory<TR> real_space_hs_history_;
    module_rt::AcceptedCurvatureTrial<TR> scf_trial_h_;
    unsigned long long h_closure_iteration_version_ = 0;
    // Instance-local provenance, not an electronic-step or workflow switch.
    // Advance only after successful accepted H/S capture; never per MD block.
    unsigned long long accepted_source_version_ = 0;
    K_Vectors::UnitaryStarMap rt_unitary_map_;
    std::unique_ptr<ModuleSymmetry::Symmetry_rotation_k> rt_sewing_;
    std::unique_ptr<ModuleRT::UnitaryDmrWorkspace<double>> rt_trial_density_;
    unsigned long long trial_source_version_ = 0;
    std::unique_ptr<K_Vectors> rt_full_grid_;
    std::unique_ptr<ModuleRT::UnitaryFullState> rt_accepted_state_;
    std::unique_ptr<psi::Psi<std::complex<double>>> rt_full_psi_;
    std::unique_ptr<ModuleRT::UnitaryDmrWorkspace<double>> rt_accepted_density_;
    std::unique_ptr<ModuleRT::UnitaryEndpointHamilt> rt_endpoint_hamilt_;
    ct::Tensor common_phase_h_history_ = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
    ct::Tensor common_phase_s_history_ = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
    void prepare_common_phase_history(const UnitCell& ucell, const int electronic_step);
    void transport_image_state(const UnitCell& ucell);
    void weight_dm_rho(const UnitCell& ucell, const int electronic_step, const int iteration);
    void restore_trial_density(const UnitCell& ucell, const int electronic_step, const int iteration);
    void capture_accepted_state(const UnitCell& ucell, const int electronic_step, const int iteration);
    void validate_unitary_field_state(const UnitCell& ucell) const;
    void record_h_closure_diagnostic(const int istep, const int iter, const bool conv_esolver);
};

} // namespace ModuleESolver
#endif // ESV_KS_LCAO_TDDFT_H
