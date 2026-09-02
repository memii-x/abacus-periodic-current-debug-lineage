#ifndef ESOLVER_KS_LCAO_TDDFT_H
#define ESOLVER_KS_LCAO_TDDFT_H
#include "esolver_ks.h"
#include "esolver_ks_lcao.h"
#include "source_base/module_container/ATen/core/tensor.h" // ct::Tensor
#include "source_lcao/module_rt/kernels/cublasmp_context.h"
#include "source_lcao/module_rt/td_info.h"
#include "source_lcao/module_rt/td_moving_gauge.h"
#include "source_lcao/module_rt/velocity_op.h"
#include "source_lcao/module_rt/td_kpoint_symmetry.h"
#include "source_lcao/hamilt_lcao.h"
#include "source_io/module_unk/berryphase.h"

#include <memory>

namespace ModuleESolver
{

template <typename TR, typename Device = base_device::DEVICE_CPU>
class ESolver_KS_LCAO_TDDFT : public ESolver_KS_LCAO<std::complex<double>, TR>
{
  public:
    ESolver_KS_LCAO_TDDFT();

    ~ESolver_KS_LCAO_TDDFT();

    void before_all_runners(UnitCell& ucell, const Input_para& inp) override;

  protected:
    virtual void runner(UnitCell& cell, const int istep) override;

    virtual void hamilt2rho_single(UnitCell& ucell, const int istep, const int iter, const double ethr) override;

    void store_h_s_psi(UnitCell& ucell, const int istep, const int iter, const bool conv_esolver);

    void iter_finish(UnitCell& ucell,
                     const int istep,
                     const int estep,
                     const int estep_max,
                     int& iter,
                     bool& conv_esolver);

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

  private:
    void weight_dm_rho(const UnitCell& ucell);

    bool same_hcontainer_structure(const hamilt::HContainer<TR>* lhs,
                                   const hamilt::HContainer<TR>* rhs) const;

    void cache_bare_endpoint_matrices(
        hamilt::HamiltLCAO<std::complex<double>, TR>* hamilt_lcao);

    void prepare_previous_endpoint_at_midpoint(
        hamilt::HamiltLCAO<std::complex<double>, TR>* hamilt_lcao);

    std::unique_ptr<hamilt::HContainer<TR>> hr_previous;
    std::unique_ptr<hamilt::HContainer<TR>> sr_previous;
    ct::Tensor hk_previous_midphase
        = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
    ct::Tensor sk_previous_midphase
        = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE);
    bool previous_midphase_ready = false;

    std::unique_ptr<berryphase> bp;

    std::unique_ptr<module_rt::TD_KPointSymmetry> td_kpoint_symmetry_;
};

} // namespace ModuleESolver
#endif // ESOLVER_KS_LCAO_TDDFT_H
