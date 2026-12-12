#ifndef ESOLVER_KS_LCAO_IMAG_TIME_H
#define ESOLVER_KS_LCAO_IMAG_TIME_H

#include "esolver_ks_lcao.h"
#include "source_lcao/module_rt/imag_time_native_seed.h"

namespace ModuleSymmetry { struct StaticMagneticPlan; }

namespace ModuleESolver
{
class ESolver_KS_LCAO_ImagTime : public ESolver_KS_LCAO<std::complex<double>, std::complex<double>>
{
public:
    void runner(BaseCell& base, int istep) override;
    void cal_force(BaseCell& base, ModuleBase::matrix& force) override;
    void finish_ionic_trial(UnitCell& cell, int istep, bool accepted) override;

protected:
    void before_scf(UnitCell& cell, int istep) override;
    void after_scf(UnitCell& cell, int istep, bool converged) override;

private:
    enum class ElectronicConvergence { intermediate, strict, approximate };
    enum class Initialization { atomic, zero_field_scf, finite_field_restart, saved_seed };
    ElectronicConvergence propagate(UnitCell& cell, int istep, bool strict, Initialization initialization);
    void output_electronic_state(UnitCell& cell, int istep, bool seed_ready);
    ModuleBase::matrix evaluate_force(BaseCell& base);
    void print_force(const ModuleBase::matrix& force) const;
    std::vector<double> ionic_phases_;
    std::vector<double> base_phases_;
    module_rt::IonicFieldImages images_;
    module_rt::IonicFieldImages base_images_;
    std::vector<std::complex<double>> base_coefficients_;
    ElectronicConvergence trial_convergence_ = ElectronicConvergence::intermediate;
    ModuleBase::matrix accepted_force_;
    ModuleBase::matrix field_force_ry_;
    std::shared_ptr<const ModuleSymmetry::StaticMagneticPlan> magnetic_force_plan_;
};
} // namespace ModuleESolver

#endif
