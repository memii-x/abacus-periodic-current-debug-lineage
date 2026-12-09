#ifndef ESOLVER_KS_LCAO_IMAG_TIME_H
#define ESOLVER_KS_LCAO_IMAG_TIME_H

#include "esolver_ks_lcao.h"

namespace ModuleESolver
{
class ESolver_KS_LCAO_ImagTime : public ESolver_KS_LCAO<std::complex<double>, std::complex<double>>
{
public:
    void cal_force(BaseCell& base, ModuleBase::matrix& force) override;

protected:
    void after_scf(UnitCell& cell, int istep, bool converged) override;

private:
    ModuleBase::matrix field_force_ry_;
};
} // namespace ModuleESolver

#endif
