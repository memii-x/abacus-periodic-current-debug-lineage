#ifndef ABACUS_DFTU_SPINOR_STATE_H
#define ABACUS_DFTU_SPINOR_STATE_H

#include "source_estate/module_dm/density_matrix.h"
#include "spinor_hubbard.h"
#include "source_pw/module_pwdft/dftu_base.h"

namespace DFTU_LCAO
{
/** @brief Complex onsite density and its derivative at the same HG endpoint.
 * The projected spin and orbital indices form a single correlated subspace.
 */
struct SpinorState
{
    using Z = std::complex<double>;
    explicit SpinorState(const hamilt::HContainer<double> &pattern, int nat)
        : density(pattern.get_paraV()), potential(nat)
    {
        std::vector<int> ijrs = pattern.get_ijr_info();
        density.insert_ijrs(&ijrs);
        density.allocate();
    }
    hamilt::HContainer<Z> density;
    std::vector<hamilt::spinor_hubbard::Matrix> potential;
};

inline void refresh_spinor(
    Plus_U_Base &state,
    module_dm::DensityMatrix<std::complex<double>, double> &dm,
    int nat,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>> &phase)
{
    if (!state.spinor_state)
    {
        state.spinor_state = std::make_shared<SpinorState>(*dm.get_dmr_ptr(1), nat);
    }
    dm.cal_dmr_full(&state.spinor_state->density, -1, phase);
    state.set_occmat_stale();
}
} // namespace DFTU_LCAO
#endif
