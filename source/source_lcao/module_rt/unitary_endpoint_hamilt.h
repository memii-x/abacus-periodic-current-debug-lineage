#ifndef MODULE_RT_UNITARY_ENDPOINT_HAMILT_H
#define MODULE_RT_UNITARY_ENDPOINT_HAMILT_H

#include "source_hamilt/hamilt.h"
#include "unitary_full_state.h"

class Parallel_Orbitals;

namespace ModuleRT
{
// Owning matrix-only endpoint provider for existing observable consumers.
// Not a propagation Hamiltonian. Caller supplies independently constructed
// full-grid H/S from this exact accepted source; no covariance is assumed here.
// Layout/communicator must outlive this view. Calls are collective on its AO grid.
class UnitaryEndpointHamilt : public hamilt::Hamilt<std::complex<double>>
{
public:
    UnitaryEndpointHamilt(const UnitaryFullState& state, const UnitaryStateIdentity& matrix_source,
        const K_Vectors& full_grid, const Parallel_Orbitals& layout,
        const std::vector<std::vector<std::complex<double>>>& h,
        const std::vector<std::vector<std::complex<double>>>& s);
    void require_source(const UnitaryFullState& state) const;
    const UnitaryStateIdentity& identity() const { return identity_; }
    void updateHk(const int ik) override;
    void matrix(hamilt::MatrixBlock<std::complex<double>>& h,
                hamilt::MatrixBlock<std::complex<double>>& s) override;

private:
    const Parallel_Orbitals& layout_;
    UnitaryStateIdentity identity_;
    std::vector<int> layout_key_;
    std::vector<ModuleBase::Vector3<double>> full_points_;
    std::vector<std::vector<std::complex<double>>> h_;
    std::vector<std::vector<std::complex<double>>> s_;
    int active_ = 0;
};
}
#endif
