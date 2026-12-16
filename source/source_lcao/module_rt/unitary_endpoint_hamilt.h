#ifndef MODULE_RT_UNITARY_ENDPOINT_HAMILT_H
#define MODULE_RT_UNITARY_ENDPOINT_HAMILT_H

#include "source_hamilt/hamilt.h"
#include "unitary_full_state.h"

class Parallel_Orbitals;
class UnitCell;
namespace module_rt { template <typename TR> class RealSpaceHSHistory; }

namespace ModuleRT
{
// Contract matching rank-local, weighted full-zone DMK and H(k) blocks.
double endpoint_band_energy(const Parallel_Orbitals& layout,
                            const std::vector<std::vector<std::complex<double>>>& dmk,
                            const std::vector<const std::complex<double>*>& h);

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
    double band_energy(const UnitaryFullState& state) const;
    const UnitaryStateIdentity& identity() const { return identity_; }
    // Borrow rank-local AO blocks of the already validated physical endpoint.
    const std::vector<std::complex<double>>& local_h(int k) const { return h_.at(k); }
    const std::vector<std::complex<double>>& local_s(int k) const { return s_.at(k); }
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

// Called collectively only when no client requires a physical H(k), S(k).
// A false result requests the full path, including its error checks.
template <typename TR>
bool can_defer_unitary_endpoint(
    const UnitaryFullState& state, const K_Vectors& full_grid,
    const Parallel_Orbitals& layout, const UnitCell& cell,
    const module_rt::RealSpaceHSHistory<TR>& history);

// Existing chronological real-space folding, at this accepted endpoint A.
// The cell must be the same geometry/frame used to capture history and sewing.
// Requires explicit nonzero matching source version; legacy untagged history
// is ineligible. Captured layout keys must match the current AO distribution.
template <typename TR>
std::unique_ptr<UnitaryEndpointHamilt> fold_unitary_endpoint(
    const UnitaryFullState& state, const K_Vectors& full_grid,
    const Parallel_Orbitals& layout, const UnitCell& cell,
    const module_rt::RealSpaceHSHistory<TR>& history);
}
#endif
