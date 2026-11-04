#ifndef MODULE_RT_PROPAGATION_ENDPOINT_H
#define MODULE_RT_PROPAGATION_ENDPOINT_H

#include "source_base/matrix_block.h"
#include "source_base/vector3.h"
#include <complex>
#include <map>
#include <vector>

class Parallel_Orbitals;
class UnitCell;
namespace hamilt
{
class HamiltBase;
template <typename T> class HContainer;
}
namespace ModuleRT { class SewingTiming; }

namespace module_rt
{
// Borrowed local blocks. Valid until the provider's next prepare() call.
struct EndpointMatrices
{
    ModuleBase::MatrixBlock<std::complex<double>> h;
    ModuleBase::MatrixBlock<std::complex<double>> s;
};

class EndpointMatrixProvider
{
public:
    virtual ~EndpointMatrixProvider() = default;
    // The caller must first update H(k), including its real-space spin buffer.
    virtual EndpointMatrices prepare(int k_index) = 0;
};

// Keep the update and endpoint fold adjacent, before the same k is propagated.
// Null provider preserves ordinary propagation's single updateHk call.
EndpointMatrices prepare_propagation_endpoint(hamilt::HamiltBase& hamiltonian,
    int k_index, EndpointMatrixProvider* provider, ModuleRT::SewingTiming* timing);

// Compatibility fallback for tensor or moving-gauge consumers: retain the old
// all-k endpoint pass before the propagation/moving-gauge preparation pass.
class StoredEndpointMatrices : public EndpointMatrixProvider
{
public:
    StoredEndpointMatrices(hamilt::HamiltBase& hamiltonian,
        EndpointMatrixProvider& source, int k_count, ModuleRT::SewingTiming* timing);
    EndpointMatrices prepare(int k_index) override;

private:
    std::vector<std::vector<std::complex<double>>> h_;
    std::vector<std::vector<std::complex<double>>> s_;
    std::vector<EndpointMatrices> endpoints_;
};

// Invocation-local scratch: no accepted-state, SCF or time-step cache. Values
// are folded afresh after every updateHk; only phase values for identical R
// keys at this immutable A_state/lattice are reused. Scan coverage on every
// prepare so spin/EXX topology changes cannot silently omit a phase key.
template <typename TR>
class RealSpaceEndpointMatrices : public EndpointMatrixProvider
{
public:
    RealSpaceEndpointMatrices(const hamilt::HContainer<TR>& hr,
        const hamilt::HContainer<TR>& sr, const UnitCell& cell,
        const Parallel_Orbitals& layout,
        const std::vector<ModuleBase::Vector3<double>>& k_points,
        const ModuleBase::Vector3<double>& state_a, bool column_major,
        ModuleRT::SewingTiming* timing);
    EndpointMatrices prepare(int k_index) override;
    std::size_t phase_count() const { return phase_.size(); }

private:
    void append_phases(const hamilt::HContainer<TR>& matrix);
    const hamilt::HContainer<TR>& hr_;
    const hamilt::HContainer<TR>& sr_;
    const UnitCell& cell_;
    const Parallel_Orbitals& layout_;
    const std::vector<ModuleBase::Vector3<double>>& k_points_;
    const ModuleBase::Vector3<double> state_a_;
    const bool column_major_;
    ModuleRT::SewingTiming* timing_;
    std::map<ModuleBase::Vector3<int>, std::complex<double>> phase_;
    std::vector<std::complex<double>> h_;
    std::vector<std::complex<double>> s_;
};
}
#endif
