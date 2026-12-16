#ifndef MODULE_RT_ENDPOINT_OVERLAP_H
#define MODULE_RT_ENDPOINT_OVERLAP_H

#ifdef __MPI
#include "unitary_endpoint_hamilt.h"

class Parallel_Orbitals;
class UnitCell;
namespace hamilt { template<class T> class HContainer; }

namespace module_rt
{
// Stack view for one synchronous force call. The accepted occupations are those
// of the restored grid, not the representative bands in the host ElecState.
class EndpointForceView final : public hamilt::Hamilt<std::complex<double>>
{
  public:
    using Scalar = std::complex<double>;
    EndpointForceView(ModuleRT::UnitaryEndpointHamilt& endpoint,
                      const psi::Psi<Scalar>& wave, const ModuleBase::matrix& weights)
        : endpoint_(endpoint), wave_(wave), weights_(weights)
    {
    }

    void updateHk(int k) override { endpoint_.updateHk(k); }
    void matrix(hamilt::MatrixBlock<Scalar>& h, hamilt::MatrixBlock<Scalar>& s) override
    {
        endpoint_.matrix(h, s);
    }

    bool enabled(const Parallel_Orbitals& layout, const K_Vectors& points) const;
    void contract(ModuleBase::matrix& force, const K_Vectors& points,
                  const Parallel_Orbitals& layout, const UnitCell& cell,
                  const std::vector<hamilt::HContainer<double>*>& gradients,
                  const ModuleBase::Vector3<double>& electric_ry);

  private:
    ModuleRT::UnitaryEndpointHamilt& endpoint_;
    const psi::Psi<Scalar>& wave_;
    const ModuleBase::matrix& weights_;
};
} // namespace module_rt
#endif
#endif
