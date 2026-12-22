#ifndef MODULE_RT_TRAVELING_NONLOCAL_H
#define MODULE_RT_TRAVELING_NONLOCAL_H

#include <array>
#include <complex>
#include <memory>
#include <vector>

class UnitCell;
class Grid_Driver;
class Parallel_Orbitals;
class LCAO_Orbitals;
class TwoCenterIntegrator;
class Position_op;
namespace hamilt { template<class T> class HContainer; }

namespace module_rt
{
class TravelingNonlocal
{
  public:
    using Complex = std::complex<double>;
    TravelingNonlocal(const UnitCell& cell, const Grid_Driver& grid, const Parallel_Orbitals& layout,
                      const LCAO_Orbitals& orbitals, const TwoCenterIntegrator& overlap,
                      Position_op& position, int radial, int angular);
    ~TravelingNonlocal();
    const hamilt::HContainer<Complex>& hamiltonian() const;
    const hamilt::HContainer<Complex>& velocity(int direction) const;
    void add_hamiltonian(hamilt::HContainer<Complex>& target) const;
    void add_velocity(hamilt::HContainer<Complex>& target, int direction) const;

  private:
    std::unique_ptr<hamilt::HContainer<Complex>> h_;
    std::array<std::unique_ptr<hamilt::HContainer<Complex>>, 3> v_;
};
}
#endif
