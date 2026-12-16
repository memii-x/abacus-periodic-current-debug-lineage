#ifndef MODULE_OPERATOR_LCAO_REAL_PROJECTORS_H
#define MODULE_OPERATOR_LCAO_REAL_PROJECTORS_H

#include <complex>

class AdjacentAtomInfo;
class TwoCenterIntegrator;
class UnitCell;
namespace ModuleBase { class matrix; }

namespace hamilt
{
template<class T> class HContainer;

bool real_projectors_requested();
bool real_projector_force(const UnitCell& cell, const TwoCenterIntegrator& integrator,
                          const AdjacentAtomInfo& images, int center, const HContainer<double>& dm,
                          ModuleBase::matrix& force);

inline bool real_projector_force(const UnitCell&, const TwoCenterIntegrator&,
                                 const AdjacentAtomInfo&, int, const HContainer<std::complex<double>>&,
                                 ModuleBase::matrix&)
{
    return false;
}
} // namespace hamilt
#endif
