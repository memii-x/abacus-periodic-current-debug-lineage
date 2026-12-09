#ifndef IMAG_TIME_LCAO_AO_H
#define IMAG_TIME_LCAO_AO_H

#include "imag_time_hybrid.h"
#include "source_base/vector3.h"

class Grid_Driver;
class K_Vectors;
class LCAO_Orbitals;
class Parallel_Orbitals;
class Position_op;
class TwoCenterIntegrator;
class UnitCell;
class unkOverlap_lcao;
namespace hamilt { template <typename T> class HContainer; }

namespace module_rt
{
ModuleBase::ComplexMatrix gather_lcao_square(const Parallel_Orbitals& layout,
                                            const std::complex<double>* local,
                                            bool column_major);

// Gather a dense block only on the k-point owner; other ranks return empty.
ModuleBase::ComplexMatrix gather_lcao_square_owner(const Parallel_Orbitals& layout,
                                                   const std::complex<double>* local,
                                                   bool column_major, int owner);

std::array<int, 3> full_lcao_mp_mesh(const K_Vectors& kv);

struct LcaoForwardLink
{
    int axis;
    int left;
    int right;
    ModuleBase::Vector3<double> displacement;
};

std::vector<LcaoForwardLink> static_lcao_links(const UnitCell& cell, const K_Vectors& kv,
                                             const std::array<double, 3>& field_ha);

void prepare_static_lcao_moments(unkOverlap_lcao& moments,
                                 const UnitCell& cell,
                                 const K_Vectors& kv,
                                 const Grid_Driver& grid,
                                 const LCAO_Orbitals& orbitals,
                                 const Parallel_Orbitals& layout);

CrossKLinks gather_static_lcao_links(unkOverlap_lcao& moments,
                                     const UnitCell& cell,
                                     const K_Vectors& kv,
                                     const Parallel_Orbitals& layout,
                                     const std::vector<LcaoForwardLink>& links);

CrossKLinks gather_static_lcao_link_derivatives(unkOverlap_lcao& moments,
                                                const UnitCell& cell,
                                                const K_Vectors& kv,
                                                const Parallel_Orbitals& layout,
                                                const std::vector<LcaoForwardLink>& links,
                                                int atom,
                                                int direction);

KSpaceMatrices gather_static_lcao_dipole(const UnitCell& cell,
                                         const K_Vectors& kv,
                                         const Parallel_Orbitals& layout,
                                         const hamilt::HContainer<std::complex<double>>& overlap,
                                         Position_op& position,
                                         const std::array<double, 3>& field_ha);

HybridFieldGeometry gather_static_lcao_ao_derivatives(const UnitCell& cell,
                                                     const K_Vectors& kv,
                                                     const Parallel_Orbitals& layout,
                                                     const hamilt::HContainer<std::complex<double>>& overlap,
                                                     const TwoCenterIntegrator& overlap_integral,
                                                     Position_op& position,
                                                     const std::array<double, 3>& field_ha,
                                                     int atom,
                                                     int direction);
// Direct contraction of all Cartesian field derivatives, in Ha/bohr.
// Native overlap forces already account for the stationary constraint EDM.
std::array<double, 3> static_lcao_field_force(
    const UnitCell& cell, const K_Vectors& kv, const Parallel_Orbitals& layout,
    const hamilt::HContainer<std::complex<double>>& overlap,
    const TwoCenterIntegrator& overlap_integral, Position_op& position, unkOverlap_lcao& moments,
    const std::vector<LcaoForwardLink>& links, const std::array<double, 3>& field_ha,
    const HybridFieldGeometry& adjoint, int atom, const ImagTimeExecution& execution);
} // namespace module_rt

#endif
