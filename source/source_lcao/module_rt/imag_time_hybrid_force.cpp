#include "imag_time_hybrid_force.h"

#include <stdexcept>

namespace module_rt
{
namespace
{
using Matrix = ModuleBase::ComplexMatrix;

double contract(const KSpaceMatrices& adjoint, const KSpaceMatrices& derivative)
{
    if (adjoint.size() != derivative.size())
    {
        throw std::invalid_argument("sHG force derivative must match its full k layout");
    }
    double contraction = 0.0;
    for (std::size_t ik = 0; ik < adjoint.size(); ++ik)
    {
        const Matrix& left = adjoint[ik];
        const Matrix& right = derivative[ik];
        if (left.nr != right.nr || left.nc != right.nc)
        {
            throw std::invalid_argument("sHG force derivative has an inconsistent AO block");
        }
        for (int i = 0; i < left.size; ++i)
        {
            contraction += std::real(std::conj(left.c[i]) * right.c[i]);
        }
    }
    return contraction;
}
} // namespace

double HybridForceTerms::total() const
{
    return material + ionic + source_dipole + field_metric + field_link + constraint_metric;
}

HybridForceTerms imag_time_hybrid_force(const ImagTimeHybridResult& state,
                                       const HybridFieldGeometry& derivative,
                                       const double material_derivative,
                                       const double ionic_force)
{
    const HybridFieldGeometry& adjoint = state.field.geometry_adjoint;
    if (state.occupied.empty() || state.multipliers.size() != state.occupied.size()
        || derivative.metric.size() != state.occupied.size())
    {
        throw std::invalid_argument("sHG stationary force requires a converged state and full metric derivatives");
    }
    const double weight = 1.0 / state.occupied.size();
    HybridForceTerms force;
    force.material = -material_derivative;
    force.ionic = ionic_force;
    force.source_dipole = -weight * contract(adjoint.source_dipole, derivative.source_dipole);
    force.field_metric = -weight * contract(adjoint.metric, derivative.metric);
    force.field_link = 0.0;
    for (int axis = 0; axis < 3; ++axis)
    {
        force.field_link -= weight * contract(adjoint.cross_overlap[axis], derivative.cross_overlap[axis]);
    }
    force.constraint_metric = 0.0;
    for (std::size_t ik = 0; ik < state.occupied.size(); ++ik)
    {
        const Matrix& occupied = state.occupied[ik];
        const Matrix orbital_adjoint = ModuleBase::transpose(occupied, true);
        const Matrix metric_response = orbital_adjoint * derivative.metric[ik] * occupied;
        const Matrix constraint = state.multipliers[ik] * metric_response;
        force.constraint_metric += weight * std::real(ModuleBase::trace(constraint));
    }
    return force;
}
} // namespace module_rt
