#ifndef MODULE_RT_ACCEPTED_CURVATURE_MIDPOINT_H
#define MODULE_RT_ACCEPTED_CURVATURE_MIDPOINT_H

#include "accepted_curvature_time_folding.h"

#include <complex>
#include <cstddef>
#include <vector>

#ifdef __MPI
#include "source_lcao/module_rt/evolve_psi.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#endif

namespace hamilt
{
template <typename T> class HContainer;
}

namespace module_rt
{
// Owning local dense midpoint blocks produced from three accepted HR/SR nodes
// and one current trial.  The result is deliberately separate from
// MidpointMatrices: a caller must still attach the correct BLACS descriptor
// before handing these buffers to the propagator.
struct AcceptedCurvatureMidpoint
{
    std::vector<std::complex<double>> hamiltonian;
    std::vector<std::complex<double>> overlap;
    int rows = 0;
    int columns = 0;
};

AcceptedCurvatureMidpoint build_accepted_curvature_midpoint(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_hamiltonian,
    const hamilt::HContainer<std::complex<double>>& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    double lattice_scale,
    const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& electric_field,
    const ModuleBase::Vector3<double>& field_derivative,
    const ModuleBase::Vector3<double>& field_second_derivative,
    int local_rows,
    int local_columns,
    int hk_type,
    std::size_t spin = 0);

#ifdef __MPI
// Attach a borrowed BLACS descriptor to an owning midpoint buffer. The owner
// must outlive every call that consumes the returned view; this function never
// copies or reallocates the dense blocks.
MidpointMatrices attach_accepted_curvature_midpoint(
    AcceptedCurvatureMidpoint& midpoint, const Parallel_Orbitals& layout);
#endif
}

#endif
