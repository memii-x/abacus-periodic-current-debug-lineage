#ifndef MODULE_RT_ACCEPTED_CURVATURE_ERROR_H
#define MODULE_RT_ACCEPTED_CURVATURE_ERROR_H

#include <complex>

#include "source_hamilt/module_hcontainer/hcontainer.h"

namespace module_rt
{
// Compute a finite, normalized local L2 difference between two H(R) owners.
// The caller must perform the appropriate MPI reduction over its layout before
// using the result as a global CurvatureAcceptance bound.
double local_hcontainer_l2_residual(
    const hamilt::HContainer<double>& reference,
    const hamilt::HContainer<double>& candidate);

double local_hcontainer_l2_residual(
    const hamilt::HContainer<std::complex<double>>& reference,
    const hamilt::HContainer<std::complex<double>>& candidate);
}

#endif
