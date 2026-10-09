#ifndef MODULE_RT_ACCEPTED_CURVATURE_ERROR_H
#define MODULE_RT_ACCEPTED_CURVATURE_ERROR_H

#include <complex>
#include <vector>

#include "source_hamilt/module_hcontainer/hcontainer.h"

namespace module_rt
{
struct HContainerL2Terms
{
    double squared_difference = 0.0;
    double squared_reference = 0.0;
};

HContainerL2Terms local_hcontainer_l2_terms(
    const hamilt::HContainer<double>& reference,
    const hamilt::HContainer<double>& candidate);

HContainerL2Terms local_hcontainer_l2_terms(
    const hamilt::HContainer<std::complex<double>>& reference,
    const hamilt::HContainer<std::complex<double>>& candidate);

HContainerL2Terms local_hcontainer_l2_terms(
    const std::vector<const hamilt::HContainer<double>*>& reference,
    const std::vector<const hamilt::HContainer<double>*>& candidate);

HContainerL2Terms local_hcontainer_l2_terms(
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& reference,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& candidate);

// Compute a finite, normalized local L2 difference between two H(R) owners.
// For a global MPI value, reduce HContainerL2Terms::squared_difference and
// squared_reference separately, then apply sqrt(sum(diff))/max(1,sqrt(sum(ref))).
double local_hcontainer_l2_residual(
    const hamilt::HContainer<double>& reference,
    const hamilt::HContainer<double>& candidate);

double local_hcontainer_l2_residual(
    const hamilt::HContainer<std::complex<double>>& reference,
    const hamilt::HContainer<std::complex<double>>& candidate);
}

#endif
