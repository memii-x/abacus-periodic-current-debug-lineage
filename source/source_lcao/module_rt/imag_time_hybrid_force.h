#ifndef IMAG_TIME_HYBRID_FORCE_H
#define IMAG_TIME_HYBRID_FORCE_H

#include "imag_time_hybrid.h"

namespace module_rt
{
struct HybridForceTerms
{
    double material;
    double ionic;
    double source_dipole;
    double field_metric;
    double field_link;
    double constraint_metric;

    double total() const;
};

// One Cartesian derivative at fixed cell. The scalar material derivative
// includes explicit KS, SOC and Hubbard projector terms at fixed C.
HybridForceTerms imag_time_hybrid_force(const ImagTimeHybridResult& state,
                                       const HybridFieldGeometry& derivative,
                                       const double material_derivative,
                                       const double ionic_force);
} // namespace module_rt

#endif
