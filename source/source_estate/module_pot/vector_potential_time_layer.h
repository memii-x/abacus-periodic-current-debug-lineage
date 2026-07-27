#ifndef VECTOR_POTENTIAL_TIME_LAYER_H
#define VECTOR_POTENTIAL_TIME_LAYER_H

#include "source_base/vector3.h"

namespace elecstate
{

inline void advance_vector_potential_endpoint(ModuleBase::Vector3<double>& at,
                                              ModuleBase::Vector3<double>& pending_increment)
{
    at = at + pending_increment;
    pending_increment.set(0.0, 0.0, 0.0);
}

} // namespace elecstate

#endif
