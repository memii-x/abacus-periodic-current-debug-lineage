#ifndef MODULE_RT_OVERLAP_FORCE_VIEW_H
#define MODULE_RT_OVERLAP_FORCE_VIEW_H

#include <complex>
#include <cstddef>
#include <functional>

class Parallel_Orbitals;
namespace ModuleBase { template <typename T> class Vector3; }

namespace module_rt
{
// Synchronous, const borrowed inputs from the actual overlap-force kernel.
// Pointers are valid only during the callback. DMK is its stored Q, not Q^T.
struct OverlapForceView
{
    int ik;
    int nks;
    int spin;
    int direction;
    const Parallel_Orbitals& layout;
    const ModuleBase::Vector3<double>& kvec_d;
    const ModuleBase::Vector3<double>& a_ha;
    const ModuleBase::Vector3<double>& electric_field_ry;
    std::size_t local_size;
    const std::complex<double>* h;
    const std::complex<double>* s;
    const std::complex<double>* dmk;
    const std::complex<double>* b;
    const std::complex<double>* y;
};

// Presence must agree across layout.comm(). Empty means no diagnostic work.
using OverlapForceObserver = std::function<void(const OverlapForceView&)>;
}
#endif
