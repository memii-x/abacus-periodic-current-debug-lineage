#ifndef MODULE_RT_ACCEPTED_CURVATURE_CAPTURE_H
#define MODULE_RT_ACCEPTED_CURVATURE_CAPTURE_H

#include "accepted_curvature_history.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <complex>
#include <memory>

namespace module_rt
{
// Explicitly promote one real production H/S container to the complex
// history representation. The returned owner is independent of the source
// and must remain alive for the consuming fold/build call.
std::unique_ptr<hamilt::HContainer<std::complex<double>>> promote_real_curvature_container(
    const hamilt::HContainer<double>& source);

// Convert a real-HR production snapshot to the complex-HR history owner
// without changing topology, layout ownership, or chronology metadata.
void append_accepted_curvature_snapshot(
    AcceptedCurvatureHistory& history,
    const std::vector<const hamilt::HContainer<double>*>& hamiltonians,
    const hamilt::HContainer<double>& overlap,
    const CurvatureHistoryStamp& stamp,
    const CurvatureAcceptance& acceptance);

// Complex production snapshots use the history owner directly.  This overload
// keeps the call site independent of the HamiltLCAO real/complex TR choice.
void append_accepted_curvature_snapshot(
    AcceptedCurvatureHistory& history,
    const std::vector<const hamilt::HContainer<std::complex<double>>*>& hamiltonians,
    const hamilt::HContainer<std::complex<double>>& overlap,
    const CurvatureHistoryStamp& stamp,
    const CurvatureAcceptance& acceptance);
}

#endif
