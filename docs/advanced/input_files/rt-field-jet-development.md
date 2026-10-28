# Continuous electric-field jets for compensation development

The explicit, const `electric_field_jet` query returns E, E-dot and E-double-dot
in Hartree field units, with derivatives per Hartree atomic time. The normalized
shifted-erf profile supplies analytic derivatives. Other profiles report
unsupported; every failed query preserves the supplied output.

For rate k, center t0, amplitude a, and N=1-erfc(k*t0)/2, the derivatives are

$$E'(t)=\frac{ak}{\sqrt{\pi}N}e^{-k^2(t-t_0)^2},\qquad
E''(t)=-\frac{2ak^3(t-t_0)}{\sqrt{\pi}N}e^{-k^2(t-t_0)^2}.$$

The query requires finite positive rate, finite nonnegative center, finite
amplitude/time, and representable intermediate coordinates/results. Logarithmic
derivative magnitudes preserve representable tails with large prefactors;
overflow reports unsupported. The value uses the existing profile evaluation.

`TDFieldManager::electric_field_jet_at_time` sums supported occurrences by
Cartesian direction. Its conservative smooth domain is strictly inside
`(td_tstart*dt, td_tend*dt)`; disabled electric fields return zero jets. File-A
samples are always rejected because stage samples do not determine a continuous
electric field. Queries do not advance the clock, integrate A, change samples,
or mutate restart state. Existing sampling and arrival activation are unchanged.

This API does not supply the true midpoint A or activate a material compensation
provider. Endpoint-average propagation A and true-time midpoint A remain distinct.
No INPUT parameter is added, so generated INPUT metadata is unchanged.

Focused tests compare analytic results to finite differences at rate different
from one, check the physical input-unit conversion, signs/center/tails and extreme
finite scales, and cover direction sums, unchanged manager state and failed-query
output preservation. These are field-function tests, not material acceptance.

On 2026-10-28 the normal CMake target `MODULE_ESTATE_potentials_new` builds and
CTest passes its full 23-GTest suite (one CTest). This includes the new field
queries and existing potential, arrival/restart and Hartree-isolation checks.
An independent read-only review caught the draft second derivative's missing
rate factor and a three-direction test array sized for only two directions;
both were fixed before this run. The final field query was also checked against
large finite prefactors for which an x-only Gaussian-tail cutoff is invalid.
No material trajectory or MPI field-state claim follows from this serial suite.

## Physical-time vector potential within a prepared interval

`TDFieldManager::vector_potential_at_time` is a const query for the current
prepared vector-gauge interval. It anchors at the stored A_left and integrates
the supported continuous field up to the requested time with the existing
Simpson subdivisions. At the right endpoint it reproduces the original node
construction and A_right. It does not change the clock, sampled fields, A state,
restart state or subsequent interval preparation.

The query requires a prepared interval, gauge 1/2, no file-A source, and a time
inside that interval and strictly inside the smooth activation window. The
supported profile query is currently erf (or a disabled constant zero field).
All failures preserve the caller's output. This is a fourth-order quadrature
estimate with the stored endpoint's accumulated integration error, not an exact
analytic A. The production propagation A remains the endpoint average.

Four additional tests verify an independent erf antiderivative, exact right
endpoint consistency, query/order/state preservation and unsupported cases.
Halving dt gives the expected quadratic difference
`A_prop-A_mid=-h*h*E_dot/8+O(h^4)`. The normal field/potential suite now passes
27/27 GTests. This supplies the distinct phase sample needed by the provider;
it does not remove the common-phase stage correction from the defect formula.
