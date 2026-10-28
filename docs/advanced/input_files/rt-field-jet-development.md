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
