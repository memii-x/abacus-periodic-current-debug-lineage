#ifndef TD_OBSERVABLE_SAMPLING_H
#define TD_OBSERVABLE_SAMPLING_H

namespace module_rt
{

/**
 * Decide whether RT observables should be evaluated at an electronic step.
 *
 * All intervals and window bounds are physical times in fs.  A non-positive
 * regular interval means that every electronic step is sampled.  Positive
 * intervals are mapped to the nearest positive number of electronic steps, so
 * a request that is not an exact multiple of td_dt still produces samples.
 * When a complete dense window is enabled, its interval takes precedence while
 * the current time is inside the window.  The caller is responsible for
 * passing a positive electronic time step; input validation enforces that in
 * normal RT-TDDFT runs.
 */
bool should_sample_td_observable(int istep,
                                 double td_dt,
                                 double interval,
                                 double dense_interval,
                                 double dense_start,
                                 double dense_end);

} // namespace module_rt

#endif // TD_OBSERVABLE_SAMPLING_H
