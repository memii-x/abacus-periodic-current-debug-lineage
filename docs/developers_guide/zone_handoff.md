# Full-zone CPU propagation with an accepted-state handoff

The CPU implementation targets complex, mixed-gauge spinor LCAO NVE with
frozen occupied weights and on-site U. The existing input controls the
trajectory, field and convergence. There are no new INPUT keywords.

## Execution

Use an MPI and OpenMP build with MKL ILP64 and the matching ILP64
LIBXSMM library for the tested configuration. Configure
`ABACUS_GINT_XSMM_ROOT` with that install. Retain the original full-zone
k list and orbital distribution for restart. The CoF2 test uses four MPI
ranks per trajectory, eight threads per rank, the original noncollinear
8 by 8 by 12 mesh and a 60 by 60 by 40 real-space grid.

The runtime options used together for this path are

```sh
export ABACUS_RT_ZONE=feedback ABACUS_RT_INTERVAL=planes_series
export ABACUS_RT_GRID=xsmm ABACUS_RT_CURRENT=zone ABACUS_RT_FORCE=zone
export ABACUS_RT_FOLD=off TD_HANDOFF=fast ABACUS_RT_PREDICT=joint
```

Within each ionic interval, an owner retains its accepted occupied columns,
overlap and real-space maps. Changing geometry starts a new interval.
The host still computes the converged on-site occupation, arrival Hamiltonian,
full current and force. The energy contraction uses the accepted density.
The last step of each interval and every snapshot materialize the state
needed for force or restart. A new interval and a replay begin with host
data. No temporary work buffer is a checkpoint.

With `ABACUS_RT_PREDICT=off`, acceptance and the fast handoff still work.
With `joint`, the first guess can also use the three preceding accepted
states in the same geometry. The optional correction uses a rejected full
trial as its anchor, 96 global k points and 288 high-resolution grid blocks.
Specifying `trace` requests observations only. All acceptance iterations
use the full k mesh and original stopping threshold. The probe mesh and
the handoff are enabled independently. A slab may contribute zero local
samples and still participates in the density reduction.

The predictor can change the last few digits of a converged trajectory.
Record the mode at the segment boundary. Compare the replayed observables
against the old endpoint, discard the repeated sample when joining the
two segments and keep the absolute time index, release step and velocities.
Do not change the number of BLACS ranks when reading a saved endpoint.
Tests of the grid rule and the supported mode combinations are in
`source/source_lcao/module_rt/test/test_zone_sampling.cpp`.
