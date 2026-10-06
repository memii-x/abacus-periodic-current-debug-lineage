# Berry INPUT and polarization output

```text
berry_phase      1
berry_link_order 2
gdir             0
```

`berry_link_order` selects the LCAO overlap expansion, not the electronic time
propagator. Values 1 (default) and 2 are supported, with MPI-synchronized INPUT
registration. Order 2 requires LCAO. `ABACUS_BERRY_LINK_ORDER` no longer selects
the algorithm; old launch scripts must specify `berry_link_order 2` in INPUT.
Other existing experimental mesh/cache environment controls are unchanged.

`gdir=1/2/3` retains R1/R2/R3 lattice-direction selection. The default is still
3. The new `gdir=0` evaluates all three directions on the same accepted state,
sharing physical orbital tables but rebuilding closed k strings and invalidating
direction-sensitive q contractions as needed. A one-point string still spans
one reciprocal vector: the LCAO link must not use zero momentum transfer.

Polarization details are now written to `OUT.<suffix>/berry_pol.log`, not the
running log, in both static NSCF and LCAO RT. Initialization/configuration messages
and warnings may remain in the running log. Only world rank 0 owns the file;
all ranks still participate in the collective calculation. A new invocation
truncates its output file. RT keeps the stream across MD blocks and geometry
reinitialization, flushes after every sample, and labels each accepted state with
zero-based electronic step and physical time in fs (`step * td_dt`, including
the ground state at step 0). Restart invocation starts a new file; it does not
append silently to an older trajectory.

The original directional P formats/units are retained, with high-precision ionic
and electronic phase values. R1/R2/R3 are lattice contributions, not Cartesian
Px/Py/Pz. For `gdir=0`, the full Cartesian sum is additionally printed:

$$\mathbf P=\frac{a_0}{\Omega}\sum_{j=1}^3
  (p_j^{\mathrm{ion}}+p_j^{\mathrm{elec}})\mathbf a_j.$$

The sum is printed in e/bohr² and C/m². It is still branch-dependent modulo
lattice polarization quanta; no automatic temporal branch-unwrapping is added.
The existing insulating occupied-band and spin-support limitations are not
expanded by the new output selector. Legacy analysis that reads polarization
from running_md.log must be updated to read the new file and sample headers.

Regression coverage includes INPUT metadata/parser/range checks; legacy/all
direction selection; oblique-lattice Cartesian reconstruction; closed-string
rebuilding on asymmetric 2x3x1 meshes; actual distributed production polarization
output parity with independent R1/R2/R3 calls at link order 1 and 2; singleton
closure checked against explicit nonzero-q determinants; repeated output on a
persistent object. These are engineering tests, not material-accuracy or speed
acceptance. Full PBE/HSE builds and CLI checks are recorded outside source Git.

Governance: the stream overload removes repeated global running-stream reads;
the diff-level global-reference budget decreases by 33. Remaining global reads
at static/solver IO boundaries select the world writer and existing output
directory; registration uses the existing Parameter input boundary. Tests save
and restore the global fixture inputs. `<iosfwd>` provides the required standard
ostream declaration without adding a full IO header to the public interface.
