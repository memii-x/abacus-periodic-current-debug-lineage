# RT SCF threshold and raw force components

For LCAO RT-TDDFT, `scf_thr` is the initial ground-state SCF density
threshold. `td_scf_thr` is optional: when positive, it is used for every later
RT electronic endpoint. When it is absent or non-positive, propagation keeps
using `scf_thr`.

```text
scf_thr     1e-10       # epsilon_0: initial ground state
td_scf_thr  1e-7        # epsilon_1: RT propagation endpoints
```

The RT runner writes the selected threshold and its phase (`initial` or
`propagation`) to `running_scf.log`.

Set `td_force_components true` together with `cal_force 1` to write
`OUT.ABACUS/td_force_components.tsv`. The file contains one row per atom and
term for each force call, in native Ry/Bohr units:

```text
call  step  atom  term  Fx  Fy  Fz
```

The rows are emitted before net-force removal, crystal-symmetry projection,
and invalid-force clipping. `raw_total` is reconstructed by summing the
reported terms offline; the existing `test_force` human-readable report is
unchanged.
