# Native fixed-frame RT continuation

The supported CPU, fixed-ion, semilocal `nspin=1` fixed-sewing path can reuse
ABACUS binary NAO wavefunctions and `Restart_td.txt`. It does not require a
new full-solver checkpoint file. This is an engineering interface; material
accuracy and split-versus-continuous trajectory agreement remain separate
validation tasks.

The restart input uses `init_wfc file binary`, `md_restart true`,
`init_chg atomic`, and `read_file_dir` pointing to the saved endpoint directory.
The native binary writer stores WFC files under its `WFC/` subdirectory; the
existing filename convention encodes zero-based endpoint $q$ as generation
$q+1$. `Restart_td.txt` contains the absolute electronic step and the integrated
vector-potential endpoints. Use the same structure, basis, pseudopotentials,
field profile, timestep, occupied bands, and native representative-k mapping.
The response client additionally checks this provenance before launch.

The native solver reads the saved wavefunctions and field during ordinary
initialization. It then reconstructs the joining endpoint $q$ while holding
the saved wavefunctions fixed. The density, effective potential, accepted
real-space H/S, and next-step Psi/H/S buffers are rebuilt through the existing
RT SCF acceptance code. This joining step does not propagate or diagonalize a
new ground state. Propagation resumes at $q+1$ in the restored physical frame.

Charge extrapolation follows the ordinary restart policy: its history starts
cold and is seeded from the reconstructed joining density. `first-order`
therefore warms up again over the first two continuation steps. This can
change the iteration count and finite-tolerance joining values; preservation
of predictor history or bitwise agreement is not promised.

`prepare_response_native_restart(cell, berry_steps, q)` connects this same
reconstruction to the fixed-ion response worker. Its request selects the
given INPUT structure during parameter initialization, avoiding the ordinary
MD structure-selection step; it does not fabricate ionic restart files.
Ordinary MD entry points retain their existing `Restart_md.txt` and
`STRU_MD_*` requirements. Sampling uses absolute electronic steps, so include
$q$ when a joining Berry sample is needed.

`write_response_native_restart(cell, directory, is_world_root)` writes the currently accepted
representative coefficients through the standard binary WFC writer and saves
the manager's native field restart. The caller creates an empty explicit
directory and records the completed file set. Full/reduced branch mappings
are reconstructed from the same input; no full-BZ mother remapping is inferred
at finite time. Accepted source counters are local to the new solver process.

The narrow support gate additionally requires double precision, an audited
CPU LCAO solver, norm-conserving pseudopotentials, integrated sHG endpoints,
LDA/PBE/PBEsol, and `chg_extrap none` or `first-order`. EXX, SOC, mobile ions,
stress, generic matrix restart, and file-sampled vector potentials remain
outside this connected path. The t=0 mother-image APIs are unchanged.
