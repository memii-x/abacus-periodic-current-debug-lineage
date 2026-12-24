# Static finite field and TD10

This opt-in integration ports the fixed-cell HG solver from the b920bc4a-based u6 candidate to the TD10 solver. Normal diagonalization and the existing shg_imag_time implementation remain separate. Do not enable both initializers.

Use CPU LCAO, one k pool, full complex k mesh, fixed integer populations, double grid precision and symmetry -1. Use scf_algorithm hg_it with calculation scf or relax and hg_dc_field in Cartesian V/Angstrom. hg_it_step controls the starting trial length and hg_it_thr the occupied residual in Ry. The density check uses scf_thr. The static electronic gradient and field force use the same occupied links. Use only a converged final geometry with its corresponding binary orbitals.

For a fresh fixed-ion run use scf_algorithm hg_rt, esolver_type tddft, calculation md, td_stype 2 and the same geometry, k mesh, model and field. Keep the original lattice scale. Use init_wfc file binary and a clean read_file_dir containing the final, unindexed wavefunctions. An additional applied field must vanish at the origin. The initial state is checked for stationarity without a virtual propagation step. From the next step the regular TD10 propagator selects the backend. Check the HG_HANDOFF_ACCEPT, HG_RT_ACCEPT and RT_ZONE_AUTO records independently.

HG spinor onsite U requires the full complex trial density with its current phase, also when computing forces. It retains the host trial path while the distributed path lacks that representation. This restriction does not apply to ordinary TD10 SOC+U. Finite-field stress, arbitrary fractional populations and moving-ion HG handoff are outside this interface.

The port retains the solver log, root rank, read directory and two-Fermi status from the existing runtime context. Other changes reuse local input references to keep the dependency count down. The Kohn-Sham solver owns the static geometry and the RT solver owns the propagated state.
