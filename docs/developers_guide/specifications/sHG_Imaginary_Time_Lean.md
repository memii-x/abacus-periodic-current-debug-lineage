# sHG strong-field diagnostics and direct force contractions

This development follows the parallel implementation. Validation results are pending.

With explicit `shg_imag_wide_branch=1`, the initial Wilson logarithm cut is recentered within its existing empty eigenphase gap, preserving the unwrapped phases. Only when that boundary gap is less than one tenth of the largest empty gap is the initial chart relocated to the largest gap. Trial states keep the selected branch. Unconditionally choosing the largest gap was rejected: nearly equal gaps allowed independent NaCl positive/negative runs to choose different branches. This prevents the initial cut from splitting an almost degenerate eigenphase group. It does not prove existence of a finite-field stationary state. The strict two-argument frame API retains its principal-branch semantics.

Debug accepted-state direction audits retain the accepted branch and compare several displacement sizes. Rejected trials report energy, residual-floor and domain categories when line search fails. Invalid geometric trials are rejected before material density and potential reconstruction. Energy rejections use safeguarded quadratic interpolation; BB growth is capped at twice the accepted step. Every accepted trial still evaluates the full material objective.

Field forces contract local AO-block adjoints directly. All three Cartesian derivatives share one spatial integral evaluation, and locally present spin channels share that evaluation. Link adjoints are summed over k before evaluating radial derivatives. OpenMP workers never mutate the phase cache or enter MPI. The original full-matrix derivatives remain available as an independent debug reference; native constraint/EDM forces are not added twice.

Production convergence requires orbital residual and density change, plus Hubbard occupation change for +U, for the configured consecutive count. Dipole, charge, magnetization and Hermiticity auxiliary gates apply only with shg_imag_debug. Their diagnostics remain logged. Existing positive shg_imag_dipole_thr values set the debug dipole gate.

Non-owner ranks still hold distinct distributed H(R) blocks. Their updateHk calls are necessary in the current layout and are retained; removing them without redistributing H(R) would drop matrix entries. Later-ion zero-field SCF reuse and field continuation are not implemented here.

The production default is `shg_imag_wide_branch=0`, preserving the original principal-first chart selection. Automatic relocation was rejected by NaCl regression: at finite spectral grids, branch changes also changed the measured response, not only a harmless constant. The strong-field chart is therefore an explicit option requiring its own physical validation, not an unconditional replacement.
