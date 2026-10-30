# Isolated PBE density-response development probe

This is an exploratory, fixed-cell/ion, nspin=1, NCPP, CPU double complex-PW,
gga_grad=0 interface. It has no INPUT switch, RT caller, or material acceptance.
The already selected backend must be builtin PBE; the probe never selects or
temporarily changes a functional.

`evaluate_pbe_hxc_response_fd` is a development oracle/temporary fallback,
not the final inexpensive response algorithm. It central-differences the
production `evaluate_pbe_hxc_snapshot` on independent `Charge` scratch objects.
The base, positive and negative snapshots account for three potential
evaluations. Signed directions with nonzero integral are retained unchanged;
the nonlinear core density is fixed, and Hartree keeps production's G=0 gauge.
All potentials are returned in Ry, with owned storage. No energy is published.

Input/scope validity is agreed over the pool before FFTs, epsilon is checked
for pool uniformity, and outputs are collectively checked for finiteness.
The borrowed PW FFT scratch is mutable: this interface is collective and not
reentrant/thread-safe. It does not mutate the candidate's rho/rhog/core,
saved/kinetic buffers, active Hartree energy, or XC runtime configuration.

## First engineering validation

An independent `/tmp/pbe-response-build` was configured from this worktree
with MPI enabled, Libxc disabled, and `BUILD_TESTING=ON`; the other worker's
build directory was not modified. The focused target is
`MODULE_ESTATE_density_potential_response`.

Both native and two-rank CTest entries passed (four focused tests each).
New XC, response and test translation units also passed `mpicxx -std=c++11
-fsyntax-only`; the ordinary focused executable used the project's GNU C++14
build setting. Numerical libraries and OpenMP used one thread in tests.

The real FFT fixture includes a signed nonzero-charge direction, analytic
Fourier Hartree values, fixed NLCC, cache/configuration noninterference,
owned lifetime, repeated calls, and collective invalid-input failures. For
the full `[-0.4,0.4]` density-perturbation interval, exact quadratic bounds on
the gradient norm prove that all builtin local/GGA cutoff branches remain
unchanged (480 active and 32 inactive GGA grid points). Adjacent central-
difference changes were `1.13922e-3`, `2.80916e-4`, `6.99878e-5`, consistent
with second-order epsilon error. An independent noncollinear signed Fourier
direction gave additivity error `1.88207e-11` at epsilon `1e-4`.

These observations support an oracle over this smooth branch region; an
epsilon plateau alone is not a proof of the exact derivative. The next step
is a same-builtin directional kernel for production LDA v and GGA v1/v2,
compared to this independent production-potential oracle. Existing Libxc fxc
does not establish derivative consistency with builtin PBE's thresholds.
