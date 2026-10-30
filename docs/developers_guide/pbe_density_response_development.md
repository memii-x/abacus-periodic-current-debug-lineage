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
epsilon plateau alone is not a proof of the exact derivative. Existing Libxc
fxc does not establish derivative consistency with builtin PBE's thresholds.

## Same-builtin analytic directional response

`evaluate_pbe_hxc_response` now evaluates the first response without perturbed
potential calls. It uses a private, first-order real dual of the actual
Slater/PW0/PBEx0/PBEc0 potential expressions, preserving the production
constants, including PW's rounded `a=0.031091`. It is intentionally a narrow
PBE probe, not a generic alternative XC architecture. The matching source
expressions live in `xc_lda_exch.cpp`, `xc_lda_corr.cpp`, `xc_gga_exch.cpp`, and
`xc_gga_corr.cpp`; independent production snapshot differences test the copy.

Let $n=\rho+\rho_{core}$, $g=G_h n$, and
$\delta g=G_h\delta\rho$. Core is fixed. The dual uses
$\delta|n|=\operatorname{sign}(n)\delta\rho$ for local scalar expressions,
while $g$ and $\delta g$ retain their signed-density convention. The response is

$$
\delta V_{xc}^{Ry}=2\delta v_{LDA}+2\delta v_1
-D_h\left[2\delta v_2 g+2v_2\delta g\right].
$$

The base-gradient construction follows production's operation order: separate
rho/core FFTs, followed by a reciprocal sum. All FFT buffers are independently
owned. Hartree uses the non-publishing `evaluate_hartree` on the signed
direction. Local/GGA branches match builtin PBE; exact density/gradient cutoff
boundaries are outside the analytic probe's scope and rejected collectively.
No density clipping, charge normalization, or Libxc backend change is made.
The new wrapper repeats the supported snapshot input checks rather than
editing the existing snapshot or evaluating an unnecessary primal potential.

The initial analytic focused executable had seven tests; native and two-rank
CTest entries passed. The three new XC/response/test TUs again passed C++11 syntax
checking; the runtime executable retains the project's GNU C++14 build setting.
Analytic XC versus independent production FD errors at epsilon
`0.1, 0.05, 0.025, 0.0125` were respectively
`9.32957e-5, 2.33079e-5, 5.82597e-6, 1.45643e-6` in global-grid L2 norm.
At epsilon `1e-4`, the error was `9.22737e-11`; spatially varying NLCC core
gave `9.69267e-11`, and the production negative-total-density extension gave
`8.46491e-11`. Analytic noncollinear-direction additivity error was
`1.48462e-16`. Independent Fourier Hartree and nonzero direction-charge
assertions also pass for the analytic entry.

Tests cover exact zero direction, fixed/spatial NLCC, signed base and direction,
scope/cutoff failures agreed over the pool, invalid low-level rho pointers,
configuration/energy/cache noninterference, repeated calls, and analytic owned
results outliving their inputs. This is evidence for the isolated density-to-
potential first response only. It does not validate C-to-rho/Gint integration,
the complete PT/CN propagator, moving S, multi-spin/hybrid response, or material
accuracy. No INPUT/runtime caller is added, so parameter documentation is
unchanged.

A final fail-closed review added an eighth test and intermediate finite gates.
Base/direction reciprocal arrays, gradients, sigma/delta-sigma, local response,
and directional flux are checked collectively before sending a known invalid
quantity into a subsequent FFT. This prevents a NaN gradient from silently
selecting an inactive GGA branch. Finite but extreme (`1e306`) input on one
pool rank is rejected collectively for both a direction and a base density.
The final native/every-rank MPI2 suite passed all eight tests, and the three
changed TUs again passed C++11 syntax checking. Smooth-domain numerical values
above remain unchanged. This hardening is separate from the retained seven-
test analytic snapshot and does not reinterpret finite overflow as a physical
instability.

## Second path derivative, without a Hessian tensor

The independent `codex/pbe-second-response-20261031` branch starts from the
retained first-response commit `5e0ecc90ca`. Its new
`evaluate_pbe_hxc_second_response` takes two signed local-grid directions:

$$
\rho(s)=\rho_0+s\rho_1+\tfrac12s^2\rho_2,
\qquad V_2=DV[\rho_2]+D^2V[\rho_1,\rho_1].
$$

The returned `first` and `second` are **actual derivatives**, not Taylor
coefficients. Primal V0 is omitted so the caller can reuse its independent
snapshot. The two charge-integral fields are the unchanged integrals of rho1
and rho2. The real parameter s has the caller's units: choosing Hartree atomic
time makes rho1/rho2 time derivatives per au/per au squared; this API performs
no fs or Ry-to-Hartree conversion. NLCC core remains fixed.

The four private potential expressions are now CPP-local scalar templates,
instantiated by the original first-order `Dual` or a separate `Jet2`. The
first-response path retains first-order arithmetic and does not compute any
second-order jet. Jet2 stores `(value, first, second)` with actual derivatives.
There is no global AD framework, perturbed-potential call in the analytic
implementation, or complete Hessian tensor.

With $g_i=G_h\rho_i$ (and core included only in $g_0$),

$$
\sigma_1=2g_0\cdot g_1,\qquad
\sigma_2=2|g_1|^2+2g_0\cdot g_2,
$$
$$
\delta^2 h^{Ry}=2\left(v_2''g_0+2v_2'g_1+v_2g_2\right),\qquad
V_{xc,2}^{Ry}=2v_{LDA}''+2v_1''-D_h\delta^2h^{Ry}.
$$

On a fixed-sign density branch, abs(n)' and abs(n)'' each receive sign(n0),
while gradient directions remain signed. Hartree's second response is just
Hartree(rho2), without a rho1-squared term. Pool finite gates cover both
reciprocal directions, all gradients, sigma2, both local/flux outputs and both
returned potentials. Supported backend/geometry/cutoff contracts are unchanged.

The focused suite now has 12 tests: all eight retained first-response tests
and four second-path tests passed natively and on both MPI ranks. The changed
XC/estate/test TUs passed C++11 syntax checking. The acceleration identity
`V2(u,v)-V2(u,0)=V1(v)` has global-grid L2 error `1.44631e-16`;
`V2(0,v)=V1(v)` and independent Fourier Hartree(rho2) also pass.

The two independent derivative oracles are:

1. Central difference of the already validated analytic first JVP at
   base plus/minus epsilon*rho1, with its direction held fixed, plus DV[rho2].
2. Direct production snapshot second difference on the curved density path
   rho0 plus/minus epsilon*rho1 plus epsilon squared*rho2/2.

For epsilon `0.1, 0.05, 0.025, 0.0125`, oracle-1 errors were
`1.26379e-4, 3.15662e-5, 7.88977e-6, 1.97233e-6`; oracle-2 errors were
`2.25398e-4, 5.63093e-5, 1.40748e-5, 3.51856e-6`. Both show the expected
epsilon-squared regime. Fine oracle-1 error is `1.26378e-10` at epsilon
`1e-4`; direct production second-difference error is `2.38054e-8` at epsilon
`0.001`, where second-difference cancellation is stronger. Curvature-only
rho2=0, spatial core, fixed negative sign and noncollinear mixed directions
are also checked. The mixed-direction oracle error is `9.68084e-11`, and the
negative-base first-JVP-difference oracle error is `1.52572e-10`.

For the curved path, sigma(s) is quartic. Tests therefore bound the whole
interval using gradient-norm triangle envelopes and the quadratic density
spread; they do not reuse the earlier linear-path vertex argument. The native
512-point fixture preserves 480 active/32 inactive points in the main scan,
and 504/8 for the spatial-core cases. Signed nonzero integrals, zero directions,
owned lifetime, repeated calls, original caches/configuration/energy,
single-rank invalid rho2 and overflowing sigma2 rejection are covered.

This is an isolated **full nonlinear directional density-to-potential jet**;
its second response no longer drops the density-Hessian term under a weak-field
assumption. It is not yet the complete C-to-rho/Gint/time-dependent propagator,
does not add INPUT/runtime/material activation, and does not establish a
material time-step accuracy result.

The staged governance check reports one non-blocking header-dependency warning:
the added `<utility>` is required by the new public `std::pair` return type and
is intentionally explicit instead of relying on an unrelated transitive include.

## Frozen Gram-tangent Cayley leaf (2026-10-31)

The separate `gram_tangent_cayley_step` primitive prepares a later physical
midpoint solver; it does not replace the existing CN/defect algorithm. Its
inputs are physical Euclidean-frame matrices, with full-rank but unnormalized
midpoint Q and Gram-tangent velocity V. It checks the original tangent residual,
then forms G=Q^dagger Q, Z=Q G^(-1/2), E=V G^(-1/2), B=Z^dagger E and
Y=E-ZB/2. The anti-Hermitian X=YZ^dagger-ZY^dagger retains occupied-space skew
motion and is checked against XQ=V. Whitening is for these factors only; no
potential/density is evaluated on Z, no V projection is applied, and no endpoint
Lowdin normalization is performed. The Cayley exponent is hX, rather than h^3 X.

The low-rank solve shares the old Woodbury arithmetic without changing the old
operation order, default settings or counters. Independent RHS count is allowed,
including linearly dependent columns and more RHS than basis functions. A known
anti-Hermitian dense-generator oracle checks the full-occupied/nonhorizontal,
nonidentity-Gram and partial-occupied cases; a one-dimensional analytic phase
checks h versus h^3. Zero V still passes all input/control/full-rank gates.

The frozen MPI adapter receives already evaluated Q and V on every rank; it
never invokes a density or PBE callback from its root-only solve. It agrees
metadata and the caller-owned nonnegative call index before redistribution,
checks active local finite data/storage collectively, gathers at actual BLACS
(0,0), checks global tangency, and broadcasts any mathematical failure before
scatter. Agreement of the call index does not prove physical k-point identity.
It handles one frozen call at a time with RHS count equal to occupied count,
without storing propagation history or claiming joint nonlinear closure.

Fresh focused checks pass: dense 32 tests (27 old plus 5 new), adapter native
15 (11 old plus 4 new), and both ranks of MPI2 pass all 15. The new MPI tests
cover 2x1 row and 1x2 column layouts with reversed root ownership, globally
valid tangency whose individual row fragments are non-tangent, non-I Gram,
coarse h, sequential tags, single-rank invalid data/controls/tag mismatch,
assembled non-tangency/singular Gram, failure-then-recovery, and empty row/column
shards. Four changed implementation/test translation units also compile into
objects with explicit C++11. Focused runtime binaries use the existing CMake
GNU++14 configuration. No INPUT, runtime caller, material run or scientific
accuracy acceptance is introduced by this engineering leaf.
