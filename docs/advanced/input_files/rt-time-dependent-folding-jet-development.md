# Time-dependent real-space block folding jets

2026-10-09. Exploratory fixed-lattice, local native-layout reference. No runtime
caller, physical SCF derivative provider, INPUT, cache or history is added.

Input HContainer pointers carry saved-block true-time derivatives HR[0..2]
at a single frame, in the same time unit as A/E/Edot, with Adot=-E. The
derivatives include all physical time dependence already inside the saved
blocks; only the independent refolding phase is factored out.

For each translation, x=E dot Rcart, xd=Edot dot Rcart,
phi=exp(i 2pi k dot R) exp(i A dot Rcart). Native libm and AtomPair BLAS packing
are retained, with translation matching by key rather than insertion order.

$$B=\sum_R H_R\phi_R,$$
$$\dot B=\sum_R(\dot H_R\phi_R-i x_R H_R\phi_R),$$
$$\ddot B=\sum_R[\ddot H_R\phi_R-2i x_R\dot H_R\phi_R
+(-x_R^2-i\dot x_R)H_R\phi_R].$$

The module also returns frozen-phase second derivative
$B_{tt}^{freeze}=\sum_R\ddot H_R\phi_R$ and directional phase shift
$\Delta B=\sum_R i\dot x_R H_R\phi_R$ for common_phase_stage_jet. These are
different from total Bddot; physical_generator_jet needs the total jets.
The mixed term has factor two and cannot be omitted.

Checks require nonnull unrestricted-R sources, identical topology/gamma mode,
local extents/block offsets and layout-owner pointers, matching translations,
allocated nonempty blocks and finite inputs/intermediates/results. Inputs are
read-only; output owns buffers. Empty local blocks are skipped. This does not
validate communicator lifetimes or physical time stamps. No gather/MPI is done.
Both real and complex input types are instantiated; row/column-major layouts
have no padding. This serial reference does not claim runtime acceleration.

Three C++11 GTests use native independent folds of quadratic-in-time blocks
and A(t), five-point differences, both layouts and reversed R insertion order.
Value and frozen curvature match native folds exactly; total first/second and
directional derivatives match differences, zero phase preserves block curvature,
omitting Hdot produces nonzero second-order mixed-term changes. Source values
are unchanged. Topology, null, invalid extents/layout and nonfinite data reject.
The initial zero-result scaffold failed expected numeric assertions before
implementation. Fresh receipt: analysis/quasistatic-defect-theory/cpp-timed-folding-20261009/final/verification.json.

Existing six folding/root/endpoint tests and 45 pure algebra tests are separately
regressed. Native CMake test registration exists, but full-project build/MPI,
physical accepted Hartree/XC/EXX block jets and SCF closure remain open.
Array/vector/complex header includes supply complete owned result types.
No INPUT behavior changed. Next combine compatible time-dependent block data
with root/F/common-phase L2/K/corrected endpoints, without frozen-L0 substitution.
