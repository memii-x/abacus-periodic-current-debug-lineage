# ABACUS sHG Hybrid-Gauge Imaginary-Time Solver
## Engineering Blueprint for periodic finite-field spinor LCAO calculations

**Status:** implementation specification with explicit mathematical conventions  
**Target:** ABACUS LCAO, 3D periodic insulators, `nspin=4`, fully relativistic SOC, Dudarev DFT+U  
**Primary use case:** fixed-cell internal-coordinate relaxation of rutile CoF₂ under a static in-plane electric field, followed by direct restart into `td_stype=2` RT-TDDFT.

---

# 0. Executive decision and non-negotiable mathematical points

The implementation shall start from the existing simplified hybrid-gauge (sHG) representation and its real-time moving-basis equation. It shall **not** implement a separate electric-enthalpy minimizer as the production driver.

However, three distinctions are mandatory:

1. The source `td_pot_hybrid.cpp` supplies the real-space AO dipole/connection block
   \[
   V^{\rm src}_{\mu\nu}(\mathbf k,\mathbf E)=
   \sum_{\mathbf R}e^{i\mathbf k\cdot\mathbf R}
   \mathbf E\cdot\left[
   \langle\phi_{\mu0}|\mathbf r|\phi_{\nu\mathbf R}\rangle
   -\mathbf R S_{\mu\nu}(\mathbf R)\right].
   \]
   It does **not** supply a global k-grid differential operator. Its `contributeHk()` is empty; it builds an HR contribution through `calculate_HR()`.

2. A fixed-real-k representation of the drift equation contains a k-derivative operator. This operator acts on the **whole k-indexed orbital field**, not independently at each k. A k-local matrix exponential is therefore not the requested algorithm.

3. There is no mathematically unique finite-grid derivative satisfying Hermiticity and gauge covariance. Several discrete derivatives can satisfy those constraints. This blueprint selects one concrete implementation: a periodic Fourier/spectral derivative on the full uniform MP mesh, combined with occupied-subspace parallel transport and explicit boundary sewing. A finite-difference SBP implementation may be added later, but it is not interchangeable without a separate convergence test.

The implementation must preserve a variationally consistent discrete operator. It must not claim that a continuum identity automatically holds for an arbitrary finite-difference stencil.

**Important scope qualification:** the spectral commutator closure below establishes AO-space discrete Hermiticity for a fixed AO Bloch frame. It does not, by itself, prove invariance under arbitrary k-dependent occupied-band rotations. The occupied polar-link connection is a separate geometric structure. To claim full \(U(N_{occ})\) covariance of the *propagator*, the implementation must use the link-covariant derivative in the variational field operator and derive its adjoint/force from the same discrete link construction. The source pack does not contain that derivation or a cross-k overlap implementation. Therefore the blueprint specifies the exact algebraic tests and the selected component formulas, but Gate 1 must treat the combined gauge-covariant operator as a blocking mathematical acceptance test; it must not be bypassed by merely gauge-fixing columns. A fully validated production propagator cannot honestly be declared complete from the supplied source files alone.

---

# 1. Conventions and source-grounded sHG equations

## 1.1 Units and Bloch convention

Use atomic units internally for the propagation equations:
\[
e=\hbar=m_e=1,\qquad \mathbf E=-\dot{\mathbf A}.
\]
ABACUS source force/Hamiltonian paths may use Ry and Bohr. Convert exactly once at each interface. The source `td_pot_hybrid.cpp` sets
`Et = efield_ha * 2.0` because its Hamiltonian/force matrices are in Ry.

Use the source-pack ordinary NAO Bloch convention:
\[
\Phi^0_{\mu\mathbf k}=
N^{-1/2}\sum_{\mathbf R}e^{i\mathbf k\cdot\mathbf R}
\phi_{\mu\mathbf R}.
\]
The atom-centre vector \(\boldsymbol\tau_\mu\) is part of the real-space orbital
\(\phi_{\mu\mathbf R}(\mathbf r)=
\phi_\mu(\mathbf r-\boldsymbol\tau_\mu-\mathbf R)\);
it is **not** included in the Bloch phase.

For fractional reciprocal coordinates, every phase uses the corresponding \(2\pi\) convention consistently.

The sHG basis from `02-sHG-midpoint-phase-FORMULAS.md` is
\[
\chi^{\rm sHG}_{\mu\mathbf R}(\mathbf r,t)
=e^{-i\mathbf A(t)\cdot(\mathbf r-\mathbf R)}
\phi_{\mu\mathbf R}(\mathbf r),
\]
\[
\Phi^{\rm sHG}_{\mu\mathbf k}(\mathbf r,t)
=e^{-i\mathbf A(t)\cdot\mathbf r}
\Phi^0_{\mu,\mathbf k+\mathbf A(t)}(\mathbf r).
\]
Thus
\[
S^{\rm sHG}(\mathbf k,t)=S^0(\mathbf k+\mathbf A(t)).
\]
The sHG metric is time dependent even at fixed sHG label \(\mathbf k\).

If an implementation instead uses the atom-centred Bloch convention
\(e^{i\mathbf k\cdot(\mathbf R+\boldsymbol\tau_\mu)}\), it must apply the
corresponding diagonal sewing matrix
\[
(D_{\mathbf G})_{\mu\nu}=\delta_{\mu\nu}
e^{i\mathbf G\cdot\boldsymbol\tau_\mu}.
\]
Do not apply this factor in the ordinary convention above; doing so would double
count the atom-centre phase.

## 1.2 Moving-basis equation

For a time-dependent basis column \(\Phi(t)\), define
\[
S=\Phi^\dagger\Phi,\quad H=\Phi^\dagger\hat H\Phi,\quad
\Xi=\Phi^\dagger\dot\Phi.
\]
The coefficient equation is
\[
iS\dot C=(H-i\Xi)C.
\]
The metric identity is
\[
\dot S=\Xi+\Xi^\dagger,
\]
and norm conservation follows from
\[
\frac{d}{dt}(C^\dagger SC)
=C^\dagger\left[\dot S+i(\mathcal H^\dagger-\mathcal H)\right]C=0,
\quad \mathcal H=H-i\Xi.
\]
The effective coefficient generator \(\mathcal H\) need not be Hermitian
pointwise. Its non-Hermitian part is required by the moving metric.

This is why the implementation must not take the HR matrix from the existing
real-time code and simply exponentiate it in imaginary time.

## 1.3 Drift-frame transformation

For constant field, the real-time drift label obeys
\[
\mathbf k(t)=\mathbf k_0-\mathbf E t.
\]
Let \(C(\mathbf k,t)\) denote the coefficient field represented on a fixed
real-\(\mathbf k\) mesh after reindexing the drift coordinate. By the chain rule,
\[
\frac{d}{dt}c(\mathbf k(t),t)
=\left(\partial_t-\mathbf E\cdot\nabla_{\mathbf k}\right)C(\mathbf k,t).
\]
Starting from the stated drift equation
\[
iS(\mathbf k)\frac{dc}{dt}
=[H_0(\mathbf k)+V^{\rm src}_{\rm hyb}(\mathbf k,\mathbf E)]c,
\]
the fixed-k real-time PDE is
\[
iS\partial_t C=
\left[H_0+V^{\rm src}_{\rm hyb}
+iS\mathbf E\cdot\nabla_{\mathbf k}\right]C.
\]
With \(t=-i\tau\),
\[
\boxed{
\hbar\,\partial_\tau C
=-S^{-1}\left[H_0+V^{\rm src}_{\rm hyb}
+iS\mathbf E\cdot\nabla_{\mathbf k}\right]C.
}
\]
The sign above follows from \(\mathbf k(t)=\mathbf k_0-\mathbf E t\) and
\(\mathbf E=-\dot{\mathbf A}\). Any source convention with the opposite
drift sign must change both signs together.

This equation is a **global k-space PDE**. It is not a set of independent
k-point imaginary-time equations.

---

# 2. Discrete k derivative and exact discrete Hermiticity

## 2.1 Why a unique derivative does not exist

Hermiticity and gauge covariance constrain a discrete derivative but do not
uniquely determine it. A periodic spectral derivative, a compatible SBP
finite-difference derivative, and a derivative obtained from a discrete
variational Berry-link functional are distinct admissible constructions.

The implementation below chooses the periodic spectral derivative because the
mesh is uniform and it gives an explicit skew-Hermitian differentiation matrix.
This is a **specified choice**, not a uniqueness theorem.

## 2.2 Full uniform MP mesh

Let
\[
\mathbf k_{\mathbf j}=
\mathbf k_{\rm shift}+
\sum_{\alpha=1}^3\frac{j_\alpha}{N_\alpha}\mathbf b_\alpha,
\quad j_\alpha=0,\ldots,N_\alpha-1,
\]
with a full uniform mesh, not an irreducible wedge. The k weights are
\(w_{\mathbf j}=1/(N_1N_2N_3)\).

For each reciprocal direction \(\alpha\), construct the periodic Fourier
differentiation matrix \(D_\alpha\). In one dimension, for grid indices
\(j,l\), define
\[
(D_\alpha)_{jl}
=\frac{1}{N_\alpha}
\sum_{m\in\mathcal M_\alpha}
i\,2\pi m\,e^{i2\pi m(j-l)/N_\alpha},
\]
where the mode set is the symmetric Nyquist convention:
- odd \(N_\alpha\): \(m=-(N_\alpha-1)/2,\ldots,(N_\alpha-1)/2\);
- even \(N_\alpha\): use the standard real-valued periodic spectral
  differentiation convention with the Nyquist mode derivative set to zero.

For a 3D mesh, use the tensor-product derivative:
\[
D_\alpha^{(3D)}
=I\otimes\cdots\otimes D_\alpha\otimes\cdots\otimes I.
\]
It satisfies
\[
D_\alpha^\dagger=-D_\alpha,\qquad D_\alpha\mathbf 1=0.
\]
Convert fractional-coordinate derivatives to Cartesian derivatives with the
reciprocal lattice Jacobian. The field contraction must use Cartesian
\(\mathbf E\cdot\nabla_{\mathbf k}\), not a componentwise fractional dot product.

The Nyquist convention, reciprocal-lattice Jacobian and k-point ordering must
be unit-tested. For nonzero MP shifts, the derivative matrix is unchanged by
the uniform shift; only the boundary sewing convention changes.

## 2.3 Discrete multiplication and commutator

Let \(\mathbb S=\operatorname{diag}(S_{\mathbf k_1},\ldots,S_{\mathbf k_{N_k}})\)
be the block-diagonal AO metric over the full k mesh, and let
\(\mathbb D_E=\sum_\alpha E_\alpha D_\alpha^{(3D)}\), acting on the k index
and as identity on AO indices.

Define
\[
\mathbb K_E=i\,\mathbb S\,\mathbb D_E.
\]
Its adjoint is
\[
\mathbb K_E^\dagger=i\,\mathbb D_E\mathbb S,
\]
and therefore
\[
\boxed{
\mathbb K_E-\mathbb K_E^\dagger
=-i[\mathbb D_E,\mathbb S].
}
\]
The commutator is Hermitian because \(\mathbb D_E\) is anti-Hermitian and
\(\mathbb S\) is Hermitian.

The continuum source identity supplied for the AO hybrid block is
\[
V_{\rm hyb}-V_{\rm hyb}^\dagger
=i\,\mathbf E\cdot\nabla_{\mathbf k}S.
\]
The discrete closure condition is consequently
\[
\boxed{
\mathbb V_{\rm hyb}^{d}-
(\mathbb V_{\rm hyb}^{d})^\dagger
=i[\mathbb D_E,\mathbb S].
}
\]
Then
\[
\boxed{
\mathbb H_E^d=
\mathbb H_0+\mathbb V_{\rm hyb}^{d}+\mathbb K_E
=(\mathbb H_E^d)^\dagger.
}
\]
This is the discrete Hermiticity identity to test in code.

## 2.4 How to preserve the existing `tmp_r - dR*S` AO term without double counting

The source `td_pot_hybrid.cpp::cal_HR_IJR()` constructs
\[
V_{\mu\nu}(\mathbf R)
=\mathbf E\cdot\left[
\langle\phi_{\mu0}|\mathbf r|\phi_{\nu\mathbf R}\rangle
-\mathbf R S_{\mu\nu}(\mathbf R)\right].
\]
This is the AO intracell/connection block. It is **not** the k derivative.

Do not replace the whole AO dipole block by the k derivative, and do not add a second copy of the `-dR*S` term. The selected discrete construction is:

1. Build the existing real-space AO block \(V^{\rm src}\) once, exactly as
   `td_pot_hybrid.cpp` does.
2. Fourier transform it to every full-mesh k point.
3. Form its discrete Hermitian part
   \[
   V_H^d=\tfrac12(V^{\rm src}+V^{{\rm src}\dagger}).
   \]
4. Replace only its anti-Hermitian part by the one required by the same
   discrete derivative:
   \[
   \boxed{
   \mathbb V_{\rm hyb}^{d}
   =\mathbb V_H^d+\frac{i}{2}[\mathbb D_E,\mathbb S].
   }
   \]
5. Add \(\mathbb K_E=i\mathbb S\mathbb D_E\) once.

In the alias-free limit, where the Fourier derivative exactly differentiates the
finite real-space overlap Fourier series, this reproduces the continuum
anti-Hermitian identity. If the AO real-space overlap support aliases on the
chosen mesh, the Hermiticity test will expose it; the code must increase the
mesh or use a consistent SBP/link variational discretization. Do not silently
symmetrize the final \(\mathbb H_E^d\), because that could hide a missing term.

The above prescription is the selected **discrete operator closure**. It is
not a claim that arbitrary k-grid differentiation is equivalent to the exact
continuous Berry connection.

## 2.5 Occupied-subspace gauge covariance and polar links

At each k, occupied orbitals may undergo an arbitrary unitary rotation:
\[
C_{\mathbf k}\mapsto C_{\mathbf k}U_{\mathbf k},
\qquad U_{\mathbf k}\in U(N_{\rm occ}).
\]
A raw finite difference of \(C_{\mathbf k}\) is not covariant under
k-dependent \(U_{\mathbf k}\).

For a nearest-neighbour k link \(b\), compute the AO cross-k overlap
\[
S^{(b)}(\mathbf k)
=\langle\Phi_{\mathbf k}|\Phi_{\mathbf k+\mathbf b}\rangle
\]
using the actual NAO Bloch sums and the same Bloch convention as \(S(\mathbf k)\).
Then form the occupied overlap
\[
M(\mathbf k,\mathbf k+\mathbf b)
=C_{\mathbf k}^\dagger S^{(b)}(\mathbf k)C_{\mathbf k+\mathbf b}.
\]
Use its unitary polar factor
\[
\boxed{
Q(\mathbf k,\mathbf k+\mathbf b)
=M(M^\dagger M)^{-1/2}.
}
\]
Do **not** use \(M^{-1}\) as a parallel-transport matrix: it is generally
nonunitary and changes the occupied-frame metric. The transported neighbour
in the frame at k is
\[
\boxed{
\widetilde C_{\mathbf k+\mathbf b}^{(\mathbf k)}
=C_{\mathbf k+\mathbf b}Q^\dagger.
}
\]
For the backward link use the corresponding polar factor and transport into
the same k frame. Then
\[
\nabla_{\mathbf k}^{\rm cov}C_{\mathbf k}
\simeq
\sum_\alpha
\frac{
\widetilde C_{\mathbf k+\mathbf b_\alpha}^{(\mathbf k)}
-\widetilde C_{\mathbf k-\mathbf b_\alpha}^{(\mathbf k)}
}{2\Delta k_\alpha}.
\]
Under \(C_{\mathbf k}\mapsto C_{\mathbf k}U_{\mathbf k}\), the transported
neighbours and central frame transform with the same \(U_{\mathbf k}\).
This gives occupied-frame covariance for the occupied-subspace derivative.

**Critical point:** the two derivatives are not interchangeable:
- the spectral \(D_\alpha\) gives the explicit AO-space commutator closure;
- the polar-link \(
abla^{cov}_k\) gives occupied \(U(N_{occ})\) covariance.

Using the spectral derivative on raw occupied columns is not invariant under
arbitrary k-dependent \(U(N_{occ})\) rotations. Conversely, replacing the
spectral derivative by the occupied polar-link derivative changes the
operator's adjoint and its relation to the AO identity
\(V-V^\dagger=iE\cdot\nabla_k S\).

Therefore the combined propagator must be derived as a single discrete
variational/link operator. It must satisfy both:
1. the full-space discrete adjoint identity; and
2. covariance under independent \(U(N_{occ})\) rotations at every k.

The supplied source pack does not uniquely determine this combined link
operator. Codex must implement the polar-link transport and the spectral
commutator test as separate unit-tested components, then only combine them
after a discrete variational derivation passes the two identities. Do not
claim full gauge covariance from column parallel transport alone.

## 2.6 BZ boundary sewing

For the ordinary Bloch convention \(e^{i\mathbf k\cdot\mathbf R}\),
\(\Phi^0_{\mathbf k+\mathbf G}=\Phi^0_{\mathbf k}\), so coefficient sewing is
identity in the ideal full basis. If the implementation uses the
atom-centred convention, apply
\(D_{\mathbf G}=\operatorname{diag}(e^{i\mathbf G\cdot\tau_\mu})\)
and the corresponding coefficient inverse. The same sewing must be applied
inside the spectral derivative and polar-link construction.

No irreducible-k-only mesh is allowed in the first implementation. Expand to
the full mesh before constructing \(D_\alpha\).

---

# 3. Spinor imaginary-time propagation with SOC and Dudarev U

## 3.1 Spinor matrix layout

For `nspin=4`, each spatial NAO has two spinor components. Use the existing
global atom-local ordering `2 * orbital + spin` documented in
`05-rt-spinor-hybrid-force.md`.

The metric and scalar electric field operator are spin diagonal:
\[
\mathbb S_{\rm sp}=\mathbb S_{\rm AO}\otimes I_2,\qquad
\mathbb V_{\rm hyb,sp}=\mathbb V_{\rm hyb,AO}\otimes I_2.
\]
The KS Hamiltonian is a full complex spinor matrix:
\[
H_{\rm KS}=
\begin{pmatrix}
H_{\uparrow\uparrow}&H_{\uparrow\downarrow}\\
H_{\downarrow\uparrow}&H_{\downarrow\downarrow}
\end{pmatrix},
\]
including fully relativistic SOC and the complete noncollinear DFT+U potential.

Never treat the four real Pauli-DMR components as four independent spin
channels. The hybrid dipole force contracts the full complex spin block and
is spin diagonal in the dipole operator, as in the supplied source.

## 3.2 Global generalized gradient flow

Collect all k points and occupied spinor columns into \(\mathbb C\). The
discrete equation is
\[
\hbar\partial_\tau\mathbb C
=-\mathbb S^{-1}\mathbb H_E^d[\mathbb C]\mathbb C
+\mathbb C\Lambda,
\]
where the last term is the occupied-subspace constraint multiplier. The
constraint is
\[
\mathbb C^\dagger\mathbb S\mathbb C=I
\]
in the global k-band direct sum, with the physical k weights included
consistently. In a formulation preserving independent k occupations, use the
corresponding block constraints and do not mix different k occupations.

For a variationally consistent implementation, use a tangent-space projected
gradient:
\[
G=\mathbb S^{-1}\mathbb H_E^d\mathbb C
-\mathbb C\,\operatorname{Herm}
(\mathbb C^\dagger\mathbb H_E^d\mathbb C),
\]
with the exact projection generalized to the weighted global metric.
The production implementation shall compute the projection from the
generalized Stiefel constraint rather than assuming \(S=I\).

## 3.3 Recommended integrator

Use **preconditioned, line-searched projected gradient flow** for the first
implementation. Do not start with a non-Hermitian k-local Crank–Nicolson
propagator. Do not start with Chebyshev propagation until the global operator
has passed the Hermiticity and spectrum tests.

For step \(m\):
\[
Y_m=\mathcal P_{\rm tangent}
\left[\mathbb P^{-1}G_m\right],
\quad
C_{\rm trial}=C_m-\alpha_mY_m.
\]
Then perform S-metric polar/Löwdin retraction:
\[
M=C_{\rm trial}^\dagger\mathbb S C_{\rm trial},
\qquad
C_{m+1}=C_{\rm trial}M^{-1/2}.
\]
Choose \(\alpha_m\) by backtracking until the discrete objective associated
with the same discrete operator decreases and the residual decreases.
The objective may be used internally for line search; this does not require
exposing or invoking an electric-enthalpy minimizer as a separate user-facing
module. The discrete operator and the objective must be variationally
consistent.

Preconditioner:
\[
\mathbb P^{-1}_{\mathbf k}
=\left[I+\eta\,T_{\rm kin}(\mathbf k)\right]^{-1}
\]
in the S-orthonormalized AO representation. Choose \(\eta\) by a short
spectral estimate and line search, not by a fixed universal number.

A generalized implicit midpoint/CN step is an allowed later optimization:
\[
\left(\mathbb S+\frac{\Delta\tau}{2\hbar}\mathbb H_E^d\right)C_{m+1}
=
\left(\mathbb S-\frac{\Delta\tau}{2\hbar}\mathbb H_E^d\right)C_m,
\]
followed by S-metric retraction. This formula is only stable as a descent
iteration when the operator is Hermitian positive after a harmless spectral
shift and the retraction/line search is retained. It is not a unitary CN step.
There is no universal explicit \(\Delta\tau\) stability bound independent of
the largest eigenvalue; estimate the spectral radius and enforce a
backtracking descent test. Do not write a fictitious fixed \(\Delta\tau\)
guarantee into the code.

## 3.4 Density, SOC and DFT+U update

From the full spinor coefficients:
\[
D_{\mathbf k}=C_{\mathbf k}f_{\mathbf k}C_{\mathbf k}^\dagger,
\quad
N_e=\sum_{\mathbf k}w_{\mathbf k}\operatorname{Tr}
[S_{\mathbf k}D_{\mathbf k}].
\]
Build the complete complex spinor real-space DMR using the ABACUS storage
convention. The source pack states that `cal_dmr_full` transposes storage to
row-major atom pairs without conjugating entries and that the explicit-phase
overload applies the supplied hybrid phase once.

For each correlated atom, construct the full spin-orbital occupation matrix
\(n^I_{m s,m's'}\) using the existing DFT+U projector convention. Dudarev:
\[
E_U=\frac{U_{\rm eff}}2\sum_I
\operatorname{Tr}[n^I-(n^I)^2],
\qquad
V_U^I=U_{\rm eff}\left(\frac12I-n^I\right).
\]
Use the complete Hermitian spinor occupation matrix, not only the three
magnetization components.

Mix the state variables with separate controlled mixers:
\[
D^{m+1}=(1-\alpha_D)D^m+\alpha_D D_{\rm out}^{m+1},
\]
\[
n^{I,m+1}=(1-\alpha_U)n^{I,m}+\alpha_U n_{\rm out}^{I,m+1}.
\]
After mixing, Hermitize \(D\) and \(n^I\), preserve electron number, and
reconstruct a positive semidefinite occupation matrix within numerical
tolerance. Use a smaller \(\alpha_U\) than \(\alpha_D\) initially and reduce
it adaptively if the U occupation residual oscillates. The final accepted
density and U matrix must be recomputed from the accepted orbitals; do not
leave a mixed density inconsistent with the saved WFC.

## 3.5 Hard convergence criteria

All criteria must hold for at least 5 consecutive accepted iterations:

- projected orbital residual:
  \[
  r_{\rm orb}=
  \|\mathcal P_{\rm tangent}(\mathbb S^{-1}\mathbb H_E^d C)\|_F
  <10^{-9}\ {\rm Ha}
  \]
  per normalized occupied orbital (scale the implementation's norm
  consistently);
- relative density residual:
  \[
  \|D^{m+1}-D^m\|_S/\max(1,\|D^{m+1}\|_S)<10^{-9};
  \]
- maximum correlated-site occupation residual:
  \[
  \max_I\|n_I^{m+1}-n_I^m\|_F<10^{-8};
  \]
- electron number error \(<10^{-10}\) electron/cell;
- field polarization/dipole change \(<10^{-9}\) in the code's documented
  polarization units per cell;
- total spin magnetization change \(<10^{-8}\ \mu_B\)/cell;
- discrete Hermiticity error \(<10^{-12}\) in double precision for the
  operator construction test, and \(<10^{-10}\) after distributed assembly.

These are target acceptance thresholds; if ABACUS's production precision or
parallel reductions impose a higher floor, report the measured floor rather
than silently weakening the criterion.

---

# 4. Static-field forces and reuse of the existing hybrid force

## 4.1 What the supplied source actually implements

`td_pot_hybrid_fs.cpp::cal_force_stress()`:
- uses the full complex DMR for the spinor path;
- contracts the scalar dipole operator only between equal spin indices;
- takes the real charge trace;
- calls `r_calculator->get_psi_r_gradpsi(...)` for the two atom-centre derivatives.

`force_stress_lcao.cpp::cal_operator_fs()`:
- computes the ordinary EDM with `edm_cal.cal_edm(...)`;
- skips ordinary `Overlap::cal_force_stress()` when `td_stype == 2`;
- calls `cal_foverlap_rt(...)` instead;
- for `nspin=4`, constructs a full complex DMR with `cal_dmr_full(..., phase)` and passes it to hybrid and nonlocal force kernels.

This is an RT endpoint force path. The source pack's `05-rt-spinor-hybrid-force.md` explicitly says its fixed-coefficient dipole finite-difference test is not a total-force derivative of a normalized evolving state, and that matched full-force finite-difference validation is not present.

Therefore, the existing code does not establish that the RT force equals the static finite-field Born–Oppenheimer force of the proposed global k-coupled imaginary-time problem.

## 4.2 General exact stationary-force identity

For a discrete generalized variational problem
\[
\mathbb H_E(\mathbf R)\mathbb C
=\mathbb S(\mathbf R)\mathbb C\Lambda,
\qquad
\mathbb C^\dagger\mathbb S\mathbb C=I,
\]
with occupation matrix \(f\), the stationary derivative is
\[
\boxed{
F_{I\alpha}
=-\operatorname{ReTr}\left[
f\,\mathbb C^\dagger
(\partial_{R_{I\alpha}}\mathbb H_E)\mathbb C
\right]
+\operatorname{ReTr}\left[
f\Lambda\,
\mathbb C^\dagger
(\partial_{R_{I\alpha}}\mathbb S)\mathbb C
\right]
+F_{I\alpha}^{\rm ion}
}
\]
with the obvious generalized form when \(\Lambda\) is not diagonal in occupied
band/k indices. Equivalently, define the global energy-weighted density
\[
\mathbb E_{\rm DM}=\mathbb C f\Lambda\mathbb C^\dagger.
\]
The overlap term is a contraction with \(\partial_R\mathbb S\). The sign in
the code must be matched to ABACUS's force convention.

For the selected global operator
\[
\mathbb H_E=
\mathbb H_0+\mathbb V_{\rm hyb}^{d}
+i\mathbb S\mathbb D_E,
\]
and a geometry-independent spectral derivative matrix \(\mathbb D_E\),
\[
\boxed{
\partial_R(i\mathbb S\mathbb D_E)
=i(\partial_R\mathbb S)\mathbb D_E.
}
\]
Thus the explicit k-derivative contribution to the force is
\[
\boxed{
\Delta F_{I\alpha}^{(k{\rm -metric})}
=-\operatorname{ReTr}\left[
f\,\mathbb C^\dagger
i(\partial_{R_{I\alpha}}\mathbb S)\mathbb D_E
\mathbb C
\right].
}
\]
If the chosen discrete covariant derivative/link depends explicitly on the
geometry, add
\[
-\operatorname{ReTr}\left[
f\,\mathbb C^\dagger i\mathbb S
(\partial_R\mathbb D_E)\mathbb C
\right].
\]
For a fixed reciprocal mesh and fixed spectral derivative in reduced
coordinates, \(\partial_R\mathbb D_E=0\). If Cartesian reciprocal vectors
change, this is a cell derivative/stress term; cell relaxation is out of
scope for this fixed-cell specification.

The multiplier \(\Lambda\) includes the k-derivative term **only if** it is
computed from the full global operator:
\[
\Lambda=\mathbb C^\dagger\mathbb H_E\mathbb C.
\]
A k-local value \(C_{\mathbf k}^\dagger
[H_{0,\mathbf k}+V_{\mathbf k}]C_{\mathbf k}\) does not include it. Because
the operator couples k points, \(\Lambda\) is generally a global occupied
space matrix, not a collection of independent \(\Lambda_{\mathbf k}\).

## 4.3 Is there an extra Pulay term?

Yes, for the selected global k-coupled operator, there is an explicit
\(\partial_R S\,D_k\) term unless it is already included by a deliberately
extended overlap/field force kernel. The supplied `td_pot_hybrid_fs.cpp`
differentiates the AO dipole block and does not contain an explicit
\(\partial_R S\,D_k\) contraction. `cal_foverlap_rt()` handles the existing
RT endpoint overlap force, but the supplied source does not establish that it
contains the new global k-derivative metric term.

Therefore do not assert that
\[
F^{\rm KS+SOC+U}+Z_I E+F^{\rm hyb}+F^{\rm Pulay,RT}
\]
is the exact static-field force for the new imaginary-time problem.

Implement the additional term explicitly and verify the sum against finite
differences of the **same discrete stationary objective**. The formula above
is the exact derivative of the selected operator term when \(D_E\) is
geometry independent. The full force still includes the geometry derivative
of the source dipole matrix, the standard KS terms, the metric term and the
ionic field term.

## 4.4 AO-level derivative assembly

For each atom pair and Cartesian displacement, reuse the existing two-centre
integral infrastructure to compute:
\[
\partial_{R_I}S_{\mu\nu}(\mathbf R),\qquad
\partial_{R_I}\langle\phi_{\mu0}|\mathbf r|\phi_{\nu\mathbf R}\rangle.
\]
The source hybrid force already uses `r_calculator` for the second object.
The standard overlap derivative infrastructure supplies the first object.
The new global metric correction contracts the Fourier transformed
\(\partial_R S(\mathbf k)\) with the k derivative acting on the full occupied
coefficient field.

Do not attempt to infer \(\partial_R S^{(b)}\) from \(\partial_R S(\mathbf k)\)
by relabelling. They are different overlaps:
- \(S(\mathbf k)\): same-k Bloch metric;
- \(S^{(b)}(\mathbf k)\): cross-k Bloch basis overlap.

The occupied polar-link transport is a gauge-fixing/parallel-transport
construction. If the discrete variational objective is implemented directly
through those links, its force must additionally differentiate the link
matrix:
\[
\partial_R M_b=
(\partial_R C_k^\dagger)S^{(b)}C_{k+b}
+C_k^\dagger(\partial_R S^{(b)})C_{k+b}
+C_k^\dagger S^{(b)}(\partial_R C_{k+b}).
\]
At a stationary state, coefficient variations are eliminated by the
variational equations; the explicit basis term remains. The derivative of the
polar factor \(Q=M(M^\dagger M)^{-1/2}\) must be obtained by differentiating
the polar decomposition, not by replacing \(M^{-1}\) with an ad hoc term.
For the spectral-operator implementation in Sections 2–3, the energy/force
must be derived from the spectral operator objective; do not add an extra
Berry-link force unless the polar links are part of that objective. This
prevents double counting.

## 4.5 DFT+U force

Dudarev:
\[
E_U=\frac{U_{\rm eff}}2\operatorname{Tr}[n-n^2].
\]
Its derivative is
\[
dE_U=\operatorname{Tr}\left[
U_{\rm eff}\left(\frac12I-n\right)dn
\right].
\]
There is no independent universal \(E\times U\) force term. The field changes
the self-consistent spinor density and hence \(n^I\); the ordinary DFT+U force
must include the derivative of the moving correlated projectors and their
overlaps. If the local projector basis depends on ionic coordinates, its
Pulay contribution is mandatory. SOC changes the spinor density/projectors
but does not create a separate electric-field–U interaction beyond the
same variational derivative.

---

# 5. Direct imaginary-time to RT sHG restart

## 5.1 What is and is not proved

A stationary solution of the **same discrete global operator** is a stationary
state of the corresponding fixed-k real-time PDE up to a phase/occupied-space
rotation. Mapping it to the drift/sHG representation then gives the RT
platform trajectory without a sudden-field excitation, provided the mapping
and the RT propagator use identical basis, phase, metric, k-grid and boundary
sewing conventions.

It is not enough to satisfy a k-local eigenproblem that omits the derivative
operator. The restart state must solve the global k-coupled stationary
equation.

## 5.2 Fixed-frame to drift-frame mapping

Define the fixed-frame coefficient field \(C_{\rm fix}(\mathbf k,t)\) and the
drift-frame coefficient \(c_{\rm drift}(\mathbf k(t),t)\) by
\[
c_{\rm drift}(\mathbf k(t),t)=C_{\rm fix}(\mathbf k(t),t),
\qquad \mathbf k(t)=\mathbf k_0-\mathbf E t.
\]
This is a relabelling relation, not an extra orbital phase. The physical sHG
basis itself carries
\[
\Phi^{\rm sHG}_{\mathbf k}(t)
=e^{-i\mathbf A(t)\cdot\mathbf r}
\Phi^0_{\mathbf k+\mathbf A(t)}.
\]
At \(t=0\), require \(\mathbf A(0)=0\), so the sHG basis coincides with the
ordinary basis under the source convention. For later times, update the
sHG metric and basis phase using the exact same \(\mathbf A(t)\) used by
`TD_info`.

The occupied orbital may acquire a deterministic dynamical phase and an
occupied-subspace unitary rotation. These do not represent electron-hole
excitation. Compare projectors/density matrices, not raw orbital columns.

## 5.3 Restart state that must be serialized

Serialize and restore atomically:

1. full complex spinor WFC \(C_{\mathbf k}\), exact band/NAO/spin ordering;
2. k-point list, weights, MP shift, full-mesh ordering and reciprocal lattice;
3. ordinary Bloch convention identifier (`exp(i k.R)` in this specification);
4. overlap \(S_{\mathbf k}\), and any cross-k overlap/link data needed by the
   solver;
5. occupations \(f_{n\mathbf k}\), frozen occupation layout and band count;
6. full complex spinor density matrix/DMR, with the same row/column and
   conjugation convention as `cal_dmr_full`;
7. DFT+U `ns` matrices, correlated subspace/projector metadata and U values;
8. SOC/noncollinear magnetization state;
9. static field in the exact ABACUS internal unit and Cartesian orientation;
10. `A_prop_ha = 0` at restart and `efield_ha = E_static` with no ramp;
11. sHG phase convention and `TD_info::get_phase_hybrid()` state;
12. `td_fixed_sewing_frame` setting and its compatible sewing convention;
13. density mixer history either serialized in the same frame or reset
    consistently (do not mix histories from different gauges);
14. converged global residual and discrete operator version/hash.

At the first RT step, verify the endpoint/midpoint values of `A_prop_ha` and
`efield_ha`. The source's sHG midpoint formula uses the source endpoint A for
input density and the target midpoint A for output Hamiltonian. Do not apply
the hybrid phase twice.

## 5.4 Platform restart protocol

- Load the virtual-time state.
- Rebuild the RT Hamiltonian from the saved density and U occupations.
- Set `A_prop_ha=0`.
- Set the static electric field to the same constant value used in virtual
  time.
- Do not execute a field ramp.
- Perform a zero-duration consistency check: density, electron number,
  magnetization and overlap metric must match.
- Advance one RT step with the existing midpoint algorithm.
- Compare occupied projectors after removing the deterministic occupied
  unitary/phase.
- Run 50–100 steps without optical pump and compare with a separately
  prepared slow-ramp plateau reference.
- Only after this passes, add the optical pulse.

The fixed-frame/drift-frame map must be applied to k labels and coefficient
arrays as above. Do not add a guessed factor \(e^{i\mathbf k\cdot\tau}\) when
using the ordinary \(e^{i\mathbf k\cdot R}\) convention.

---

# 6. ABACUS implementation plan

## 6.1 New components

Add a new module, for example:

- `source_lcao/module_rt/imag_time_hybrid.h`
- `source_lcao/module_rt/imag_time_hybrid.cpp`
- `source_lcao/module_rt/kspace_covariant_derivative.h`
- `source_lcao/module_rt/kspace_covariant_derivative.cpp`
- `source_lcao/module_rt/imag_time_hybrid_force.h`
- `source_lcao/module_rt/imag_time_hybrid_force.cpp`

Suggested classes:

### `KSpaceSpectralDerivative`

Responsibilities:
- full MP mesh indexing;
- Cartesian reciprocal Jacobian;
- periodic spectral derivative matrices;
- BZ sewing;
- application of \(\mathbb D_E\) to distributed k/AO/band arrays;
- adjoint test \(D^\dagger=-D\).

### `HybridFiniteFieldOperator`

Responsibilities:
- reuse `TD_pot_hybrid` real-space AO dipole block;
- assemble \(H_0+V_{\rm hyb}^d+iS D_E\);
- construct the discrete anti-Hermitian closure;
- provide matrix-free apply and adjoint apply;
- report Hermiticity error.

### `ImagTimeHybridSolver`

Responsibilities:
- spinor state and occupation layout;
- tangent projection;
- S-metric retraction;
- preconditioned line-searched gradient flow;
- charge/magnetization/U mixing;
- convergence diagnostics;
- checkpoint/restart writer.

### `ImagTimeHybridForce`

Responsibilities:
- ordinary KS+SOC+U force;
- ionic \(Z_I E\);
- existing `TD_pot_hybrid::cal_force_stress()` dipole contribution;
- existing RT overlap force only where its variational meaning matches;
- new \(\partial_R S\,D_E\) global metric term;
- optional cross-k link derivative only for a link-based objective;
- total force closure diagnostics.

## 6.2 Existing files to reuse or modify

### `td_pot_hybrid.cpp`

Reuse:
- `initialize_HR()`;
- `calculate_HR()`;
- `cal_HR_IJR()`;
- `r_calculator`;
- AO pair screening and `tmp_r - dR*S` construction.

Add a read-only accessor/export path for the real-space dipole blocks before
they are folded into the RT HR. Do not add the k derivative here; it belongs
to the global k-space operator.

### `td_pot_hybrid_fs.cpp`

Reuse:
- `cal_force_stress()`;
- `cal_force_IJR()`;
- `r_calculator->get_psi_r_gradpsi(...)`;
- spin-diagonal contraction of the full complex spinor DMR.

Add a separate global metric-force kernel. Do not silently merge it into the
existing dipole force until its finite-difference test passes.

### `force_stress_lcao.cpp`

Preserve the current `td_stype==2` branch semantics:
- ordinary EDM overlap force is skipped;
- RT endpoint overlap force is called;
- nspin=4 constructs full complex DMR with the hybrid phase once.

For the new static imaginary-time relax mode, add a distinct force mode rather
than pretending it is the existing RT endpoint force. The new mode must
consume the global \(\Lambda\)/EDM and k-derivative metric correction.

### `source_io/module_unk/unk_overlap_lcao`

Reuse the existing cross-k overlap infrastructure if it can compute
\(\langle\Phi_{\mathbf k}|\Phi_{\mathbf k+\mathbf b}\rangle\) with the
specified Bloch convention and distributed AO layout. If it only computes
same-k overlap or ordinary real-space S blocks, add an explicit cross-k
overlap API; do not reinterpret a same-k S matrix as \(S^{(b)}\).

### DFT+U

Reuse the existing spinor `ns` construction and Dudarev potential/force
routines. Add serialization of the complete complex spinor `ns`. Confirm
that the static relax force uses the same projector convention as the
Hamiltonian and energy.

## 6.3 Main solver pseudocode

```text
read structure, basis, full MP mesh, E_static
initialize nspin=4, SOC, Dudarev U

run ordinary zero-field SCF
save C0, D0, spinor ns0

build full-mesh S(k), H0(k), AO dipole Vsrc(k)
build spectral D_alpha and BZ sewing
build Vhyb_discrete = Herm(Vsrc) + (i/2)[D_E, S]
build H_E = H0 + Vhyb_discrete + i S D_E

assert relative_hermiticity_error(H_E) < 1e-12

C = C0
D = D0
ns = ns0

for iter = 1 ... max_iter:
    build full spinor DMR from C and occupations
    build charge and magnetization density
    build complete spinor ns on correlated sites
    mix D and ns with separate adaptive mixing factors

    build Hartree, XC, SOC and Dudarev U Hamiltonian
    build global H_E[C]

    compute projected generalized gradient G
    precondition G with kinetic preconditioner
    choose alpha by backtracking
    C_trial = C - alpha * preconditioned_tangent_gradient
    C_trial = S-metric_polar_retraction(C_trial)

    recompute D_trial and ns_trial from C_trial
    evaluate discrete objective and residuals

    if objective increases or residual worsens:
        reduce alpha and retry from last accepted C

    accept C, D, ns
    test all convergence criteria for 5 consecutive iterations

save converged C_eq, D_eq, ns_eq and restart metadata
```

## 6.4 Fixed-cell ionic relaxation pseudocode

```text
R = initial internal coordinates

for ionic_iter = 1 ... max_ionic_iter:
    rebuild geometry-dependent NAO integrals:
        S(k), H0(k), dipole AO blocks, dS/dR, dr/dR

    solve imaginary-time spinor finite-field state at fixed R
    require electronic convergence before force evaluation

    calculate:
        F_KS+SOC+U
        F_ion_field = Z_ion * E_static
        F_hybrid_dipole from existing r_calculator kernel
        F_metric_k = -Re Tr[C† i (dS/dR) D_E C]
        F_U_projector from existing DFT+U force path

    F_total = sum of non-overlapping terms

    check force against central finite difference of the
    same discrete stationary objective on selected ionic steps

    update internal coordinates with CG/BFGS
    keep lattice fixed
    preserve magnetic branch and Berry/sewing branch

write STRU_RE and full virtual-time electronic restart
```

The ionic optimizer must not start until Gate 1 force closure is passed.

---

# 7. Three-level acceptance gates

## Gate 1 — operator, gauge and force closure

Use Si₂ or a one-dimensional two-atom insulating chain.

Required tests:

1. `D_alpha† + D_alpha = 0` to \(10^{-13}\) relative Frobenius norm.
2. discrete field closure:
   \[
   \|V^d-(V^d)^\dagger-i[D_E,S]\|_F/
   \max(1,\|V^d\|_F)<10^{-12}.
   \]
3. full operator:
   \[
   \epsilon_H=
   \|\mathbb H_E-\mathbb H_E^\dagger\|_F/
   \max(1,\|\mathbb H_E\|_F)<10^{-12}
   \]
   in serial double precision; distributed target \(10^{-10}\).
4. k-dependent occupied unitary rotation test: random \(U(N_{\rm occ})\) at each k must leave density, objective and force invariant to \(10^{-10}\) relative tolerance.
5. BZ sewing test: crossing each reciprocal boundary preserves density and operator action to \(10^{-10}\).
6. zero-field limit: imaginary-time energy, density and forces agree with ordinary SCF to the established ABACUS baseline.
7. finite-field force closure: compare each Cartesian force component with central finite differences of the same discrete stationary objective. Target maximum discrepancy \(<10^{-4}\) eV/Å initially, then \(<10^{-5}\) eV/Å after tightening electronic and finite-difference tolerances.
8. verify the new k-metric force term separately by toggling it; total force closure must improve, not merely the total force norm.
9. `nspin=4` test with complex spin coherences and SOC; no Pauli-component misuse.
10. Dudarev-U test: force finite difference includes moving correlated projectors and full spinor `ns`.

The source pack's existing fixed-coefficient dipole-force test and its Si₂ static/RT checks are useful regressions, but they do not replace this gate.

## Gate 2 — direct virtual-time to RT platform restart

At fixed ions:

1. converge the imaginary-time state at the target constant field;
2. load it directly into `td_stype=2`;
3. set `A_prop_ha=0` and the same constant `efield_ha`;
4. run 50–100 RT steps with no optical pump;
5. compare against an independently prepared slow-erfc-ramp plateau state.

Required comparisons use physical projectors/densities, not raw orbital columns:

- electron number discontinuity \(<10^{-10}\) electron/cell;
- initial density-matrix/projector mismatch \(<10^{-8}\) relative Frobenius norm after allowed occupied-space unitary alignment;
- no one-step longitudinal current impulse larger than \(10^{-6}\) of the characteristic plateau current scale (also report absolute current);
- polarization difference from ramp plateau \(<10^{-6}\) in the code's documented polarization units per cell;
- no abrupt \(M_z\) change larger than \(10^{-6}\ \mu_B\)/cell at the seam;
- over 50–100 steps, energy drift and current oscillation must converge with dt and be no worse than the slow-ramp plateau reference at the same dt;
- BZ sewing must preserve the above tests at every boundary crossing.

A deterministic occupied-space unitary rotation and dynamical phase are allowed; electron-hole leakage is not.

## Gate 3 — CoF₂ production calculation

System:
- 6-atom rutile CoF₂;
- PBE + Dudarev \(U_{\rm eff}=2.50\) eV;
- fully relativistic SOC;
- `nspin=4`;
- full \(8\times8\times12\) MP mesh for the initial comparison;
- fixed cell;
- \(\mathbf E=0.50\) V/nm along [110].

Required sequence:

1. reproduce the existing zero-field SOC+U SCF reference;
2. converge the finite-field imaginary-time electronic state;
3. compare direct restart against the existing 50 fs dark RT plateau reference;
4. run the no-pump direct-platform test;
5. perform finite-field internal-coordinate relaxation;
6. save `STRU_RE`, the electronic restart, Berry/sewing metadata and force diagnostics;
7. re-evaluate the final structure with independent finite-difference force checks on symmetry-inequivalent internal coordinates.

Production acceptance:
- electronic residuals satisfy Section 3.5;
- no drift in electron number;
- direct-restart seam satisfies Gate 2;
- maximum force component after relaxation \(<10^{-4}\) eV/Å (or the stricter production threshold used by the project);
- selected-coordinate force finite-difference closure \(<10^{-4}\) eV/Å;
- structure is reproducible from the saved restart and same magnetic branch.

The user's previously reported 50 fs dark-state work value is a project baseline, not a substitute for these new virtual-time and force-closure tests.

---

# 8. Implementation prohibitions

Codex must not:

1. propagate each k point independently while omitting the global k derivative;
2. replace the global derivative by a raw central difference of occupied columns without parallel transport;
3. use \(M^{-1}\) as a unitary parallel transporter; use the unitary polar factor;
4. add the full k derivative and then also add a second copy of the same Berry-link field term;
5. remove the existing `tmp_r - dR*S` AO dipole contribution;
6. apply the atom-centred \(\tau\) phase when using the ordinary \(e^{ik\cdot R}\) convention;
7. use ordinary static EDM overlap force and RT endpoint overlap force simultaneously for the same overlap contribution;
8. treat `nspin=4` as four independent spin channels;
9. calculate DFT+U force from only diagonal spin populations;
10. claim force exactness before Gate 1 finite-difference closure;
11. claim a no-seam restart by comparing raw WFC columns without occupied-space gauge alignment;
12. run ionic BFGS before electronic convergence and force closure.

---

# 9. Source audit map

The following statements are directly supported by the supplied source pack:

| Source | Supported content |
|---|---|
| `source/td_pot_hybrid.cpp` | AO hybrid block built from `tmp_r - dR*S`; `Et=efield_ha*2`; `contributeHk()` empty |
| `source/td_pot_hybrid_fs.cpp` | hybrid dipole force via `r_calculator`; full complex spinor DMR; equal-spin scalar dipole contraction |
| `source/force_stress_lcao.cpp` | `td_stype==2` skips static EDM overlap force and calls `cal_foverlap_rt`; nspin=4 full DMR is phase dressed once |
| `theory/02-sHG-midpoint-phase-FORMULAS.md` | ordinary Bloch convention, sHG basis, source/target A phases, moving overlap metric |
| `theory/01-gauge-and-lowdin.md` | moving-basis metric equation, density-kernel conventions, occupation and orthogonalization caveats |
| `theory/05-rt-spinor-hybrid-force.md` | spinor ordering, full-block force contraction, test coverage and explicit validation gaps |
| `theory/04-photoinduced-forces-and-bias-relaxation.md` | force/relaxation boundaries and warning that RT force availability alone does not establish BO relaxation |

The spectral derivative, discrete commutator closure, imaginary-time solver and k-metric force in this blueprint are **new implementation proposals derived from the continuum equation**, not existing ABACUS source functionality.

---

# 10. Definition of done

The implementation is complete only when:

- the full-grid discrete operator passes Hermiticity and gauge covariance tests;
- the virtual-time solver converges a spinor SOC+U finite-field state;
- the total force is the derivative of the same discrete stationary problem;
- the direct RT restart passes the no-pump seam test;
- the CoF₂ internal relaxation passes the independent force oracle;
- all restart metadata are sufficient to reproduce the result.

The deliverable is the converged `STRU_RE`, the electronic restart, and the three gate reports.