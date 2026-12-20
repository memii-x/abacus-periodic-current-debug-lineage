# Frozen fractional occupations on the ordinary mobile grid

## Domain

The scalar CPU moving-basis calculation can retain k ownership even if a frozen Gaussian distribution has unequal positive occupations or the number of positive columns varies by k. Use the ordinary full grid, automatic spatial defaults and per-step orthonormalization. Keep fixed frames, spin, DFT+U, user interval selection and diagnostic requests on their existing policies. The narrower uniform route still wins when applicable.

All points need a finite, nonnegative distribution with at least one positive band and no holes. A positive weight of any size counts. Unsupported local layouts fall back collectively at selection time. The distributed endpoint density and the k owner must agree on all frozen weights. Detect inconsistent active widths and different values on different ranks before returning columns. A changed occupation set requires a separate protocol.

## Data flow

Use the largest positive prefix only to size the existing redistribution. The owner builds the normal moving and endpoint operators, including the connection. For a point with b positive columns, solve only these b right hand sides. Apply the same endpoint overlap metric and occupation-weighted polar rotation as the distributed implementation, including its unequal-weight SVD. Evaluate band energies on the b physical columns. The conjugated-first density entering the existing Fourier transform is

    D = conjugate(C) diag(w) transpose(C).

The weights include the k weight. The physical prefix controls the factorization's right-hand side count, the size of the metric, the weighted polar rotation, the density product and the current contribution. The exchange maps use column-major global slots. The host keeps inactive columns and their energies for outputs and restart. Scratch padding is cleared before a dense contraction so an unused nonfinite coefficient cannot contaminate the signal. The first weighted path diagnostic prints `band_weights=per_k`.

## Reuse and observables

At a given geometry the midpoint and endpoint overlap, transported left Hamiltonian and connection stay fixed throughout the SCF loop. Fold them once per electronic interval. Refold the new Hamiltonian on every full trial. A new interval rebuilds these operators. The plan can reuse the phase of a repeated lattice translation within one Fourier table. This does not apply to a time-dependent field factor or a displaced overlap. The short graph cache verifies the full ordered layout before reuse.

On an eligible ordinary scalar trajectory, a k owner can form the accepted density matrix and evaluate the current and overlap force using the measured weights. The trace uses the physical prefix at each k. Force evaluation retains the full SCF correction, existing output mode and all force terms. Export requests still retain the corresponding host objects. Grid reduction, moving-basis corrections, polar normalization and checkpoint contents keep their existing meanings. See [launch planning](td10_layout.md) for the independent layout choice.

## Distributed fallback

A full-grid host step can distribute the large overlap, wavefunctions
and matrix products independently of the smaller occupied metric. For
at most 256 active columns, place the metric in a single block on BLACS
coordinate (0,0). This is at most 1 MiB of complex input. Form the Gram
and apply the resulting transform by collective GEMM. Only the owner
factors the original metric, using the existing dense Hermitian solve and
weighted polar rotation. All participants confirm success before updating
any coefficient. A failed or singular solve leaves the input intact.

An unrecognized or remapped world-rank order also uses one block at
larger sizes. Such a run may use extra memory and time on the grid root.
The ordinary row-major order retains distributed factorization above the
cutoff. The rank check is collective. Never infer a grid root from the
world rank. The local solve is included under the eigensystem timer.
The distributed phase retains the five weighted SVD timers.

Two failures motivated this separation. The older host solver can get
[ScaLAPACK PZGESVD](https://www.netlib.org/scalapack/explore-html/dd/d2b/pzgesvd_8f_a50949973e078007154dfc1735d91941a.html)
`INFO=N+1` on fractional occupations. The factors cannot be trusted.
A separate reversed-grid experiment also yielded an incorrect spectrum
at zero return status. The implementation chooses a solver before
factorization. Neither failure is handled by ignoring a return code.
The reversed-grid tests compare coefficients with a dense reference
and measure post-transform orthogonality.

## Checks

Run the policy and zone math tests, including a reordered BLACS layout with more ranks than k points. The two-orbital test uses direct linear algebra and a closed-form polar factor independently of the production solver. Verify both endpoint and propagation phases, density, band energies, and preservation of empty columns. Use the same stored mobile state for both backends. Compare full force components, total and k-resolved currents, and an actual restart. A small weight can make an individual coefficient ill-conditioned. Compare the occupied density as well as the weights, and keep this distinct from the effect of changing the SCF initial guess.
