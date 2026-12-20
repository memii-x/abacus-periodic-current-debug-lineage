# Frozen fractional occupations on the ordinary mobile grid

## Domain

The scalar CPU moving-basis calculation can retain k ownership even if a frozen Gaussian distribution has unequal positive occupations or the number of positive columns varies by k. Use the ordinary full grid, automatic spatial defaults and per-step orthonormalization. Keep fixed frames, spin, DFT+U, user interval selection and diagnostic requests on their existing policies. The narrower uniform route still wins when applicable.

All points need a finite, nonnegative distribution with at least one positive band and no holes. A positive weight of any size counts. Unsupported local layouts fall back collectively at selection time. The distributed endpoint density and the k owner must agree on all frozen weights. Detect inconsistent active widths and different values on different ranks before returning columns. A changed occupation set requires a separate protocol.

## Data flow

Use the largest positive prefix only to size the existing redistribution. The owner builds the normal moving and endpoint operators, including the connection. For a point with b positive columns, solve only these b right hand sides. Apply the same endpoint overlap metric and occupation-weighted polar rotation as the distributed implementation, including its unequal-weight SVD. Evaluate band energies on the b physical columns. The conjugated-first density entering the existing Fourier transform is

    D = conjugate(C) diag(w) transpose(C).

Here w already includes the k weight. Unequal weights cannot be represented by the scalar prefactor in the uniform Hermitian rank-k update. Padding is never a physical band. The exchange maps use column-major global slots, so a lower bound on b times the AO count also works with noncontiguous columns and empty owners. Leave the inactive columns and their energies in the host state. Retain the existing host endpoint DMK, force, current and restart writers. Avoid the constant-width interval caches and reduced trial samples in the new branch. The first automatic path diagnostic prints `band_weights=per_k`.

## Checks

Run the policy and zone math tests, including a reordered BLACS layout with more ranks than k points. The two-orbital test uses direct linear algebra and a closed-form polar factor independently of the production solver. Verify both endpoint and propagation phases, density, band energies, and preservation of empty columns. Use the same stored mobile state for both backends. Compare full force components, total and k-resolved currents, and an actual restart. A small weight can make an individual coefficient ill-conditioned. Compare the occupied density as well as the weights, and keep this distinct from the effect of changing the SCF initial guess.
