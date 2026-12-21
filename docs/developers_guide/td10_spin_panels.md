# Spinor projectors, independent grid checks and ordered records

The ordinary full-zone RT CPU path can assemble the nonlocal Hamiltonian in
batches when the local orbital map contains complete spin pairs. The
overlap between a real spatial orbital and a real projector does not depend
on spin. Evaluate it once for each projector center, image and local spatial
orbital. Multiply the ket overlaps by each of the four original sparse
complex couplings. Keep both indices and both components in their original
order. The new contraction is

    B(i,p) = <i | beta_p>
    K(j,p,s,t) = sum_q D(p,q,s,t) B(j,q)
    H(2i+s,2j+t) += sum_p B(i,p) K(j,p,s,t)

Pack the real and imaginary parts in successive columns for 00, 01, 10, 11.
A real GEMM with a transpose gives the contributions of all four channels.
Each worker owns both spin rows of a group of left orbitals, across all
centers. Accumulate the right image minus the left image into the original
row-major bank. No threshold is applied to small elements. No matrix,
projector or pointer is retained after this construction. Missing spin
partners, gamma-only storage and missing linear storage use the original
kernel. The scope is separate from the real scalar and fixed-frame defaults.
Set `ABACUS_RT_PROJECTORS=off` for a reference run. Check for
`RT_PROJECTORS spinor_centers` when enabled.

This factorization is confined to the nonlocal projector term. In the
hybrid gauge the position operator also carries a translation times overlap.
Do not fill the reverse image of the total Hamiltonian by conjugation.
At acceptance the force correction uses the difference of the output and
input potentials. Updating the onsite U alone does not rebuild the endpoint.

## Verification mode

The previous fast transfer performed the ordinary grid and Hubbard
contractions a second time on the first electronic step of every ionic
interval after the first one. This was a diagnostic. The primary result
was retained even when both paths ran. Automatic mode now uses the primary
projection and preserves all layout, solver, convergence and output checks.
Use `TD_HANDOFF=verify_grid` on a supported full-zone spinor calculation
to compare with the independent contractions after **every** geometry
change, including interior steps. Confirm `handoff=3`, a nonzero `ncheck` on
the relevant `RT_ROUTE` lines and `verify_s` on `RT_PROJECT`. The existing
`check` mode still checks the accepted state handoff separately. Disagreement
among ranks disables the optional transfer before their collectives.

## Empty owners during an accepted handoff

The BLACS rectangle, the k slice and the real-space grid have independent
owners. Check the writer's nonempty BLACS rectangle requirement before
committing the handoff. An owner with zero k points has exactly zero
coefficients. It keeps the replicated H and S banks, participates in current
publication and can carry the accepted endpoint to the next substep.
A vacuum slab with no orbital pairs has a valid empty density map. All ranks
agree on map construction once per geometry, including the empty owners.

Once the host has released H and S, an invalid version, a missing bank,
an incorrect column length or disagreement about deferred DMK precludes
publication. Check this in the existing current vote before writing a record.
Compare one k on two ranks with handoff disabled, fast and verify_grid.
Include a vacuum slab, the next substep and the next force frame. Match all
current components and the accepted energy, and require an RT_ACCEPT record
for every requested handoff. A truncated column on a nonempty owner must
fail collectively before any current record for that step.

## Eigenvalue output

In the persistent single-writer RT stream, worker threads format consecutive
k ranges and a single stream writes them in order. The first k header in
each spin channel uses eight significant digits. Later headers inherit
sixteen from the band rows. A worker formatting failure discards the entire
unpublished batch and uses sequential formatting. No MPI call, file write
or wavefunction mutation occurs in a formatting worker. Small outputs keep
the sequential path. Both paths still flush at the original boundaries.
