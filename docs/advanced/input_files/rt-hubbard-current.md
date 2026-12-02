# Onsite Hubbard contribution to the standard RT current

The standard LCAO velocity operator includes the radius-adjustable onsite
Hubbard potential for `dft_plus_u=1`, `out_current=1`, and `td_stype=0` or `2`.
The first-zeta legacy method (`dft_plus_u=2`) and the explicit velocity-gauge
projector path (`td_stype=1`) are not connected to this implementation and are
rejected for this combination. No new INPUT parameter is introduced.

For real spatial projectors, write $B_{\mu m}=\langle\phi_\mu|\alpha_m\rangle$
and $X^d_{\mu m}=\langle\phi_\mu|r_d|\alpha_m\rangle$. The additional velocity is

$$
v_U^d=\frac{i}{2}\left(B V_U^{\rm Ry}(X^d)^T-X^d V_U^{\rm Ry}B^T\right).
$$

The factor $1/2$ converts the stored potential from Rydberg to Hartree units.
The current consumer supplies the electron charge sign, cell volume, occupation
and k-point weights, exactly once. This correction is not added to
`out_current=2`, whose commutator already uses the total Hamiltonian.

`Velocity_op` caches the overlap and position integrals at initialization, with
the same smoothed first-zeta radial collection, correlated angular channel,
cutoff neighborhood and distributed orbital layout as `DFTU_onsite`.
Position integrals use a common projector-centered origin, which cancels in
the commutator. These are not pseudopotential beta projectors. The cache has
the lifetime of the velocity operator; ionic-step reconstruction rebuilds it.

The onsite Hamiltonian retains the potentials actually used by `contributeHR`,
separately for each atom and collinear spin. After a converged electronic step,
`store_h_s_psi` visits each k/spin to save H/S. The subsequent observation reads
those retained potentials, rather than computing occupations a second time.
An unconverged endpoint is rejected for Hubbard standard-current output.
This is the potential of the saved Hamiltonian; it is not a claim of an
independent zero-residual rebuild from the output density. The existing SCF
tolerance still controls that distinction. Native H/S-only replay does not
restore an onsite-potential snapshot and is not validated by this contract.

For `nspin=1`, the correction uses one scalar channel and does not add another
factor of two. For `nspin=2`, each density channel contracts its own potential;
the standard total output sums both channels when the onsite path is active.
This also avoids the ordinary legacy consumer's first-channel-only behavior.
Consequently a collinear `dft_plus_u=1, U=0` run can differ from that legacy
total even though the Hubbard operator is zero; compare against the sum of
the legacy per-k/per-spin outputs. Runs with `dft_plus_u=0` retain their
existing current path. For `nspin=4`, the already converted spinor blocks
from the Hamiltonian are used in their `[up-up, up-down, down-up, down-down]`
ordering; no second Pauli conversion is applied. This does not extend the
underlying DFT+U occupation implementation or full-grid symmetry eligibility.

The focused `MODULE_LCAO_hubbard_current_test` checks the sign, unit conversion,
an independent dense commutator, Hermiticity, complex spin blocks, collinear
channels, origin invariance, zero potential and invalid layouts. The onsite
operator test checks the retained potential against the occupation used for
HR. These checks do not establish material-level Berry/current closure;
that requires an insulating state and matched field, time grid, branch and
unit conventions.
