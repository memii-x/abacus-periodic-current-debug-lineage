# CPU spinor interval preparation and storage

## Matrix convention

The CN step uses the mean of two Hamiltonian operands at the common
propagation field. The physical left operator is folded with its
transported image convention. The moving connection P uses the arriving
overlap graph, with **its own** phase at the propagation time. Adding
2P to the private left matrix contributes exactly P to the mean. It
does not alter the Hamiltonian used by the endpoint energy, current,
forces or checkpoint.

In a complete local FFT plane, every entry of the current S, the old S
and the connection is checked for the form A ⊗ I₂ in the interleaved
spin basis. Both spin diagonals must be identical and both off-diagonals
must be zero. After this check, fold the spatial entries and insert the
connection in both spin diagonals. H retains all spin components. The
two halves of the midpoint S use their respective graphs and fields.
The arrival S uses the new graph and the arrival field. A nonzero
spin-mixing entry, different old H image list, fixed right operand or
missing plane selects the existing complete fold.

## Storage lifetime

The array of occupied columns gathered for the last accepted spinor step
is scratch after publication. On a subsequent electronic step in the
same ionic interval, the wave exchange may overwrite two disjoint ranges
of that array. Receivers, including empty k owners, still take part in the
same all-to-all exchange. The layout maps give every output coefficient
one writer. The exchange needs no matching allocation policy across ranks.

After exchange, a plane can take the storage by swap if the live size
covers its two dense panels. FFT plans and maps are constructed before the
swap. With missing AO blocks each active panel starts at zero. Every
other panel element read by a consumer was set by the latest transform.
The physical connection, phase tables, trial wave, occupied weights and
density are not borrowed. A rejected trial keeps its plane. Once the
final density is ready, the plane retires before exporting columns or
finishing with a native DMK. Only the array storage returns. The next
coefficient gather overwrites all occupied slots. Starting another ionic
interval clears the store.

Regression points cover a shifted plane with repeated residues, a sheared
lattice with different stage and arrival fields, a non-scalar connection,
a sparse H graph and an old H with a changed image list. Poisoned buffers,
an undersized store, nonuniform BLACS ownership and empty k ranges check
the staging contract. Compare propagated coefficients, band energies and
the Pauli density against direct dense folding. Also check actual force,
current, magnetic moment and continuation on a native mobile checkpoint.
