# Moving basis support in the hybrid gauge

For each directed ket derivative use the actual unwrapped midpoint displacement and
the arrival image label. The search over arrival neighbors is complete if its
radius exceeds twice the largest orbital cutoff plus the largest atomic drift.
The triangle inequality bounds half the relative drift by this last term.
A wider neighbor search covers larger displacements. Taking only the union of
the endpoint overlaps can lose a tangential crossing. Use the strict pair cutoff.

The distributed host folds the resulting derivatives with the stage vector
potential. The k owners reuse the overlap mapping only after agreeing on the
ordered local images and layout. Otherwise a separate layout and stage phase
table supply the connection, including the necessary scratch capacity. The
spin-independent plane shortcut requires shared support. Only the private CN
left slot receives twice the connection. Neither physical endpoint changes.

Regression coverage includes independent off-site images and a spinor comparison
against an explicitly padded metric. The AlN crossing at electronic step 2937
also has a separate same-input trial comparison and force repeat control.
