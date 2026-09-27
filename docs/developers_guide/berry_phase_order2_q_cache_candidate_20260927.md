# Order-2 Berry q-contraction cache candidate

This branch adds rank-local reuse of the $q_iq_jQ_{ij}$ contraction for
`ABACUS_BERRY_LINK_ORDER=2`. The same cache also holds the cubic contraction
when order 3 is selected. The cache key includes the exact $q$ vector, link
order, overlap generation, local layout epoch, and entry count. Rebuilding the
local overlap layout or overlap tables invalidates the cache. Order 1 does not
populate it. If the local arrays fail validation, prepare uses the existing
inline contraction. No INPUT parameter or default behavior changes.

## Scope and evidence

The patch is based on `e261e83d10df323278b5bba1167af891e638f3c1`;
the source patch SHA-256 is
`91924418f4809082c30eea8c182e21a13844710cb38c6de26945d3d9dd176129`.
The tested temporary candidate binary SHA-256 is
`c194ff4df7e5fdee9675c114e1358299c9984b02c3a7e9b7de3d18d36b932bbca`.
On a one-step MoS2 10x10x1 LCAO input, separate order-2 and order-3 runs
each produced 600 `BERRY_PREPARE_COMPARE status=PASS` records against the
same-order inline prepare path. The paired three-run 2-MPI x 3-OMP test reduced
the order-2 Berry wall median from 39.255 to 25.610 ms and order-3 from
46.584 to 28.695 ms. Complete process wall did not improve reproducibly.
Raw evidence is under `/tmp/berry-moment-q-cache-runs-20260925/` and
`/tmp/berry-moment-q-cache-speedpairs-20260925/` on the validating host.

The later 2-MPI x 3-OMP and 1-MPI x 6-OMP smoke tests of a diagnostics
variant also obtained 600/600 order-2 prepare comparisons and confirmed cache
hits. That diagnostics variant contains extra counters and is not this branch's
shipping code. These tests establish matrix equivalence on the checked input;
they do not establish Berry order-2 physical accuracy or second-order response
convergence. The production default remains order 1. This branch is a
candidate for controlled server compilation and validation, not a completed
scientific release.

For server use, record this branch's exact source commit and the server binary
SHA-256. Set `ABACUS_BERRY_LINK_ORDER=2` explicitly for an order-2 test. A
meaningful second-order response acceptance still needs matched zero, positive,
and negative fields, a field-scaling check, and k-point and time-step checks.
