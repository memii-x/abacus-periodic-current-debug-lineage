# Private RT baseline integration

This candidate starts from upstream `ebc79913134f314888b44c78e27edcac4555b5b4`.
It does not merge the legacy private branches or the experimental compensation
worktree. Existing scientific commits and their run identities remain unchanged.

## Integration slice 1: Berry output precision

Ported from private commit `b1d30274342b788d7483f58a3689db5e9980951c`.
The upstream formatter still uses seven fixed decimal places, which rounds
sufficiently small nonzero polarization components to zero in textual output.
Use scientific notation with fifteen fractional digits for polarization, modulus
and all three Cartesian components. Delimiters and units are unchanged.

This changes textual serialization, not the Berry algorithm, current, propagation
or INPUT behavior. Parsers limited to fixed-decimal numbers need to support
scientific notation. No INPUT documentation regeneration is needed.

Verification: run `python3 tools/03_code_analysis/tests/test_berryphase_output.py`
with a C++11 compiler. The test compiles the production formatter body in an
isolated harness using the real Vector3 header. It checks signed small values,
modulus, zero, delimiters and numerical round trips. It fails on the unmodified
upstream formatter and passes after this port. This is not a full ABACUS
translation-unit build, Berry integration test or material validation.

The test is a standalone tooling script, so it adds no CMake source target or
header dependency to production code. It does not duplicate the formatter body.

## Remaining gates

Review full HR/EXX phase keys and common-frame density mixing, then migrate
common-phase endpoint history and endpoint H/S handling with focused tests.
Occupied-only orthogonalization must be optional, retain upstream behavior when
disabled, and define a fixed propagated occupation set before implementation.
The old weighted-occupation threshold behavior is not imported automatically.
Experimental compensation, k-star functionality, projection exports and restart
extensions are outside this common-baseline slice.

No formal scientific release is established until the candidate has the required
tests, a pushed commit with verified remote SHA, and a separately identified
binary. Remote scientific jobs require separate authorization.
