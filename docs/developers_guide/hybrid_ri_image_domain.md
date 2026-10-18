# Hybrid-gauge RI image domain (validation implementation)

This isolated validation implementation retains ordinary-NAO density on actual
images rather than extending its representative blocks with ordinary BvK
periodicity. The physical k mesh is unchanged.

For retained coefficient and interaction supports bounded componentwise by c
and v, all four exchange contractions require density/output offsets within
v+2c. The RI index box is therefore chosen as 2(v+2c)+1 in each direction.
Bounds are reduced globally after applying the existing LibRI max-norm C/V
thresholds. Each raw density source is extended on this box before applying its
own input phase and before storing/mixing common-frame history. Mixed sources
must not be extended using one current vector potential.

The RI output indices are decoded using the internal box rather than the
physical BvK mesh. OperatorEXX grows H(R) when new images appear, preserves
contributions already assembled by preceding operators, and registers their
field phases before final folding and current evaluation.

Current supported validation scope: HSE kernels, fixed ions without force or
stress evaluation, kpar=1, full Gamma-centred meshes without space-group reconstruction.
Unsupported paths fail explicitly. This is not yet a general hybrid-functional,
moving-ion, finite-field stress or arbitrary shifted-mesh implementation.

Endpoint-overlap normalization is included in the common validation baseline;
the RI image-domain change is a separate diff. Occupied-subspace
orthonormalization has not been added. The branch also inherits test-only erf,
restart repair and Berry-observer support; these are not additions to PR8170.

Tests cover odd/even index centering, C/V bounds and thresholds, per-source
image extension, a real plain density mixer across history/reset, and output
index decoding. Production adapter/MPI/material validation remains a separate
requirement; focused helper tests alone do not establish it.

The new header contains tensor-dependent template helpers used by existing
template implementations; its standard-library/Tensor includes and the callers'
header includes are required definitions rather than new cross-layer services.
The reduction wrapper keeps MPI operations behind the existing guarded API.

Thresholding selects actual integral images before periodization. Near-threshold
image sums can therefore differ from the original fold-then-filter path even at
zero A. A frozen-material zero-A comparison and threshold sensitivity must be
checked alongside the finite-A phase comparison; scalar tests do not quantify
this truncation effect.
