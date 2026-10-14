# Fixed-frame Berry occupation compatibility

The accepted full-state Berry consumer previously aborted on any conduction
occupation tail or a relative valence occupation deficit above 1e-12. This
rejected both full and reduced fixed-frame initial states in jobs 54076,
54077 and 54082-54085 despite converged initial SCF.

The compatibility adapter now permits the existing leading-band determinant
for integer-electron manifolds, labeling non-integer band weights as
LeadingBandManifold rather than claiming ExactInsulator. It retains the
existing integer electron-count, dimensions, finite/nonnegative weights and
positive k-weight checks. It does not certify a material gap or a physical
Berry polarization for metals. Fractional electron counts remain unsupported
in this adapter.

No occupation, density, DMK, or propagation weight is rounded or truncated.
The initial accepted endpoint logs the leading-band convention when needed.
The strict valid_insulating_berry_weights diagnostic retains its old meaning.
Earlier descriptions requiring exactly empty trailing bands for this consumer
are superseded by this compatibility behavior.

Validation: standalone C++11 build of the production unitary_full_state.cpp
and matrix.cpp with test_unitary_full_state.cpp, GoogleTest, function sections
and linker garbage collection. Both tests pass, including recorded AlAs/MoS2
weights, unchanged weight checks, both spin metadata modes, and invalid inputs.
The test is also registered in MODULE_ESTATE_dm_cal_DMR_test.

Full executable build, full CTest target and material endpoint validation are
still pending. This change introduces no new INPUT key or default.
