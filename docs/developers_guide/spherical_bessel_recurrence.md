# Optimized spherical Bessel recurrence

The GCC 11.4 `-O3 -march=x86-64-v3` build used for the AlN current diagnostic
evaluated the fourth-order sine coefficient as -42 instead of -45. This is
the coefficient of x^2 in P4(x) = 105 - 45 x^2 + x^4. The same source at
`-O0` or with `-fno-tree-vectorize` produced -45. Replacing the complex
component cast with `.real()`/`.imag()` alone did not resolve the failure.

Separate the two boundary coefficients from the interior recurrence, removing
the conditional complex subtraction. This preserves the mathematical recurrence
and produces -45 under the original optimized build flags. No global compiler
flags or integration tolerances change.

For the actual Al/N second d radial functions at separation
(-2.9893142126672045, -1.5277449666988119, 0.035974118289248354) Bohr,
the d0/d0 overlap changed from -0.15261141526531882 to -0.10657357256229447.
Independent real-space quadrature gave -0.10657357458387454 and direct Fourier
integration gave -0.10657357417240179. The discrepancy was not caused by the
two-center shell cache: disabling that cache left the original matrices identical.

Validation used the existing optimized ABACUS objects with only the spherical
Bessel object replaced. The added `FourthOrderGaussian` analytic regression
fails against the original object. The corrected object passes all 10 tests
in `SphericalBesselTransformTest`, including the existing sixth-order test.
The AlN snapshot and current readout consequences are recorded separately in
the owning project's velocity-boost/readout analysis; this test alone does not
validate an earlier propagated trajectory or other compiler configurations.
