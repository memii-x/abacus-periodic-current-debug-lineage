# Finite-field magnetic symmetry implementation

Status: implementation in progress. The production solver is not yet connected to reduction; no material equivalence or speedup is claimed.

The approved design is [sHG_Imaginary_Time_Symmetry_Design.md](sHG_Imaginary_Time_Symmetry_Design.md). The unchanged full-BZ reference starts at commit919097359427f7524089ac7806dfc89bf6e1700e.

The first layer has explicit forward geometric operations: fractional rows transform as f'=fR+t and reciprocal rows as k'=eta*k*inverse(R)^T. Stable operation IDs are distinct from accepted-table indices. It checks electric field, magnetic axial moments, atom/species maps and integer returns, mobility constraints, FFT compatibility, point-grid permutations, active closed-string permutations and subgroup closure. String images retain reversal and cyclic offset. These geometric tests do not certify production H/S, AO links, density or +U covariance.

The native AO constructor instead restores C_member=M^dagger C_rep with the inverse spatial k route. Its adapter must resolve the inverse operation explicitly. This distinction is covered by non-self-inverse C3/C4 planner tests and will be checked against the existing native sewing tests.

The numerical layer implements C_target=U C_source^[anti] V, with V aligned from the initial occupied subspace. It implements the real Frobenius adjoint and inverse-adjoint covector transformation, representative star weighting and little-group projections. Tests cover nonreal nonorthogonal metrics, nonunitary AO transformations, occupied-space gauges, Theta^2=-I, even-dimensional Kramers fixed-point spaces, broken subspace rejection and weighted full/reduced directional contractions.

Exploratory test receipts: project tmp/shg-imagtime-symmetry-planner-tests and tmp/shg-imagtime-symmetry-sewing-tests. Five planner model cases and four numerical sewing cases pass; the existing imaginary-time serial/threaded core targets also pass. No scientific run has used these unconnected layers. Next: native AO sewing, actual operator/state covariance, representative optimizer and closed strings, then full-grid force/seed export and repeated material benchmarks.

The native static spinor visitor now streams AO sewing tiles without mutating the live RT cache and rejects noninteger atom returns in release builds. C3/screw tests match the existing native full-grid matrices. The numerical optimizer accepts an explicit point reduction, updates representative points, restores complete buffers, and weights residuals, slopes and BB secants by star multiplicity. It recomputes the unrestricted full-space residual before returning; a spin-asymmetric model must fail this gate. Four remote lab CTest targets pass, including native sewing, full/reduced Kramers models, and the unchanged serial/threaded core. Production magnetic-group/state validation and closed-string reduction remain pending. The automatic initial-branch fix 48967b460 is retained.
