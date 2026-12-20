# Spin response on a moving orbital basis

The time advance, field integration, moving-basis connection, accepted
occupations and force definition belong to the existing RT driver. The
sampled calculation proposes an SCF input. Every accepted state passes
the original full map on the physical k points and the complete grid.

## Separating k selection from spatial integration

The optional response requires a regular, equal-weight Cartesian product.
Reduce fractional coordinates modulo one, determine the axis lengths and
verify a bijection before selecting a shear of one coordinate through the
other two. A stride between four and eight must divide an axis, leaving
at least 32 representatives. There is one selected point in each group of
that stride. Scale only the difference from the full anchor by the stride.
Owners with zero local representatives contribute zeros and enter the same
reductions. Irregular meshes keep the ordinary full route.

A compact grid proposal also needs a complete physical map of 5 by 5 by 5
tiles. It retains the largest interpolation defects within pairs of global
z layers. If the slab tiling cannot represent this sampling, the k response
can still use a complete real-space map. Check the `grid`, `sample` and
`repeats` fields in `TD_PROBE` in addition to the plan in `RT_INTERVAL_POLICY`.
An interior substep can return to the exact map after a contracted residual.
The force endpoint retains all trial corrections because its SCC term depends
on the input as well as the accepted density.

## Grid workspace and exchange-correlation terms

The triangular real-space potential packs only destination blocks consumed
by the merge. Different atoms have one orientation. Two opposite images
of the same atom require both contributions with the spatial indices
transposed. The diagonal zero image contributes once. Density reads keep
the native offsets. A sampled tile inherits its geometry's packed potential
offsets. The plan reports the spatial lengths `nnr` and `partial_nnr` before
multiplication by four spin channels and the worker count.

For built-in projected local-collinear PBE, large local slabs can split
point-local arithmetic across the OpenMP team. Each point writes its own
potential and energy. The energy sum retains the original point order.
Gradient and divergence transforms and pool reductions remain outside
worker loops. Keep the saturation derivative and the low-magnetization
radial Hessian. The LibXC branch keeps its existing dispatch.

## Occupied columns, onsite projections and output

During a moving spinor interval the owner exchange can reuse its receive
allocation. The only legal consumer after a move is a complete all-gather
that replaces every entry, including when the distribution has an empty
tail. The physical columns are validated collectively before publication.
The buffer is returned after each successful export and released at the
ionic endpoint. Peak memory can increase by the size of the active global
column panel per rank.

For the factored d-shell onsite path, reduce contiguous blocks of up to
2048 spatial pairs independently and combine the partial 5 by 5 matrices
in block order before the existing MPI sum. The return product writes
disjoint 2 by 2 spin rectangles only when the two index maps agree.
A different ordering uses the same blocked operation serially. Every new
geometry rebuilds the projector, adjacency and scatter maps.

When the MD scope enables collective charge output, gather all four
noncollinear components in FFT-rank order and write them synchronously in
the PW pool. Asynchronous publication remains scalar only. Check the
Miller indices and all four complex fields in addition to the file size.
The MPI regression compares file bytes on the exact same input buffers.

## Checks

Exercise permuted, shifted, incomplete and unequal-weight meshes, empty
owners, packing and opposite-image transposes. Run the noncollinear
functional tests for the energy derivative and stress, including reversed
magnetization, saturation and vanishing magnetization. A trajectory check
also needs the actual checkpoint readback, full per-atom forces, total
current, small accepted moments and a tighter reference with the same
seed. Compare at matching physical times. A smaller SCF count alone is
insufficient evidence of speedup.
