# Physical noncommuting same-member sewing contract

The regression
`SymmetryDensityRestoration.PhysicalNoncommutingSameMemberCoset` belongs to the
existing `MODULE_CELL_SYMMETRY_rotation_k` target. It changes tests only; no
production cache policy, INPUT, density projection or restoration algorithm is
changed.

## Actual geometry and mapping

The controlled geometry has one atom at the origin with a complete p shell,
in the implemented real-harmonic order $[z,-x,-y]$. The eight spatial C4v/D4
operations are $r^j$ and $r^jh$, where $r$ rotates the xy plane by a quarter
turn in the row-vector convention and $h=\operatorname{diag}(1,-1,1)$.
Production atom-map construction and `cal_Ms_for_operations` build all sewing
matrices used by the test. No synthetic rotation injection is used.

The representative is $k_{\rm rep}=(1/4,0,0)$ and the selected nontrivial
member is $k_{\rm full}=(0,1/4,0)$. The actual
`FieldSymmetry::build_static_star_map` convention is

$$k_{\rm full}G_a=k_{\rm rep}.$$

With operation IDs $0\ldots3$ for $r^j$ and $4\ldots7$ for $r^jh$, the first
complete allowed-operation ordering chooses $a=r^3$ (ID3). Reordering the same
complete closed group to prioritize ID7 makes the production mapper choose
$b=r^3h$ (ID7) for exactly the same member. Both routes are checked against
their actual star IDs. Conversely, $ha$ (ID5) maps this member to
$(-1/4,0,0)$, not the representative; $ah\ne ha$ is asserted directly.

For any two legal routes $k_{\rm full}a=k_{\rm full}b=k_{\rm rep}$,
$h=a^{-1}b$ fixes the representative and $b=ah$. Reversing that product is
not generally legal. The representative's production little group is
exactly identity and the mirror $h$ in this fixture.

## Independent Cartesian and stored-density oracle

Let $L$ map Cartesian coordinates to p harmonics:

$$
L=\begin{pmatrix}0&0&1\\-1&0&0\\0&-1&0\end{pmatrix},
\qquad p(d)=Ld_{\rm col}.
$$

Since $d_{\rm row}\mapsto d_{\rm row}G$ means
$d_{\rm col}\mapsto G^Td_{\rm col}$, the independent Cartesian sewing oracle
at this origin is

$$M(G)=LG^TL^T.$$

Every cached production matrix in both owners is checked against this oracle.
The atom is fixed without return lattice, so these matrices are k-independent
in this fixture. Therefore

$$M(ah)=M(h)M(a),\qquad M(h)M(a)\ne M(a)M(h).$$

For the implemented stored density $Q=\overline C f C^T$, define the unscaled
action $T_g(Q)=M_g^TQ\overline{M_g}$. It follows that

$$
T_b(Q)=T_a(T_h(Q)),\qquad
T_b(Q)-T_a(Q)=T_a(T_h(Q)-Q).
$$

The four-member star divides Q by 4 exactly once after this action. The test
uses independent dense four-index loops, not the production rotation kernel,
to calculate each expected target density from the Cartesian matrices.

The positive Hermitian, strictly diagonally dominant Q has unequal diagonal
values and a nonzero complex z/x coupling. It is mirror-invariant but not
quarter-turn-invariant. Two actual same-member restoration routes agree.
Adding a small complex x/y coupling gives a Hermitian positive-definite
negative control that is not mirror-invariant: the two restored routes differ.
The z/x coupling also makes the incorrectly ordered matrix product produce a
distinct density, not just an undetectable common phase. Inputs, both complete
cached matrix sets and both sewing generations remain unchanged by restoration.

These are coefficient-space contract assertions. There is no little-group
averaging to make the negative control agree; the existing no-project
restoration behavior is retained.

## Cache and evidence boundaries

Production builds only chosen star operations plus little-group operations.
The base owner does not cache ID7, and the alternate owner does not cache ID3;
those absences are asserted. Each owner uses its own valid production star
selection and fresh geometry construction. This does not claim that the
runtime cached-only covariance diagnostic covers this alternate pair with one
owner, and does not expand that diagnostic's cache.

Origin/no-return-lattice sewing avoids a k-dependent Bloch cocycle here. The
same matrix product is not certified for displaced atoms, reciprocal wrapping,
general k-dependent sewing, antiunitary operations or time-dependent A sewing.
This fixture is not a material accuracy or full solver certification.

Implementation verification is limited to read-only source/interface review
and `git diff --check`. The implementation agent did not compile, execute the
test, launch a material calculation, commit or push. Root must perform the
guarded complete-target and selected-case MPI checks before test acceptance.
