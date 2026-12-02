# One prescribed plane wave identifies a planar sound-soft obstacle through \(kR=2.28\)

Let \(D\) be a bounded planar sound-soft obstacle with one-sided \(C^{1,\mathrm{Dini}}\) walls and connected exterior, possibly with multiple material components. Suppose \(D\) fits in some closed disk of radius \(R\) and \(kR\le57/25\). The exact complex far field at wavenumber \(k\), measured in every observation direction for one prescribed incident plane wave, identifies \(D\) among all obstacles in this class. Only \(D\) has the stated size restriction. The disk center can be unknown. The largest admitted disk has diameter \(2.28/\pi\approx0.726\) wavelengths. [Corollary 8 and Figure 14](../../finite_list_short.pdf#page=20)

## Where the larger radius changes the proof

Scale lengths by \(k\), center the native disk at zero, and point the incident plane toward increasing \(x\). Every matching obstacle lies in the preliminary polygon \(W=(69/64)Q\). At radius \(2.28\) a finite outgoing field can satisfy the optical identity, all the real-phase energy budgets and the flat-contact equations at the previous right cap. Its fourth derivative rules out a regular wall there for this particular field. The second-order comparison needs a new right cap. The replacement supporting-line estimates place the closure of every rival in
\[
              -37635/8192<x<48527/8192 .
\]
This leaves more room in front of the obstacle. [Preliminary polygon](276-envelope.md) · [Axial caps and explicit fields at the former cap](278-axial-caps.md)

Let \(T\) be the upper comparison curve. To the left of \(x=1/2\), alter the \(2.27\) profile by at most \(21/10240\) near the rear knot \(x=-19/8\). This changes the tangent and the minimum possible normalized curvature of the touching wall. To the right of \(x=1/2\), integrate the rational forward curvature correction. It gives the forward tip more height while also prescribing how sharply a touching wall must bend. Heights and slopes agree exactly at the join. Every intervening quadratic is concave and all tangent lines strictly separate the native disk. The joined profile and each one-sided second derivative are covered by the exact geometry checks. [Rear geometry and inequalities](280-rear-curve.md) · [Forward geometry and inequalities](279-forward-curve.md)

## Why this gives uniqueness

If any rival reaches the upper graph, maximize \(e=y-T(x)\) on its compact closure. Then \(e\ge0\). The axial bounds put this maximum in the interior of the interval on which the curve is defined. Its translated tangent supports the rival and misses the native disk. Equality from the outer half-plane forces the analytic native pressure to vanish on the rival wall near the contact. Consequently its value, tangential derivative and a curvature-dependent combination of its second tangential derivative and normal derivative vanish there. Several necessary energy inequalities must all hold for the *same* complex angular mean of the outgoing field. The interval calculations rule this out at every allowed location, offset and one-sided curvature, including a point of vanishing pressure gradient. They bound all omitted angular orders beyond 24. [Contact equations](216-curved-graph.md) · [Simultaneous tests and error bounds](254-rear-projective.md)

The comparison covers 104 horizontal panels by 140 closed pieces. The right axial cap bisects the last panel. Its first half closes the partition exactly at the cap. The combined audit reconstructs every exact endpoint and the upper offset for each piece from \(W\). Its independent full replay and the component replays give identical cell counts for all 140 pieces. They use 15,170 terminal spatial cells, 96,518 terminal curvature intervals and 20,028,687 projective nodes on accepted spatial cells. Reflection about the incident axis gives the lower comparison. [Combined verifier](282-native-radius.py) · [Complete replay](282-native-replay.tsv)

Both solids lie in the single convex polygon formed by the two axial lines, \(W\), and the tangents at the curve's knots and extra eighth-grid nodes, together with their reflections. The native disk clears every defining line. The rational square-average comparison on 30,104 upper-half grid cells gives at most two eigenvalues through \(2009/2000\), both in the even subspace. A pair of distinct matching obstacles would give a bounded discrepancy chamber in the polygon with a ground state below one and two independent real pressure components at eigenvalue one. Extending these three functions by zero gives a three-dimensional space on which the Rayleigh quotient is at most one, a contradiction. This also proves the endpoint. [Joined polygon and spectral bound](281-joined-spectrum.md) · [Why a discrepancy costs three modes](../../finite_list_short.pdf#page=21)

The previous singleton threshold was \(2.27\). The size-only result through \(2.367\) allows at most two candidates. At arbitrary size the list is finite, and the remaining pair has yet to be excluded. [Previous singleton proof](275-native-radius.md) · [Two-candidate bound](231-list-two.md)

## Replay

Run from the repository root. The preliminary-envelope verifier reports its tested native radii for each supporting normal. The axial-multipliers script verifies the stricter forward limit at \(2.28\). The combined run uses only the roof panels needed for this slab.

~~~sh
check() {
  script=$1
  shift
  OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt \
    python -IB "scratchpad/unconditional-round/$script.py" "$@"
}
check 276-envelope --jobs 12
check 278-axial-caps --audit
check 278-axial-caps --jobs 12
check 282-native-radius --audit
check 282-native-radius --jobs 12
check 281-joined-spectrum
~~~
