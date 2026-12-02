# One prescribed wave identifies every planar obstacle through \(kR=2.26\)

Suppose a bounded planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) boundary fits in a closed disk of radius \(R\). If \(kR\le113/50\), its exact complex far field for one prescribed incident plane wave, observed in every direction, uniquely determines the obstacle. Both it and its rivals may have several components. A rival's size and location are unrestricted, and the disk center need not be known to the observer.

The 2.25 proof fitted all rivals inside a single two-mode polygon. At 2.26 we move the bounding curve forward along the incident direction and give the rival more room at the forward end. The same placement works for every measurement. [Centered comparison at 2.25](261-native-radius.md) · [The theorem and its diagram](../../finite_list_short.pdf#page=20)

## Why the shifted curve works

Measure lengths in units of \(1/k\). Center the true disk at the origin and take the incident wave to be \(e^{ix}\). Write \(d=1/8\), \(x_L=-37635/8192\) and \(x_R=46735/8192\). Since \(2.26<2.27\), the physical bounds at the latter radius place every rival inside \(W=(69/64)Q\) and give the strict axial slab
\[
             x_L < x < x_R+d=47759/8192 .
\]
The enclosure proof tests 164 face pieces. The axial proof covers both extrema throughout the enclosure, including contacts outside the axial face cones. [Preliminary polygon at 2.27](262-envelope.md) · [Axial bounds at 2.27](264-axial-caps.md)

Let \(Y\) be the concave quadratic spline of the 2.225 proof. Compare the upper rival wall with \(Z(x)=Y(x-d)\) over the entire extended slab. If the rival reaches this graph, choose a point maximizing \(e=y-Z(x)\) on its closure. Then \(e\ge0\). Concavity puts the whole rival below the tangent through that point. The native disk lies strictly below the tangent. Thus the native field is analytic near the contact, agrees with the rival field on the common exterior side and vanishes along the rival wall there. Its pressure, tangential derivative, and a curvature-dependent combination of its normal and second tangential derivatives must all vanish. This applies on either side of a spline knot and includes singular points of the pressure. [Supporting-wall equations](216-curved-graph.md) · [Shift and rational panel construction](265-shifted-roof.py)

Each energy inequality at the proposed contact restricts the real and imaginary parts of the outgoing field's angular mean. The actual wave must satisfy all of the inequalities with one complex value. The comparison checks every such value by normalizing one of the three real homogeneous coordinates. On each resulting chart box at least one inequality is violated. The check bounds every higher angular mode beyond the 24 retained orders. It also covers every admissible wall curvature up to the singular endpoint. Each spatial interval runs from the curve itself to an explicit upper offset covering the preliminary polygon. Rectangles discarded by the extra left-hand check lie wholly beyond a known cap of that polygon. [Common angular mean](254-rear-projective.md) · [Left-hand checks](268-shifted-left.md) · [Forward checks](269-forward-shift.md)

There are 102 closed horizontal intervals. Seven central intervals use four quarters each. The resulting 123 pieces match at their rational endpoints from \(x_L\) to \(x_R+d\). Together they give 21,743 terminal spatial rectangles and 149,317 terminal curvature intervals, with 43,016,024 projective chart nodes recorded on accepted spatial rectangles. Excluding all the upper contacts gives \(y<Z(x)\). Reflection of the entire experiment across the incident axis preserves its disk and plane wave. Applying the upper bound to this reflected pair gives \(y>-Z(x)\) on the original rival. [Partition audit and complete verifier](265-native-replay.py) · [Per-piece replay](265-native-replay.tsv)

## Why the enclosure implies uniqueness

Bound the slab from above and below by tangents to \(Z\) and their reflections. This gives a fixed polygon containing the entire curved region. Every one of those half-planes also contains the closed native disk, as checked by exact squared distances. On a mesh of spacing \(1/32\), 29,918 upper cells give at most two even Dirichlet eigenvalues and zero odd eigenvalues through one, counting multiplicity. [Construction and spectral count](265-shifted-spectrum.py)

Two distinct solids with the same far field would produce a bounded chamber of disagreement in the polygon. The real and imaginary parts of the common traveling-wave field give two independent Dirichlet modes there at eigenvalue one. The connected chamber also supplies a ground state strictly below one. Extending these functions by zero to the polygon would give three independent trial functions with Rayleigh quotient at most one. This contradicts the count. Smaller native disks qualify by containment. [Chamber argument in the paper](../../finite_list_short.pdf)

## Replay

Run from the repository root. The partition audit reads the manifest. The full physical replay recomputes each inequality, including all seven central quartered intervals and both supplements. Real-valued solver output only proposes multipliers. Acceptance uses outward interval bounds. A fresh full replay reproduced all 123 rows and every stored count. The cut-cell spectral estimate is a separate calculation on the exact rational polygon.

```sh
check() {
  script=$1
  shift
  OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt \
    python -IB "scratchpad/unconditional-round/$script.py" "$@"
}
check 245-translated-enclosure --coarse
check 262-envelope --jobs 12
check 264-axial-caps --jobs 12
check 265-native-replay --audit
check 265-native-replay --jobs 12
check 265-shifted-spectrum
```

The new bound exceeds 2.23 by 0.03. The largest qualifying native disk spans \(2.26/\pi\approx0.719\) wavelengths in diameter. At 2.27, the preliminary polygon and the extended axial slab still hold. A hypothetical chamber must have exactly a double second eigenvalue at the measured frequency. Extending uniqueness to 2.27 still requires excluding that chamber. The three regional contact estimates at 2.27 give sufficient local heights for portions of the original curve. Through 2.367, the general size-only list bound remains two. At arbitrary size the finite-list theorem leaves the last pair open. [Three-mode result](262-envelope.md) · [Regional wall estimates at 2.27](266-local-lifts.md) · [Two-candidate theorem](231-list-two.md)
