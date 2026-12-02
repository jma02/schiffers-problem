# One prescribed plane wave identifies a planar sound-soft obstacle through \(kR=2.27\)

Suppose the true obstacle fits in a closed disk of radius \(R\) and \(kR\le227/100\). Its exact complex far field in all observation directions for one prescribed incident plane wave uniquely determines it among all bounded planar sound-soft obstacles with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls. The true obstacle and its rivals may be disconnected. A rival has no size restriction, and the center of the disk need not be known to the observer.

The preliminary enclosure at 2.27 had room for a chamber with a double second eigenvalue. The tighter enclosure excludes that chamber. The new ingredient is the slope and curvature of an upper comparison curve *inside* the polygon already certified at 2.26. Making the comparison curve steeper or more sharply curved changes the derivatives that the pressure would have to satisfy at first contact. One can thereby exclude a contact even at a lower height. [Earlier three-mode bound](262-envelope.md) · [Previous two-mode polygon](265-native-radius.md) · [Theorem and diagram](../../finite_list_short.pdf#page=20)

## Proof

Scale lengths by \(k\), take the disk center as origin, and orient the incident plane in the positive horizontal direction. The established supporting-line tests at 2.27 confine every rival to \(W=(69/64)Q\) and to the axial interval
\[
        x_L=-37635/8192<x<x_+=47759/8192 .
\]
Here \(Q\) is the preliminary polygon used in the earlier size bounds. [Full outer comparison](262-envelope.md) · [Both axial extrema](264-axial-caps.md)

Write \(Z(x)=Y(x-1/8)\) for the upper comparison curve at 2.26. Use \(T=Z+\delta\), where the correction and its first derivative vanish through \(x=3/2\). Integrate a rational, piecewise constant second derivative over eight intervals from \(3/2\) to \(17/4\). This correction returns to zero height and slope at \(17/4\). On \([45/8,183/32]\) add a further second derivative of \(-1/8\), and continue its final slope through the right endpoint. The exact geometry check gives
\[
          -289/11264\le\delta(x)\le0, \qquad T''\le0
\]
on each quadratic interval, with continuous matching values and slopes. All tangents to \(T\) strictly separate the native disk from a contact on or above \(T\). The verifier finds the true extremum on each whole interval by also checking any interior stationary point. [All correction coefficients and the geometry proof](271-inward-curve.md)

If a rival reaches the graph, take a maximizer of \(e=y-T(x)\) on its closure. Then \(e\ge0\). The concave graph translated upward by \(e\) touches the rival there, and its tangent supports the rival and misses the native disk. The exterior half-plane belongs to the unbounded common exterior. Thus the analytic native field vanishes along the touching rival wall. Its value, first tangential derivative and a curvature-dependent combination of its second tangential and first normal derivatives must vanish there. Each native energy inequality imposes a quadratic constraint on the same complex angular mean of the outgoing wave. At every admissible contact the checks exclude all possible means. They bound the contributions of every angular order beyond 24 and cover the full permitted curvature interval, including the singular contact. [Contact equations](216-curved-graph.md) · [Simultaneous inequalities](254-rear-projective.md)

| Panels | Physical comparison used in the final replay |
| --- | --- |
| 0–17 and 23–60 | The 2.27 tests on the original shifted curve, which is identical to \(T\) here. [Left and central proof](274-left-center.md) |
| 18–22 | The rear test at 2.27, including both one-sided curvature values at the tight knot. [Rear-wall proof](272-rear-knot.md) |
| 61–101 | The corrected curve throughout the forward region, including its last point. [Forward proof](271-inward-curve.md) |

The combined partition has 111 closed pieces over 102 panels. Its audit verifies each exact horizontal interval, its full upper offset in \(W\), and the absence of gaps over \([x_L,x_+]\). The physical checks report 11,086 terminal spatial rectangles, 66,802 terminal curvature intervals and 14,612,354 projective chart nodes on accepted spatial rectangles. A fresh combined replay reproduced all 111 rows and every stored count. Reflection of the entire experiment across the incident axis gives the lower bound. Consequently every rival lies in \(|y|<T(x)\). [Combined verifier](275-native-radius.py) · [Full replay](275-native-replay.tsv)

Since \(T\le Z\), the fixed two-mode polygon from 2.26 contains this entire curved region. At the *new* radius the native disk also lies in all 105 tangent half-planes of that polygon and inside its two axial bounds. The combined geometry check verifies that disk inclusion directly by exact squared distances. The polygon still has at most two even Dirichlet modes and zero odd modes through one, counting multiplicity. If two distinct obstacles produced the same data, a bounded chamber within the polygon would carry two independent real quadratures of the plane-wave field at eigenvalue one and a ground state strictly below one. Extension by zero would supply three independent trial functions of Rayleigh quotient at most one. This contradiction proves uniqueness, including the endpoint. [Polygon and spectral verifier](265-shifted-spectrum.py) · [Chamber argument](../../finite_list_short.pdf)

## Replay

Run from the repository root. The geometry and partition audits can be run separately from the full physical replay.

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
check 275-native-radius --audit
check 275-native-radius --jobs 12
check 265-shifted-spectrum
```

The certified singleton threshold has moved from 2.23 to 2.27. At 2.27 the outer disk spans \(2.27/\pi\approx0.723\) wavelengths in diameter. Through 2.367 the current size-only conclusion allows at most two candidates. The finite-list theorem applies at arbitrary size, where ruling out a final pair remains open. [Two-candidate theorem](231-list-two.md)
