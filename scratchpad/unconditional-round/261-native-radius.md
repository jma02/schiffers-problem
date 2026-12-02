# One prescribed plane wave identifies every planar obstacle in a disk of radius \(9/(4k)\)

Let a bounded planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls be contained in a closed disk of radius \(R\). If \(kR\le9/4\), its exact complex far field, measured in all observation directions for one prescribed incident plane wave, identifies the obstacle among all obstacles of that class. The true obstacle and its rivals may have several components. Rivals have arbitrary size and location. The observer need not know the center of the disk.

At 2.235 the sign of seven measured sine coefficients selected the vertical position of the enclosure. At 2.25 a single centered polygon works for every measurement. What matters is that at any point of a rival's wall, every energy inequality for the incident wave must hold for the **same complex angular mean** of the outgoing field. Checking these inequalities together excludes contacts that survived the individual tests. [Earlier translated enclosure](257-native-radius.md) · [Example where every individual test fails](258-unshifted-rear.md)

## Proof

1. Measure distances in units of \(1/k\), center the containing disk at the origin, and put the incident direction along the positive horizontal axis. The native obstacle fits in the disk of radius \(9/4\). The preliminary support tests place every matching rival in \(W=(69/64)Q\), where \(Q\) is the preliminary polygon of the 2.225 proof. A second test using only \(W\) puts both horizontal extrema of any rival strictly between \(x_L=-37635/8192\) and \(x_R=46735/8192\). [All preliminary faces](253-three-modes.md) · [Axial comparison at 2.25](259-axial-caps.md)
2. Let \(Y\) be the concave spline of the earlier fixed polygon. Suppose a point of the rival has \(y\ge Y(x)\). Maximize \(y-Y(x)\) on the rival. Its wall touches the translated curve \(Y+e\) at that point, for some \(e\ge0\). Concavity puts the whole rival below the tangent there. The tangent also misses the true disk. The native field is analytic across the contact, agrees with the rival's field from its exterior side, and therefore vanishes on the wall near that point. This gives a zero pressure, a zero first tangential derivative, and a relation between the second tangential derivative and the normal derivative. The wall curvature is allowed to range over all values compatible with support. The zero-gradient case is included. [Wall equations including singular contacts](216-curved-graph.md)
3. For each horizontal panel the test covers every offset from zero up to the largest possible height of a point in \(W\). Each set of wall readings would require several quadratic energy inequalities in the real and imaginary parts of the same outgoing coefficient \(b_0\). The inequalities come from the native disk and the wall equations, after bounding the other angular orders. For each possible \(b_0\), the interval verifier certifies a strict violation of at least one inequality. The three bounded charts cover all its possible values by normalizing the largest coordinate of \((1,\Re(b_0-c),\Im(b_0-c))\). The shift \(c\) is fixed. Each cell check includes spatial interpolation errors, the full admissible curvature range, and a uniform estimate of the tail beyond order 24. The table covers all 101 closed panels with no gap. [Projective test](250-forward-projective.md) · [Corner interpolation and graph tails](254-rear-projective.md)

| Panels | Horizontal interval | Certified disk radius | Verification |
| --- | --- | ---: | --- |
| 0–16 | \([x_L,-89/32]\) | 2.25 | [Left and central verifier](261-central-roof.py) |
| 17–30 | \([-89/32,-21/16]\) | 2.27 | [Rear proof and replay](258-unshifted-rear.md) |
| 31–59 | \([-21/16,5/4]\) | 2.25 | [Left and central replay](261-central-replay.tsv) |
| 60–100 | \([5/4,x_R]\) | 2.25 | [Forward proof and replay](260-forward-zero.md) |

   A native disk of radius 2.25 also satisfies the radius-2.27 hypothesis of the rear test. Each test uses the same curve, zero offset and polygon scale \(69/64\). On panels 0–16 and 31–59 together the proof accepted 6,284 spatial rectangles and 24,045 curvature intervals.

4. The exclusions rule out the maximum and give \(y<Y(x)\) on the rival. Reflect the entire experiment across the horizontal axis. This preserves the horizontal incident wave and disk. Applying the same exclusion to the reflected pair gives \(y>-Y(x)\) on the original rival. Thus every rival is in the centered region \(x_L<x<x_R,\ |y|<Y(x)\).
5. This region lies in the fixed polygon \(P_*\). Its nonaxial caps in \(Q\) have slack at least \(2254617/67108864\) on the spline, and its remaining upper and lower tangents bound the spline by concavity. Both axial lines and every upper and lower supporting line miss the native disk. Hence both obstacles are in \(P_*\). The Dirichlet count on the polygon gives at most two eigenvalues through one, counting multiplicity. Two distinct obstacles would produce a bounded chamber in their enclosure where the real and imaginary parts of the field were independent eigenfunctions at eigenvalue one. The connected chamber also supplies a ground state strictly below one. Extending all three functions by zero violates the polygon count. [Geometry and spectral proof](237-native-radius.md) · [Exact panel and polygon containment check](261-coverage.py)

## Reproduction

From the repository root the commands below reproduce the physical and spectral bounds. The spectral run checks the spline against the polygon and its two parity counts on 16,817 upper cells. The replay files contain the rational panel endpoints and per-panel counts.

```sh
check() {
  script=$1
  shift
  OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt \
    python -IB "scratchpad/unconditional-round/$script.py" "$@"
}
check 245-translated-enclosure --coarse
check 253-three-modes --jobs 12
check 259-axial-caps --jobs 12
check 258-unshifted-rear --all --jobs 12 --widen 69/64
check 261-central-roof --jobs 12
check 260-forward-zero --jobs 12
check 261-coverage
check 245-translated-enclosure --spectrum
```

The improvement from 2.23 to 2.25 corresponds to an additional \(0.02/\pi\) wavelengths across the diameter of the true disk. The result allows a diameter of about \(0.716\) wavelengths. At \(kR\le2.367\) the size-only bound on the one-wave list is two. At arbitrary size the finite-list theorem still leaves open how to exclude the last pair. [Two-candidate theorem](231-list-two.md) · [Finite-list paper](../../finite_list_short.pdf)
