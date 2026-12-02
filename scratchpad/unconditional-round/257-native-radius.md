# One prescribed wave identifies the obstacle through \(kR=2.235\)

Let the true planar sound-soft obstacle fit in a closed disk of radius \(R\). If \(kR\le447/200\), the full complex far field of one prescribed incident plane wave identifies the obstacle among all bounded planar obstacles with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls. Both solids may have several components. Only the true obstacle needs to satisfy the disk hypothesis.

The enclosing polygon is the one used at 2.23. Its position is selected by the sign of a real combination of seven sine coefficients of the measured pattern, with the expansion centered on the containing disk. To extend the argument, we use another coefficient of the same measurement. The angular mean \(b_0\) is a single complex number. A proposed wall contact must give the same \(b_0\) in every energy inequality derived from the incident wave. At the difficult rear contacts, individual inequalities admit possible means. Their admissible sets have empty common intersection. The comparison checks all complex means and therefore imposes no extra condition on the measured data. [Placement and physical equations](245-translated-enclosure.md) · [Individual-test obstruction](251-rear-lift.md) · [Simultaneous comparison](254-rear-projective.md)

## Proof and coverage

Take \(k=1\) after rescaling, put the disk center at zero and the incident direction along the positive horizontal axis. Write \(Q\) for the preliminary polygon of the 2.225 proof, \(Y\) for its fitted concave comparison curve, and \(d=1/16\).

1. All 164 face and substrip tests place every rival inside \((33/32)Q\). Separately, since the native disk fits in the disk of radius \(9/4\), the established larger enclosure \((69/64)Q\) applies. Inside that larger enclosure, the axial contact test confines all rivals to \(-37635/8192<x<46735/8192\). [Face replay](257-polar-replay.tsv) · [Larger enclosure](253-three-modes.md) · [Two axial extrema](255-axial-caps.md)
2. If a rival reaches \(y\ge Y(x)+d\), maximize \(y-Y(x)\) on its closure. Concavity gives a supporting line through that point which the native disk misses. The shared exterior field would have to vanish along the wall through the point and satisfy the two derivative readings there. The table covers every such contact, up to the axial endpoints. The fringe includes the inner polygon boundary. The reflected physical experiment gives \(y>-Y(x)-d\).

| Closed panels | Inside \(Q\) | From \(Q\) to \((33/32)Q\) |
| --- | --- | --- |
| 0–16 | 26 polar pieces | Polar fringe |
| 17–30 | 14 entire panels using the same \(b_0\) | Polar fringe, with panel 20 covered out to \((69/64)Q\) by the rear test |
| 31–59 | 29 entire panels using the same \(b_0\) | Polar fringe |
| 60–100 | 189 pieces including the right tip | 158 fringe pieces |

   The left and central fringe covers 194 pieces in addition to the whole-panel check at 20. The central comparison accepted 835 spatial rectangles and 3,624 curvature intervals. The wall curvature can take its full admissible range. Each interval check includes the infinite tail of the outgoing angular expansion. [Left and fringe verifier](257-outer-and-rear.py) · [Rear comparison](254-rear-projective.md) · [Central verifier](257-central-projective.py) · [Central replay](257-central-replay.tsv) · [Forward comparison and counts](256-forward-lift.md)

3. If the measured sine functional is nonpositive, the signed test excludes the maximum in \(Y(x)-d\le y\le Y(x)+d\). Its 404 closed quarters cover all 101 panels. Thus every rival fits in the downward translate of the centered curved region by \(d\). For the opposite sign apply the argument to the reflected experiment and translate up. [Functional and reflection](242-odd-sign.md) · [Signed replay at 2.235](249-signed-strip.md)
4. Each translated region fits in its translate of the same spectral polygon. The supporting lines remain farther than \(5/2\) from the origin on the two inward curved walls. The axial lines also miss the native disk. Both solids are therefore in the selected polygon. Its two parity counts bound the total number of Dirichlet eigenvalues through one by two, counting multiplicities. A discrepancy between two solids would give a bounded chamber carrying both independent real phases of the total field at eigenvalue one, and a ground state strictly below one. Extension by zero contradicts the polygon count. A smaller native disk qualifies by containment. [Polygon geometry and spectral calculation](237-native-radius.md) · [Translation geometry](245-translated-enclosure.md)

## Reproduction

From the repository root set the shell function below. The earlier coarse enclosure can be replayed with the first call. The two geometry checks and the spectral count use exact rational comparisons.

```sh
check() {
  script=$1
  shift
  OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt \
    python -IB "scratchpad/unconditional-round/$script.py" "$@"
}
check 245-translated-enclosure --coarse
check 253-three-modes --jobs 12
check 255-axial-caps --jobs 12
check 257-outer-and-rear wide --jobs 12
check 257-outer-and-rear graph --jobs 12
check 257-outer-and-rear fringe --jobs 12
check 254-rear-projective --all --jobs 12
check 257-central-projective --jobs 12
check 256-forward-lift --workers 12
check 249-signed-strip --workers 12
check 245-translated-enclosure --spectrum
```

The global radius gain over 2.23 is \(1/200\). The unrestricted planar one-wave problem still requires eliminating a possible rival for arbitrarily large \(kR\). Through \(2.367\) the current size-only list bound is two. [Two-candidate theorem](231-list-two.md)
