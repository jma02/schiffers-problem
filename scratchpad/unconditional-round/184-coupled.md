# A rival at radius 2.15 must reach both tilted caps

Set \(k=1\), write the prescribed plane as \(e^{ix}\), and suppose the native planar sound-soft solid fits in the closed disk \(r\le43/20\). Assume the one-sided \(C^{1,\mathrm{Dini}}\) boundary and connected exterior hypotheses of the one-wave theorem. Every rival with the same complex far field lies in the polygon \(P\) given by
\[
 -145/32\le x\le23/4,\qquad (i/16)x+|y|\le j/64
\]
for each of the pairs
\[
 (-5,236),(5,268),(-8,256),(-4,232),(4,260),(0,238),
 (2,247),(-10,271),(-2,235),(6,281),(-12,293).
\]
The physical verification first proves the \((-5,236)\) guard. It uses that guard and its reflection to prove the right axial guard and rows \((-8,256),(-4,232),(4,260)\). Those five guards and their reflections give the remaining seven oblique or horizontal rows. All previously proved guards then give the left axial guard. The full-angular-order estimate bounds scattered modulus by \(0.983\) on \(r\ge32\). This procedure uses the native total, its tangential derivative, and nonnegative supporting curvature over the whole candidate half-plane. Strict containment in the native disk passes to the closed-disk statement as in the preceding proof. [Physical verifier](184-coupled.py) · [Wall-jet theorem](172-walls.md)

Both clipped polygons \(P\cap\{5x/8\pm y\le73/16\}\) have at most two Dirichlet eigenvalues at or below one. The exact cut-cell count uses 3,818 cells of side \(1/8\) for the upper cut, and reflection gives the other. The native disk lies strictly behind both cuts. If the obstacles differ, a discrepancy chamber supports two independent unit-frequency Dirichlet modes and has a ground state strictly below one. It cannot lie in either clip. In particular a competing wall reaches both strict caps. The resulting two supporting jets are readings of **the same physical outgoing coefficient sequence**. This verifies the geometric and spectral premises posed in the earlier pilot, with a slightly looser left axial bound. [Cut-cell estimate](178-cut-cells.md) · [Horizontal trace witness](175-paired-contacts.md)

Run the complete guard and spectrum checks from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/184-coupled.py
```

For two contacts varying independently across these new caps, two floating-point searches over both positions and both normalized curvatures found the smallest projected trace deficit near \(+3.024\), at \((3.3193,\pm2.4879)\) with both curvatures zero. Positive deficit means exclusion. This value uses orders up to 16 and leaves the continuum two-contact step open. The single-contact verifiers establish uniqueness at this same native radius independently. [Real quadrature verifier](182-radius.py) · [Refined support verifier](183-refined-support.py)
