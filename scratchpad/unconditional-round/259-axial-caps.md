# Both original axial caps at native radius 2.25

Take \(k=1\), rotate the incident plane to \(e^{ix}\), and center the closed native disk of radius \(9/4\) at the origin. For bounded planar sound-soft solids with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls, every rival producing the same complex far field is confined to
\[
                    -37635/8192 < x < 46735/8192 .
\]
Thus the original right endpoint works at 2.25, including for a rightmost wall point on the incident axis. The competing obstacle can be disconnected and its size is unrestricted. The conclusion concerns horizontal extent; the known three-mode enclosure still allows one competing obstacle for general data. [Three-mode enclosure at 2.25](253-three-modes.md)

The outer guard is \((69/64)Q\), established independently at the same radius. For each of the two normal directions, every potentially violating supporting point in that polygon lies in one of the 114 initial rectangles in the [axial slab argument](255-axial-caps.md). Reflecting the whole experiment across the incident axis covers the negative ordinates. On each rectangle, the free complex monopole must agree in every real-phase energy estimate for the native. The projective certificate excludes the supporting-wall equations for the full closed curvature interval on every spatial and projective subbox. It uses the same integer multipliers as at 2.235, with newly computed Bessel ratios, positive-order completions and infinite tails at \(a=9/4\). The new verifier keeps its own radius-specific multiplier cache. The spatial interpolation, the change of incident phase when checking the rear and the uniform projective margin \(2^{-12}\) are as in the earlier slab argument. [Interval verifier](259-axial-caps.py)

In particular, any proposed supporting point in an auxiliary comparison polygon restricted to \(x\ge 23/4\) is excluded already by this slab, since \(23/4-46735/8192=369/8192>0\). This conclusion uses only the \((69/64)Q\) enclosure at 2.25.

## Replay

Every one of the 114 initial regions closed at the larger radius. The proof tested the full coarse-guard region beyond each original cap, including all near-axis strips and the complements of the face cones.

| Side | Initial regions | Accepted spatial tiles | Tiles outside the coarse guard | Terminal curvature intervals | Projective chart nodes | Maximum spatial depth |
|---|---:|---:|---:|---:|---:|---:|
| Left | 27 | 2,130 | 50 | 25,299 | 1,835,653 | 7 |
| Right | 87 | 4,141 | 15 | 102,313 | 4,140,231 | 9 |
| Total | 114 | 6,271 | 65 | 127,612 | 5,975,884 | 9 |

The per-region replay records the side, ordinate band and axial subinterval followed by the five numerical counts shown after the initial-region column. [Full replay counts](259-replay.tsv)

Run from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/259-axial-caps.py --jobs 13
~~~
