# Two axial comparisons inside the preliminary polygon

Normalize \(k=1\), center the native disk at the origin, and let its incident plane be \(e^{ix}\). Suppose a matching rival lies strictly inside the fixed polygon \(W=(69/64)Q\). Put \(x_L=-37635/8192\) and \(x_R=46735/8192\). Then its entire closure lies in the following strict axial slabs.

| Maximum native radius | Left endpoint | Right endpoint | Forward extension |
|---|---:|---:|---:|
| \(57/25=2.28\) | \(x_L\) | \(48527/8192\) | \(x_R+7/32\) |
| \(229/100=2.29\) | \(x_L\) | \(49295/8192\) | \(x_R+5/16\) |

The preliminary polygon is already certified at 2.28, so the first slab holds unconditionally for every rival of a native obstacle in the prescribed disk. The 2.29 slab uses strict containment in \(W\) as a hypothesis. Both bounds cover contacts at arbitrary ordinates of the polygon and rivals with any number of components. A two-mode uniqueness argument also needs control of the transverse walls. [Preliminary enclosure at 2.28](276-envelope.md) · [Axial contact geometry](255-axial-caps.md) · [Earlier comparison at 2.27](264-axial-caps.md)

## Verifying the upper bounds

At each tested axial extremum the closed supporting line separates the native disk. Reflection across the incident axis reduces the search to nonnegative ordinates. The 255 construction partitions the entire remaining part of \(W\) at each end, including the complement of the axial face cone. For each nonempty rectangle the 278 checker tests all \(0\le\rho\le1\) and all values of the complex monopole. It recomputes phase energies and infinite tails at the reporting radius. Each proposed dual is fixed for both endpoints of a curvature interval. The outward projective tests cover every physical monopole. A mid-interval calculation can request further spatial subdivision. Only a successful test on both endpoints accepts a curvature interval. [Outward verifier](278-axial-caps.py) · [Selected phase multipliers](278-rows.json)

At 2.29 the two ends require 69 rectangles, 27 at the rear and 42 at the front. At 2.28 the larger-radius result already excludes the original left side and all points with \(x\ge x_R+5/16\). An additional 44 forward rectangles cover the closed strip from \(x_R+7/32\) through \(x_R+5/16\). Taking a smaller reporting radius uses the same disk center and the same preliminary polygon. The manifest stores all signed-coordinate rectangles as positive axial distances with a separate side sign. [Rectangle and tree counts](278-replay.tsv)

| Reporting radius and region | Accepted spatial tiles | Tiles outside the polygon | Curvature intervals | Projective nodes |
|---|---:|---:|---:|---:|
| 2.29, both ends | 3,021 | 30 | 57,351 | 7,995,721 |
| 2.28, additional forward strip | 1,191 | 8 | 28,989 | 3,816,918 |

## Limitation of the second-order wall test

The earlier forward cap \(x_R+1/8\) encounters feasible second-order field jets at both larger radii. In fact there are explicit finite outgoing cosine columns at the following points on the incidence axis, all strictly inside \(W\).

| Native radius | Forward point | Upper bound on \(Q+\lvert C\rvert\) | Lower bound on \(\operatorname{Im}(\overline{U_x}U_{yyyy})\) |
|---|---|---:|---:|
| \(57/25\) | \(x_R+1/8\) | \(-0.21314\) | \(0.0007033\) |
| \(57/25\) | \(x_R+23/128\) | \(-0.0023950\) | \(0.0006944\) |
| \(229/100\) | \(x_R+1/8\) | \(-0.54014\) | \(0.0006963\) |
| \(229/100\) | \(x_R+35/128\) | \(-0.0072367\) | \(0.0006722\) |

The degree-16 columns satisfy \(U=U_y=U_{yy}=0\) at the point. They satisfy the optical identity exactly and every real-phase budget strictly. Following the 264 construction, fix \(b_2,\ldots,b_{16}\) at the given dyadics except for a real parameter in \(b_2\). Solve the two complex contact equations for \(b_0,b_1\). The verifier bounds the determinant away from zero, brackets an exact optical root by opposite signs, and checks \(Q+|C|<0\) throughout this bracket. At each radius the physical upper cap lies just \(5/128\) beyond the outermost listed feasible point. To exclude the point itself, a proof must use information beyond these second-order contacts, the optical identity and all real-phase energy budgets. The nonzero fourth residual explicitly prevents each displayed field from vanishing on a regular local sound-soft wall through the flat contact. [Outward column verification](278-columns.py) · [Dyadic coefficients](278-columns.json) · [Fourth-order condition](264-axial-caps.md)

Run from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/278-columns.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/278-axial-caps.py --audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/278-axial-caps.py --jobs 12
~~~
