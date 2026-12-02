# Axial support bounds at native radii 2.295 and 2.30

Normalize the wave number to one, center the reporting disk on the origin and take the incident wave to be \(e^{ix}\). Set \(x_L=-37635/8192\) and \(x_R=46735/8192\). If the native obstacle is contained in the indicated disk, the closure of every obstacle with its complex far field lies strictly between the following axial supports.

| Maximum native radius | Left support | Right support |
|---|---|---|
| \(459/200=2.295\) | \(x_L\) | \(x_R+23/64=49679/8192\) |
| \(23/10=2.30\) | \(x_L-1/64=-37763/8192\) | \(x_R+13/32=50063/8192\) |

At 2.30 any rear extremum with \(|y|\geq1/4\) also satisfies the original strict cap \(x>x_L\). A rear supporting point that violates the original cap must therefore lie in \(|y|<1/4\) and \(x_L-1/64<x\le x_L\).

The bounds include rivals of arbitrary size, location and number of components. Both ends of each slab separate the native disk. For general wave number \(k\), the displayed lengths are in units of \(1/k\). The transverse contacts needed for a two-mode uniqueness proof are a separate condition.

## Excluding an axial support

The preliminary polygon \(W=(69/64)Q\) contains every matching obstacle strictly through native radius 2.30. An axial extremum outside the indicated slab would therefore be a contact in the corresponding closed half of \(W\). Reflecting the experiment about the incident axis allows nonnegative ordinates, with a separate parity transformation of the angular symbols on the rear side. Step 255 partitions the entire search region into signed-coordinate rectangles, including points outside the axial face cones. [Preliminary polygon](276-envelope.md) · [Axial reduction](255-axial-caps.md)

For each radius the verifier rebuilds the native energy bank with the supplied optical and phase multipliers. At each possible supporting point it excludes the three simultaneous complex conditions \(U=U_y=(1-\rho)U_{yy}-\rho U_v=0\), for all \(0\leq\rho\leq1\), where \(v\) is the outward horizontal normal. It applies the order-24 jet enclosure, infinite tail and common complex monopole test of 250. A trial dual stays fixed at both endpoints of the curvature interval. Both endpoint checks use outward arithmetic and a subdivision of the real projective plane. The midpoint only selects duals or requests a subdivision. [Contact test](250-forward-projective.md) · [Curvature and projective loop](278-axial-caps.py) · [Axial verifier](288-axial-caps.py) · [Phase multipliers](288-rows.json)

At 2.30 the first 47 regions cover the front from \(x_R+13/32\) and the rear from axial distance \(-x_L+1/32\) out to \(W\). Ten more rear rectangles, labeled axial stripe −1, reach inward from that rear support to distance \(-x_L+1/64\) for \(0\le y\le 1/4\) and to \(-x_L\) for \(y\ge1/4\). At 2.295 the original 47-region result applies with the same center and larger reporting disk. The additional 52 rectangles extend the rear to \(x_L\) and the front to \(x_R+23/64\). Signed axial distances in the manifest are measured from the origin and are nonnegative on each side. [Complete rectangle manifest](288-replay.tsv)

| Radius and side | Rectangles | Accepted spatial tiles | Tiles outside the polygon | Curvature intervals | Projective nodes |
|---|---:|---:|---:|---:|---:|
| 2.30, rear | 36 | 1,510 | 24 | 15,971 | 2,644,403 |
| 2.30, forward | 21 | 869 | 2 | 23,806 | 3,807,603 |
| 2.295, additional rear strip | 10 | 377 | 3 | 4,369 | 737,884 |
| 2.295, additional forward strip | 42 | 942 | 6 | 24,988 | 3,789,807 |

An attempt to retain the original rear cap at 2.30 over the two lowest ordinate bands reached the spatial subdivision limit in both. The proved 2.30 rear bound uses the relaxed cap on those two bands. This calculation leaves the validity of the original rear cap at those ordinates open.

## How tightly can the forward support be placed?

The following explicit even cosine columns through degree 16 satisfy the optical identity and every real-phase energy inequality while enforcing \(U=U_y=U_{yy}=0\) at the listed forward-axis points. The verifier solves for the two low modes from the contact equations and brackets an exact real optical root in the remaining coefficients. The strict energy and fourth-derivative bounds hold on that entire bracket. [Optical-root argument](278-axial-caps.md) · [Outward verification](288-columns.py) · [Dyadic coefficients](288-columns.json)

| Native radius | Offset from \(x_R\) | Upper bound on \(Q+\lvert C\rvert\) | Lower bound on \(\operatorname{Im}(\overline{U_x}U_{yyyy})\) |
|---|---:|---:|---:|
| \(459/200\) | \(5/16\) | \(-0.0560462\) | \(0.0006628\) |
| \(459/200\) | \(83/256\) | \(-0.0083455\) | \(0.0006607\) |
| \(23/10\) | \(3/8\) | \(-0.0206970\) | \(0.0006494\) |
| \(23/10\) | \(97/256\) | \(-0.0045371\) | \(0.0006487\) |

Each point lies strictly in \(W\). The outermost displayed feasible offsets are respectively \(9/256\) and \(7/256\) inside the proved forward caps. A pointwise test using only the three second-order contact equations, the optical identity and the real-phase energy budgets therefore accepts a feasible jet beyond each previously proved forward support. The fourth residual is nonzero with \(|U_x|>0\), which rules out an actual smooth wall for each displayed column. [Fourth-order necessary condition](264-axial-caps.md)

Run from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/288-columns.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/288-axial-caps.py --audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/288-axial-caps.py --jobs 12
~~~
