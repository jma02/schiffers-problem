# The axial comparison at 2.27 and an obstruction at the original forward tip

Set \(k=1\), keep the prescribed incident plane \(e^{ix}\), and center the native disk of radius \(a=227/100\) at the origin. Write \(x_L=-37635/8192\), \(x_R=46735/8192\) for the original axial endpoints, and \(W=(69/64)Q\). At this larger native radius the full second-order supporting-jet and real-phase energy test admits exact finite columns at the original forward tip and at \(x_R+383/4096\). A horizontal extension by \(1/8\) suffices for the physical contact checks inside \(W\). The certified axial slab, conditional on the outer enclosure, is
\[
                       x_L < x < x_R+1/8=47759/8192.
\]
The original left endpoint is retained. The following evidence specifies which parts of this statement use the outer guard.

## What prevents the original forward test

Let \(h=x_R\) or \(h=x_R+383/4096\). The two points \((h,0)\) are strictly inside \(W\). In the cosine basis write the scattered field as \(\sum_{n=0}^{16} w_n b_n H_n^{(1)}(r)\cos(n\theta)\), where \(w_0=1\) and \(w_n=2\) otherwise. Set all sine and higher coefficients to zero. At \((h,0)\) impose the exact contact equations \(U=U_{yy}=0\); symmetry also gives \(U_y=0\). These are the three wall equations for a flat forward support. The cosine scattered symbols for the two imposed rows are
\[
       w_n H_n(h),\qquad
       w_n\bigl(H'_n(h)/h-n^2H_n(h)/h^2\bigr).
\]
The incident entries are \(e^{ih}\) and zero. Two-by-two complex interval determinants certify that \(b_0,b_1\) are uniquely determined by these equations when the other coefficients are fixed. Vary the real part of \(b_2\) by \(t\in[-2^{-29},2^{-29}]\) about its stored dyadic value. At the two ends, the optical defect \(\sum w_n(|b_n|^2+\Re(i^{-n}b_n))\) has strict opposite signs. The intermediate value theorem gives an exact optical solution on each segment. Throughout the entire segment the real-phase energy and normal derivative obey the following bounds. Here \(Q+|C|\le0\) is the complete family of real-phase energy inequalities at the actual reporting radius.

| Forward displacement | Upper bound on \(Q+|C|\) | Lower bound on \(|U_x|\) |
|---|---:|---:|
| \(0\) | \(-0.34503\) | \(0.01619\) |
| \(383/4096\) | \(-0.00008627\) | \(0.01559\) |

Thus testing every candidate contact with \(x\ge x_R+\delta\) against only those second-order jet, optical and real-phase inequalities cannot prove an exclusion for any \(\delta\le383/4096\). The check addresses the global coefficient relaxation, including all angular orders, since both exhibited columns have finite support. [Interval column verifier](264-contact-columns.py) · [Dyadic coefficients](264-contact-columns.json) · [Native phase inequalities](180-quadrature-budget.md)

Neither column can vanish on a regular wall arc through its test point. Indeed the regular normal derivative lets a suitable real phase represent its zero line near the contact by an analytic graph \(x=f(y)\). For the even field the graph is even, and the flat second-order condition gives \(f''(0)=0\). A common complex zero arc therefore requires \(\Im(\overline{U_x}U_{yyyy})=0\) by the fourth derivative of its trace. For these two columns this quantity is strictly greater than \(0.00073029\) and \(0.00071622\), respectively, throughout the optical bracketing segments. The verifier uses the signed Hankel recurrences for all fourth derivatives. The counterexamples characterize the obstruction to this order of contact testing; they do not assert nonuniqueness of the scattering problem. [Earlier fourth-order contact test](200-joint-contacts.md)

## Physical exclusion and mode count

Intersect the potentially violating axial rectangles of the [two-sided slab verifier](255-axial-caps.md) with \(x\ge x_R+1/8\) on the right. On the left use the original rectangles. Both choices cover the entire range of ordinates on the two sides of \(W\), including the incident axis and the complements of the face cones. Every supporting point must satisfy the known linear wall equations with \(0\le\rho\le1\). The new checker recomputes the native energy blocks and infinite tails at \(a=2.27\), and augments the phase choices on the difficult low-ordinate cells. The same complex monopole must work for every tested phase. The Cartesian and projective subdivision proves that at least one lower form is strictly positive for each proposed point, curvature and monopole. It uses the right extension \(1/8\) while testing the entire remaining right strip through the original outer cap of \(W\). [Axial verifier and spectrum](264-axial-caps.py) · [Additional phase choices](264-rows.json)

For the spectral comparison keep the original left cap, all nonaxial caps and all 45 sampled tangents of the 2.225 comparison polygon, and move its right cap out by \(1/8\). The exact cut-cell calculation at mesh \(1/24\) uses 16,949 upper cells and gives parity counts at most \([2,0]\) through one. Thus the comparison still allows at most two modes. Containment under the corresponding graph on the enlarged interval, as well as the preliminary enclosure, is needed to conclude uniqueness. [Original spectral construction](237-native-radius.md)

## Replay

All 92 initial regions closed. The following counts refer to the full spatial and curvature cover built from the coarse polygon.

| Side | Initial regions | Accepted spatial tiles | Tiles outside the guard | Terminal curvature intervals | Projective nodes | Maximum spatial depth |
|---|---:|---:|---:|---:|---:|---:|
| Left | 27 | 2,103 | 49 | 25,242 | 1,846,265 | 7 |
| Right | 65 | 4,056 | 21 | 103,690 | 4,513,022 | 10 |
| Total | 92 | 6,159 | 70 | 128,932 | 6,359,287 | 10 |

The per-region replay uses the same eight columns as the 2.25 calculation. [Full replay counts](264-replay.tsv)

Run from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/264-contact-columns.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/264-axial-caps.py --spectrum
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/264-axial-caps.py --jobs 12
~~~
