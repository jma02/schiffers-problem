# One prescribed plane wave identifies a planar obstacle through \(kR=2.23\)

Suppose the true sound-soft obstacle lies in a closed disk of radius \(223/(100k)\). Its exact complex far field from any one prescribed traveling plane wave identifies it among all bounded planar obstacles with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls. The obstacles may be disconnected. Rivals can have any size and location. The disk is a hypothesis about the true obstacle. Its center need not be given to the observer.

At 2.225 a fixed polygon contained every possible rival. At 2.23 we use two placements of that polygon. With coordinates centered on a containing disk and oriented along the incident wave, one number computed from the far field tells us which placement to use. Each placement has only two Dirichlet modes through the measurement frequency. A distinct rival would require three. [Earlier fixed polygon](237-native-radius.md) · [Chamber argument](../../finite_list_short.pdf)

## The physical enclosure

Scale to \(k=1\). Let \(Y\) be the concave spline in the 2.225 proof, \(Q\) its preliminary polygon and \(d=1/16\). Write \(x_L=-37635/8192\) and \(x_R=46735/8192\) for the axial caps of \(Q\). First we establish the bounds
\[
 x_L<x<x_R,\qquad -Y(x)-d<y<Y(x)+d
\]
for every point of every matching solid. All contact tests in this step use the reporting radius \(223/100\).

* **Coarse supports.** The established radius-32 and outer supporting lines for 2.30 and 2.27 apply by inclusion. Dilate the polygon \(W=(33/32)Q\) about the origin until it first contains a proposed rival. At any contact of scale at least one, the point lies in the closed cone belonging to its active face and beyond that face of \(W\). The wider polygon and \(Q\) have identical cones. The 164 tests on the eighteen upper or axial faces exclude every such contact. Reflection of the physical configuration gives the lower faces. This places the entire rival strictly inside \(W\). Some oblique faces of the smaller \(Q\) failed the earlier single-contact test at 2.23.
* **Two axial cuts.** For an extremum in the original cone, exclude contact at the level of the original axial face of \(Q\). The three innermost forward strips use a separate choice of ten phase multipliers. For an extremum outside that cone, impose the opposite cone-edge inequality and the already established bounds of \(W\). The upper half-plane suffices by reflection. For each axial face, 48 overlapping strips of height \(1/8\) cover the whole range since the coarse bound is \(|y|<37/8\). The resulting exclusion gives the strict axial caps above. [Forward strips](246-forward-cap.md)
* **Upper and lower curves.** If a rival reaches the graph \(Y+d\), maximize \(y-Y(x)\) on it. Concavity puts the solid on the inner side of the tangent through the maximizing point. The exterior half-plane also misses the native disk, so the native analytic field supplies the three contact equations there. The physical checks partition the 101 abscissa panels. Inside \(Q\) they use its strict polygon guards. For the complement in \(W\), they include equality and keep points whose possible ordinate reaches the lowest upper face of \(Q\) at that abscissa. These two searches cover the entire strip, including its internal boundaries. The difficult rear interval \([-321/128,-5/2]\) uses 25 phase choices covering every curvature. The reflected experiment gives the lower bound. [Wall equations](216-curved-graph.md) · [Rear interval](247-rear-guard.md)

To see why reflection can be used on an asymmetric obstacle, reflect both the obstacle and its rival. The centered native disk and horizontal incident plane are preserved, and the uniform upper-contact test applies to that reflected pair as well.

## Choosing the vertical shift

In the outgoing circular harmonic expansion, the seven measured sine coefficients define the real number \(L\) in the signed verifier. For \(L\le0\), it excludes an upper contact with ordinate between \(Y-d\) and \(Y+d\). Indeed one may add any nonnegative multiple of \(L\) to the native energy inequality without changing its required sign. The maximum of \(y-Y(x)\) would give a contact in exactly this strip if the rival reached \(Y-d\). Hence the whole rival lies between \(-Y-d\) and \(Y-d\). For \(L\ge0\), the reflected sine coefficients change sign. Reflecting the resulting enclosure back places the original rival between \(-Y+d\) and \(Y+d\). At zero, either placement works. This is a dichotomy for every possible measurement. [Weights, interval proof and signed replay](242-odd-sign.md)

Let \(P_*\) be the two-mode polygon of the 2.225 proof. The centered region \(x_L<x<x_R,\ |y|<Y(x)\) lies in \(P_*\). On every panel the exact maximum against each nonaxial face of \(Q\) occurs at an endpoint or stationary point. The smallest cap slack in these coordinates is \(2254617/67108864>0\). The other faces of \(P_*\) are tangents to a concave curve above \(Y\). Every tangent to \(Y-d\) is more than \(5/2\) from the origin, as checked on each closed panel. Accordingly the entire native disk lies in both placements of the curved region. For example, the upward placement contains the disk because each of its bounding upper and lower tangent half-planes and its axial half-planes do.

The selected translate of \(P_*\) therefore contains both solids. Translation preserves its spectrum. The mesh-\(1/24\) rational cut-cell bound on 16,817 upper cells gives at most two even and zero odd modes through one in the centered polygon. A discrepancy would produce a bounded chamber inside the translated polygon carrying the two independent real quadratures of the plane-wave field at eigenvalue one and a ground state strictly below one. Extending these three functions by zero contradicts that count. The result applies to smaller native disks by inclusion.

## Verification and the remaining question

From the repository root run the following commands. The physical verifier includes the forward and rear supplements. The signed verifier checks 404 closed subpanels on 447,376 polar boxes, with maximum depth nine. The unsigned run covers 1,074 pieces on 1,398,540 polar boxes through depth 14. The reported counts include intermediate boxes visited during refinement. [Physical verifier](245-translated-enclosure.py) · [Physical replay](245-replay.tsv) · [Signed replay](242-odd-replay.tsv)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/245-translated-enclosure.py --coarse
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/245-translated-enclosure.py --jobs 12
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/245-translated-enclosure.py --spectrum
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/242-odd-sign.py --workers 12
```

The size-only singleton threshold increases by 0.005. The new ingredient is that one feature of the measured wave chooses the location of the spectral comparison, while leaving its number of modes fixed. At \(kR\le2.367\) a second candidate remains possible under our bounds. For arbitrary size the finite-list theorem holds, and excluding the last pair remains open. [Complete signed stage at 2.235](249-signed-strip.md) · [Three-mode requirement through 2.25](253-three-modes.md) · [Two-candidate proof](231-list-two.md) · [Four-contact test at 2.367 and its limitations](244-paired-graph.md)
