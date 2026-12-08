# A six-edge opening forces two separated measured wall zeros

Use \(k=1\) coordinates with the native disk centered at zero and the incident plane directed horizontally. Let \(W=(33/32)Q\) be the certified enclosure at native radius at most \(2.368\). Let \(\Gamma\) bound the union of the closed grid squares of side \(1/7\) whose centers belong to the closed disk of radius \(3.79\) about \((3/8,5/4)\). This fixed simple closed polygon has 212 edges. Its minimum distance from the origin is \(17/7>2.368\). Its entire pressure trace is therefore determined by the measured complex far field. [Six-mode enclosure](325-list-two.md) · [Exact verifier](326-window.py)

For **each of the 212 choices of six consecutive edges**, including choices across the cyclic indexing seam, remove the other 206 closed edges from \(W\). The resulting open set has at most two Dirichlet eigenvalues at or below one. In particular any contiguous arc of length at most \(5/7\) may be left open: it is contained in one of the six-edge blocks, and reducing the opening cannot increase the count.

If there is a distinct matching regular closed solid with connected exterior, then two points \(x,y\in\Gamma\) are **non-isolated complex zeros in the two-dimensional native fluid**, with

\[
             |x-y|\ \ge\sqrt8/7,\qquad
             d_\Gamma(x,y)>5/7
\]

for the same pair, where \(d_\Gamma\) is shorter cyclic arclength. Divide the distances by \(k\) in physical units. Thus positivity of \(\min\{|U(x)|^2+|U(y)|^2:x,y\in\Gamma,\ |x-y|\ge\sqrt8/7\}\) suffices for uniqueness. One can exclude isolated zeros separately if using the stronger spatial condition. No rival size, symmetry, component count, or incidence change enters the test.

## Passage from the windows to the zeros

A different rival forces a bounded native nonzero chamber \(C\subset W\) with two independent pressure quadratures at one and a strictly lower ground state. Indeed the native cannot be the greatest matching solid in a nonunique fiber, since any smaller match would then have its discrepancy chamber inside a disk of radius \(2.368<j_{0,1}\). Use the component projection for the variational rough-wall formulation. [Variational chamber recovery](312-rough-recovery.md)

Enumerate the vertices counterclockwise from the lexicographically smallest grid vertex, starting with index zero. Vertices \(159,160,161,165\) lie strictly outside \(\overline W\). For every choice of six edges at least one of these vertices is outside the relative interior of the block. Since being outside \(\overline W\) is open, even when it is a block endpoint the complementary open arc contains an outside anchor.

Suppose all spatially non-isolated zeros on \(\Gamma\) fit in a single closed six-edge block. The complementary open arc is connected. At each isolated spatial zero its sufficiently small punctured fluid disk is connected and nonzero. Elsewhere on the arc the native chamber label is locally constant. Consequently all nonzero points of the complementary arc belong to a single native chamber, distinct from \(C\) since there is an open piece outside \(\overline W\). The native field cannot vanish identically along any edge: from an exterior point on its supporting line at least one ray avoids the native disk, so analytic continuation along that line would contradict the unit incident amplitude at infinity. In particular the outside anchor may be taken nonzero. The complementary endpoints cannot belong to \(C\) either because \(C\) is open. Therefore \(C\) lies in the six-edge-window domain, contradicting its three modes and domain monotonicity.

It follows that the indicated zero set on the loop does not fit in an arclength interval of length \(5/7\). A set of cyclic diameter at most \(d=5/7\) on a circle of length \(212/7>3d\) does fit in such an interval. Lift the set about any one of its points into \([-d,d]\). A pair whose lifted distance exceeds \(d\) has cyclic distance above \(d\), since its other distance is at least \(212/7-2d>d\). Thus some pair has cyclic distance greater than \(5/7\). The cyclic indices of their containing edges differ by at least five in both directions. The smallest Euclidean distance of two closed edges meeting that index condition is \(\sqrt8/7\), by exact segment comparison.

## Spectral transfer across a Dirichlet grid edge

Extend each Dirichlet test by zero, and use means on the full grid squares as in the cut-cell proof. On an ordinary oriented edge the normalized tent has ascending moment \(\alpha\) in the first cell and descending moment \(\beta\) in the next. Its discrete energy is \((m_i-m_j)^2/(\alpha+\beta)\). On a slit edge the common trace is zero. Apply the fundamental theorem separately from the mean of each square to the zero edge trace. The same two halves of the tent now give the sum \(m_i^2/\alpha+m_j^2/\beta\). Omit a missing square. More explicitly each weighted squared mean is bounded by its corresponding tent-half integral of \(|\partial_e u|^2\); summing over edges still uses the partition of unity by tents. These identities hold first for smooth Dirichlet tests and then by density. The full-square mean/Poincaré inequality remains valid for the zero extension, so on continuous quotient at most one the grid quotient is at most \(h^2/(1-h^2/9)\), with \(h=1/7\). [Cut-cell mean inequality](178-cut-cells.md)

All 5,974 intersected grid cells use exact rational polygon moments. Each reciprocal weight is rounded down to a multiple of \(2^{-20}\). In integer units of \(2^{-64}\) subtract the ceiling of \(2^{64}h^2/(1-h^2/9)\) and an additional diagonal shift \(5974^2+1\). During symmetric elimination the quotient of integers in each Schur update is rounded down, costing less than one integer unit per entry. Each error is an additive perturbation on the surviving original coordinates: adding it to the lower principal block before elimination produces the same Schur update. There are at most \(5974\) stages and at most \(5974\) affected entries per row per stage. Hence the exact operator norm of all such errors together is below the additional shift. By congruence the negative pivot count bounds from above the continuum count including the threshold. No floating eigenvalue estimate is used.

To reuse work across the windows, begin with every slit edge closed. With a group of possible window starts, eliminate only vertices untouched by the union of their possible changes. Branch into two groups and repeat. At each leaf replace its six closed-edge contributions by the ordinary open-edge weights before eliminating the remaining vertices. Changing these still-locked entries commutes exactly with all prior rounded Schur updates. Each of the 212 leaves gives two negative pivots and no zero pivot.

From the repository root, run

```sh
python3 -IB scratchpad/unconditional-round/326-window.py
```

The polygon, outside anchors, arclength-to-distance comparison, and integer counts are checked in the same run. A general physical field could have such separated zeros; the result is a sufficient uniqueness test on the measured field.
