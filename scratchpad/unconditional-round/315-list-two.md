# Spectral room for a larger two-candidate radius

Let \(Q\) be the polygon that contains all matches for one prescribed planar incident plane when the true sound-soft obstacle fits in a disk of scaled radius \(a_0=2.367\). Use the same bounded one-sided \(C^{1,\mathrm{Dini}}\) class with connected exterior. There is no restriction on rival size or component count. Coordinates are centered at the true disk with \(k=1\). Two disjoint bounded chambers would give six modes through one, so a five-mode enclosure bounds the number of candidates by two. [Established enclosure and list theorem](231-list-two.md)

The available uniform dilation of this polygon satisfies
\[
                 1.0042 < \sqrt{\lambda_6(Q)} < 1.005 .
\]
In particular the dilations \(1.015Q\), \(1.03Q\), and \(1.045Q\) all have at least six modes strictly below one. The exact lower bound comes from a square cut-cell count on \(Q\) at threshold \((5021/5000)^2\). On 18,169 upper-half squares of width \(1/18\), the even and odd upper counts are three and two. The upper bound comes from six inscribed piecewise-linear trials on 118,272 triangles in \(Q\) with maximal Rayleigh quotient certified strictly below \((201/200)^2\). Floating-point arithmetic selects the trials. The final negative-definiteness bound uses integer arithmetic on the rounded coefficients. Scaling gives the stated bracket. [Cut-cell certificate](205-symmetric-count.py) · [Inscribed trial certificate](207-inner-modes.py)

## A proposed enclosure at \(a=2.368\)

Let \(h_i\), \(0\le i<7\), be the old upper facet heights. Enlarge them to
\[
             h_i'=\frac{513}{512}h_i+
                    \frac{1}{64}\mathbf 1_{\{i=2\ \mathrm{or}\ i=4\}}.
\]
Include the reflected facets. Indices 2 and 4 correspond to \((-3/16,1)\) and \((-3/8,1)\), the two rear oblique normals that needed added room in the previous step. The enlarged polygon has exactly five modes through one. The cut-cell upper count is again three even and two odd modes, this time on 18,313 upper-half squares of width \(1/18\). The old five trials remain inside. This verifies the spectral part of a potential \(2.368\) calculation. To prove that explicit radius one must also certify that every candidate lies inside the new polygon. The existing radius-32 guard applies at \(2.368\). The two coarse supports and the remaining guarded contact exclusions on the enlarged facets require verification at the larger native radius. [Existing staged contact verifier](231-list-two.py)

Two direct rear-face strips have been checked at \(a=296/125=2.368\). Stage 3, face 2, \(-1\le x_1\le0\) closed on 2,596 boxes through depth 6. Stage 3, face 4, \(-3\le x_1\le-2\) closed on 1,640 boxes through depth 4. To reproduce just these strips from the repository root:

~~~sh
cd scratchpad/unconditional-round
OPENBLAS_NUM_THREADS=1 python3 -B - <<'PY'
from fractions import Fraction
from importlib import import_module

proposal = import_module("315-list-two")
wall = proposal.enclosure
wall.FACETS = proposal.proposed_facets()
wall.RADIUS = Fraction(296, 125)
for piece in [(3, 2, -1, 0), (3, 4, -3, -2)]:
    wall.check_piece(piece)
PY
~~~

## The established size range extends to the right

There is some \(\eta>0\) such that the **original** \(Q\) still encloses all matches whenever \(a\le 2.367+\eta\). This qualitative conclusion uses the strict inequalities already verified in the wall proof.

Keep its outer guards, polygons, strip boundaries and subdivisions fixed, including all curvature subdivisions. Each polar box discarded by a geometric guard remains discarded, since those guards are independent of the native reporting radius. Each remaining terminal box has a successful strict obstruction at \(a_0\). In the ordinary wall test this is a positive separating margin. In the two-jet tests the selected dual coefficients give strict endpoint inequalities on the selected curvature interval. The conditional monopole test uses three strictly positive principal minors of a homogeneous three-by-three matrix. This checks every monopole amplitude at once. Freeze the successful choices, including every rounded dual vector, at their certified values. The choices do not need to continue to maximize the numerical selection criterion.

For fixed multipliers and a fixed box, the bounds appearing in these tests can be taken continuous in the native reporting radius near \(a_0\). The finitely many Bessel functions at the reporting circle are continuous, with strictly positive denominators wherever the proof divides. The omitted angular modes are bounded by geometric-series moments at the fixed exterior anchors. Their ratios are strictly below one and their denominators stay positive near \(a_0<j_{0,1}\). Evaluate the same bounds with exact real inputs and the frozen multipliers. The strictly successful outward-rounded evaluation at \(a_0\) gives slack in these real inequalities on the entire box, including the curvature endpoints. Uniform continuity on each such compact parameter box preserves the obstruction on a neighborhood of \(a_0\). This argument concerns the mathematical bounds and does not require a floating-point branch to make the same choices on nearby inputs. [Trace and tail estimates](162-trace.py) · [Wall margins](172-jet-cert.py) · [Real jets](182-real-jets.py) · [Conditional monopole](208-conditional-monopole.py)

There are finitely many comparisons in the two coarse supports and the 99 later panels. Intersect their neighborhoods and decrease the upper endpoint if necessary so the uniform radius-32 guard still applies and the true disk stays strictly inside every face. The same staged contact argument now gives the original \(Q\), with its unchanged spectrum, for a closed interval extending past \(a_0\). This proves right-openness of the existing two-candidate certificate without compactness assumptions on a sequence of rival walls. The argument gives no numerical lower bound for \(\eta\), and the proposed \(2.368\) contact inclusions remain open.

Run the spectrum-only verifier from the repository root with the repository's Python requirements installed. It checks both upper counts and the upper bound on the sixth eigenvalue.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB scratchpad/unconditional-round/315-list-two.py
~~~
