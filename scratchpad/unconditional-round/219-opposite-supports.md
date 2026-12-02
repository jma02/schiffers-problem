# A rival must touch opposite supporting lines

Work in the class of bounded planar sound-soft obstacles with one-sided \(C^{1,\mathrm{Dini}}\) boundary and connected exterior. Suppose the true obstacle fits in a disk of radius \(2.365/k\). The full complex far field is measured for one prescribed plane wave. Any distinct matching obstacle has two parallel supporting lines on opposite sides of the disk center, **each at distance greater than \(3.10/k\)**. Their points of contact are more than \(6.20/k\) apart. Both are accessible from infinity, and the same measured total pressure must vanish along the wall near each point. The two contacts may belong to different material components. The obstacles may be asymmetric or nonconvex.

The axis perpendicular to the lines can be chosen from 28 explicit directions relative to the incident wave. Rotating that axis up to \(1/12\) radian in either direction preserves opposite contacts at distances exceeding \(2.40/k\). Consequently a whole interval of orientations, of length \(1/6\) radian, has both contacts strictly outside the true disk. The [two-candidate theorem at 2.365](220-list-two.md) retains the [original enclosing polygon](214-list-two.md). The spectral calculations below depend only on that polygon and on the native disk fitting inside each cut.

## Counting after cutting on either side

Use units \(k=1\), with the disk centered at the origin. Every candidate lies in the convex polygon \(Q\) from the two-candidate theorem. Its farthest vertices have norm \(M=1105/128\). For the closure \(K\) of a proposed rival let
\[
 h(v)=\max_{x\in K}v\cdot x,\qquad m(v)=\min\{h(v),h(-v)\},\qquad |v|=1.
\]
The two support lines perpendicular to \(v\) clear the centered disk of radius \(A\) precisely when \(m(v)>A\).

If every tested axis had \(m(v)\le A=3.10\), then for each axis at least one of the two inequalities \(v\cdot x\le A\) or \(-v\cdot x\le A\) would hold throughout \(K\). The true disk satisfies every one of these cuts. Intersect the outer polygon with one half-plane at a time, following both signs. At a node whose interior has at most two Dirichlet eigenvalues through one, the branch is impossible. Indeed a pair of distinct matching obstacles would supply a bounded, connected discrepancy chamber inside the convex enclosure. Its two independent real pressure quadratures at eigenvalue one and its strictly lower ground state supply three Dirichlet trial functions. This comparison uses the interior of the closed enclosure even if a solid touches a supporting line. The chamber is open and the exterior of the enclosure connects to infinity. [Discrepancy and spectral comparison](197-radius.md)

The verifier uses the coordinate axes and the axes of slopes \(\pm y/x\) for
\[
 (x,y)=(1,1),(2,1),(1,2),(4,1),(3,2),(2,3),(1,4),
 (1,8),(1,16),(1,32),(1,64),(1,128),(2,5).
\]
Independent sign choices cover every configuration. Reflection in the incidence axis permits checking just the upper choice for the vertical cut, since it exchanges the remaining directions in pairs and preserves \(Q\). The integer calculation rounds every half-plane outward to a rational one and uses square cells of width \(1/6\). The 47 terminal enclosures all have count at most two. The longest path uses 27 of the 28 axes. [Verifier](219-opposite-supports.py) · [Cut-cell variational inequality](178-cut-cells.md)

Choose an axis that survives, so \(m(v)>3.10\), and supporting points \(p_+,p_-\). Their projected separation exceeds 6.20. For a rotation by \(t\), either original support point still projects at least
\[
 3.10\cos t-\sqrt{M^2-3.10^2}\,|\sin t|
\]
on its corresponding rotated normal. For \(|t|\le1/12\) this exceeds 2.40, using \(\sqrt{M^2-3.10^2}<8.1\). At an extremal point beyond the disk, the outer half-plane reaches infinity and misses both solids. The exterior of the local wall graph meets that half-plane. Equality of the total fields there gives a zero of the true pressure on the entire local wall arc. In unit tangent and outward normal coordinates every such contact satisfies
\[
 U=U_\tau=0,\qquad U_{\tau\tau}=sU_\nu,\qquad s\ge0 .
\]
At a critical zero both sides of the last equation vanish. The two contacts can have different curvatures. [Wall regularity and contact equations](172-walls.md)

There is also an orientation in the interval for which **both contact arcs have curvature greater than \(1/330\)** in scaled coordinates. To see this, discard directions whose support includes a zero with \(\nabla U=0\). Such zeros are finite in the compact annulus \(2.40\le |x|\le M\). For the nontrivial real part of the pressure, the first nonzero Taylor term at a singular zero is a homogeneous planar harmonic polynomial of degree \(m\ge2\). Its gradient on each small circle has constant length proportional to \(r^{m-1}\), while the remainder gradient is \(O(r^m)\). Every singular zero is therefore isolated. Each gives at most one outward support direction because the rival wall has a tangent.

All other contact points lie on analytic wall arcs. Let \(E\) be the set of their support points in the annulus where curvature is at most \(1/330\). The arclength of \(E\) is bounded by the perimeter of the convex hull of \(K\), since each point lies on that hull. Its outward normal image has angular measure at most \(\operatorname{length}(E)/330\): in wall arclength the derivative of the normal angle has magnitude equal to the curvature. The estimate on a measurable subset follows by restricting to charts on which that derivative is at most \(1/330+\epsilon\), partitioning into disjoint pieces and sending \(\epsilon\) to zero. The convex hull sits in \(B_M\) and its perimeter is at most \(2\pi M\). For an inscribed convex polygon this follows by integrating its projection widths over a half-circle: the sum of the absolute projections of its edges equals twice its width in each direction. Take the supremum over inscribed polygons.

If every orientation in the interval had a slow-turning contact on at least one side, the normal image of \(E\), together with the finitely many discarded directions, would have measure at least \(1/6\). The two opposite normal intervals are disjoint. But \(2\pi M/330<1/6\), proving the claim. Restoring units gives curvature greater than \(k/330\) at both points.

## A test on the first measurement

For each of the 28 axes, take the two closed parts of \(Q\) beyond the lines at distance 3.10, and call them \(W_+,W_-\). On each part minimize \(|U|^2+|U_\tau|^2\), where \(\tau\) is the unit tangent to the lines. Give an empty part minimum \(+\infty\). If **on every axis at least one of its two minima is positive**, the exact one-wave list has one member. The criterion allows zeros of pressure elsewhere, including points of either sign on other axes. A second candidate would have forced two zero minima on the same axis.

Passing this test is stable under small errors in finitely many Fourier coefficients of the native far field. Otherwise take a sequence of native patterns approaching a passing pattern on the first \(j\) orders within \(1/j\), each failing the test on some axis. Pass to a subsequence with that axis fixed. The [exterior compactness estimate](191-all-size-planar-list.md) and interior derivative estimates give a subsequence converging in \(C^1\) on the test sets, which are a positive distance outside the native disk. The limit has all the prescribed far-field coefficients and therefore equals the passing field there. Minima on the two compact sets converge, contradicting their simultaneous vanishing. The finite readings thus certify a property of the list for the entire exact measurement. No common numerical tolerance over all passing patterns is asserted.

The two sites can impose a restriction that no separate energy check detects. At \(kR=2.27\), the axial points \((-17/4,0)\) and \((45/8,0)\) each admit their own outgoing coefficient sequence satisfying the wall readings, the optical identity and all the real-phase energy inequalities. Requiring the same sequence at both points rules out the pair. This has been checked over a strip of axial positions; the arbitrary orientations in the opposing-support theorem still have to be considered. [Joint calculation and the separate coefficient examples](217-axial-pair.md)

## What the most widely separated parallel lines tell us

Maximize \(m(v)\) over the circle and denote its maximum by \(r\). The axis now varies continuously. The maximizing pair obeys one of two further geometric restrictions.

* **Unequal support heights.** Orient \(v\) so \(h(v)=r<h(-v)\). There is a unique supporting point on the shorter side, exactly \(p=rv\). Near that point the wall lies in the centered disk of radius \(r\). Its curvature, wherever the pressure gradient is nonzero, is at least \(1/r\). The opposite supporting plane may touch at another transverse coordinate.
* **Equal support heights.** Both lines have distance \(r\) from the center. In a common tangent coordinate \(t\perp v\), any choice of points on those lines obeys \((t\cdot p_+)(t\cdot p_-)\ge0\).

Here is the local calculation. As the normal rotates toward \(t\), the right derivative of \(h(v)\) is the largest transverse coordinate on its supporting face, and the left derivative is the smallest. For example, a current maximizing point gives one inequality by evaluating the rotated linear functional there. For the reverse inequality, take maximizers for angles tending to zero and a convergent subsequence. Every limit maximizes the original functional. In the unequal case \(h(v)\) has a local maximum, so both extreme transverse coordinates are zero. The whole face reduces to \(rv\). A nearby point of \(K\) with radius greater than \(r\) would contradict the support maximum in its own radial direction. Comparison to the disk graph now gives the curvature bound.

In the equal case let \(T_+\) and \(T_-\) be the sets of tangent coordinates at the two faces, using the same vector \(t\) on both. The right and left maximum tests, respectively, give
\[
 \min\{\max T_+,-\min T_-\}\le0,\qquad
 \max\{\min T_+,-\max T_-\}\ge0.
\]
Either one face has only zero tangent coordinates, or both faces lie on the same side of the radial axis. This proves the asserted product inequality.

A simple bound also follows without a signed search. For any compact \(K\subset B_M\), continuity of the odd function \(h(v)-h(-v)\) gives an axis where the support heights agree. If \(m\le A\) everywhere, both heights on that axis are at most \(A\). On a perpendicular axis at least one height is at most \(A\), and the other is at most \(M\). Thus the native disk and \(K\) fit in a rectangle with sides \(2A\) and \(A+M\). For \(A=2.78\) its third eigenvalue is strictly above one by the elementary rectangle formula. This gives opposite supports exceeding 2.78 directly. In dimension \(N\), repeat the odd-function argument in successive orthogonal subspaces of dimension at least two. The resulting box has \(N-1\) sides \(2A\) and one side \(A+M\).

## How far can the spectral argument go?

There is an explicit convex test region inside \(Q\) which contains the native disk, has \(m(v)\le3.30\) in **every** orientation, and still has three Dirichlet modes strictly below \(0.995\). Take the intersection of \(Q\) with the radius-3.30 neighborhood of the positive horizontal ray. Every normal with nonpositive horizontal component has support at most 3.30 on that neighborhood. One of the two normals on each axis has this property.

The verifier inscribes rational chords in the rear semicircle and constructs three piecewise linear functions on 7,552 inscribed triangles. It bounds the stiffness minus \(0.995\) times the mass matrix by integer arithmetic on their span. Negative definiteness gives the strict variational bound. This region serves as a comparison domain. Constructing an actual second obstacle would also require its wall to be made of zeros of a physical traveling-wave total field. The opposing-contact condition gives a way to test precisely this remaining requirement against a measured field.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/219-opposite-supports.py --example
~~~
