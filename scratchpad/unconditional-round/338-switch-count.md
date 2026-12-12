# How many rival walls can cross one planar obstacle?

Fix a planar sound-soft solid \(D\) in a disk of radius \(R\), with connected exterior and \(n_D\) material components. Use the one-sided \(C^{1,\mathrm{Dini}}\) wall class, one prescribed incident plane at \(k>0\), and exact full far fields. Set \(A=\max(1,kR)\). At an exposed transverse crossing the boundary of the unbounded common fluid switches from the wall of \(D\) to that of a rival. The following bounds are simultaneous over **all** matching rivals, whose sizes and numbers of components are unrestricted.

* On each material component of \(D\), at most \(C A^2\) pairs consisting of a crossing point and an inward-to-fluid tangent ray are available to the rivals. Over the entire native wall the bound is \(C A^2+2n_D\). Each ray has at most two choices of fluid side, each of which identifies at most one whole rival material component.
* At every such point the joint-fluid angle is \(a\pi/q\) in lowest terms, with \(1\le a<q\le C A^2\). In particular both the angle and its distance from \(\pi\) are at least \(c/A^2\). No individual wall regularity constant occurs in these bounds.

The previous measured estimate charged the vanishing orders on one wall to an interior spectral count and a number of measured sign intervals. The near reporting circle gives a size-only bound on those intervals for one judiciously chosen real phase. Accounting for all holes at once and identifying oriented rays gives the bounds above. [Measured order estimate](../../finite-list/finite_list.tex#L12017) · [Relative reporting-circle estimate](236-connected-wall-count.md#a-quadratic-bound-for-connected-candidates-that-miss-true-material)

## Choosing a single pressure phase before examining the rivals

Scale to \(k=1\). The reporting-circle estimate gives \(b\in[2048A,2048A+2\pi]\), a positive \(B(b)\), and \(\theta_0\) with
\[
   |U_D(b,\theta_0)|\ge cB(b)/\sqrt b,\qquad
   \sup_{|\Im z|\le1}|U_D(b,z)|\le e^{C A^2} B(b).
\]
Choose \(|\alpha|=1\) so \(v=\Re(\alpha U_D)\) takes value \(|U_D|\) at the seed. Its analytic continuation as an angular function is the half-sum of \(\alpha U_D(b,z)\) and \(\overline{\alpha U_D(b,\bar z)}\). It has the same strip bound. Jensen's formula in that strip bounds the number of real zeros on one period, counted with multiplicity, by \(C A^2\). For example, map the strip to the disk centered at the seed by \(z\mapsto\tanh(\pi(z-\theta_0)/4)\). The real interval of length \(2\pi\) centered there maps into an absolute subdisk; apply Jensen on a concentric larger subdisk. This choice controls the real phase even when an individual angular Fourier mode of the physical scattered field is large.

Let \(h\) be the number of sign domains of \(v\) in \(B_b\setminus D\). At most \(c_b\le 1+C A^2\) sign domains meet a nonzero trace interval on the reporting circle. Any other sign domain has zero trace all around its frontier. Its signed restriction extends by zero to \(H^1_0(B_b)\) with Rayleigh quotient one, by positive-level truncation. Their disjoint supports give a nonpositive subspace for \(\int(|\nabla z|^2-z^2)\). Projection onto the ball's eigenmodes strictly below one is injective there. A vector in the kernel would have to be a threshold eigenfunction and vanish on the material interior. Since the ball lies in a square of side \(2b\), \(h\le c_b+N_{B_b}^{<}(1)\le C A^2\). The argument works first with any finite collection of sign domains.

## Counting rays on all boundary components

At a native wall point \(p\), let \(m_p\) be the order of \(v\) from the fluid side. Its leading homogeneous polynomial in tangent half-plane coordinates is a nonzero multiple of \(r^{m_p}\sin(m_p\theta)\), \(0<\theta<\pi\). Indeed the Dini boundary expansion for the harmonic lift \(e^s v\) has a planar leading term, as follows by comparing at \(s=0\) and \(s=r t\) in the interior cone. It has zero trace on the tangent line. The gradient expansion on compact interior sectors gives \(C^1\) convergence there after homogeneous rescaling. In particular \(m_p\) alternating signed spokes enter the native fluid, and a transverse zero wall entering this half-plane can use only one of its \(m_p-1\) interior rays. [Boundary expansion of Kenig and Zhao](https://doi.org/10.4171/RMI/1380) · [Switch expansion in the manuscript](../../finite-list/finite_list.tex#L11838)

Take finitely many marked points of order at least two. On each used material wall, list the spokes in cyclic boundary order, with their half-plane order at a common point. The number of cyclic sign changes on wall \(i\) is an even integer \(e_i\ge\sum_{p\in i}(m_p-1)\). Retain one spoke per sign run. To draw disjoint spokes at a multiple point, fan their endpoints slightly apart on a parallel collar around the wall, retaining their strict signs and order there. Equivalently, in the embedded graph, contract each filled material disk and preserve the local order of the outgoing spokes.

For each represented sign domain connect a point on each retained spoke of that domain by an embedded finite tree in the domain, trimming each spoke at its first meeting with the tree. The trees are disjoint because the open sign domains are disjoint. Contract the trees and the material disks to obtain a bipartite planar multigraph. Its \(s\) used material vertices have alternating incident signs and degree \(e_i\ge2\). Each of its \(h'\le h\) other vertices has a single sign. There is no two-edge face bounded by parallel edges, since those would be consecutive at a material vertex and go to the same signed vertex. A two-edge facial walk retracing a bridge would be an isolated single edge, impossible by the degree condition. Apply the face count separately in each connected component of the graph, including its unbounded face. If there are \(t\) components then
\[
   \sum_i e_i\le 2(s+h')-4t .
\]
Thus \(\sum_p(m_p-1)\le 2n_D+2h\), and on a single wall it is at most \(2h-2\). Since finite selections were arbitrary these inequalities bound all points of order at least two. Only the number of active material components incurs the additive cost. The proof is the many-boundary version of the [planar fan count](../../finite-list/finite_list.tex#L11805).

At any exposed switch the entering half of the rival wall is in \(E_D\). There \(U_D\) vanishes along that half-wall by equality from the common exterior. Thus \(m_p\ge2\), the entering ray is one of the listed rays, and \(m_p\) is a multiple of the angle denominator. For a fixed ray, the limiting sine has simple angular derivative at its zero. In a small fixed cone around the ray the derivative of the rescaled \(v\) keeps its sign, and the two cone sides have opposite values. Thus every sufficiently small circle about \(p\) meets just one zero of \(v\) in that cone. All rivals selecting this ray share its whole open half-arc near \(p\).

For a given choice of fluid side, any two such rivals agree with \(U_D\) on the same fluid-side patch in \(E_D\), by their respective exposed-wedge agreements. They consequently agree on the joint-fluid component containing the patch. Propagation of a common open wall patch on a connected agreeing component identifies the entire boundary component. Its bounded material side identifies the solid component by connectedness of each native exterior. This step also works if the two rivals together trap the patch away from infinity. It bounds all wall choices at once. [Propagation on agreeing components](../../finite-list/finite_list.tex#L7422)

## How much material can hide a switch?

For a distinct matching pair \(D,K\) with **no exposed transverse switch**, every protrusion \(D^\circ\setminus K\ne\varnothing\) requires
\[
                  |D\setminus K|\ \ge\ 2v_k,\qquad
                  v_k=\pi(j_{0,1}/k)^2 .
\]
The same statement holds with the owners interchanged. To prove it, the common exterior's boundary is locally one whole native wall when there are no switches. At a pure point this is immediate, and at a joint point the exposed-contact theorem excludes opposite tangency and identifies same-side tangent walls. Each boundary curve of the filled union is therefore a complete Jordan wall owned by at least one of the two candidates. Its owner fills its bounded side, since its own exterior is connected. The union of the candidates equals their filled union, so there is no bounded common-fluid component. A discrepancy component in \(E_K\setminus\overline G\) meeting a ball of \(D^\circ\setminus K\) then lies in \(D\setminus K\). It contains a bounded nonzero chamber of \(U_K\), of area at least \(2v_k\). [Exposed contact](../../Schiffer_Ansh/scratchpad/exposed-contact-and-rough-walls.md) · [Chamber area](../../finite_list_short.tex#L337)

In particular, if the true solid has material area less than \(2v_k\), every matching rival either contains it or uses one of the component choices counted above. This still allows a strictly enclosing rival. If both private material areas are below \(2v_k\), every distinct matching pair must use a switch and hence must meet the angular separation bound. The material may extend over many wavelengths.

## Thin obstacles near a common closed curve

Let \(\Gamma\) be a fixed embedded closed \(C^2\) planar curve. Write \(s>0\) for an exterior rolling-disk radius of the solid it encloses, smaller than its tubular radius. Suppose both candidates lie in the closed \(\delta\)-tube of \(\Gamma\), \(0<\delta<s/2\). The tube has area \(2\delta\,\mathrm{length}(\Gamma)\). If that area is below \(2v_k\), a match requires an exposed transverse switch. At *each* such switch \(p\), the two smooth faces cannot both admit large tangent disks inside the filled union. More precisely, if tangent disks from the material side of both exposed faces have limiting radii at least \(r>0\) as the switch is approached, then
\[
                         \min(r,s)\le C\,\delta A^4 .
\]
The radii here measure the outside profile of the filled union. They do not constrain the obstacle material on the hidden side of the wall.

For the estimate replace \(r\) by any smaller positive value at most \(s\), then pass to the limit. Let \(p=y+t n_0\) with \(y\in\Gamma\), \(|t|\le\delta\), and \(n_0\) the reference outward normal. The filled union lies inside the reference solid enlarged by \(\delta\), since the exterior of that parallel solid is connected and misses both candidates. The open disk centered at \(y+s n_0\) of radius \(s-\delta\) is disjoint from its interior. For either limiting face normal \(n_i\), the disk centered at \(p-r n_i\) of radius \(r\) lies on the material side in the filled union. Comparing centers gives
\[
 (s-\delta+r)^2
 \le |(s-t)n_0+r n_i|^2
 =(s-t+r)^2-2r(s-t)(1-n_0\cdot n_i).
\]
It follows that \(1-n_0\cdot n_i\le 10\delta/r\). The angle between the two face normals is \(\pi-a\pi/q\ge c/A^2\). At least one normal therefore has Euclidean distance at least \(c'/A^2\) from \(n_0\). Combining the estimates gives the assertion.

Consequently a family confined to sufficiently thin tubes, on a bounded frequency band, is one-wave injective if every pair's filled union admits a fixed positive interior rolling-disk radius along its exposed smooth faces. A candidate can have sharp or irregular openings on its hidden side, subject to the stated native wall class. No such bound on the enclosing faces is known for arbitrary matching pairs. The unconditional outcome is the finite choice of crossing components and the cost of avoiding every crossing; the general last pair remains open.
