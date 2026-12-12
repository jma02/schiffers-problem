# Where a third rough filling must enter the native wall

Work in the plane at \(k=1\). One prescribed traveling plane wave yields a full complex far field. The true nonempty regular closed solid \(D\) has connected exterior and lies in \(\overline B_a\), \(a\le2.367<j_{0,1}\). Competitors are arbitrary compact regular closed solids with connected exterior and the variational sound-soft condition. Their radii and boundary regularities are unrestricted.

Let \(H\) be the greatest matching solid, and \(A_0\) the common unbounded nonzero chamber. The five-mode enclosure gives a unique bounded spatial nonzero chamber \(C_K\) for each proper match \(K\subsetneq H\). Its two quadratures are independent real Dirichlet eigenfunctions at 1, its ground state has eigenvalue below 1, and \(H=K\cup\overline{C_K}\). The openings \(O_K=\partial H\setminus K\) of different proper matches are nonempty, relatively open and pairwise disjoint. We use the spatial identification lemma: a local nonzero germ and its nonzero continuations determine the spatial chamber, and here its chamber determines the proper match. These facts apply to rough walls. [Five-mode enclosure](312-rough-recovery.md) · [Component projection and greatest solid](../one-chamber-nested-reduction.md) · [Spatial identification](../counting-one-wave-obstacles-from-overlapping-continuations.md)

If \(D=H\), every proper chamber would lie in the subcritical disk, so the datum is unique. Assume \(D\ne H\) below, and let \(T\) be the component of \(H^\circ\) containing \(C_D\).

## A third candidate requires an exposed analytic arc and a buried crossing

For every \(K\notin\{D,H\}\),

1. \(C_K\subset T\). Every opening of \(K\) lies in \(\partial H\cap\partial D\cap\overline T\).
2. Every relative neighborhood of an opening point contains a nontrivial real analytic arc of \(\partial H\) lying in \(\partial D\setminus K\). In a ball at an ordinary point of this arc, \(H\) occupies one closed side, and the analytic continuation supplied by \(K\) is nonzero on both open sides.
3. From a point of \(C_K\cap D^\circ\) arbitrarily near the opening there is a path in \(C_K\) to a point outside \(\overline B_a\). Its exit from the initial native material interior crosses \(\partial D\) inside \(T\), away from \(\partial H\).

Indeed \(C_K\) cannot lie in \(\overline B_a\) by domain monotonicity and \(\lambda_1(B_a)>1\). Any ball in \(C_K\) outside that disk meets \(C_D\) by \(H=D\cup\overline{C_D}\). Connectedness gives the first containment. At \(p\in O_K\), disjointness from \(O_D\) puts \(p\) in \(D\), necessarily on its boundary. In a small ball free of \(K\), the field \(U_K\) is analytic. It vanishes on \(\partial H\) there. Otherwise division of the variational zero extension of \(U_H\) by \(U_K\) on a smaller nonzero ball would give a binary local \(H^1\) function equal to one on fluid and zero on open material. Here the fields agree on \(E_H\), by continuation from \(A_0\). Any nonzero point inside \(H^\circ\) in the free ball belongs to \(C_K\). Such points approach \(p\), including from \(D^\circ\) by regular closedness.

The scalar zero set of a nontrivial real quadrature has isolated critical zeros locally. The wall separates nonempty open material and exterior arbitrarily near \(p\), so it contains a scalar regular zero in each neighborhood. Take a disk there in which the scalar zero set is one regular analytic arc. Neither open side contains a boundary point of \(H\), and both types of open set occur, so the two sides are material and exterior and the whole arc is wall. All this arc belongs to \(O_K\), hence to \(\partial D\). Finally \(C_K\) is open and path connected. A path from the indicated native material-interior point to its portion outside the disk crosses the native wall inside \(C_K\subset T\).

In particular a native boundary containing **no nontrivial real analytic arc** gives at most two matches in the entire rough class. The same conclusion holds if \(\partial H\cap\partial D\cap\overline T\) contains no such arc.

## Finite counts from one native wall

For this section assume \(D\) is a finite union of pairwise disjoint closed Jordan domains. The entrance arc above and a buried wall point inside \(T\) occur on the boundary \(\Gamma\) of the same material component. Start in that component near an ordinary entrance and follow the path up to its first exit from its interior. Compact disjointness separates it from the other components. At the entrance, the native Jordan wall contains the outer-hull arc, so they coincide on a smaller relatively open subarc. The native interior there occupies the material side of \(H\). At the buried exit an open subarc of \(\Gamma\) lies in \(H^\circ\). Thus any third member requires on the same \(\Gamma\) an open arc incident from the fluid side to \(A_0\) and a relatively open buried arc whose fluid-side points are in \(\overline{C_D}\). For the latter, take a ball in \(H^\circ\) and use the formula for \(H\). At the entrance, the local Jordan fluid side coincides with \(E_H\), and \(A_0\) is dense there.

If each native component has its exterior collar incident to only one native nonzero chamber, the whole rough list therefore has cardinality at most two. This holds, for instance, for one-sided \(C^{1,\mathrm{Dini}}\) native walls with nowhere-vanishing complex conormal. A real projection with nonzero derivative gives a nonzero one-sided collar locally, and the native chamber label is locally constant around the connected wall. No condition on a rival's conormal is needed.

There is a finite bound whenever all the native Jordan walls are real analytic, even with critical zeros of the conormal. Write \(q=\partial_\nu U_D\). On each \(\Gamma\), \(q\) is real analytic and is not identically zero by boundary Cauchy uniqueness, so \(Z_\Gamma=\{q=0\}\) is finite. The regular arcs (components of \(\Gamma\setminus Z_\Gamma\), including the full circle when \(Z_\Gamma\) is empty) each have one fluid-side native label \(A_0\) or \(C_D\). Call a wall mixed when both labels occur on its regular arcs. Put \(e_\Gamma=\#\{\text{regular arcs incident to } A_0\}\). Then

\[
                  \#\{\text{all regular closed matches}\}
                 \ \le\ 2+\sum_{\Gamma\ \mathrm{mixed}}e_\Gamma .
\]

Every additional match has an entrance on a regular \(A_0\) arc of a mixed wall, since the exposed and buried open subarcs found above both meet regular points. On an analytic wall the native Dirichlet solution extends analytically to a two-sided collar locally. These extensions agree on overlaps meeting the fluid collar. At \(q\ne0\), a real projection has nonzero normal derivative, so the inward side also has a connected local nonzero collar. Along any compact subarc of a regular arc, the inward collars can be joined by a path of nonzero germs of this single analytic continuation. At the entrance the continuation is the field of the rival, by identity on the fluid side. Two rivals entering anywhere on the same regular arc would therefore give the same bounded spatial chamber by the spatial identification lemma. This proves the count. The conormal partition of the native wall also occurs in the smooth-rival count. Here analytic continuation into the native material gives the count for unrestricted rough rivals. [Wall-separator theorem](../../finite-list/finite_list.tex#L15597)

### At most three for a connected analytic native obstacle

In fact, if \(D\) has \(m\) real analytic Jordan material components, the whole rough list has at most \(m+2\) members. In particular a connected analytic native solid permits at most one further rough candidate besides \(D,H\). This bound is independent of the number of conormal zeros.

Keep only the one-dimensional branches of the common zero set in \(E_D\). They form a finite embedded analytic graph up to the native walls. The field is nonzero near infinity. On the remaining compact set, including the analytic wall collars, each real quadrature has the usual finite analytic planar nodal star, with distinct tangent lines at each multiple zero. On any full analytic branch of a scalar star the other quadrature vanishes identically or has locally isolated zeros. In particular off-wall joint branches have no interior ends, their vertices have even valence at least two, and any joint branch meeting a wall continues transversely through the wall to the material side. The wall itself is one full scalar branch and occupies its tangent direction. Conversely every inward joint arm at a wall point has just such an outward continuation. Isolated joint zeros do not affect the connectivity of the complementary open regions. This is the planar nodal-graph argument used for annular chambers. [Annular graph count](../../finite-list/finite_list.tex#L13505)

Collapse each closed Jordan material component to a point in the sphere. The quotient is a sphere (equivalently cap each exterior collar by the cone on its boundary circle). The resulting graph has precisely two faces: they are the two native nonzero chambers after isolated zeros are restored and infinity is added. Retain the \(m'\le m\) wall vertices with positive degree, and put one degree-two vertex on any otherwise unmarked closed graph curve. Write \(e\) for the sum of degrees of the retained wall vertices, \(Q=\sum_v(\deg(v)/2-1)\ge0\) over the other vertices, and \(c\) for the number of graph components. When the graph is nonempty, Euler's formula gives

\[
       2=1+c+E-V=1+c+e/2-m'+Q,\qquad e\le 2m'.
\]

Omitted isolated wall vertices leave the number of faces unchanged. For a wall with any off-wall arms, remove from its circle their finitely many attachment points. Each remaining interval has a single fluid-side chamber and a single inward nonzero collar label. In fact near an interior point of such an interval the common zero set of the two-sided analytic extension is just the wall, after shrinking the ball. The scalar star description proves this even when the conormal vanishes. Along a compact subarc the nonzero collars connect as above.

An additional candidate's entrance and buried exit occur on two intervals of the same wall with opposite fluid-side labels, by the preceding argument. In particular that wall is mixed. A mixed wall has at most \(\deg(\Gamma)-1\) exposed intervals because it has at least one buried interval and at most \(\deg(\Gamma)\) distinct attachment points. Each exposed interval can serve at most one candidate by the nonzero inward continuation. If \(h_0\) walls are mixed, the other \(m'-h_0\) positive-degree walls consume at least one incident arm each. Thus

\[
        \sum_{\Gamma\ {\rm mixed}}\bigl(\deg(\Gamma)-1\bigr)
        \le e-(m'-h_0)-h_0\le m'\le m .
\]

If there are no wall attachments there is no mixed wall and no additional candidate. The sharper result of two for the smooth-rival class uses propagation of contact on the rival wall; the third candidate in the connected analytic case here is only an upper-bound allowance.

## What an infinite rough list would do to the exterior passages

For each additional proper match define its maximal clearance on the outer wall by

\[
                     w(K)=\max_{p\in\partial H}\operatorname{dist}(p,K)>0 .
\]

The maximizer lies on \(O_K\), hence in \(\overline B_a\). For two different such matches, the maximizer of each lies in the other's material. Consequently the maximizing points of matches having \(w(K)\ge d>0\) are pairwise at distance at least \(d\). Packing the disjoint open disks of radius \(d/2\) about them inside \(B_{a+d/2}\) bounds their number by \((1+2a/d)^2\). Along any sequence of distinct proper matches \(w(K_j)\to0\). Any Hausdorff limit of their solids is contained in \(H\) and contains \(\partial H\); its fill is \(H\). A limit with connected exterior must thus equal \(H\).

There is a fixed amount of fluid behind these increasingly narrow passages. Put \(W=2\pi j_{0,1}^2\). The two signs of a real chamber eigenfunction and Faber–Krahn give \(|C_K|\ge W\). Choose \(h>0\) so that \(|\{x\in H^\circ:\operatorname{dist}(x,\partial H)<h\}|<W/2\). This is possible by continuity of finite measure from above. Each \(C_K\) has area at least \(W/2\) at depth at least \(h\) in \(H^\circ\). On every path in \(E_K\) from such a point to the outside of \(H\), the first outer-wall crossing is within distance \(w(K)\) of \(K\), after a path length of at least \(h\).

For example, suppose every candidate in a subclass admits escape curves from its exterior points to outside \(H\) with \(\operatorname{dist}(\gamma(s),K)\ge c s\) through the first crossing, where \(s\) is arclength from the starting point and \(c>0\) is fixed throughout the subclass. Then the subclass has at most \(2+\lfloor(1+2a/(ch))^2\rfloor\) members. This one-sided John condition can be imposed just on one depth-\(h\) point per additional chamber. The argument supplies no positive clearance for an unrestricted variational rival. The existence or exclusion of a third rough match for a general native wall remains open.
