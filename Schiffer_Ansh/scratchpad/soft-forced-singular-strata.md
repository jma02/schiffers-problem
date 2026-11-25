# A nonextendible singular stratum can identify an entire soft wall

Fix one measured traveling plane-wave column, an arbitrary dimension \(n\ge2\), and a **connected** common partial exterior \(T\) containing the far region, as in the [binary angular construction](soft-binary-tangent-choices.md). All comparisons below concern admissible \(C^2\) sound-soft configurations realizing this same state. Let \(S\subset\partial T\) consist of the points where the measured field does not admit a real-analytic solution in a full ball agreeing with its germ on the local part of \(T\). Its complement is relatively open, so \(S\) is compact. Every candidate must carry all of \(S\) on its wall; at a physically free point its field would give the missing continuation.

A local way of establishing this condition uses a connected real-analytic hypersurface germ \(\Sigma\) through \(p\). Suppose arbitrarily near \(p\) it contains relatively open patches with known zero trace on \(\partial T\), while points of \(T\cap\Sigma\) with nonzero field also accumulate at \(p\). Any ball continuation would restrict analytically to the connected local sheet of \(\Sigma\). A single such zero patch in the ball would make its restriction identically zero, contrary to the nonzero sequence. Connectedness here concerns the local hypersurface germ through \(p\), not two unrelated analytic branches meeting there.

## 1. A forced point and one viable oriented normal

At \(p\in S\) take the set \(\mathcal N(p)\) of proposed oriented unit normals to tangent planes through \(p\) that pass the measured common-mirror and supporting-hemisphere tests in the binary construction. Every actual normal belongs to this finite set; other local or global necessary checks may shrink it. If two physical walls through \(p\) have the same oriented normal, the whole respective connected boundary components are equal. In fact the local joint exterior above their two graphs is connected and meets \(T\), hence lies in the unbounded joint exterior; the [exposed same-side contact theorem](cusp.md) gives patch equality and propagation. This proof does not assume the two obstacles are nested.

Consequently, for connected candidates there are at most \(|\mathcal N(p)|\) possibilities, independently of a wavelength or volume count. A single eligible normal at any one forced point proves uniqueness among connected candidates. For unrestricted component counts it identifies an entire boundary component shared by all realizations of \(T\). Thus even if an angular singularity has multiple conceivable branches elsewhere, a suitable second singular observation can eliminate the global ambiguity.

If the degree of one measured leading real phase is \(m\), two different viable normal directions have angle \(\theta\ge\pi/m\). Indeed odd reflection in both planes multiplies to an invariant \(2\theta\)-rotation; the dihedral orbit of the first linear factor contains at most \(m\) different planes. An irrational angle is impossible; a reduced denominator \(q\) is at most \(m\), and the smaller nonzero angle between oriented normals is at least \(\pi/m\). The spherical area fraction in the two supporting hemispheres is \((\pi-\theta)/(2\pi)\) in any dimension, by rotational invariance of the azimuth in their normal two-plane. In particular the more directly measurable inequality
\[
  \frac{\mathcal H^{n-1}(C_T(p))}{\mathcal H^{n-1}(S^{n-1})}
                >\frac12-\frac1{2m}
\]
pins the component at a forced point. Here \(C_T(p)\) is the measured set of spherical approach directions of \(T\) at \(p\). The strict threshold allows competing local flat wedges at equality for the appropriate dihedral angles.

There is also a common-solid conclusion even before selecting an orientation. The base direction \(b\) of any reached open cap lies strictly in all viable exterior hemispheres. Hence a sufficiently small spherical cap around \(-b\) lies strictly on the solid side for every viable orientation. Each actual candidate therefore contains a truncated cone with that angular cap and vertex \(p\). The known finite-fiber theorem makes the radius uniform over this fixed datum by taking the minimum over its finite generators. This proves a nonempty common *open* solid core for any such state with a forced point, including disconnected candidates, without requiring their pairwise joint exteriors to be connected. The numerical common length is not specified by this argument. With a prescribed rolling radius \(\rho>0\), the intersection of the finitely many tangent interior balls \(B(p-\rho N,\rho)\), over viable \(N\), gives an explicit positive-volume common subset instead.

## 2. Defects that two different walls cannot cover

If two physical candidates have distinct connected walls, their intersections on \(S\) must be transverse. Equal oriented normals give component equality; opposite oriented normals are impossible at this exposed point by the two-parallel-plane Dirichlet contact argument. Every point of \(S\) therefore has a neighborhood where \(S\) is contained in the single \(C^2\) codimension-two submanifold obtained by intersecting those two walls. This proves the parent's stronger criterion: if \(S\) is not locally contained in any such manifold at one of its points, a whole common component is forced. In two dimensions an infinite compact \(S\) has an accumulation point and cannot locally be contained in a singleton there.

For two distinct connected realizations, compactness supplies a *finite* chart cover by such submanifolds. It follows that \(\mathcal H^{n-2}(S)<\infty\) and the volume of its \(\epsilon\)-neighborhood is \(O(\epsilon^2)\). Failure of either condition gives uniqueness among connected realizations. At a single point the tangent directions of \(S\) must lie in a linear space of dimension at most \(n-2\) with uniform quadratic distance error for nearby points (Taylor's bound on a \(C^2\) manifold). An overly large tangent span or failure of every such local quadratic approximation is itself a sufficient defect. These are geometric obstructions in addition to a dimension bound.

There is also a global obstruction even when local codimension-two charts exist everywhere. Suppose \(S\) contains a connected compact embedded \(C^2\) submanifold \(M\) without boundary of dimension \(n-2\), and its real normal bundle in the ambient Euclidean space is nontrivial. Any two distinct connected candidate walls have globally defined outward normals on \(M\). Their transversality makes those two sections everywhere independent; both are normal to \(M\) since the two walls contain it. They would trivialize its rank-two normal bundle, a contradiction. In particular a nonorientable \(M\) has this obstruction. The same argument pins the components containing \(M\) for disconnected candidates.

## 3. Inspect the normal pencil along a forced stratum

At a point where \(S\) contains a smooth \(n-2\)-dimensional germ with tangent \(V\), candidate planes must all contain \(V\). Fix normal-plane polar coordinates in \(V^\perp\). For the two independent leading real phase polynomials, form every nonzero positive angular Fourier frequency of
\[
      P_j\!\left(t+\rho(\cos\phi\,e_1+\sin\phi\,e_2)\right),
                       \qquad t\in V,\quad \rho>0.
\]
These are finitely many polynomial coefficient tests. Some positive frequency is present when a wall is possible, since the leading nonzero field is odd across its mirror. If two mirror orientations occur, their difference angle \(\theta\) has \(l\theta\in\pi\mathbb Z\) for *each* active frequency \(l\). Thus for \(g\) the gcd of this finite list there are at most \(g\) possible different unoriented mirror planes; each has a unique supporting orientation owing to the reached open cap. In particular \(g=1\) pins a whole component. Tangential degrees cannot be counted as normal angular frequencies, as the compact- and straight-edge models in the [binary note](soft-binary-tangent-choices.md) illustrate.

More generally on a connected forced stratum \(M\) suppose the finite oriented viable normal sets form an ordinary finite covering \(\mathscr N\to M\), with the topology induced from the ambient unit normal vectors, and \(M\) is locally path connected. The actual outward normal is a continuous section of this covering; hence its value at a basepoint is fixed by monodromy around every closed loop based there. For a path-connected \(M\), the number of possible components containing \(M\) is at most the number of such fixed labels, again by same-side contact. If there is just one global label, local angular multiplicity alone does not cause any connected inverse ambiguity. For an ordinary orientable normal two-plane bundle along a codimension-two stratum, this particular monodromy argument is frequently silent: a continuous choice of a common open-hemisphere direction exists by positive averaging of local choices, and orientation orders distinct eligible normal directions in an interval. Permutation along a loop then cannot occur. The normal-bundle obstruction above does not presuppose a candidate pair framing.

## 4. Global return of a predicted chamber can eliminate a tangent orientation

For a proposed exterior hemisphere \(H\), use the conical continuation to all representatives of sign cells contained in \(H\). If the proposed wall is physical, all resulting nonzero chambers are physical on their entire projected domains by the first-hit argument. In particular each one's tangent directions at \(p\) must be contained in \(\bar H\). A single chamber continuing around the unknown body and returning to \(p\) in an inward-solid direction rules out this \(H\). Further rejects come from overlap of different predicted physical nonzero chambers, entering a previously reserved solid room, or exceeding the unused disjoint third-Dirichlet-eigenvalue packing budget. Such whole-chamber tests use information outside the tangent model and can reduce multiple local mirror choices to one before applying section 1.

**What worked.** Nonextension requires actual contact at one specifically located point. Same-side contact turns agreement of one normal there into equality of an entire physical component. A forced set too large, too rough, or with the wrong normal topology disallows competing transverse components. **Where it stops.** The compact circular local example permits smooth codimension-two transverse sets with zero phase winding. It is not an example of two admissible bounded plane-wave scatterers or of a nonsmooth regularized frontier for a true one-wave obstacle. The criteria do not eliminate distinct globally completed orientations in general.

## 5. Two locally admissible walls along a whole closed nonextension edge

This model satisfies the exact three-dimensional Euclidean Helmholtz equation, half-neighborhood sound-soft conditions, and nonextension on every point of a compact circle. It tests whether nonextension on a smooth closed stratum alone eliminates a transverse orientation.

Use cylindrical coordinates \((r,\phi,z)\) near \(r=R,z=0\), with \(R>0\). Put \(u=r-R\), choose a nonzero integer \(m\), and write \(U=e^{im\phi}r^{-1/2}v(u,z)\). Its equation becomes
\[
 v_{uu}+v_{zz}+Q(u)v=0,\qquad Q(u)=k^2+(1/4-m^2)/(R+u)^2.
\]
For \(w=u+iz,\ \zeta=u-iz\), set \(B(w,\zeta)=Q((w+\zeta)/2)/4\). For each real \(\alpha>0\), take the unique holomorphic solution on a sufficiently small bidisk of
\[
 F_\alpha(w,\zeta)=1-w\zeta\int_0^1\!\!\int_0^1
 s^\alpha B(sw,t\zeta)F_\alpha(sw,t\zeta)\,dt\,ds.
\]
The integral operator on the bidisk sup norm has norm at most its squared radius times \(\sup|B|/(1+\alpha)\). In particular \(F_\alpha=1+O(w\zeta)\). Cut the real normal plane along the ray of angle \(5\pi/4\), and take \(-3\pi/4<\arg w<5\pi/4\). Set \(G_\alpha=w^\alpha F_\alpha\). After multiplying by \(w^\alpha\), the integral identity becomes
\[
 G_\alpha=w^\alpha-\int_0^w\int_0^\zeta
 B(\xi,\eta)G_\alpha(\xi,\eta)\,d\eta\,d\xi .
\]
Thus \((G_\alpha)_{w\zeta}=-BG_\alpha\). On \(\zeta=\bar w\), \(\Im G_\alpha\) solves the real reduced equation. Choose \(q=2,\lambda=9/2\), a real \(\varepsilon\ne0\), and \(v=\Im G_q+\varepsilon\Im G_\lambda\). With \(\varrho=|w|\), its normalized form is
\[
 \varrho^{-q}v=\sin(q\theta)+O(\varrho^2)
 +\varepsilon\varrho^{\lambda-q}\big(\sin(\lambda\theta)+O(\varrho^2)\big).
\]
Each bracket is real analytic in \((\varrho,\theta)\) up to zero on the indicated angular branch. The four simple angular zeros of the first term give one zero curve near each of \(0,\pi/2,\pi,-\pi/2\). Its angular coordinate is analytic in the independent variables \((\varrho,b)\) upon replacing \(\varrho^{\lambda-q}\) by \(b\). Hence \(\theta_j=\theta_j(0)+O(\varrho^2)+O(\varrho^{5/2})\) with the corresponding differentiated estimates. Opposite radial curves join into one regular \(C^2\) curve through zero. In a signed radial parametrization each half differs from its common tangent by \(O(\varrho^3)\), with first and second derivative errors \(O(\varrho^2)\) and \(O(\varrho)\).

Rotation about the axis produces two \(C^2\) surfaces intersecting transversely along the entire circle. Their locally free sides have tangent halfspaces \(z>0\) and \(u>0\). With the tubular radius small, each side avoids the cut. The same single-valued complex Helmholtz field on this union restricts to a field on each side with zero trace on its entire local wall. Its real and imaginary parts are linearly independent because \(m\ne0\). The measured-side sector between the positive-coordinate zero curves has both of these possible next directions. Its two successors across the bounding walls cannot both be forced by this local datum.

No analytic continuation from this sector through any circle point exists. Fix its azimuth and any straight normal ray strictly inside the sector with \(\sin(\lambda\theta)\ne0\). The restriction has an analytic integer-power part plus a nonzero leading \(\varrho^{9/2}\) term times an analytic factor. The nonvanishing analytic factor \(e^{im\phi}r^{-1/2}\) preserves this obstruction. A full-ball analytic continuation would have analytic restriction to that straight ray. Elsewhere near the sector-wall arcs the slit formula already gives continuation. Thus the local measured nonextension set is exactly the circle.

**What worked.** A fractional Goursat seed gives a genuine nonextendible Helmholtz germ both competing smooth walls can carry. Compactness of the transverse edge and failure of analytic continuation everywhere along it do not remove the two local choices. **What remains.** This construction supplies a solution only near the circle. Global bounded obstacles, continuation to infinity, and matching a prescribed traveling plane wave still impose conditions absent from the model. Its angular winding is \(m\); the separate entire circle model in the binary note has winding zero.
