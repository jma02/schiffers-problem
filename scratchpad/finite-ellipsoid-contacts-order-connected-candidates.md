# One-wave ordering by finitely many enclosing-ellipsoid contacts

In every dimension \(n\ge2\), there is a dense class of connected smooth sound-soft solids for which a single traveling plane wave selects the truth by minimizing the volume of its enclosing ellipsoid among all connected matching solids. At most \(q=n(n+3)/2\) isolated nonanalytic wall points suffice, and the remainder of the wall can be real analytic. The ellipsoid has free center, axes and orientation. The competitor can be nonconvex. With disconnected competitors, the pair (enclosing-ellipsoid volume, material volume) selects the connected truth. For an array of \(m\) components, a sequence of ellipsoid volumes and component counts gives a rule on all matching arrays with at most \(qm\) marks on the truth. The statements hold simultaneously for all positive frequencies and incident directions.

Two other geometric measurements reduce the number of marks for arrays. The maximum volume of a simplex with physical vertices gives a rule invariant under common affine transformations using at most \((n+1)m\) points. Diameter gives a rule invariant under similarities using at most \(2m\) points. For each rule the marked examples are dense even in the \(C^2\) graph topology among arbitrary admissible \(C^2\) arrays.

Candidates are finite unions of pairwise disjoint compact connected solids with embedded \(C^2\) walls and connected physical exterior. The data are the full complex far field for the same incident wave. Write \(E(S)\) for the minimum-volume enclosing ellipsoid of a nonempty union \(S\), and \(v(S)=|E(S)|\). A mark is a point where no nonzero real-analytic germ vanishes on the wall germ. Every smooth nonanalytic hypersurface germ is a mark, even if the proposed analytic function has a singular zero. Earlier work used a connected set of marks to place them in one convex rival component. Here the contacts constrain the convex hull of the *whole* rival. [Malgrange, Chapter VI, Proposition 3.11 and Example 3.11.2](https://mathweb.tifr.res.in/Documents/Publications/Studies/SM_03-Ideals-of-Differentiable-Functions.pdf#page=106) · [Connected marked curves and component ellipsoids](one-wave-for-independent-affine-arrays-with-marked-contact-curves.md)

## What the rival hull must contain

Let \(S,T\) be the residual unions after setting aside any collection of geometrically identical components from a matching pair. At every marked wall point \(p\) of \(S\) on a supporting plane of \(S\),

\[
                           p\in\operatorname{conv}T.                 \tag{1}
\]

Indeed, suppose \(p\notin\operatorname{conv}T\). A ball about \(p\) misses the rival and all set-aside components. The local exterior of the true wall in a smaller graph box contains points strictly beyond its supporting plane. These are outside both convex hulls. Every point \(x\) outside two nonempty compact convex sets has a ray to infinity missing both. Take the outward vectors from its two nearest points to \(x\), and choose a nonzero direction with nonnegative dot product with both vectors. The sum of the two unit vectors works unless they are opposite, in which case take a perpendicular direction. The two strict separating inequalities at \(x\) persist along the ray. For empty \(T\) only the true half-space is needed. This proves access even when the actual union has bounded complementary components. The use of two convex supersets has a precursor in a quantitative analytic-marker argument. [Convex-hull comparison, Section 2](../Schiffer_Ansh/scratchpad/analytic-marker-review.md)

The set-aside components are disjoint from both residuals by a positive distance. Each has connected boundary since a bounded cavity would leave fluid in that cavity adjacent to its wall, disconnected from the physical exterior at infinity. In disjoint thin neighborhoods of the set-aside components, replace any intervening path segment between its first entry and last exit by a path on a connected outer parallel surface. Thus a path to infinity in the residual exterior from the graph box still gives a path in the original physical joint exterior. Rellich's lemma and unique continuation identify the two original total fields there, including on the entire connected local outer side of the true wall. The rival field is analytic across \(p\), and its real part has a nonzero germ by continuation to the incident cosine plus the decaying scattered field at infinity. Its zero trace on the true wall contradicts the mark, proving (1). [Collar detours after component cancellation](ordering-the-finite-list-by-component-supports.md)

All the selection rules below also admit \(C^1\) rival walls in the plane and \(C^{1,\mathrm{Dini}}\) rival walls in higher dimensions, for smooth marked truths. Zero-trace continuity follows by flattening and reflecting each component of the harmonic lift in a Lipschitz chart. Collars of set-aside components can be formed by flowing along a smooth transverse vector field. For a shared supporting contact the two exterior sides are exposed from the supporting half-space and the normals agree. Same-side propagation holds at this regularity, including at zeros of the conormal. [Dini contact and collars](singular-normals-of-a-supported-helmholtz-wall.md) · [Planar contact for tangent graphs](../Schiffer_Ansh/scratchpad/exposed-contact-and-rough-walls.md)

## A finite certificate and its equality case

For any nonempty residual union \(S\), one can choose at most \(q\) contacts of \(S\) with \(\partial E(S)\) whose own minimum-volume enclosing ellipsoid equals \(E(S)\). Normalize \(E(S)\) to the unit ball by an affine coordinate change in this geometric calculation. The contact theorem gives points \(u_i\) and positive weights \(a_i\) satisfying

\[
 |u_i|=1,\qquad \sum_i a_i=1,\qquad
 \sum_i a_i u_i=0,\qquad \sum_i a_i u_i u_i^T=I/n.               \tag{2}
\]

Although the theorem can be applied to \(\operatorname{conv}S\), all its contact points lie in \(S\). A supporting plane of the ball meets it at just one point, and the support maximum over the compact set \(S\) is attained. To check the certificate, an ellipsoid \((x-b)^T H(x-b)\le1\), \(H>0\), enclosing the listed contacts satisfies

\[
 (\det H)^{1/n}\le\operatorname{tr}(H)/n
                 \le 1-b^T H b.
\]

The second inequality is the weighted sum of the contact inequalities. Thus the volume is at least the unit ball volume, with equality only when \(H=I\) and \(b=0\). This also shows how to test a proposed finite certificate. [Güler and Gürtuna, Theorems 2.2 and 2.7](https://arxiv.org/pdf/0709.0707#page=6)

When these contacts are marked, (1) gives a region inside every matching rival hull. For a unit direction \(w\), let \(-a,b\) be the minimum and maximum of \(t_i=w\cdot u_i\). Averaging \((t_i+a)(b-t_i)\ge0\) with (2) gives \(ab\ge1/n\). Since \(a\le1\), the contact hull has support at least \(1/n\) in every direction. Undoing the normalization, every matching \(\operatorname{conv}T\) contains the homothetic copy of \(E(S)\) with its original center and radii divided by \(n\). The entire convex hull of the selected contacts is available if their locations are known. [Güler and Gürtuna, Corollary 2.8 and Theorem 2.9](https://arxiv.org/pdf/0709.0707#page=9)

If these certificate contacts of \(S\) are marked, (1) puts them in \(\operatorname{conv}T\). A nonempty \(S\) therefore forces nonempty \(T\) and \(v(T)\ge v(S)\). Equality implies \(E(T)=E(S)\) by the certificate. In that case **every marked contact of \(S\) with this ellipsoid identifies its entire material component**. Indeed (1) and strict convexity of the ellipsoid put the contact in the physical \(T\) itself, by the same supporting-plane argument. Both smooth walls there have the ellipsoid's outward normal. The connected epigraph of their maximum in a small graph box meets the exterior of the common ellipsoid, which reaches infinity with the preceding collar detours. Same-side Dirichlet contact gives local equality and propagates equality around their connected boundaries. This step includes contacts with zero measured normal derivative. [Boundary doubling and component propagation](../Schiffer_Ansh/scratchpad/contact-audit.md)

For connected \(D\) with a marked certificate, any matching \(K\) therefore has \(v(K)>v(D)\) or contains \(D\) as a whole component. In the latter case every additional component strictly increases material volume, while inclusion gives \(v(K)\ge v(D)\). This proves the two connected-truth selection rules above.

## Removing components at successive ellipsoids

For any array \(D\), begin with all its components. At each step record the pair \((v(S),b(S))\), where \(S\) is the remaining union and \(b(S)\) counts its components meeting \(\partial E(S)\). Remove all those components and repeat until none remain. Order the resulting finite sequences lexicographically, comparing volume first and count second, with the shorter sequence first after a common prefix. Each step removes at least one component.

**Selection theorem.** Suppose that at every step the truth has a marked certificate for \(E(S)\) and at least one marked contact on each component counted by \(b(S)\). Then the sequence for any different equal-data candidate is strictly larger.

At the first step (and subsequently after any tied steps), the certificate gives \(v(T)\ge v(S)\). In case of equality the ellipsoids agree and each of the \(b(S)\) touching true components is an identical touching rival component. Thus \(b(T)\ge b(S)\). Equality of counts makes the two sets being removed geometrically identical, so the detour argument applies to the original fields at the next step. A rival cannot run out while a nonempty true residual remains, by (1). Extra rival components after the last tie make its sequence longer. Ties all the way to simultaneous exhaustion identify every component. This proves strict selection against unrestricted arrays and, by exchanging the roles, injectivity on the marked class. A common invertible affine change preserves the rule, since it multiplies all reported volumes by the same positive factor and preserves component contacts.

If \(L\) steps remove \(b_1,\ldots,b_L\) components, each certificate already touches at least one of the components removed at that step. Adding one contact on each otherwise unrepresented component uses at most

\[
                  qL+\sum_{j=1}^L(b_j-1)=m+(q-1)L\le qm
\]

distinct points in total. An alternative pairwise comparison is available if *every* nonempty subcollection of the truth has a marked certificate for its own enclosing ellipsoid. Cancel all geometrically common components of a matching pair at once. Whenever a true residual remains, the rival residual has strictly greater enclosing volume, since equality would identify another component. The successive-removal theorem only needs certificates along a single sequence determined by the truth.

## Dense examples with exactly the chosen isolated marks

Start with an arbitrary admissible array of class \(C^s\), \(2\le s<\infty\), and choose its certificates and supplementary contacts down that sequence. Write \(Z\) for the finite union of chosen points. In a large closed box use a \(C^s\) defining function \(f\) negative in the original solid and positive outside, equal to signed distance on disjoint collars of its walls and bounded away from zero off those collars. Signed distance there is \(C^s\), since its gradient is the unit normal composed with nearest-point projection, both \(C^{s-1}\). Smoothly truncate signed distance to fixed constants before leaving the collars. Approximate \(f\) in \(C^s\) by a polynomial \(a\) matching its first jets at \(Z\), with error at most \(\delta\). For instance, extend \(f\) with compact support beyond the box, convolve with a Gaussian, and truncate its entire Taylor series on the box. Correct the finitely many jet errors by polynomials. At \(z\in Z\), a multiple of \(\prod_{w\ne z}|x-w|^2\) by an affine-linear function realizes arbitrary first jets at \(z\) and zero first jets at the other nodes. The correction is bounded by a fixed constant times the approximation error.

Put \(Q(x)=\prod_{z\in Z}|x-z|^2\). The matched first jets give \(|a-f|\le C\delta\operatorname{dist}(x,Z)^2\) on the box by Taylor's inequality. Distinct nodes and compactness give \(Q\ge c\operatorname{dist}(x,Z)^2\). Thus \(a_0=a+(C/c)\delta Q\) satisfies \(a_0\ge f\) and remains arbitrarily close in \(C^s\). Take the sublevel set in the box of

\[
              F(x)=a_0(x)+\eta\rho(Q(x)),\qquad
              \rho(t)=\begin{cases}e^{-1/t},&t>0,\\0,&t\le0.\end{cases}
\]

It lies inside the original array and retains \(Z\) on its boundary. For sufficiently small \(\delta,\eta>0\), the signs are unchanged off the collars and the derivative along each original outward normal stays positive throughout its collar segment. Each new wall crosses every such segment once. The collar isotopy preserves the number of components and connected exterior. For the \(C^s\) estimate use finitely many fixed Cartesian graph charts, each with one coordinate axis transverse to the original wall. The new regular defining functions converge to the original one in \(C^s\), with transverse derivatives bounded away from zero, so their implicit graphs converge in \(C^s\) on smaller charts covering the wall. This also handles an initial \(C^2\) wall. Positive wall curvature persists when present. Outside \(Z\) the new defining function is analytic and regular. At each node the wall has the full graph jet of the regular analytic level \(a_0=0\), since the added term is flat. Their graphs differ arbitrarily close to the node because that term is strictly positive elsewhere. Hence the new wall is smooth and nonanalytic at exactly \(Z\).

At the first step, inclusion in the old array and retention of its certificate fix the old ellipsoid. Every component previously touching it retains its selected contact, and each nontouching component stays strictly inside. Thus exactly the original component indices are removed. Induction preserves the actual ellipsoid and its touching indices at every step, proving the density assertion. In a smooth neighborhood only finitely many derivative norms need to be controlled. The same interpolation can retain all subcollection certificates when that stronger pairwise comparison is desired.

## A simplex and a prescribed center

Let \(u_0,\ldots,u_n\) be the vertices of a regular simplex on the unit sphere centered at zero. Their uniform weights satisfy (2). In every dimension \(n\ge2\), the radial wall

\[
 x(u)=\bigl(1-\varepsilon\rho(\textstyle\prod_{j=0}^n|u-u_j|^2)\bigr)u,
 \qquad u\in S^{n-1},
\]

is positively curved for sufficiently small \(\varepsilon>0\). Its only nonanalytic wall points are the \(n+1\) simplex vertices, its entire solid is in the ball, and those points certify the ball. Any invertible affine image gives an example. An unconstrained enclosing-ellipsoid certificate needs at least \(n+1\) points, since a lower-dimensional finite set admits ellipsoids of arbitrarily small volume. This lower bound concerns certificates for ellipsoid volume.

If ellipsoid centers are prescribed at one common point \(o\) for both rankings, the same proof works with at most \(q_0=n(n+1)/2\) certificate contacts per step, replacing \(q\) in the bound above. In coordinates centered at \(o\), apply (2) to the centrally symmetric hull \(\operatorname{conv}((S-o)\cup(o-S))\). Its unique free-center ellipsoid is centered at zero by symmetry and is precisely the centered optimum of \(S\) after translation. Contact signs may be chosen from \(S-o\) because their outer products agree. In unit-ball coordinates \(I/n\) lies in the convex hull of the resulting \(uu^T\) in the trace-one affine space of dimension \(q_0-1\). Carathéodory gives \(q_0\) or fewer original contacts, and the determinant argument uses just their second moment since \(b=0\). Equality therefore fixes the centered ellipsoid and again identifies its touching components. In the radial example, taking the \(n\) positive coordinate unit vectors as the entire marked set gives a centered certificate of minimum possible size, since fewer vectors leave a direction in which the ellipsoid can be compressed. The free-center result uses the additional first-moment condition in (2).

## Diameter with two marks per component

At each step record the diameter of the remaining union \(S\) and the number of its components carrying an endpoint of some diametral pair, then remove all those components. On each such component choose one diametral endpoint and mark both points of its pair. Across all layers this uses at most \(2m\) marks, independent of dimension. This gives a similarity-invariant ordering. The earlier diameter argument treated a connected truth. [Diameter rule for one connected solid](ordering-the-finite-list-by-component-supports.md)

For a selected pair \(p,q\) at distance \(d\), the ball \(\overline B(q,d)\) contains \(S\) and supports it at \(p\), and likewise at \(q\). Thus (1) puts both points in \(\operatorname{conv}T\), forcing \(\operatorname{diam}T\ge d\) since a compact set and its convex hull have the same diameter. At equality \(\operatorname{conv}T\subset\overline B(q,d)\) because \(q\in\operatorname{conv}T\). Strict convexity puts \(p\) in \(T\), and the exterior of that ball exposes same-sided contact at \(p\). Interchange \(p,q\) to identify the other owner. Every selected pair is now a physical rival pair of maximum length. Equality of the component counts therefore makes the removed sets identical, and iteration proves strict lexicographic selection. Inward approximation retaining the finitely many selected pairs preserves every layer's diameter and all its participating component indices. Any newly maximizing pair would already have maximized the same diameter before the inward change.

## Maximum simplex volume with at most \((n+1)m\) marks

There is also an affine-invariant rule using \(n+1\) points for each component, valid at any shape. Write \(\Delta(S)>0\) for the greatest volume of an \(n\)-simplex with all vertices in \(S\). At each step record \(\Delta(S)\) and the number of components that supply a vertex of any maximizing simplex, then remove those components. For each component being removed, choose one maximizing simplex with a vertex on that component, and mark all its vertices. The total number chosen over the array is at most \((n+1)m\). For a connected truth this uses precisely the \(n+1\) vertices of one maximum-volume simplex, including for solids whose minimum-volume enclosing ellipsoid needs more contacts. Under a common affine transformation every reported simplex volume acquires the factor \(|\det DT|\).

Orient a selected simplex so its signed volume is \(\Delta(S)\). Holding every vertex except \(p\) fixed, its signed volume is a nonconstant affine-linear functional of \(p\), equal to its maximum on \(S\) at \(p\). This supplies a supporting plane at every selected vertex. By (1) they are all in \(\operatorname{conv}T\). The maximal simplex volume is unchanged on passing from \(T\) to \(\operatorname{conv}T\), since successive convex expansions in each vertex write the signed volume as a convex combination of signed volumes of physical tuples. Thus \(\Delta(T)\ge\Delta(S)\).

At equality the other \(n\) selected vertices are in \(\operatorname{conv}T\), so varying the remaining vertex over \(T\) shows that the same affine-linear functional is bounded by \(\Delta(S)\) on \(T\). In particular both residual solids lie in the same supporting half-space through \(p\). If \(T\) misses \(p\), the opposite open half-space exposes the marked true wall to the analytic rival total, a contradiction. If \(T\) contains \(p\), both smooth walls have the common supporting normal, and same-side contact from that half-space identifies the components. The argument applies even when \(p\) belongs to a flat face of the rival convex hull. Collar detours restore the original physical fields throughout. All vertices of each selected simplex are now in \(T\), so it is a physical maximizing simplex of the rival. Equal component counts identify exactly the components to remove. Iteration gives strict selection by this sequence among all matching candidates.

Inward approximation retaining these selected vertices preserves each layer's maximum, since the old simplices are still feasible and the feasible set only shrinks. Every previously participating component retains a selected vertex, and any maximizing simplex in the smaller union also maximized the original problem. The construction above therefore gives a dense class of smooth arrays, analytic off at most \((n+1)m\) points, for this affine-invariant rule. The same reasoning gives \((\Delta(D),|D|)\) as a lexicographic selector for a connected marked truth against possibly disconnected rivals.
