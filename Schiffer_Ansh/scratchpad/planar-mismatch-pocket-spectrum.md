# Trapped planar pockets carry the discrepancy doublet up to an explicit spectral error

Fix two distinct planar sound-soft solids \(K_1,K_2\) with the same far-field pattern for a single traveling incident wave at \(k>0\). Each solid is a finite union of admissible \(C^2\) components. Its exterior \(E_i=\mathbb R^2\setminus K_i\) is connected. Denote the two total fields by \(U_i\), and their unbounded common exterior by \(O\). Call a joint fluid component *matched* when \(U_1=U_2\) there. Let \(M\) be the union of all matched joint components, including \(O\), and let \(P\) be the union of all other joint fluid components. These definitions use only physical fields at the single fixed \(k,d\). All components of \(P\) are bounded.

## 1. Removing every matched pocket keeps the relevant discrepancies simply connected

Assume for the moment \(K_i\) is connected and meets \(\overline O\). Every bounded joint fluid component \(V\) has closure meeting **both** solids. If its closure missed \(K_i\), its full boundary, which is contained in \(K_1\cup K_2\), would lie in \(K_{3-i}\), making \(V\) a nonempty clopen subset of the connected unbounded exterior \(E_{3-i}\). This is impossible. Hence \(F_i=K_i\cup\overline{M\cup\{\infty\}}\) is a compact connected set in the sphere. Indeed the closure of each matched component meets the connected \(K_i\), including the compactified unbounded one, and taking closure of their union preserves connectedness. The same argument applies to a disconnected \(K_i\) if all its components meet the compactified \(\overline O\), or more generally whenever \(F_i\) is connected.

Let \(C\) be a nonempty component of \(E_i\setminus\overline M\). It is bounded and simply connected. For the latter assertion the complement of \(C\) in the sphere is connected: it is \(F_i\) together with all its other complementary domains, each attached through its closure to \(F_i\). For a planar domain this criterion is equivalent to simple connectedness. Define \(P_C=C\cap E_{3-i}\). It consists of whole *mismatched* fluid pockets and of nothing else. Every joint component is open, so no point inside an unmatched one lies in the closure of the matched ones.

Both real quadratures of \(U_i\) are Dirichlet eigenfunctions at \(k^2\) on \(C\). On \(\partial C\) within \(K_i\) their trace is zero by the physical soft condition. A point of \(\partial C\) in \(E_i\) must belong to \(\overline M\); if also in \(E_{3-i}\), a joint fluid neighborhood meets \(M\), so the point lies in the open matched component itself, impossible. Thus it lies on the other solid's wall, and the limit through matched points gives zero by continuity of both physical fields. Compact positive-amplitude truncation yields \(H^1_0(C)\) even for an irregular \(\partial C\). Independence follows by unique continuation from the traveling wave and outgoing condition in \(E_i\). In particular the first eigenvalue is strictly less than \(k^2\), and \(k^2\) occupies at least two consecutive indices.

For nonnested connected solids both \(K_i\) meet \(\overline O\). If \(K_i\) missed it, the boundary of \(O\) would lie in the other solid, giving \(O=E_{3-i}\) by connectedness, which implies \(K_i\subset K_{3-i}\). The component and spectral claims therefore hold on **both** sides for these pairs.

Every nonempty \(C\) contains an open subset of the interior of \(K_{3-i}\). Otherwise \(C\) is disjoint from \(K_{3-i}\), since \(C\) is open and that solid is the closure of its interior. In that case \(C=P_C\) is one whole mismatched joint fluid component: each such component in \(C\) is open and relatively closed in the joint fluid, and \(C\) is connected. Because \(C\) is bounded and \(E_i\) connected unbounded, take \(p\in\partial C\cap E_i\). The frontier argument above shows \(p\in\partial K_{3-i}\cap\overline M\). A small neighborhood of \(p\) in \(E_i\) has a connected exterior half-chart of the \(C^2\) wall of \(K_{3-i}\). Both \(C\) and \(M\) have points in that chart. All its points are in the same joint fluid component, which would be both matched and mismatched. This is impossible. The conclusion holds whether \(P_C\) has one, several or no components.

**What worked.** Mere presence of a trapped fluid component is unnecessary for the estimate if the fields analytically agree there. Removal of every such component strengthens the physical conclusion without increasing the connectivity of the remaining discrepancies. **Limit.** The matched-vs-mismatched distinction is defined for a proposed pair of physical solutions. Geometry of their union alone does not determine that label.

## 2. A uniform low-spectrum comparison on the mismatched pockets

For \(C\) as above set \(d(x)={\rm dist}(x,\partial C)\) inside \(C\), and set
\[
 h_C=\sup_{x\in C\setminus P_C}d(x)
 \le \sup_{x\in K_{3-i}}{\rm dist}(x,K_i)
 \le d_H(K_1,K_2).
\]
The supremum of the empty set is conventionally zero, although section 1 gives \(h_C>0\) on every nonempty physical \(C\). The first inequality holds because \(C\setminus P_C=C\cap K_{3-i}\) and \(K_i\) lies in the complement of \(C\). Consequently \(\{x\in C:d(x)>h_C\}\subset P_C\subset C\). For every Dirichlet eigenvalue \(\lambda_j(C)=l^2\) with \(t=l h_C<1/4\),
\[
1\ <\ \frac{\lambda_j(P_C)}{\lambda_j(C)}
 \ \le\ \frac{1+16\sqrt t}{(1-2\sqrt t)^2}.
 \tag{1}
\]
The bound is uniform in index, diameter, shape, curvature, number of pockets, and thickness of fine channels. The eigenvalues of a disjoint open union count multiplicity over its components.

To prove (1), let \(H=-\Delta_C^D\) and let \(u\) be in its spectral subspace through \(l^2\). Simply connected planar domains satisfy the Hardy bound \(\|u/d\|_2\le4\|\nabla u\|_2\). The sharpened boundary-layer estimate gives, for all \(s>0\),
\[
 \int_{\{d<s\}}\frac{|u|^2}{d^2}\,dx
 \le 32s^{1/2}\,\|Hu\|_2\,\|H^{1/4}u\|_2
 \le32s^{1/2}l^{5/2}\|u\|_2^2 .
\]
This is an inequality for every deterministic \(u\) on every such domain. [E. B. Davies, Theorem 4 and Corollary 10](https://arxiv.org/pdf/math/9809171#page=6)

Use the Lipschitz cutoff \(\zeta=(1-\sqrt{h_C/d})_+\). The function \(\zeta u\) belongs to \(H^1_0(P_C)\). For example first truncate \(\zeta\) away from zero, approximate \(u\) by smooth compactly supported functions of \(C\), and then let the truncation height decrease to zero in \(H^1\). On a bounded \(C\) each truncated product stays a positive distance from the complement of \(P_C\), by compactness of the strict \(d>h_C\) superlevels. The ordinary Hardy bound and Cauchy–Schwarz give
\[
   \|u-\zeta u\|_2^2\le h_C\int_C |u|^2/d
                     \le 4l h_C\|u\|_2^2 .
\]
For its gradient error, Tonelli's theorem and the boundary-layer bound give
\[
 \int_C |u|^2|\nabla\zeta|^2
 \le \frac{h_C}{4}\int_{d>h_C}|u|^2/d^3
 \le \frac{h_C}{4}\int_{h_C}^{\infty}s^{-2}
                \int_{d<s}|u|^2/d^2\,dx\,ds
 \le16\sqrt{lh_C}\,l^2\|u\|_2^2 .
\]
Finally integration by parts with \(\zeta^2u\) gives
\[
 \|\nabla(\zeta u)\|_2^2
 ={\rm Re}\langle Hu,\zeta^2u\rangle+\int_C |u|^2|\nabla\zeta|^2
 \le l^2(1+16\sqrt t)\|u\|_2^2 .
\]
The cutoff is injective on this spectral subspace by the preceding norm lower bound. Min–max proves the upper side of (1); in particular its hypotheses force \(P_C\) nonempty. For strictness of the lower side, suppose \(\lambda_j(P_C)=\lambda_j(C)=\lambda\). The zero extensions to \(C\) of the first \(j\) eigenfunctions on \(P_C\) span a \(j\)-space on which the quadratic form is at most \(\lambda\) times the squared norm. Choose a nonzero \(w\) in that space orthogonal to all the eigenfunctions of \(C\) strictly below \(\lambda\), whose total dimension is at most \(j-1\). The spectral expansion on \(C\) then gives equality in the Rayleigh bound and makes \(w\) an eigenfunction on \(C\) at \(\lambda\). Its zero extension vanishes on the open subset of \(C\cap {\rm int}K_{3-i}\) supplied by section 1. Unique continuation on connected \(C\) gives a contradiction. This uses the same missing open set for the entire trial space even when \(P_C\) is disconnected.

There is also a short proof of convergence using just ordinary Hardy. For \(h_C<s<1/(4l)\), take a cutoff logarithmic in \(d/h_C\), zero up to \(h_C\) and one from \(s\) onward. Its lost squared norm is at most \(16 s^2l^2\|u\|_2^2\); the added energy is at most \(16l^2\|u\|_2^2/\log^2(s/h_C)\). Thus an alternative upper factor is \([1+16/\log^2(s/h_C)]/[1-16s^2l^2]\), tending to one with a suitable choice \(ls\downarrow0,\ s/h_C\to\infty\).

For the two indices occupied by \(k^2\), (1) gives **two actual eigenvalues of the mismatched pockets in \(C\)** in the half-open interval \((k^2,k^2(1+16\sqrt{kh_C})/(1-2\sqrt{kh_C})^2]\) when \(kh_C<1/4\). They may be on distinct pockets. Different \(C\)'s on the same side use disjoint families of pockets, so these guaranteed counts add. One cannot add the guarantees of the two opposite sides indiscriminately because they may use the same pockets. Each \(C\) also provides a third state, below the upper edge by comparison from \(\lambda_1(C)<k^2\). This gives a frequency-selective exclusion if the pockets' Dirichlet spectrum avoids the indicated band or has insufficient total multiplicity there. In particular exact pocket eigenvalues *at* \(k^2\) do not count toward these two.

**What worked.** Complementary topology supplies a uniform Hardy constant where geometric boundary regularity might degenerate. A distance cutoff then transfers the whole spectral subspace into the mismatched pockets, with domain monotonicity fixing the lower side for the physical doublet. **Limit.** Eigenvalues of the trapped pockets can approach \(k^2\) from above. A strict confinement gap for every geometry cannot be deduced solely from spectral proximity.

## 3. Exact two-sided doublets persist when the Hausdorff distance tends to zero

This deterministic geometric countertest distinguishes spectral feasibility from actual equality of two scattering patterns. Start with the closed circular annulus \(1\le r\le2\). Form a \(C^2\) C-shaped solid \(K_1^\epsilon\) by removing a narrow cut centered on the positive real radius, rounding the four corners inward. It agrees with the whole annulus outside an angular \(\epsilon\)-sector, contains no point on the centerline of the cut, and is invariant under reflection about the horizontal axis. One can use a triangularly narrower angular opening first and round only within the original sector, leaving a positive-width passage through its middle. Define \(K_2^\epsilon=-K_1^\epsilon\). For small \(\epsilon\) their union is exactly the closed annulus, each is a smooth filled topological disk, and \(d_H(K_1^\epsilon,K_2^\epsilon)=O(\epsilon)\). The bounded joint pocket is exactly the open unit disk. The discrepancies relative to the unbounded joint component are this disk with one thin appendage reaching the outer circle through the respective cut, and they are congruent.

Apply a common area-preserving stretch \(S_s(x,y)=(e^s x,e^{-s}y)\). Each discrepancy remains invariant under \(y\mapsto-y\). In the limiting stretched inner disk consider the *second even* eigenvalue and *first odd* eigenvalue for this reflection. At \(s=0\) these are the first disk dipole doublet, with modes proportional to \(J_1(j_{1,1}r)\cos\theta\) and \(J_1(j_{1,1}r)\sin\theta\). Each is simple in its parity sector. Hadamard's derivative at \(s=0\) uses wall speed \(\cos2\theta\), so the derivatives of the even and odd eigenvalues have opposite signs and are respectively negative and positive. Indeed the integrals of \(\cos^2\theta\cos2\theta\) and \(\sin^2\theta\cos2\theta\) over the unit circle have opposite signs. Fix sufficiently small \(s_*>0\) to obtain opposite strict orderings at \(-s_*,s_*\).

For each of these two fixed stretch parameters the respective eigenvalues of the discrepancy converge, within each parity sector, to those of the stretched inner disk as \(\epsilon\to0\). For the upper bounds use disk trial functions extended by zero, retaining parity. For the lower bounds zero-extend each finite family of normalized eigenfunctions into a fixed larger ball. Their \(H^1\) norms stay bounded, and a subsequence converges strongly in \(L^2\). The limit vanishes almost everywhere outside the stretched disk since the only other limiting set is the collapsed line segment of zero planar measure. The smooth disk then has the zero-extension characterization of \(H^1_0\). Orthogonality and parity pass to the limits and min–max gives the required reverse bounds. For each fixed small \(\epsilon\) the two eigenvalues depend continuously on \(s\), as seen by pulling the affine deformation back to the fixed discrepancy. The intermediate value theorem gives some \(s_\epsilon\in[-s_*,s_*]\) with an exact even/odd doublet. The other discrepancy is congruent and has the same doublet.

Finally dilate the whole configuration by the square root of this common eigenvalue divided by \(k\), so that the doublets are exactly at \(k^2\). These factors stay bounded above and bounded away from zero by inclusion of the fixed inner ellipse and a fixed enclosing disk at every permitted \(s\). The Hausdorff distances still tend to zero. Each discrepancy supports its own two independent real acoustic Helmholtz modes, and one may assign choices on the two discrepancies whose restrictions to the common pocket disagree. This is a counterexample to inferring a uniform Hausdorff gap from the two independent Dirichlet eigenfunction requirements and joint geometry alone. The modes were not matched through the unbounded exterior to one prescribed incident wave.

**What worked.** A single scalar shape parameter and opposite reflection parity guarantee exact degeneracy on both sides, with no numerical tuning and no limiting equality substituted for exact equality. **Limit.** The exterior traveling-wave Cauchy data impose additional constraints. This construction gives no pair of actual acoustic obstacles with equal far fields.

## 4. The same countertest with transverse rational-angle contacts and analytic wedge fields

The preceding countermodel has common boundary arcs. They can be removed while retaining exact discrepancy doublets. Fix an integer \(m\ge3\) and let \(\alpha=\pi/m\). Write \(\theta\) for the polar angle before the stretch \(S_s\), and put \(c_s=e^{2s}\tan(\alpha/2)\). Take a smooth odd function \(h\) equal to the identity on \([-1,1]\), with the sign of its input outside zero and bounded by 2. Let \(t_\epsilon(\theta)=\epsilon h(\cos\theta/\epsilon)\). Choose \(w_\epsilon(\theta)>0\), depending smoothly and evenly on \(\cos\theta\), equal to \(|\sin\theta|\) where \(|\cos\theta|<\epsilon\), and equal to one where \(|\cos\theta|>2\epsilon\). It can be chosen to differ from one by \(O(\epsilon^2)\). Prescribe the two walls of the first annular band by
\[
 r_1=\frac1{w_\epsilon-c_s t_\epsilon},
 \qquad R_1=\frac2{w_\epsilon+c_s t_\epsilon}.
\]
For all sufficiently small \(\epsilon\), \(r_1<R_1\) uniformly on the fixed stretch interval. Form \(K_1\) by cutting and smoothly rounding a thin gap through this band at the positive real axis as before, and put \(K_2=-K_1\). Then apply the common stretch \(S_s\).

The first band is strictly contained in the second across its gap and vice versa. Their union is the whole deformed ring with inner radius \(\min(r_1,r_2)\) and outer radius \(\max(R_1,R_2)\) in the unstretched coordinates. The only four wall intersections are the pair at each radius with \(\cos\theta=0\). Near the upper two points the profiles are exactly the straight lines \(y\pm c_s x=1\) and \(y\pm c_s x=2\) respectively; near the lower points replace \(y\) by \(-y\). After \(S_s\) the slopes are \(\pm \tan(\alpha/2)\). All four crossings are transverse with the same prescribed angle, and there are no shared arcs or tangencies. The union's outer two crossings are exposed to infinity. The discrepancy at either exposed crossing contains locally the wedge of opening \(\alpha\) between the two walls. Dirichlet eigenfunctions of its full discrepancy extend analytically through the vertex: odd reflection in the straight sides gives a Helmholtz solution on the punctured full disk by the finite dihedral reflection group, and the \(H^1\) extension across the single point is removable. Thus even the local Helmholtz Cauchy compatibility at the crossing is present in this spectral countertest. The same conclusion applies whenever one of the discrepancy germs at a contact is such a wedge.

The central joint fluid is connected and star-shaped with radius \(\min(r_1,r_2)\) before stretch. Each \(C_i\) is connected. In addition to the central part it contains the radial gap and a thin outer crescent on the half-circle where the other band's outer wall is farther out. That crescent connects through its own gap. All material not covered by the other solid lies within \(O(\epsilon)\) of it: away from the short rounded gaps compare along rays, and near a gap first shift the angle by \(O(\epsilon)\) to an intact section and then compare radii, all uniformly for the selected \(s\). Hence the filled Hausdorff distance still tends to zero.

The parity convergence at \(s=\pm s_*\) is unchanged. The discrepancies contain the stretched disk of radius \(1-O(\epsilon)\), and their additional possible limiting supports outside the stretched unit disk comprise only the collapsed radial gap and part of the limiting outer ellipse. Both have zero planar area. For fixed \(\epsilon\), continuity of the eigenvalues in \(s\) still holds including the four corners. One may radially interpolate between the ordered four pre-stretch wall radii for two nearby values of \(s\), mapping the corresponding radial intervals affinely. At their double radii \(\cos\theta=0\), the ratio of corresponding interval lengths extends smoothly on each side with positive limit. For fixed \(\epsilon\) this gives bi-Lipschitz maps with the operator norms of the derivative and its inverse tending to one as the stretch parameters approach one another. Within the thinner band at each cut the mapping is one smooth radial-affine chart, so fix its smooth rounding in that chart throughout. Composing with the external stretch preserves both the convergence and horizontal reflection symmetry. Pullback of the Rayleigh quotient and min–max yield continuity in each parity class. The same intermediate-value and dilation arguments now produce exact doublets at the prescribed \(k^2\).

For odd \(m\), the two complex Helmholtz fields can even agree as analytically continued germs on both exposed exterior corner neighborhoods while disagreeing in the trapped pocket. Let \(X(x,y)=(-x,y)\). It exchanges the discrepancies and fixes the upper and lower exposed vertices. The straight edges at each vertex have directions \(\pm\pi/(2m)\); the reflection lines of their local dihedral group have directions \((j+1/2)\pi/m\). For odd \(m\) this includes the vertical line, and every reflection acts by minus one on the continued Dirichlet eigenfunction. Choose \(U_1=u_{\rm even}+i u_{\rm odd}\), where the two real functions are the doublet modes in their respective horizontal parity sectors, and define \(U_2=-U_1\circ X\) on its congruent discrepancy. Near each exposed vertex the analytic extensions therefore coincide throughout a ball, including on an open exterior piece. But \(u_{\rm odd}\) is the first odd eigenfunction in its parity class. It is positive on the connected upper half of the first discrepancy after choosing its sign, by equivalence with the first Dirichlet eigenfunction on that half-domain. Connectedness follows from the star-shaped center and the positive-angle portion of the same gap joining the upper crescent. At a point \(x=0,\ y>0\) in the central pocket one obtains \({\rm Im}\,U_2=-{\rm Im}\,U_1\ne0\). Thus the continuations definitely disagree there. Agreement in the two exterior corner balls does not identify their germs along a connecting path throughout the unbounded joint exterior; a single traveling exterior solution remains an independent physical constraint.

**What worked.** The uniform angular width of the transverse crossings can stay fixed as the Hausdorff distance goes to zero. A small-amplitude geometric variation over a shrinking angular interval enforces that width without changing the limiting spectrum. **Limit.** Local reflection determines an analytic continuation near each exposed corner, but does not identify its Cauchy data with one common physical traveling wave on the unbounded joint exterior.

## 5. The measured wave quadratures must themselves concentrate in the pocket modes

Let \(u\) be any real Dirichlet eigenfunction on \(C\) at \(k^2\), in particular either physical quadrature or a linear combination. Write \(t=kh_C\) and \(w=\zeta u\) as in section 2. For \(v\in H^1_0(P_C)\), use its zero extension in \(H^1_0(C)\) and the equation with test \(\zeta v\). It gives
\[
 \int_{P_C}\nabla w\cdot\nabla v-k^2wv
   =\int_C u\nabla\zeta\cdot\nabla v-v\nabla\zeta\cdot\nabla u .
\]
The first term is at most \(4k t^{1/4}\|u\|_2\|\nabla v\|_2\) by the cutoff energy estimate. On the second term apply \(\|v/d\|_2\le4\|\nabla v\|_2\). For all \(s>0\), the planar gradient boundary estimate gives \(\int_{d<s}|\nabla u|^2\le114\sqrt{s}k^{5/2}\|u\|_2^2\). The layer integral from section 2 now gives
\[
 \|d|\nabla\zeta|\,|\nabla u|\|_2^2
 \le\frac{h_C}{4}\int_{d>h_C}|\nabla u|^2/d
 \le57\sqrt{t}\,k^2\|u\|_2^2.
\]
Thus the residual in the dual of the gradient norm on \(H^1_0(P_C)\) is at most \(A kt^{1/4}\|u\|_2\), with \(A=4+4\sqrt{57}\). [Davies, Corollary 10](https://arxiv.org/pdf/math/9809171#page=9)

Let \(\Pi_\eta\) be the spectral projection of the Dirichlet Laplacian of \(P_C\) on \([k^2(1-\eta),k^2(1+\eta)]\), \(0<\eta<1\). In its eigenbasis the squared dual residual is \(\sum_j (\mu_j-k^2)^2|\langle w,v_j\rangle|^2/\mu_j\). Outside this band the spectral factor is at least \(k^2\eta^2/(1+\eta)\). Section 2's cutoff norm estimate now gives
\[
 \|(1-\Pi_\eta)(u|_{P_C})\|_{L^2(P_C)}
 \le e(t,\eta)\|u\|_{L^2(C)},\qquad
 e(t,\eta)=2\sqrt t+A\sqrt{1+\eta}\,t^{1/4}/\eta.
\]
The same absolute bound applies on any one pocket \(V\subset P_C\) with its own corresponding spectral projection. Choose a real orthonormal basis of each side's physical quadrature pair on its corresponding \(C_i\) containing \(V\), and let \(\sigma^2\) be the smallest eigenvalue of the \(4\times4\) Gram matrix of these four functions restricted to \(V\). If
\[
 \sigma>\sqrt{2e(t_1,\eta)^2+2e(t_2,\eta)^2},
\]
then the four projected functions remain independent by Cauchy–Schwarz on their individual error bounds. The pocket \(V\) alone must have at least four Dirichlet eigenvalues in the band. In particular for families with a uniform lower Gram bound, any choice \(\eta=t^\alpha,\ 0<\alpha<1/4,\ t=\max(t_1,t_2)\to0\) implies four eigenvalues converge to \(k^2\).

There is a different conclusion when the two physical spans do intersect *exactly*. Let \(Z_i\) be the real span of the two quadratures restricted to \(V\). Each has dimension two by continuation to its own exterior. Every \(f\in Z_1\cap Z_2\) vanishes on all of \(\partial V\): at every boundary point at least one of the obstacles supplies a soft boundary value, and \(f\) has a linear representation in that obstacle's two quadratures. Their continuity up to the physical wall from the side of \(V\) gives the full zero trace. Boundedness and first-order regularity of the physical fields together with zero-amplitude truncation give \(f\in H^1_0(V)\). Therefore
\[
 {\rm mult}_D(k^2;V)\ \ge\ \dim(Z_1\cap Z_2)
                           =4-\dim(Z_1+Z_2).
\]
This is valid with no small-distance assumption. Under (1) each exact eigenvalue thus pinned at \(k^2\) is disjoint from the two eigenvalues strictly above \(k^2\) guaranteed over \(P_C\). In particular if the physical continuations on \(V\) are related by an invertible constant real \(2\times2\) change of quadratures while they disagree as complex functions, the pocket carries a full doublet exactly at \(k^2\). Three-dimensional combined real span gives at least one such eigenvalue.

**What worked.** The result concerns the actual two independent quadratures, and not only eigenvalues with the same numerical sizes. Exact relations between opposite continuations turn into genuine eigenvectors of the trapped pocket. A quantitative four-phase independence condition gives a different increase in the required number of near modes. **Limit.** No uniform positive lower bound for that local Gram matrix follows just from nonidentical continuation. The exact intersection and well-conditioned alternatives do not cover a sequence of four independent but increasingly dependent quadratures.
