# A planar Dirichlet doublet matches the pressure phase at only finitely many incidence angles

Let \(D\) be a bounded smooth sound-soft obstacle with connected exterior. Assume enough boundary regularity for the classical conormal and its first tangential derivative; real analytic Jordan boundaries in the planar problem suffice. Fix \(k>0\) and a real two-dimensional eigenspace of the ordinary interior Dirichlet problem at \(k^2\), or any fixed real two-dimensional subspace of that eigenspace. Let \(h_1,h_2\) be its real basis conormals, pointing out of \(D\). Write \(q_d=\partial_\nu U_{D,d}\) for the exterior normal derivative of the native total for the single traveling plane with direction \(d\). Fix any nonempty open wall arc \(I\).

There are only **finitely many** \(d\in S^1\) for which some nonzero \(P\in\mathrm{span}_{\mathbb C}\{h_1,h_2\}\) satisfies
\[
                        \Im(P\overline{q_d})=0\quad\hbox{on }I.       \tag{1}
\]
In fact there are four fixed points of \(I\) at which the four scalar tests already exclude all directions outside a finite set. A simple eigenspace satisfies (1) at no incidence. At a fixed smooth planar host, the finite union over all simple and double interior eigenfrequencies in any bounded positive band is still finite. No additional incoming wave is required in the matching experiment; the dependence on incidence is used to prove the deterministic exceptional-angle statement. Under [bounded shell mass in a full thin-screen limit](group-invariant-pressure-limit.md), the pressure order \(P=cq_d\), \(c\ge1\), requires (1). Thus at an exact doublet outside this finite set such sequences must have unbounded mass. If there is no interior eigenvalue, the normalized limiting eigenfunctions already exclude the full-screen shell limit. A disk has the stronger all-incidence exclusion, from its separate Fourier calculation.

## A real covariance identity of the physical exterior problem

For wall points \(s,t\),
\[
                   K(s,t)=\int_{S^1}q_d(s)\overline{q_d(t)}\,dd
                     \quad\hbox{is real}.                            \tag{2}
\]
For a proof, take distinct exterior points \(x,y\) and the outgoing exterior Dirichlet Green function \(G\). Reciprocity gives \(G(x,y)=G(y,x)\). Green's second identity for \(G(\cdot,x),\overline{G(\cdot,y)}\) on a large truncated exterior, with small balls about the two poles removed, gives
\[
          \Im G(x,y)=c_k\int_{S^1}G^\infty(\omega,x)
                                      \overline{G^\infty(\omega,y)}\,d\omega,
\]
up to reversing the two arguments under the integral, which makes no difference to reality. Indeed the small-circle terms yield the difference of \(G(x,y)\) and its complex conjugate, the obstacle term is zero, and the outgoing large-circle flux is \(2ik\) times the far-pattern pairing in the usual \(e^{ikr}/\sqrt r\) normalization. The real factor \(c_k\ne0\) depends only on that normalization. The total Green far pattern is a common nonzero constant times \(U_{D,-\omega}(x)\) by mixed reciprocity, including the explicit direct free point source. Hence the covariance of the two physical total-field evaluations is real. For distinct boundary marks use exterior normal difference quotients of the zero Dirichlet values at both wall points; division by real distances and the limit preserve reality. The smooth integral in (2) extends continuously to the diagonal by compactness in direction. Differentiating that integral tangentially before setting \(t=s\) gives the identity
\[
             \int_{S^1}\Im(\overline{q_d(s)}\,q'_d(s))\,dd=0          \tag{3}
\]
in any smooth real local wall coordinate. No differentiation of a Green kernel at its singular diagonal is involved. [Planar and three-dimensional mixed point-source reciprocity](https://oulurepo.oulu.fi/bitstream/handle/10024/37375/isbn951-42-6872-5.pdf?isAllowed=y&sequence=1#page=40)

## The sign of a doublet representation

No scalar projection of \(q_d\) vanishes on a nonempty open arc. Such a phase of the physical total would have zero Dirichlet and Neumann data there, hence vanish in the exterior by Cauchy uniqueness. Its incident sine or cosine has nondecaying values along suitable rays while the scattered part decays. Equally, no fixed nonzero real combination of \(h_1,h_2\) vanishes on any open wall arc, by interior Cauchy uniqueness and basis independence. Thus on any nonempty subarc there is a smaller arc \(J\) where
\[
                  W=h_1h'_2-h_2h'_1
\]
is nonzero of fixed sign. Otherwise on an interval where \(h_1\ne0\) the quotient \(h_2/h_1\) would be constant. In particular \(h=(h_1,h_2)^T\ne0\) on \(J\) and its projective direction ranges over an interval.

Suppose temporarily that every incidence satisfies (1). Represent \((\Re P,\Im P)^T=C_d h\) by a real \(2\times2\) matrix. Any nonzero such matrix must be invertible. A rank-one matrix restricts \(P\) to a fixed real line in the complex plane, and \(P\ne0\) on some open subarc. There (1) would force \(q_d\) to have that same line, which was just ruled out. This gives the simple-eigenspace assertion as well.

The representing matrix is unique up to nonzero real scalar. For two possible matrices \(C,B\), take the subarc of \(J\) on which \(q_d\ne0\); there \(Ch\) and \(Bh\) are collinear, so each occurring line \([h]\) is an eigenline of \(C^{-1}B\). There are more than two such lines, forcing scalarity. Thus \(\operatorname{sgn}\det C_d\) is unambiguous. It is locally constant in \(d\): normalize the matrix by Frobenius norm one, and along any sequence of directions tending to \(d\) extract a limiting matrix. Continuity of the exterior data leaves it a unit-norm representative at \(d\), hence invertible and unique projectively. Its determinant has the same sign as all sufficiently late determinants. Connectedness of \(S^1\) gives a common sign if every direction is represented.

On \(J\), \(P\) is nonzero, so \(q_d=a_dP\) for a smooth real \(a_d\), allowing zeros and changes of sign. Direct differentiation gives
\[
                 \Im(\overline{q_d}\,q'_d)=a_d^2(\det C_d)W .         \tag{4}
\]
The right side has the same weak sign for every direction and point of \(J\). Its integral over any smaller compact interval of positive length in \(J\) is strictly of that sign for every direction by the native nonvanishing-on-arcs property. Integration over directions contradicts (3). This proves that some direction has no representation, even if only the fixed local arc is inspected.

## Four fixed wall evaluations

At that direction the real linear functionals \(C\mapsto\Im((Ch)_\mathbb C\,\overline{q_d(s)})\), \(s\in I\), have trivial common kernel in dimension four. Select four linearly independent rows. With these marks fixed, their determinant \(F(\theta)\) is real analytic in the incidence angle \(\theta\): plane waves are analytic in that parameter in all fixed boundary norms and the exterior solution map is a fixed continuous linear map. It is nonzero at the selected direction. Its zero set on the compact analytic circle is finite. Every exceptional direction lies in that zero set. The zeros of this one minor can include extra angles; the statement does not identify all determinant zeros as physical matches.

The same proof in dimension \(n\ge3\) takes a short smooth curve inside a boundary patch along which the ratio of the two independent basis traces varies. Mixed reciprocity and (3) use \(S^{n-1}\). The four-mark analytic determinant has empty-interior zero set on the connected direction sphere. Finiteness in the planar assertion uses specifically the one-dimensional parameter.

There are explicit nonexceptional directions on some symmetric nonround hosts. Suppose a plane reflection preserves \(D\) and acts nonscalarly on the real doublet, so one basis mode is even and another odd. For an incidence fixed by the reflection the physical \(q_d\) is reflection-even, after placing the coordinate origin on the mirror. If the mirror is affine the physical invariance is still exact because the incidence is parallel to it. A global representing \(P\) and its reflected pullback would both represent the same \(q_d\), hence would be real scalar multiples by uniqueness. Invertibility of the coefficient matrix would make the reflection act scalarly on the doublet, a contradiction. Thus both traveling directions along a planar mirror are excluded for global phase matching. On an analytic connected wall equality on a local arc analytically extends globally and gives the same exclusion. This applies to each mirror of a nonround dihedral host on which the relevant doublet has opposite reflection parities.

## What the same data imply at higher multiplicity

For a fixed real \(m\)-dimensional eigenspace the finite-dimensional test always gives a dichotomy: either every incidence admits (1), or all exceptional directions are among the finitely many zeros of a nonidentically-zero \(2m\)-row minor. For \(m=2\), (2) decides between the alternatives. For \(m\ge3\) the two-dimensional coefficient planes can rotate in \(\mathbb R^m\), so the determinant sign step no longer applies. A concrete analytic algebraic model shows that reality of the full covariance and absence of a constant phase alone cannot decide this case. Set \(s,\theta\in\mathbb R/(2\pi\mathbb Z)\) and
\[
 p(s,\theta)=1+i\cos(s-\theta),\qquad
 q(s,\theta)=\exp(\epsilon\cos(2(s-\theta)))p(s,\theta),\quad \epsilon>0.
\]
Every column is nowhere zero and has genuinely varying phase on every open wall arc. Its phase is represented in the fixed real three-dimensional space spanned by \(1,\cos s,\sin s\); scaling \(p\) by \(e^\epsilon\) even gives the order \(P=cq,\ c\ge1\). Since \(q(s,\theta+\pi)=\overline{q(s,\theta)}\), its entire two-point covariance is real. Its incident family nevertheless spans a dense complex subspace of \(L^2(S^1)\): it is a translate kernel, and its even Fourier coefficients are the positive modified Bessel coefficients of the exponential while its odd coefficients are \(i/2\) times sums of adjacent positive even coefficients. Thus analytic dependence, dense span, physical-phase nondegeneracy and real covariance are all compatible with a representation at every angle in this model. It is not constructed from a physical Dirichlet obstacle or its eigenspace.

**What worked.** The one-wave wall phase has a signed tangential derivative when represented by a two-dimensional space. The sign cannot switch around the incidence circle without losing the representation. The actual exterior Green function forces the direction average of that derivative, weighted by the squared pressure magnitude, to vanish at each mark.

**Where it stops.** At a finite exceptional angle the rank test is necessary only. For full-screen limits the bounded-mass implication leaves the unbounded physical-field alternative. At multiplicity three and above the analytic minors remain usable if a full-rank angle can be supplied independently.
