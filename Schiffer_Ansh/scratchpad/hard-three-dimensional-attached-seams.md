# When two three-dimensional hard walls can separate along a shared patch

For one prescribed plane wave, a rank-one point of a three-dimensional hard wall has a measurable transverse Hessian test for continuation of contact. The test propagates equality across certain curves that the measured gradient flows themselves cannot cross. A complete compact countermodel exhibits a genuine nonanalytic attachment when the Hessian ratio exceeds the differentiability of the wall. Its incident field is specified below.

## 1. What the radiative first-order flux measures in three dimensions

Let \(U=A+iB\), \(X=\nabla A,Y=\nabla B\). For any unit \(e\perp d\), \(W=\partial_e U\) is outgoing. On a complete physical collection of hard wall components, oriented toward the fluid, Green's identity gives a strictly positive multiple of \(\int_{S^2}(e\cdot\omega)^2|F(\omega)|^2\,d\omega\). Using the same translation identity as in the plane, \(W=e_T\cdot\nabla_\Gamma f\) and \(\partial_\nu W=-\operatorname{div}_\Gamma((e\cdot\nu)\nabla_\Gamma f)-k^2(e\cdot\nu)f\), where \(f=U|_\Gamma\). Surface integration by parts gives

\[
       \Im\int_{\partial D}\overline W\partial_\nu W
       =\int_{\partial D}(e\cdot\nu)e\cdot L,\qquad
       L=k^2(A Y-B X)-[X,Y].
\]

For the Hessian term the tangential derivative of \(e_T\) involves a real symmetric shape operator; its contraction with the imaginary skew product of the two gradients is zero. The tangential part of the ambient bracket equals the intrinsic bracket, and the full bracket is tangent because both gradients are tangent. This calculation applies directly at \(C^{2,\alpha}\) wall regularity and to any complete smooth enclosing wall taking over all the material. The resulting nonzero tangential vector somewhere on the bundle is different from a simple normal zero of the three-dimensional Frobenius scalar \(H=(X\times Y)\cdot[X,Y]=-(X\times Y)\cdot L\). On rank-two wall patches a nonzero tangential \(L\) has zero dot product with the wall normal, and the positive integral supplies no direct information on \(\partial_\nu H\). For an axial single-wave ball \(H\equiv0\) everywhere, although the physical transverse flux is strictly positive. [Physical Frobenius dichotomy](hard-lie.md) · [Translation flux](hard-planar-one-wave-shape-differential.md)

**Experiment outcome.** The planar inference from nonzero flux to a first-order normal mark of its analytic scalar fails literally in three dimensions, even on a ball with genuine scattering. The axial reduction may instead use another scalar; the following attachment calculation concerns physical rank-one points directly.

## 2. A transverse planar dynamical equation at a potential departure

Suppose the inner and outer hard solids are nested and touch at \(p\) with common wall tangent plane, or that two exposed hard walls already share an open patch up to \(p\). The true field in the gap agrees with the other physical field from the common exterior up to the outer wall. Assume it is \(C^{2,\alpha}\) up to the inner wall near \(p\), \(\alpha>0\); this holds on a \(C^{2,\alpha}\) true patch by local boundary Schauder regularity. For two free competitor walls inside a known analytic field there is no such additional smoothness requirement. The walls being compared need only be \(C^2\).

At rank two, both gradients are tangent to both walls and linearly independent. Their local flows generate an open surface patch through the common point on both, hence the walls agree nearby. At rank one choose a real unit vector \(e\) along their common nonzero direction, so \(\nabla U(p)=f_e e\), \(f_e\ne0\). Write \(n\) for the common unit normal and \(t\) for a unit wall tangent perpendicular to \(e\). Intersect both surfaces with the plane \(\Pi=p+e^\perp\). The real field

\[
        Z=\Im(\overline{\partial_e U}\,\nabla U)
\]

is everywhere tangent to every parallel copy of \(\Pi\), and on either hard wall is tangent to its intersection curve. At \(p\), \(Z=0\). Its linearization on \(\Pi\) is the symmetric real matrix

\[
       M_{ij}=\Im(\overline{f_e}\,D^2U(p)[i,j]),\qquad i,j\in\{t,n\}.
\]

The mixed entry vanishes: differentiating \(\partial_nU=0\) along \(t\) on the true wall makes \(D^2U[t,n]\) a real multiple of \(f_e\). Equivalently, the tangent line of the invariant cross-section is an eigenline of the symmetric matrix. Set \(\lambda_t=M_{tt},\lambda_n=M_{nn}\). If \(\lambda_t\ne0\), use Cartesian coordinates \((x,z)\) on \(\Pi\) in these two directions. The two curves are \(z=g_i(x)=O(x^2)\) and satisfy \(g_i'=Z_n/Z_t\) away from zero. On the segment between their two heights, \(Z_t=\lambda_t x+O(|x|^{1+\alpha}+x^2)\), \(Z_n=O(|x|^{1+\alpha}+x^2)\), and \(\partial_z Z_n=\lambda_n+O(|x|^\alpha)\), \(\partial_z Z_t=O(|x|^\alpha)\). Shrink \(\alpha\) to at most one. The segment is on the physical side of the inner graph; overlap equality beyond the outer graph is available from the native field too. The mean-value equation for \(\delta=g_2-g_1\) is

\[
       \delta'=\left(\frac{\beta}{x}+O(|x|^{\alpha-1})\right)\delta,
       \qquad \beta=\lambda_n/\lambda_t.
\]

On either side a nonzero solution is a nonzero constant times \(|x|^\beta(1+O(|x|^\alpha))\). Thus **same-sided tangent contact gives equality if \(\beta<2\)**. At the edge of an already shared patch the second jets agree by continuity, giving \(\delta=o(x^2)\); here equality follows also at \(\beta=2\). For shared \(C^r\) jets the same argument gives equality for \(\beta\le r\). If the graph difference is zero at any punctured point, ordinary local ODE uniqueness gives zero along that half-interval. Once both curves in \(\Pi\) agree, use a real quadrature gradient nonzero along \(e\) at \(p\). Its local flow transports that cross-section transversely to an entire surface patch on both walls. Near a one-sided true patch extend the \(C^{1,\alpha}\) gradient to a chart neighborhood to apply ordinary flow uniqueness; its values on the actual surfaces already agree.

In particular, suppose the good set of a connected true component consists of the rank-two points and the rank-one points with \(\lambda_t\ne0,\beta<2\). If the complement is finite and the gradients do not both vanish there, any first exposed contact with a containing hard rival gives the entire component. From an exceptional rank-one contact a nonstationary tangent flow gives further contacts away from the finite set. On the connected two-manifold with these finitely many points removed the contact set is then open by the criterion and closed relatively. Continuity restores the removed points. More generally it suffices that a connected dense good locus is reached from every possible contact by these wall flows. If a contact is already open, the bound \(\beta\le2\) suffices for every subsequent departure point to which the common-patch test is applied. These statements do not provide the first contact for a strictly separated pair.

For an actual analytic seam parametrized by arclength \(s\) with tangent \(e\) along the seam, let \(f=U|_\gamma\). On the seam \(\nabla U=f'e\). Curvature of the unit-speed curve contributes nothing to \(f''\) since \(\gamma''\perp e\). Taking the imaginary product of Helmholtz with \(\overline{f'}\) gives

\[
  \lambda_n+\lambda_t=k^2\Im(\bar f f')-\Im(\overline{f'}f'')=:j_\gamma.
\]

Thus \(\beta=j_\gamma/\lambda_t-1\). If two germs have equal \(C^2\) jets and subsequently depart along a subanalytic seam, every ordinary point with \(\lambda_t\ne0\) must have \(\beta>2\). Any leading transverse power of their difference is exactly \(\beta\) there. At a point of a connected seam with \(\beta\le2\), a common patch cannot stop there. This argument crosses characteristic rank-one seams for which neither measured gradient points across the seam on the true surface. [Earlier propagation along the individual gradients](hard-seam-flow-uniqueness.md)

**Experiment outcome.** A measured second-jet inequality controls nonanalytic attachment using only the physical side of the inner surface. Rank one does not by itself prevent branching. Simultaneous critical points, \(\lambda_t=0\), and ratios above the differentiability threshold are not resolved by this test.

## 3. The same threshold for a merely C² true wall

At a rank-one point rotate and rescale the two quadratures so \(U=u+iv\), \(\nabla u(p)=c e\), \(c\ne0\), and \(\nabla v(p)=0\). The transverse matrix is then \(c D^2_\Pi v(p)\) in the sense of the pointwise quadratic expansion below. No full second derivative of the other real quadrature at the rough wall is needed. Work in a \(C^{1,1}\) normal flattening with zero reflected mixed coefficient at the flat wall, extending the hard field evenly. Its principal matrix \(A\) is uniformly elliptic and Lipschitz, its first-order coefficient is bounded and its zero-order coefficient is Lipschitz. Each reflected phase is in \(W^{2,P}\) for every finite \(P\) on a smaller ball, and its gradient obeys \(C\delta(1+|\log\delta|)\) there. The smoothed-normal flattening, coefficient reflection and frozen-matrix proof of this last estimate are available at the stated \(C^2\) regularity. [Three-dimensional true-wall estimates](hard-seam-flow-uniqueness.md)

Set the chart origin to \(p\). Freezing \(A(0)\) and moving lower terms to the right hand side gives \(A(0):D^2v=g_0+G\), with \(g_0\) constant and \(|G(z)|\le C(|z|\,|D^2v(z)|+|z|^\sigma)\) for any fixed \(0<\sigma<1\). Here the first-order drift multiplies \(\nabla v(z)=O(|z|(1+|\log|z||))\); Lipschitz continuity controls the zeroth-order coefficient at zero. Taylor subtraction of the frozen Newton potential of \(G\) gives a quadratic \(P_2\) with \(A(0):D^2P_2=g_0\) and

\[
 |v(z)-P_2(z)|\le C r^{2+\alpha},\qquad
 |\nabla v(z)-\nabla P_2(z)|\le C r^{1+\alpha}
 \quad (|z|\le r)
\]

for \(0<\alpha<\min(\sigma,1-3/P)\), choosing \(P>3\). In detail the frozen second-derivative kernel against \(G\) is absolutely integrable at the origin by dyadic shells and Hölder. In the gradient remainder on \(|z|\le2r\) the \(|z|D^2v\) term costs \(O(r^{2-3/P})\), using the \(L^{P'}\)-norm of the translated gradient kernel, and the power term costs \(O(r^{1+\sigma})\). On outer shells the first-order Taylor remainder of the gradient kernel is bounded by \(Cr^2/|z|^4\) in three dimensions and gives the same bounds after summation. Local cutoff terms away from the origin are smooth, and integrating the gradient estimate yields the value estimate.

There is a scale-improved two-point estimate, needed because the two walls can have arbitrarily small gap. On \(B_{3r}\) the residual \(v-P_2\) has magnitude \(O(r^{2+\alpha})\). Its variable principal-part right hand side is \(O(r^\alpha)\): the drift times \(\nabla v\), coefficient changes times the constant \(D^2P_2\), and the zeroth-order remainder are bounded pointwise there. Rescale space by \(r\) and the residual value by \(r^{-2-\alpha}\). The reflected interior \(W^{2,P}\) and gradient log-Lipschitz estimates have uniform constants for this bounded, bounded-forcing family on a smaller ball. In particular, denoting by \(M_v\) the physical Hessian jet and \(\delta=|x-y|\le r\), for physical-side points in \(B_r(p)\),

\[
 |\nabla v(x)-\nabla v(y)-M_v(x-y)|
          \le C r^\alpha\delta(1+\log(r/\delta)).
\]

Changing back to physical coordinates preserves the estimate because the coordinate differential is Lipschitz and it multiplies a gradient vanishing at \(p\). Also \(\nabla_\Pi u(p)=0\), so \(\nabla_\Pi u=O(r(1+|\log r|))\). The product rule for differences, using the original log-Lipschitz bound for \(\nabla u\), gives this same estimate on \(\Pi\) for \(Z_\Pi=u_e\nabla_\Pi v-v_e\nabla_\Pi u\), subtracting \(M(x-y)=c M_v|_\Pi(x-y)\). The pointwise version \(Z_\Pi=M(x-p)+O(r^{1+\alpha})\) follows as well. The mixed \(tn\) entry of \(M\) is zero by differentiating the true normal condition for the stationary phase using its linear gradient expansion along the true wall.

Apply these bounds directly at the two graph endpoints of §2 with \(r\) comparable to \(|x|\), \(\delta=|g_2-g_1|\). The tangential component of \(Z\) equals \(\lambda_t x+O(|x|^{1+\alpha})\) there. Wherever \(\delta>0\), subtraction of the two ratios \(Z_n/Z_t\) now gives

\[
 \left|\frac{d}{dr}\log(\delta/r^\beta)\right|
 \le C r^{\alpha-1}\bigl(1+|\log r|+|\log(\delta/r^\beta)|\bigr).
\]

One can use \(r=|x|\) as independent variable here. Backward Gronwall bounds the logarithm on a punctured interval, since \(r^{\alpha-1}(1+|\log r|)\) is integrable. The same inequality then shows it has a finite limit. Endpoint contact away from zero cannot initiate departure, by the usual log-Lipschitz/Osgood integral for the transverse field with nonzero tangential component. Thus every genuinely separated half-graph still satisfies \(\delta/r^\beta\to c_*>0\). This proves both thresholds of §2 at the original \(C^2\) regularity. For propagation from the common planar curve by a nonstationary real gradient, its log-Lipschitz modulus gives uniqueness and the one-sided contact flow used in the cited true-wall estimates; one can equivalently use a modulus-preserving componentwise extension across the chart and its unique continuous flow. A transverse section and the flow parameter give an open local neighborhood in each smooth surface by the local flow-box property for a continuous nonvanishing field with unique trajectories.

**Experiment outcome.** The log loss at the true wall does not alter the exponent. The factor \(r^\alpha\) in the two-point estimate is essential: an unscaled log-Lipschitz estimate would not make the coefficient in the logarithmic comparison integrable.

## 4. Compact closed hard surfaces that realize attachment above the threshold

Take cylindrical coordinates \((\rho,\phi,z)\), any integer \(m\ge1\), \(a,b>0\) with \(a^2+b^2=k^2\), and the entire Helmholtz solution

\[
               U=e^{im\phi}J_m(a\rho)\cos(bz).
\]

Regularity at the axis follows from the Bessel power series. Let \(R(\rho)=J_m(a\rho)\), and \(\rho_1\) its first positive maximum. It is nondegenerate, \(R(\rho_1)>0\), and \(R''(\rho_1)/R(\rho_1)=-(a^2-m^2/\rho_1^2)<0\). Choose \(b/a\) so \(\beta=b^2/(a^2-m^2/\rho_1^2)\) is noninteger and exceeds two; this is possible at any specified \(k\) since \(a\rho_1\) depends only on \(m\). On \(\rho>\rho_1\) just to the right of that maximum, \(R>0\), \(R'<0\). An axial surface of revolution is hard precisely when its meridian tangent is parallel to \(\nabla_{\rho,z}(R\cos bz)\) wherever this meridional gradient is nonzero. The integral curves there satisfy

\[
      \sin(bz)=C A(\rho),\qquad
      A(\rho)=\exp\left(-b^2\int^{\rho}R(t)/R'(t)\,dt\right).
\]

Absorb any additive integration constant into \(C\). The positive \(A\) is strictly increasing on this interval and \(A(\rho)=(\rho-\rho_1)^\beta a_0(\rho)\) with \(a_0\) positive real analytic up to \(\rho_1\), by expansion of the simple pole of \(R/R'\). Choose \(C>0\) large enough that \(CA\) first reaches 1 while \(R>0,R'<0\), at \(\rho_*\). For \(\rho_1<\rho<\rho_*\) take the lower profile \(z=b^{-1}\arcsin(CA(\rho))\) and its upper reflection \(\pi/b-z\). They meet in one smooth analytic turning point, since \(A'(\rho_*)>0\) makes \(\rho\) an analytic function of \(z\) near \(\pi/(2b)\). Attach them to the two flat caps \(z=0,\pi/b\) respectively on \(0\le\rho\le\rho_1\). The caps, regular turning side and the two \(C^2\) seam rings form an embedded compact Jordan surface bounding a solid with connected exterior. At the seam the two meridional derivatives vanish, and the remaining azimuthal derivative is tangent. All its points therefore satisfy the homogeneous hard condition for this same nonstanding entire field.

Varying \(C\) produces distinct nested complete solids sharing the flat caps and leaving them at the same rings with the same second jets. At each such ring \(\nabla U\) is nonzero along the azimuthal direction; the transverse matrix has eigenvalue ratio exactly \(\beta\), as seen from \(R''(\rho_1)\) and \(-b^2R(\rho_1)\). The attached half-profiles are genuinely nonanalytic there because of the noninteger power. One can increase \(\beta\) above any prescribed finite differentiability. The construction also shows that simple topology of the compact enclosing surface supplies no local continuation principle across an arbitrary characteristic seam.

**Experiment outcome.** Compactness, two independent quadratures, nonzero running phase along a closed seam and any prescribed finite wall regularity all allow attachment above the indicial threshold. This is an exact analytic local and global Helmholtz countertest, **not** the prescribed single-plane-wave scattering datum: the field is a cylindrical angular Bessel mode, without the required incident plane plus radiating correction. Its physical Frobenius scalar is identically zero as a function of space since the gradient distribution is spanned by the azimuthal line and the gradient of the same real meridional function. A nonzonal physical scattering field cannot have that property.

## 5. Detecting every nonanalytic free attachment from the transverse field

Call a wall germ free if the selected physical exterior field continues as one analytic germ to a full neighborhood containing it, it obeys the hard condition there, and the germ is exposed to that continuation. For example, the entire enclosing wall of any strictly separated containing rival is free in the inner reference's exterior. In the nonaxial case the analytic scalar \(h=(X\times Y)\cdot[X,Y]\) is nontrivial on the connected native exterior and vanishes on the exposed wall. In the axial case the physical rotational rigidity theorem supplies a nontrivial Cartesian component of \(X\times Y\) vanishing on all exposed physical hard walls. Thus \(h\) is nontrivial in any of the free continuation neighborhoods considered here. [One-wave carrier dichotomy](hard-lie.md)

**Claim.** At a free rank-one point of a \(C^r\) hard wall, for integer \(r\ge2\), suppose the measured symmetric transverse matrix \(M\) from §2 is nonzero. If the wall fails to be real analytic at this point, then \(M\) is definite and its two eigenvalues satisfy

\[
              \lambda_n/\lambda_t\in\mathbb Q,\qquad
              \lambda_n/\lambda_t>r.
\]

The eigendirection with greater absolute eigenvalue is the wall normal. The rank-one locus is an analytic curve near this point. The common gradient direction is tangent to the curve, and the eigenvalue ratio is constant on an open segment containing the point. Each assertion can be tested using only the extended field. In particular, the criterion applies even if the tangential eigenvalue is zero while the normal eigenvalue is nonzero.

To prove the claim take coordinates \((s,x,z)\) along \((e,t,n)\), centered at the point. Choose an analytic transverse disk \(\Sigma=\{\phi=0\}\), with \(\phi=s-\epsilon(x^2+z^2)\), for which \(h|_\Sigma\) is nontrivial. If every \(\epsilon\) in a bounded interval gave a zero germ, insert convergent power series for \(h\) at the origin: every restricted Taylor coefficient is a polynomial in \(\epsilon\), and they would all vanish for all these values. Common convergence on a sufficiently small set would force \(h=0\) on the open wedge swept out by the disks. On a chosen disk the wall is a \(C^r\) graph \(z=g(x)\) with \(g(0)=g'(0)=0\). It is contained in the nontrivial real analytic plane curve \(h|_\Sigma=0\). Remove an identically vertical factor \(x^j\), then use Weierstrass preparation in \(z\) and convergent Newton–Puiseux factorization. On each sufficiently short half-interval \(g\) is one convergent Puiseux graph in \(|x|\). Distinct reduced branches are disjoint there after shrinking, so continuity prevents repeated branch changes. [C. T. C. Wall, Puiseux's theorem](https://www.cambridge.org/core/books/abs/singular-points-of-plane-curves/puiseux-theorem/430DD12CCBE2AE3C9729C7783E3BDDC3)

On \(\Sigma\) use the analytic field

\[
       Z_\phi=\Im\!\left(\overline{\nabla\phi\cdot\nabla U}\,\nabla U\right).
\]

It is tangent to both \(\Sigma\) and the wall, hence leaves the graph invariant. At the origin it vanishes. Its two projected coordinates have linear part \((\lambda_t x,\lambda_n z)\), since there the derivative of the conjugated factor multiplies a vector parallel to \(e\), and the disk is tangent to \(e^\perp\). Denote the two coordinates by \(P,Q\). On the wall the analytic invariance equation is \(P(x,g)g'=Q(x,g)\); this formulation also works when \(\lambda_t=0\).

If a half-germ has a first noninteger term of exponent \(b\) and coefficient \(c\ne0\), then \(b>r\) by \(C^r\) regularity. Subtract the finite polynomial of the lower integer terms and compare the coefficient of that first fractional power in the invariance equation. On the left it equals \(b\lambda_t c\), since \(P(x,g)=\lambda_t x+O(x^2)\), its \(z\)-derivative vanishes at the origin, and \(g'=O(x)\). On the right it equals \(\lambda_n c\). The same identity holds on the negative half-interval using \(|x|\). Thus \(b\lambda_t=\lambda_n\). If there is no fractional power, both half-germs are ordinary analytic graphs and extend past the origin. Their analytic invariance identities extend too. If these two graphs differ, their first differing coefficient has an integer order \(m>r\) by agreement of their \(r\)-jets, and comparing the two equations gives \(m\lambda_t=\lambda_n\) by the same expansion. If they agree, there is a single analytic graph.

The flow of a real quadrature gradient nonzero along \(e\) is an analytic local diffeomorphism and is tangent to the entire \(C^r\) wall. Flowing the transverse graph therefore reconstructs the full wall germ. Consequently its analyticity is equivalent to that of the section. The two alternatives above prove the stated ratio at a nonanalytic point, including the exclusion of any rank-one \(M\ne0\) of determinant zero.

An analytic flow along the chosen real quadrature gradient preserves nonanalyticity of this wall germ at every short time in both directions. Nearby \(M\) remains nondegenerate at its rank-one points. Rank two would already imply an analytic surface patch, by the analytic map of two successive independent gradient flows. Thus the short orbit through the nonanalytic point is entirely rank one. The parallel-gradient equation at the point has nonsingular transverse derivative \(M\): using the fixed direction \(e\), the two projected components of \(Z=\Im(\overline{\partial_e U}\nabla U)\) vanish precisely where both gradients are parallel, since \(\partial_e U\ne0\) nearby. The implicit function theorem makes this locus an analytic curve and it contains the entire short orbit. The ratio of the eigenvalue with greater absolute value to the other eigenvalue is continuous along the orbit and takes only rational values by the preceding calculation. It is therefore constant on the segment.

For data-only implementation, the transverse plane and \(M\) are determined wherever the two gradients are parallel and at least one is nonzero. Reversing the choice of unit \(e\) changes the sign of both eigenvalues and preserves their ratio. For invertible \(M\), the unordered ratio is encoded in \((\operatorname{tr}M)^2/\det M=2+\beta+\beta^{-1}\). A nonconstant ratio on the measured regular rank-one curve, or a curve whose tangent fails to agree with the nonzero gradients on every neighborhood of the point, excludes a nonanalytic attached wall there. An irrational constant ratio, a saddle, and any nonzero singular matrix also exclude it. If two free wall germs sharing an open patch disagree on the other side of such an ordinary point, at least one germ must fail to be analytic there, so the same tests propagate their shared patch. A single free \(C^\infty\) wall is analytic at every rank-one point, even for \(M=0\): both Puiseux graphs have only integer powers and their Taylor series agree. That last observation itself uses just the analytic carrier and the nonzero gradient flow.

**Experiment outcome.** The physical radiation condition supplies the missing analytic carrier and restricts possible hidden nonanalytic free portions to simultaneous critical points, rank-one points with \(M=0\), and regular characteristic curves with a constant rational ratio exceeding the differentiability of the wall. These provide local tests at the prescribed incidence. The nonzonal entire countermodel in §4 can be chosen to have an irrational ratio, demonstrating exactly where the physical carrier is needed. This classification gives continuation of wall patches and excludes many nonanalytic enclosing competitors. It does not force an arbitrary strictly separated pair to touch, or prove that the surviving rational curves are realized by a physical scattered field.

## 6. A finite discriminant test, including a zero transverse Hessian

Use the free rank-one chart and plane curve from §5. Take its squarefree monic Weierstrass equation \(W(x,z)=0\), after deleting the vertical factor. Put \(D=\operatorname{ord}_0\operatorname{disc}_z W\). The discriminant is nonzero on a punctured disk after shrinking. At degree one take \(D=0\). Then the first nonanalytic or mismatched graph exponent at any free \(C^r\) wall satisfies one of the following.

* If it is a first differing integer coefficient of order \(m>r\), continue the two half-branches into the same slit complex \(x\)-disk. The lower terms are identical integer powers and this coefficient differs, giving \(2m\le D\). In particular this applies when both roots are ordinary analytic.
* If it is \(p/q>r\) in lowest terms with \(q\ge2\), at least \(q\) conjugate Puiseux roots have pairwise contact order exactly \(p/q\). Consequently \((q-1)p\le D\).

Indeed the discriminant of a monic squarefree polynomial is, up to sign, the product of the squared differences of every pair of roots. All these differences have nonnegative valuation at zero. For a first fractional exponent the lower integer terms stay fixed under monodromy about zero and the first fractional coefficient assumes \(q\) distinct values. This proves both bounds, including when a later term further enlarges the total ramification index. In either case \(D>2r\). Thus **\(D\le2r\) forces the entire \(C^r\) wall germ to be analytic**. Moreover any two \(C^r\) wall continuations of a common open patch must then coincide, by the analytic identity theorem. A section with \(D\le4\) already tests this at the original wall regularity. When \(M\ne0\) the two integer inequalities give a finite list of candidate ratios from §5; in particular a ratio larger than \(D/2\) cannot branch. The order \(D\) belongs to the actual reduced measured carrier and the chosen section. It may differ between sections. A single section satisfying the test is enough.

The disconnected choice of root can be treated even without first proving analyticity: two selected Puiseux roots on the same side with graph difference \(o(|x|^r)\) have order of contact \(>r\); their squared difference gives \(D>2r\). This version proves uniqueness of the \(C^r\) continuation directly.

At a simultaneous zero of both gradients, a single analytic section no longer generates the wall by a flow. For instance the real analytic scalar hypersurface
\[
       z^2=(x^2+y^2)^2+x^8
\]
contains the \(C^5\) nonanalytic graph of the positive square root at the origin. With \(\rho^2=x^2+y^2\), its leading part is \(\rho^2\), followed by \(x^8/(2\rho^2)\), a homogeneous term of degree six that is not a polynomial. Higher terms have degree at least ten with smooth bounded angular factors, which gives \(C^5\) regularity. The squared-root discriminant has order four and the restriction to every line through the origin has an analytic square root with leading order two. It shows why the nonzero transport direction is essential for the single-section test. This is an analytic carrier example rather than an asserted scattering field.

**Experiment outcome.** The discriminant leaves a finite, data-dependent list of first possible branching orders even when the ratio test is inconclusive. It gives an explicit mark for verifying a unique wall continuation at a rank-one point. At joint critical points, linewise regularity alone gives insufficient information in two transverse variables.

## 7. A joint critical curve cannot support a seam of departure

Suppose \(\gamma\) is a regular real analytic arc in the continued fluid, contained in a \(C^2\) hard wall, with \(\nabla U=0\) on the arc. Then \(U|_\gamma=c\) is constant. Choose a real quadrature \(v=\Re(\alpha U)\) which vanishes on the arc. Its gradient vanishes there too, and \(v\) is a nonzero solution of the homogeneous Helmholtz equation, by the traveling incident wave. On every subarc where the first nonzero normal Taylor order of \(v\) is constant, the following holds:

**The wall is analytic and its tangent plane at one point of the arc determines its complete local germ.** In particular two hard wall patches cannot depart across such a joint critical arc. This also applies whenever just one fixed real quadrature vanishes together with its gradient along an analytic wall arc, even if the other gradient is nonzero. The test uses the full Helmholtz equation in the two variables transverse to the seam.

Take analytic arclength \(s\) and a normal orthonormal frame parallel in the normal bundle along \(\gamma\). Such a frame is obtained from the analytic linear ODE \(E_j'=-(\gamma''\cdot E_j)\gamma'\). In \((s,y_1,y_2)\mapsto\gamma(s)+y_1E_1(s)+y_2E_2(s)\) the metric is \(\operatorname{diag}((1-\kappa_1y_1-\kappa_2y_2)^2,1,1)\). The first possibly nonzero normal Taylor term of \(v\) has degree \(m\ge2\). At its degree \(m-2\) the Helmholtz equation contains only the flat normal Laplacian of this term: curvature first derivatives lower degree by one and tangential derivatives preserve normal degree. Thus with \(y=\rho(\cos\theta,\sin\theta)\),
\[
 v(s,y)=\rho^m p(s,\theta)+O(\rho^{m+1}),\qquad
 p=A(s)\cos(m\theta)+B(s)\sin(m\theta).
\]
All remainders are analytic in signed \(\rho,s,\theta\), and \(A^2+B^2>0\) on a short ordinary subarc. The first coefficient degree not identically zero exists by analyticity. Its two coefficients can vanish simultaneously only at isolated points on the regular analytic arc.

Write the transverse tangent line of the wall at \(\gamma(s)\) at angle \(\theta_0(s)\) modulo \(\pi\). Evaluating \(\nabla v\cdot\nu=0\) on the wall at transverse radius tending to zero, dividing by \(\rho^{m-1}\), gives \(p_\theta(s,\theta_0(s))=0\). In this limit the normal is the transverse angular direction, and the tangential derivative along the arc is of order at least \(m\). All \(m\) unoriented possible lines are simple because \(p_{\theta\theta}=-m^2 p\) and \(p\ne0\) at its extrema. The wall's continuously varying tangent selects an analytic \(\theta_0(s)\) locally.

Use a signed radius and restrict \(\theta\) to a short interval about \(\theta_0(s)\). Both sides of the lifted wall approach this same angular graph, with \(\eta=\theta-\theta_0(s)=O(|\rho|)\) by \(C^2\) regularity. In gradient flow time rescaled by division of the vector field by \(\rho^{m-2}\), the three motion equations become
\[
 \dot s=O(\rho^2),\qquad
 \dot\rho=\rho\{m p+O(\rho)\},\qquad
 \dot\theta=p_\theta+O(\rho).
\]
They are analytic at \(\rho=0\). Along the approached graph \(p\ne0\), so \(\rho\) is a valid independent variable on each nonzero side. The exact equations have the form
\[
 \frac{ds}{d\rho}=\rho A_1(s,\rho,\eta),\qquad
 \rho\frac{d\eta}{d\rho}=-m\eta+B_1(s,\rho,\eta),\qquad
 B_1=O(|\rho|+|\eta|^2)
\]
with analytic \(A_1,B_1\). The coefficient \(-m\) follows by differentiating \(p_\theta/(m p)\) at an extremum. The correction from differentiating \(\theta_0(s)\) is of order \(\rho^2\) in the second equation.

For each limiting longitudinal position \(a\), the unique small bounded trajectory reaching \((a,0,0)\) is analytic jointly in \(a,\rho\). To see this directly, solve the integral equations
\[
\begin{split}
 s(a,\rho)&=a+\rho^2\int_0^1 t\,A_1(s(a,t\rho),t\rho,\eta(a,t\rho))\,dt,\\
 \eta(a,\rho)&=\int_0^1t^{m-1}B_1(s(a,t\rho),t\rho,\eta(a,t\rho))\,dt .
\end{split}
\]
On a smaller complex \(a\)-disk and \(|\rho|\le h\), iterate on holomorphic functions with \(|s-a|\le C h^2,\ |\eta|\le C h\). Uniform analytic bounds give invariance for fixed sufficiently large \(C\) and small \(h\). The first right-hand side has Lipschitz constant \(O(h^2)\) in the two functions. The second has constant \(O(h)\), since \(B_1(s,0,\eta)=O(\eta^2)\) uniformly and analytically in \(s\). Contraction proves existence and uniqueness. The same contraction works for continuous real solutions restricted to either single real interval. More generally two solutions with small \(\eta\) and \(|\rho|\) obey the same strict contraction difference bound, independent of the chosen \(C\).

Each nonzero-side lifted wall trajectory extends down to \(\rho=0\) after shrinking the original interval. It cannot exit the angular chart there because the wall has \(|\eta|\le C|\rho|\), and \(|ds/d\rho|\le C|\rho|\) keeps the limiting \(a\) in the chart. The bounded solution necessarily satisfies the displayed integrals by integrating the equations after multiplication of the second by \(\rho^{m-1}\), with the vanishing integration constant. It is therefore the restriction of the same analytic function on both signed sides. The parametrization by \((a,\rho)\) after blowing down is an analytic immersion through \(\rho=0\), since the derivative in \(a\) there is the longitudinal tangent and the derivative in \(\rho\) is a transverse unit vector. The wall is locally its full image, by the local graph property. This proves the claim without any assumption on the Frobenius scalar.

The joint critical locus of a physical free field has real dimension at most one. An analytic two-dimensional stratum of it would carry \(U=c\) and \(\nabla U=0\); selecting a real phase annihilating \(c\) would give zero Cauchy data on an open analytic hypersurface, making that phase identically zero. The physical plane wave excludes this. A smooth one-dimensional stratum along which a wall switches must therefore obey the preceding transverse harmonic argument at its ordinary points. Isolated joint critical points or order-jump points cannot by themselves form the boundary between two distinct open patches on a surface. This observation excludes a shared-patch switch supported entirely in the joint critical locus: in a small free chart stratify the analytic locus; if a point of a regular critical arc is an ordinary point of a separating boundary, a subarc lies in both walls. More explicitly, the two wall graphs are locally subanalytic, because they select roots among finitely many connected cells of a common transverse Weierstrass polynomial for the physical carrier. Their coincidence and the boundary of their common open patch are therefore subanalytic. A local separating set has a one-dimensional stratum if it has empty interior. Its ordinary subarc is contained in a regular analytic arc of the joint critical locus and in both walls. The preceding uniqueness gives equality across that subarc, a contradiction. [Local wall graph selection](mixed-controlled-maximal-wall-audit.md)

**Experiment outcome.** A fixed zero quadrature turns the transverse dynamics at a critical line into a saddle with nonzero characteristic rates of opposite signs. It rules out hidden nonanalytic departures supported exclusively on joint critical points, including a critical closed curve. At rank one the same conclusion holds if the wall's seam trace lies in a fixed real line through zero. A nonconstant traveling complex trace on a rank-one seam does not automatically supply this zero quadrature.

## 8. Higher transverse orders at rank one

At any free rank-one point rotate the two quadratures to \(u,b\) with \(\nabla u\ne0\). Use the analytic surface \(S=\{u=u(p)\}\) as the transverse section. On \(S\) set \(f=b|_S-b(p)\). Its intrinsic gradient \(V=\nabla_S f\) is exactly the projection of \(\nabla b\) perpendicular to \(\nabla u\). If a hard wall is present, both those gradients are tangent to it, and \(V\) is tangent to the wall's section curve. If \(h\) vanishes identically on this \(S\), in coordinates \((u-u(p),x,z)\) divide out the largest power of \(u-u(p)\) before restricting. The wall is transverse to \(S\) and hence the quotient still vanishes on it by continuity. Its planar restriction gives a nontrivial analytic carrier as in §5.

Take orthonormal analytic coordinates on \(S\) at \(p\), and write the first nonzero Taylor term of \(f\), of degree \(m\ge2\), as \(\rho^m p_m(\theta)\). Such a term exists unless \(b\) is constant on this particular \(u\)-level. Any transverse wall tangent direction \(t=(\cos\theta_0,\sin\theta_0)\) must satisfy \(p_m'(\theta_0)=0\), by projecting the leading gradient onto the perpendicular to the tangent. If \(p_m(\theta_0)\ne0\), define the measured ratio
\[
         \beta_m=1+\frac{p_m''(\theta_0)}{m p_m(\theta_0)}.
\]
Then all conclusions of §§5–6 on the **possible first nonanalytic graph exponent** hold with \(\beta_m\) in place of \(\lambda_n/\lambda_t\). Thus nonanalyticity requires a constant rational allowable exponent \(>r\) on any orbit segment of constant transverse order to which the calculation applies. In particular directions at which \(|p_m|\) has a nonzero local maximum cannot support a switch. The test is meaningful for \(m>2\), when the entire transverse Hessian vanishes. When \(p_m\) has only simple angular zeros, every possible tangent direction can be tested with this formula.

To verify it rotate the transverse coordinates \((x,z)\) along the tangent and its perpendicular, and write the components of \(V\) as \(P,Q\). The analytic metric corrections start one order beyond the leading gradient. Thus
\[
 P(x,g(x))=m p_m(\theta_0)x^{m-1}+O(x^m),\qquad
 Q_z(x,g(x))=(m p_m(\theta_0)+p_m''(\theta_0))x^{m-2}+O(x^{m-1})
\]
on any \(C^2\) wall graph \(g=O(x^2)\). In the graph equation \(P(x,g)g'=Q(x,g)\), the first fractional term \(c x^{a}\), \(a>r\), gives by comparison at order \(a+m-2\)
\[
 a\,m p_m(\theta_0)c=(m p_m(\theta_0)+p_m''(\theta_0))c .
\]
Indeed the contribution of \(P_z\) multiplied by the derivative of the lower graph has an extra factor \(O(x)\). Higher Puiseux terms enter only at larger order. Comparing two analytic half-germs gives the same equality at their first differing integer order. The argument for negative \(x\) uses the reversed line; \(\beta_m\) is the same at antipodes. The local nonanalyticity of the wall is preserved along the analytic transverse flow of \(\nabla u\), so on any such arc the continuously varying ratio must be constant. A physical field cannot have \(b\) constant on every nearby complete \(u\)-level, since that would give rank at most one on a full open subset. A single exceptional constant level or a tangent direction at a repeated angular zero may require a different section or further blowups.

**Experiment outcome.** The first nonzero jet of the quadrature restricted to a measured level surface supplies a finite directional list even where the ordinary transverse Hessian gives no mark. Higher directional order resolves all tangent lines when this binary form has only simple roots. Actual nonanalyticity after a positive minimum of \(|p_m|\) still requires the rationality, size and discriminant conditions. No argument here eliminates every positive-minimum or repeated-root case.

## 9. A global quadrature test for completing one exposed patch

Let \(\Gamma_1,\Gamma_2\) be two compact connected \(C^2\) physical hard wall components in one free continuation region, and suppose they coincide on a nonempty open patch. For example they can be components of two enclosing rivals lying strictly in the reference exterior, exposed to the native reference field throughout. Denote the set where they coincide as surface germs by \(O\subset\Gamma_1\). If \(O\ne\Gamma_1\), its relative frontier \(F\) is nonempty, compact and contained in both walls. Every point of \(F\) is nonanalytic for at least one of the walls. Indeed if both were analytic there, their local graphs would agree by analytic continuation of the approaching open patch. Both gradients and every fixed real quadrature gradient preserve both walls by their local analytic flows, and hence preserve \(O\) and \(F\).

On each free wall its nonanalytic locus is locally subanalytic. For a direct justification, choose transverse Weierstrass graph coordinates for its nonzero physical carrier. The wall gives a continuous root selection of a bounded restricted analytic polynomial, globally subanalytic on a smaller box by its finitely many connected cells of ordered roots. By Tamm's theorem its analytic points are exactly the points where it has a fixed finite number of continuous derivatives locally; this is a definable condition on the subanalytic root selection. Its nonanalytic locus intersected with the joint critical set is locally zero-dimensional: a one-dimensional subanalytic intersection would contain a regular analytic arc of joint critical points lying in the wall and consisting wholly of its nonanalytic points, contrary to §7 at an ordinary point. It follows that on the compact walls only finitely many frontier points can be joint critical. [Root selection in local wall charts](mixed-controlled-maximal-wall-audit.md) · [Van den Dries and Miller, Extending Tamm's theorem](https://www.numdam.org/articles/10.5802/aif.1438/)

Fix a real quadrature \(u\) of the known complex field. Suppose the measured region containing the two walls satisfies the following conditions:

1. No admissible rank-one nonanalytic point in that region is stationary for \(u\). It suffices that every rank-one point with \(\nabla u=0\) is ruled out by the transverse polynomial, discriminant, or orbit criteria above for every admissible wall tangent.
2. The joint critical points in the region are absent or \(u\) has the same value at all of them.

Then \(\Gamma_1=\Gamma_2\). To prove this, a maximum or minimum of \(u|_F\) must have \(\nabla u=0\); otherwise the preserving orbit changes \(u\) strictly at rate \(|\nabla u|^2\). Rank two never occurs at a nonanalytic point. By (1) both extrema must be joint critical. If there is none this already gives a contradiction. Otherwise (2) forces \(u\) to be constant on all of \(F\). The same flow identity now forces \(\nabla u=0\) everywhere there. Hence \(F\) consists solely of finitely many joint critical points. The complement of a finite set in the connected surface \(\Gamma_1\) is connected. Since \(O\) is a nonempty open and closed subset relative to that complement, it fills the complement. The other closed embedded surface then contains \(\Gamma_1\); equality follows from the local manifold charts and connectedness. This also makes \(F\) empty. Extra disconnected components require their own marks.

More generally, if the joint critical values of \(u\) are spread out, the same reasoning confines \(u(F)\) to the closed interval between their extreme values under (1); independent choices of the quadrature give additional strips in the complex \(U\)-plane. Conversely, if a switch frontier has no joint critical points then every real projection must have both a maximum and a minimum at a rank-one resonant point. Thus the collection of real quadrature directions stationary at the measured possible resonant points must cover the whole projective circle. Missing a single direction suffices for equality whenever the joint critical projections agree.

**Experiment outcome.** Compactness converts the local tests into a deterministic completion rule even when the field has joint critical points. It proves full equality from one shared surface patch and gives an explicit residual obstruction in terms of measured quadrature phases. The requirement of an initial common patch remains essential to this argument.
