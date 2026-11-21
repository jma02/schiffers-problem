# A three-dimensional sound-hard ball at every frequency

**Theorem.** At any positive wavenumber, the complex far field of one prescribed incident plane wave identifies a three-dimensional sound-hard ball against every bounded admissible \(C^2\) sound-hard competitor with connected exterior, including disconnected competitors.

Scale to \(k=1\), center the true ball at the origin, remove the resulting constant incident phase, and let \(a>0\) be its scaled radius. Write \(s=x\cdot d,\ r=|x|,\ b=s/r,\ t=1/r\). The meridian total field is
\[
 U=e^{is}+t e^{ir} A(t,b).
\]
The function \(A\) is entire in both arguments. Its logarithmic positive part and those of its fixed-order partial derivatives are bounded by \(C(1+|t|)(1+|b|)\). In fact the spherical Hankel polynomials and the fixed-radius Neumann ratios bound the order-\(l\) angular summand by \(C^{l+1}[(1+|t|)(1+|b|)]^l/l!\) after absorbing polynomial factors. Differentiation follows by Cauchy's estimates on fixed-size circles. Put \(F(b)=A(0,b)\), so \(\Im F(1)>0\) by the strict optical theorem in this far-field normalization. [Sphere estimates and forward identity](hard-sphere-algebraic.md)

## Experiment 1. A closed complex hard meridian has no infinite radius at finite direction

The continued field is analytic on punctured real space. Rellich and unique continuation identify it with any rival's physical field throughout its connected exterior minus the center. The [zonal-column symmetry theorem](zonal-data.md) makes any equal-data rival invariant under rotations about the incident axis. Its off-axis meridian arcs are consequently \(C^2\), and on them the meridional gradients of \(U\) and of its conjugate reflection are tangent. Consider an open patch where \(r\ne a\). A fixed radius there is impossible by the high-angular-order shell energy identity detailed in Experiment 4 below; a fixed direction \(b\) is impossible by the [algebraic hard-meridian theorem](hard-sphere-algebraic.md). These algebraic exclusions only require the local equations and the exact sphere partial waves, independently of this argument.

In the following superscript \(\#\) means conjugation of coefficients, or \(f^\#(t,b)=\overline{f(\bar t,\bar b)}\). Define
\[
c=(i-t)A-t^2A_t-btA_b,\quad d=A_b,\quad E=e^{i(s-r)},\quad B=iE+t^2d.
\]
The letter \(d\) in these formulas denotes the scalar angular derivative, distinguished from the fixed incident direction used in \(s\). Then \(U_r=e^{ir}tc,\ U_s=e^{ir}B\), with the other one of \(r,s\) held fixed. Define a polynomial in a formal exponential argument \(E\) by
\[
P(t,b,E)=-ic-ic^\#E^2+t^2(cd^\#-dc^\#)E.
\]
When evaluated at the actual exponential it equals \(E(U_rU_s^\#-U_sU_r^\#)/t\), and hence vanishes on the hard arc. Its meridional directional derivative along \(\nabla U\) vanishes there. As computed in [the resultant calculation](ball-meridian-audit.md), this yields a second polynomial \(Q(t,b,E)\) with entire coefficients. Explicitly put
\[
\mathscr D_r=-t^2\partial_t-bt\partial_b-iE\partial_E,\qquad
\mathscr D_s=t\partial_b+iE\partial_E,
\]
and take \(Q=(tc+bB)\mathscr D_rP+(btc+B)\mathscr D_sP\). Their entire resultant in \(E\) is nontrivial. At \(t=0\) the two polynomials become \(F-F^\#E^2\) and \((b-1)E^2\partial_E(F-F^\#E^2)\). They have full degrees two and three and no common projective root for \(b\ne1\) with \(F F^\#\ne0\).

The physical meridian patch therefore lies in a nontrivial entire curve. Choose a subarc in the regular locus of its reduced zero set (the singular set of a reduced complex curve is locally discrete) and let \(C\) be its global irreducible component. It is closed analytic in \(\mathbb C^2_{t,b}\). Both gradient tangencies extend on its normalized surface wherever \(t\ne0\). For precision the normal relation is the vanishing of the determinant of the tangent of the curve and the meridional gradient of the corresponding field, a holomorphic one-form on the normalized curve. On the original real arc it follows from the Neumann data. Zeros of derivatives of a meridian coordinate and singular crossing points cause no problem for extension of a one-form. The punctured normalization obtained by deleting discrete sets is connected. The factors \(c,c^\#\) are not identically zero on \(C\): otherwise \(U_r=0\) on the real arc and, unless \(U_s\) also vanishes identically, the hard meridian is locally a straight line parallel to the incident direction, excluded by the same algebraic theorem. Vanishing of both gradients would give constant trace on an arc, hence a fixed-phase contradiction by Neumann Cauchy uniqueness and the traveling incident wave.

We claim \(C\) contains no point \((0,b_0)\). If it did, choose a local normalized branch through that point. The nonzero quadratic \(P\) makes the actual exponential \(E=e^{i(b-1)/t}\) at most polynomially large in the inverse local parameter, since the nonidentically-zero leading coefficient has at most a finite-order zero and the other coefficients are bounded. Accordingly \((b-1)/t\) cannot have a pole there: the exponential of a meromorphic pole grows faster than every polynomial on some ray. Thus \(b_0=1\) and \(s=r+C_0+o(1)\) in the local Puiseux parameter. Also \(ds/dr=1+o(1/r)\) and \(b=1+C_0/r+o(1/r)\). Along this place select \(r\to+\infty\) on a local real-radius lift, allowing the direction to be complex. If \(C_0\ne0\), the continued conormal identity
\[
 (b-ds/dr)U_r+(1-b\,ds/dr)U_s=0
\]
is impossible: its coefficients are \(C_0/r+o(1/r)\) and \(-C_0/r+o(1/r)\), while \(U_r=O(1/r)\) and \(|U_s|\) tends to a positive constant. The conormal identity follows from \(\nabla r\cdot\nabla s=b\), hence continues as a meromorphic identity on the branch. If \(C_0=0\), the equation \(P=0\) itself, evaluated as \(t\to0\) and \(E\to1\), gives \(F(1)=F^\#(1)\), contradicting the strict forward optical theorem. This proves the claim. It also gives a uniform bound \(|r|\le M_L\) on the entire component above each compact direction disk \(|b|\le L\): otherwise its closedness would produce a point with \(t=0\) there.

**What worked.** Keeping both hard boundary conditions when continuing the meridian eliminates every finite-direction place with infinite radius. **Obstacle in the original coordinate.** At large complex \(b\) the two extreme coefficients of the quadratic may be tiny, so it gives no direct uniform bound on its exponential root.

## Experiment 2. Project instead to the incident/outgoing phase difference

Use \(\zeta=s-r=(b-1)/t\) as the projection coordinate. The change between \((t,b)\) and \((t,\zeta)\) is biholomorphic for \(t\ne0\). Let \(Z\) denote the image of \(C\). It is irreducible and closed analytic even in \(\mathbb C^2_{t,\zeta}\), since any finite limit with \(t\to0\) would have \(b=1+t\zeta\to1\), just excluded. If \(\zeta\) were constant, the original meridian would satisfy the algebraic equation \(s-r=\mathrm{constant}\), excluded by the cited algebraic theorem. Thus projection is nonconstant.

With \(b=1+t\zeta,\ E=e^{i\zeta}\) set \(P_*(t,\zeta)=P(t,b,E)\). An entire expression vanishing on \(Z\) is
\[
D=-t(tc+bB)\partial_tP_*+\zeta(tc-B)\partial_\zeta P_* .
\]
Indeed this is \(t^{-1}e^{-ir}\nabla U\cdot\nabla P_*\) on the original arc, because \(\nabla t=-t^2\nabla r\) and \(\nabla\zeta=\nabla s-\nabla r\). It continues over the component. Put \(P_0(\zeta)=P_*(0,\zeta)=F(1)-F^\#(1)e^{2i\zeta}\). Then \(D(0,\zeta)=-i\zeta e^{i\zeta}P'_0(\zeta)\) is a nonzero constant times \(\zeta e^{3i\zeta}\). Take \(\alpha=1/P_0(0)\), well-defined by the strict forward optical theorem, and
\[
\beta(\zeta)=\frac{1-\alpha P_0(\zeta)}{D(0,\zeta)} .
\]
The only possible finite singularity at zero is removable. This entire function has \(\log^+|\beta|\le C(1+|\zeta|)\), by the explicit numerator and denominator. Consequently
\[
G=\alpha P_*+\beta D,\qquad
G|_Z=0,\qquad G(0,\zeta)=1,\qquad
\log^+|G(t,\zeta)|\le C(1+|t|)^2(1+|\zeta|).
\tag{1}
\]
The bound follows from the growth of \(A\), its derivatives, \(|b|\le1+|t\zeta|\), and the two exponentials.

Uniformly over all points of \(Z\) at large \(|\zeta|\),
\[
|r|=o(|\zeta|).
\tag{2}
\]
In fact \(|r|\ge\delta |\zeta|\) would imply \(|b|\le 1+1/\delta\), where Experiment 1 gives a uniform bound on \(|r|\). This argument applies even if there are infinitely many points of a projection fiber.

**What worked.** The new variables turn the exponential into a known function of the projection variable. The strictly nonreal forward amplitude supplies an entire equation normalized on the full line \(t=0\).

## Experiment 3. Large roots are impossible above the imaginary phase axis

On the normalization of \(Z\), tangency of the gradient of either continued field gives the differential identity
\[
\zeta(B_\pm-tc_\pm)\,dr+r(tc_\pm+bB_\pm)\,d\zeta=0,
\tag{3}
\]
where \(c_+=c,d_+=d\), \(c_-=c^\#,d_-=d^\#\), and \(B_\pm=\pm i e^{\pm i\zeta}+t^2 d_\pm\). This follows by expressing the components of the meridional gradient in the two coordinates \(r,\zeta\): up to the common factor \(e^{\pm ir}\) they are \(tc_\pm+b B_\pm\) and \(t\zeta(tc_\pm-B_\pm)\). When the denominator in (3) is nonzero, it gives the exact slope formula
\[
\frac{dr}{d\zeta}=-1-\frac r\zeta
 -\frac{(1+b)c_\pm}{\zeta(B_\pm-tc_\pm)} .
\tag{4}
\]
Equivalently \((r\zeta+\zeta^2/2)'=-(1+b)c_\pm/(B_\pm-tc_\pm)\).

Use the cone \(|\Im\zeta|\ge |\zeta|/2\), and choose the sign with \(|e^{\pm i\zeta}|=e^{|\Im\zeta|}\). For \(|r|\ge R\ge1\), \(\log^+(|c_\pm|+|d_\pm|)\le C_1(1+|\zeta|/R)\) with a fixed \(C_1\), using \(|t|\le1\) and \(|b|\le1+|\zeta|/R\). Choose \(R\) so large that \(C_1/R<1/8\). For sufficiently large \(|\zeta|\) in the cone, \(|B_\pm-tc_\pm|\ge e^{|\Im\zeta|}/2\). The last term of (4) is exponentially small uniformly there. By (2) one obtains
\[
\left|\frac{dr}{d\zeta}+1\right|<1/4
\tag{5}
\]
on \(Z\) for \(|r|\ge R\) and large \(|\zeta|\) in the cone. This is a slope estimate on every local branch. Indeed in this region the right-hand side of (4) is holomorphic in \((r,\zeta)\), with \(r\ne0\). A local holomorphic ODE flow box at any point turns (3) into constancy of a first integral along its normalized branches. Each branch thus coincides locally with the unique solution graph through that point, also at any apparent singular or ramified projection point.

Suppose some point over \(\zeta_0=iY\) for arbitrarily large \(|Y|\) had \(|r_0|\ge2R\). Write \(v=r_0/|r_0|\). Follow the base line \(\zeta=\zeta_0-u v\), \(0\le u\le |Y|/4\), contained in that cone with \(|\zeta|\ge3|Y|/4\) and with the same sign choice throughout. By (5), \(d\Re(\bar v r)/du\ge3/4\), so \(|r|\) never falls below \(2R\). Moreover \(|dr/du|\le5/4\). The branch continues over the entire segment: if it stopped earlier, bounded slope would give a finite limit with \(|r|\ge2R\), the point would remain on \(Z\) by closedness, and its nonvanishing denominator would give local ODE extension. The uniqueness of the local solution graph keeps the continuation on \(Z\). At the endpoint \(|r|\ge 3|Y|/16\) while \(|\zeta|\le5|Y|/4\), contradicting (2) for large \(|Y|\). We have proved
\[
\sup\{|r|:(1/r,iY)\in Z,\ Y\in\mathbb R\}<\infty.
\tag{6}
\]
For bounded \(Y\), (1) uniformly excludes \(t=0\) near the compact base interval, completing this bound.

**What worked.** On the imaginary phase axis one of the two incident exponentials dominates every scattering coefficient at large radius. Tangency then forces a slope near \(-1\) throughout a cone. A root cannot maintain this slope and the sublinear growth (2) over a macroscopic segment. **Limit of this estimate.** No pointwise control on the real phase axis is needed for the final argument.

## Experiment 4. Polynomial traces freeze the radius

For each \(\zeta\) let \(t_j\) denote the projection fiber of \(Z\) with positive analytic intersection multiplicities and put \(r_j=1/t_j\). By (1), one-variable Jensen on \(|t|\le2T\) bounds the counting function by
\[
\#\{|t_j|\le T\}\le C(1+T)^2(1+|\zeta|),\quad T\ge1.
\tag{7}
\]
The multiplicities for the reduced component are at most those for \(G\). By dyadic summation the tails \(\sum_{|t_j|\ge T}|r_j|^p\le C_p(1+|\zeta|)T^{2-p}\) for \(p>2\). The finite roots on any root-free truncation circle vary locally as analytic cycles. Thus the complete sums \(S_p(\zeta)=\sum_jr_j^p\) are continuous. They are entire for integers \(p\ge5\), as follows from the [closed-current proof for the soft sphere](sphere-trace-audit.md) with the growth orders in (1). More explicitly, the zero divisor of \(G\) in the Euclidean ball of radius \(L\) in \(\mathbb C^2\) has area \(O(L^5)\), by the real-four-dimensional radial Jensen inequality for \(\log|G|\), its bound \(O(L^3)\), the normalization \(G(0,0)=1\), and the Poincaré–Lelong formula. The reduced component area is no greater. For a compactly supported smooth \(\psi(\zeta)\), integrate \(t^{-p}d(\psi\,d\zeta)\) on \(Z\) with a smooth cutoff at \(|t|\le2T\) equal to one on \(|t|\le T\). The area formula and uniform tails give its limit as the distributional test of \(S_p\). By Stokes on the closed complex integration current only the cutoff derivative contributes; the pulled-back holomorphic two-form \(d(t^{-p})\wedge d\zeta\) vanishes. The cutoff error is \(O(T^{4-p})\to0\) for \(p\ge5\). The locally absent set \(t=0\) introduces no boundary terms. This proves \(\bar\partial S_p=0\).

All \(S_p\), \(p\ge5\), are polynomials: (2) gives \(|r_j|\le C(1+|\zeta|)\) globally, so (7) and the tails bound \(|S_p|\le C_p(1+|\zeta|)^{p+1}\). Along the imaginary phase axis (6) and (7) improve this to \(|S_p(iY)|\le C'_p(1+|Y|)\). A polynomial with that bound on an unbounded straight ray has degree at most one. Thus they are all affine.

For each \(\zeta\) form the meromorphic function
\[
K_\zeta(z)=\sum_j\frac{r_j^5}{1-zr_j}.
\]
It converges normally away from its discrete poles, by \(\sum|r_j|^5<\infty\) and \(r_j\to0\) on any infinite fiber. A nonzero fiber value \(r\) of multiplicity \(M\) gives residue \(-Mr^4\ne0\) at \(z=1/r\). The Taylor coefficients at zero are the affine \(S_{5+l}\), so \(K_\zeta=(1-\zeta)K_0+\zeta K_1\) near zero and hence meromorphically everywhere. Every pole lies in the fixed countable union of poles of \(K_0,K_1\). Thus the continuous function \(t\) on the connected irreducible curve \(Z\) has countable image and is constant.

The physical subarc therefore has constant positive radius, with direction varying. The true field has zero radial derivative on that subarc and hence, by analyticity in direction, on the entire sphere of this radius. If the radius differed from \(a\), every spherical radial mode would satisfy zero endpoint derivatives on the interval between the radii. Integrating the radial ODE against its conjugate gives
\[
\int \left(r^2|R_l'|^2+[l(l+1)-r^2]|R_l|^2\right)\,dr=0 .
\]
For \(l(l+1)\) larger than the square of either endpoint this forces the mode identically zero, contradicting the plane wave's nonzero regular coefficient and the regular/outgoing Wronskian. Therefore the radius is \(a\). If any rival wall point off the incident axis had \(r\ne a\), the argument could be run on an open patch with this strict inequality to reach a contradiction. Off-axis points are dense in any \(C^2\) boundary surface, so \(\partial K\subset S_a\). A nonempty compact smooth boundary component contained in \(S_a\) is open and closed in that sphere, hence equals it. Boundedness and one-sided regularity give \(K=B_a\). An empty obstacle is excluded by the nonzero sphere far field.

**What worked.** Polynomial growth of all sufficiently high reciprocal-root moments and their linear growth along just one ray suffice to identify every possible pole with a fixed countable set. This gives one-wave uniqueness for the true ball at arbitrary size. **Scope.** The proof uses the exact single-valued exponential form of the three-dimensional outgoing spherical modes and the strictly nonreal forward scattering amplitude.

## Experiment 5. The forward-phase criterion in higher odd dimensions

For odd \(n=2q+1\ge3\), write the outgoing part as \(e^{ir}t^q A(t,b)\). The same global logarithmic growth bound for \(A\) follows from the finite spherical Hankel polynomial of degree \(l+q-1\), the Gegenbauer coefficients, and the fixed-radius Neumann ratios. Polynomial factors in the angular index are absorbed by increasing the exponential constant. In the formulas above replace \(tc\) by \(t^q c\) with \(c=(i-qt)A-t^2A_t-bt A_b\), and \(t^2d\) by \(t^{q+1}d\). Normalize the meridional Jacobian using \(E/t^q\), so its limiting quadratic remains \(F-F^\#E^2\). Both formal resultants and the normalization on the phase plane are unchanged at \(t=0\). The meridian metric on any Euclidean two-plane is independent of ambient dimension. In (4), the last numerator acquires the factor \(t^{q-1}\), and the denominator becomes \(\zeta(B_\pm-t^q c_\pm)\), so the same large-radius trajectory bound holds. The final shell energy argument uses the spherical angular eigenvalue \(l(l+n-2)\).

Thus the one-wave sound-hard ball theorem holds in every odd dimension and at every size for which \(\Im F(1)\ne0\) in the normalization \(W\sim e^{ir}r^{-q}F\). For \(n\equiv3\pmod4\) the strict forward partial-wave identity ensures this at every positive frequency. For \(n\equiv1\pmod4\) the frequencies failing this criterion form a discrete set for a fixed radius. The phase and discreteness proofs use the regular Neumann coefficients and are given in the [odd-dimensional sphere expansion](hard-sphere-algebraic.md).

**What worked.** The meridional differential equation still has a dominant incident exponential on the imaginary phase ray. **Limit.** A real forward coefficient makes \(P_0(0)=0\), preventing the normalization used in this proof. The argument does not cover even spatial dimensions.
