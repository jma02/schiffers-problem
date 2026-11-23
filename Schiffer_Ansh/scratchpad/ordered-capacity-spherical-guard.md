# One-angle ordering through \(kR=1/5\) using an exact spherical exterior condition

In three dimensions, let \(K\subset D\subset\overline B_R(c)\) be arbitrary sound-soft \(C^2\) solids with connected exteriors. They can touch and can have any finite number of components. Use the outgoing convention \(U_J=e^{ikd\cdot x}+e^{ikr}F_J(\omega,d)/r+O(r^{-2})\), \(\operatorname{cap} B_R=4\pi R\). For each single prescribed incident direction \(d\) and each single receiver \(\omega\),
\[
 -4\pi\Re\{e^{-ik(d-\omega)\cdot c}[F_D(\omega,d)-F_K(\omega,d)]\}
 \ \ge\ .00030\,\{\operatorname{cap}D-\operatorname{cap}K\},
 \qquad 0<kR\le 1/5 .
\]
The coefficient is coarsened to display a uniform positive constant at the endpoint. The earlier [small-size estimate](one-angle-ordered-capacity-gap.md) has a coefficient approaching one at zero, and the [quadratic estimate](nested-capacity-relative-lower.md) controls the leading signed relative error.

## 1. Audit of the original inequality

The earlier trial \(I-G_k*(I\mu)\) has boundary error at most \(2k\,\operatorname{cap}(J)/(4\pi)\); the bound uses \(|\,|x-y|+d\cdot(y-x)|\le2|x-y|\), uniformly on the wavefront and its complement. The screened lift and boundary contraction give precisely the stated \((p+b)/(1-3kR)\) correction. The root of the two-disk-product minimization switches at radius \(1/2\) as stated. Its phase and product estimates hold for the usual nonconjugated reciprocal field with incidence \(-\omega\).

The exterior Dirichlet map's domain is the smooth exterior of the larger solid, where the total-field difference has trace \(U_K\) with the sign \(4\pi(F_K-F_D)\). Each shared wall point has \(U_K=0\). Thus no uniform clearance between the solids is required. The translated field and far phase follow by applying \(x\mapsto x-c\) to the actual plane wave. The capacity factor follows from the symmetry of Newton's kernel and the equilibrium potential of \(D\) being one on all of \(K\). These checks also justify using the same concluding identity for the new construction below.

## 2. Replace the exterior radiation condition by a real positive comparison

Recenter, and scale the spatial guard radius \(S=.2001/k\) to one. Its dimensionless frequency is \(t=.2001\). Both solids lie **strictly** inside the guard even if \(kR=1/5\). Drop the subscript \(J\) for one of them. Inside the unit sphere retain \(-\Delta-t^2\), with the physical Dirichlet condition on \(J\). Outside use the Laplace equation with zero limit at infinity. Give the connected transmission field a prescribed derivative jump (inside minus outside) \(\sigma\) at the unit sphere. Denote the field by \(V[\sigma]\) and its sphere trace by \(P\sigma\).

This operator is real, self-adjoint on the sphere, positivity preserving, and satisfies \(|P\sigma|\le(P1)\|\sigma\|_\infty\). Indeed, if \(G_J^0\) is the positive Newton Green kernel in the exterior of \(J\), solve
\[
 V=G_J^0*(\sigma\delta_{S^2})+
       t^2G_J^0*(1_{B_1\setminus J}V).
\]
Here the first convolution means integration of the Green kernel in its source variable. Since \(G_J^0(x,y)\le 1/(4\pi|x-y|)\) and the unit ball's Newton potential of unit volume density has supremum \(1/2\), iteration is a convergent positive Neumann series. Symmetry follows termwise from symmetry of the Green kernel. It also shows monotonicity against the solution for the empty body. For the empty body and sphere density one, elementary radial matching of \(Aj_0(tr)\) to \(C/r\) gives \(P_\emptyset1=H=\tan t/t\). Thus \(f=P1\) has \(0\le f\le H\).

In the whole inner ball \(V[1]\ge h=1-p_J\), for \(p_J\) the Newton equilibrium potential. Indeed the first, static sphere-source term is exactly \(1-p_J\) there, because a uniform unit-sphere layer is one inside and \(1/r\) outside; subtract the exterior-potential extension of \(p_J\) to enforce zero trace and decay. All later terms are nonnegative. Both \(V[1]\) and \(h\) vanish on the physical wall so the same inequality holds for their normal derivatives into the fluid.

Let \(\Lambda_t,\Lambda_0\) be exterior Dirichlet-to-Neumann operators for outgoing Helmholtz and decaying Laplace, with the derivative directed radially outward. On the guard put
\[
 g=(\partial_r-\Lambda_t)I,\quad D=\Lambda_t-\Lambda_0,\quad
 \sigma=g+DP\sigma .
\]
Then \(V[\sigma]\) on the inside and the exterior incident-plus-outgoing solution with matching trace have equal physical normal derivatives by this very equation. Thus the inside equals the native total field. Below the source equation is solved by uniform contraction after a rank-one term is inverted. All functions may initially be taken smooth and the sphere convolution estimates extend to continuous inputs.

## 3. A sharp enough norm bound for the exterior correction

Use normalized area \(d\omega/(4\pi)\) in sphere averages, denoted by brackets, and write \(\Pi_0 v=\langle v\rangle\). On harmonic degree \(l\), \(D\) has eigenvalues \(d_0=it\),
\[
 d_l=t\,h_{l-1}^{(1)}(t)/h_l^{(1)}(t)
     =t^2/(2l-1-d_{l-1}),\quad l\ge1 .
\]
This is the spherical Hankel recurrence and the subtraction of the static eigenvalue \(-(l+1)\). Write \(D_\perp=D-it\Pi_0\). The leading multiplier \(A_l=1/(2l-1)\) for \(l\ge1,\ A_0=0\), can be implemented by the sum of the Newton spherical kernel \(1/|\omega-\eta|-1\) and a square-integrable kernel \(B\) with degree-\(l\) eigenvalue \(2/[(2l-1)(2l+1)]\) for \(l\ge1\) and zero constant. Indeed the Newton spherical operator has eigenvalues \(1/(2l+1)\). The addition theorem and telescoping yield
\[
 \|B(\omega,\cdot)\|_2^2
  =\sum_{l\ge1} \frac4{(2l-1)^2(2l+1)}
  =\frac{\pi^2}{4}-1<1.212^2 .
\]

The difference \(t^{-2}D_\perp-A\) has a kernel with \(L^2\) row norm below \(1.8t\). For \(l=1\), \(|d_1-t^2|\le t^3\). Inductively \(|d_l|\le t^2/(2l-1-t)\le t\) at \(t<.21\); for \(l\ge2\),
\[
 |d_l-t^2/(2l-1)|
 \le \frac{t^4}{(2l-1)(2l-1-t)(2l-3-t)}
 \le \frac{4.1t^4}{(2l-1)^3}.
\]
For the squared row norm sum \((2l+1)|d_l-t^2/(2l-1)|^2\). Its \(l\ge2\) part is bounded by \(4.1^2 t^8(5/3)(3^{-5}+3^{-4}/8)<.16t^8\). Including \(3t^6\) establishes the stated bound.

Let \(\ell=\langle f\rangle,\ u=\ell/H\). For \(|h|\le f\), the Newton-minus-constant kernel has absolute integral at most \(H\min(1/2,\sqrt u)\). In fact the chord length \(r=|\omega-\eta|\) has normalized density \(r\,dr/2\) on \([0,2]\), where \(|1/r-1|\le1/r\) and its mean is \(1/2\). Given \(0\le f\le H,\ \langle f\rangle=uH\), the largest integral against \(1/r\) comes from the inner cap \(0\le r\le2\sqrt u\), giving \(H\sqrt u\). This is the elementary one-threshold rearrangement of a decreasing function. Also \(\|f\|_2\le H\sqrt u\). Combining the bounds gives the **shape-dependent** directional-operator bound
\[
 \|D_\perp P\|_{\infty\to\infty}
 \le n_u=t^2H\{\min(1/2,\sqrt u)+(1.212+1.8t)\sqrt u\}.
\]

## 4. The actual native source lies in both required cones

In the zonal coordinate \(s=d\cdot\omega\), write \(g=e^{-it}(1+B)\), \(B=\sum_{l\ge1} b_l P_l(s)\). The plane expansion and the Wronskian give \(e^{-it}b_l=-i(2l+1)i^l/[t h_l^{(1)}(t)]\); in particular
\[
 b_1=\frac{3it}{1-it},\qquad
 b_2=\frac{-5t^2/3}{1-it-t^2/3}.
\]
The modulus formula for spherical Hankel functions gives \(|t h_l^{(1)}(t)|\ge(2l-1)!!/t^l\). Hence the uniform remaining tail is bounded by \(T=(7t^3/15)/(1-9t/49)\). Put \(A_1=e^{-it}b_1,\ A_2=e^{-it}b_2\). An upper bound \(G\) for \(\|g\|_\infty\) is the Euclidean norm of \((\cos t+|\Re A_1|+|\Re A_2|+T,\,\sin t+|\Im A_1|+|\Im A_2|+T)\). [DLMF squared modulus, Eq. 10.49.18](https://dlmf.nist.gov/10.49.E18)

The inverse of \(I-it\Pi_0P\) is \(L v=v+it\langle f v\rangle/(1-it\ell)\), with \(\|L\|\le q=1+v/\sqrt{1+v^2}\) for \(v=t\ell\). Thus \(\sigma=Lg+LD_\perp P\sigma\); the numerical bound below has \(q n_u<1\), giving \(\|\sigma\|\le qG/(1-qn_u)\). In the leading term
\[
 Lg=\frac{e^{-it}}{1-it\ell}
       +e^{-it}B+\frac{it e^{-it}}{1-it\ell}\langle fB\rangle.
\]
The first term has \(\Re z-|\Im z|=[(1+v)\cos t+(v-1)\sin t]/(1+v^2)\), since \(v\le\tan t\). The second costs at most
\[
 d_1=|\Re A_1|+|\Im A_1|+|\Re A_2|+|\Im A_2|+\sqrt2 T
\]
in either real projection \(\Re\pm\Im\). For the third, the variable \(s\) has constant normalized density \(1/2\) on \([-1,1]\); hence \(|\langle fs\rangle|\le\ell(1-u)\) by putting all the allowed mass at one end. For terms of degree at least two, subtract either 0 or \(H\) from \(f\), since these readings have zero mean. The resulting modulus cost of the third term is at most
\[
 d_2=\frac{|b_1|v(1-u)+(|b_2|+T)\min(v,tH-v)}{\sqrt{1+v^2}}.
\]
The residual \(LD_\perp P\sigma\) costs \(q n_u (qG)/(1-qn_u)\) in complex modulus. A 160-bit Arb evaluation on 1,024 closed subintervals of \(0\le u\le1\) proves
\[
 \frac{(1+v)\cos t+(v-1)\sin t}{1+v^2}
   -d_1-\sqrt2\left[d_2+\frac{q^2 n_uG}{1-qn_u}\right]
 > .01837 .
\]
The interval endpoints are inserted separately in increasing numerator/denominator factors, so the tabulation covers the whole real interval. This proves \(\Re\sigma\pm\Im\sigma>.0174\) for every incident plane and every admissible obstacle within the guard. [Reproducible Arb calculation](ordered-capacity-spherical-guard.py)

By positivity of the real solution operator \(V\), everywhere in the guarded fluid,
\[
 \Re U\pm\Im U\ge .0174\,V[1]\ge .0174(1-p_J),
\]
and the same estimate holds for the wall conormal with rightmost factor \(q_J^0=\partial_{\nu_J}(1-p_J)\). These are statements about physical values and their rescaled conormals, so are invariant when restoring the original length units. Apply them to the true \(D\) with reciprocal incidence \(-\omega\) and to the contained \(K\) with the one native incidence \(d\). Polarizing the two opposite projections bounds \(\Re[(\partial_\nu U_D^{-\omega})U_K^d]\) below by \((.0174)^2 q_D^0(1-p_K)\). Integrating gives the claimed ordinary capacity increment, including at touching walls where the native trace is zero.

**What worked.** A real sphere comparison transmits inequalities through arbitrarily narrow passages, while its *trace on the outer sphere* has the geometry-independent bound \(P1\le \tan(t)/t\). Extracting the exact rank-one outgoing monopole and retaining the first two known incident harmonics allow the signed receiver estimate to remain positive through \(kR=1/5\). A direct corrected equilibrium monopole on a \(2.75R\) guard reached approximately \(0.12\) before its pointwise remainder bounds ceased to prove a sign. No universal upper capacity-gap bound is used in either argument.

## 5. A physical upper limit of .22768 on the universal centered-real ordering

Take the outer true wall \(D=B_R(0)\), a backscattering receiver \(\omega=-d\), and \(kR=.22768\). At the sphere point with outward normal \(-d\), the preceding Wronskian computation gives the physical conormal
\[
 R q_d(-Rd)=\sum_{l=0}^\infty
        \frac{-i(2l+1)(-i)^l}{(kR)h_l^{(1)}(kR)} .
\]
The same portable Arb checker evaluates through \(l=16\) and bounds the remainder by \(35(kR)^{17}/[33!!(1-kR)]\) from the positive Hankel squared-modulus formula. The real part of the **complex square** lies between \(-5.1747109078\,10^{-6}\) and \(-5.1747109076\,10^{-6}\). Thus it is strictly negative on an open cap around that pole.

Preset a strictly positive analytic inward speed \(h_\lambda(y)=\exp[-\lambda|y/R+d|^2]\) on this sphere. For sufficiently large fixed \(\lambda\), its normalized cap average of \(\Re(q_d^2)\) is also strictly negative. Move the sphere inward with this speed to form \(K_\epsilon\), retaining strict convexity and strict containment for small positive \(\epsilon\). The reciprocal Hadamard formula gives
\[
 -4\pi\Re(F_D(-d,d)-F_{K_\epsilon}(-d,d))
       =\epsilon\int_{\partial D}h_\lambda\,\Re(q_d^2)\,dS+o(\epsilon)<0 .
\]
Its capacity increment is strictly positive. Therefore no positive ordering with the prescribed center-only phase can hold throughout all \(kR\le.22768\), even for centered-ball enclosures and arbitrarily close strictly convex analytic shapes. This does not assert equality of the full complex backscatter readings or failure after a different receiver-specific rephasing. [Reciprocal shape derivative and local phase tests](sphere-capacity-native-receivers.md)

## 6. The sharp universal Rayleigh coefficient is \(61/3\)

Write \(x=kR\) and \(Z=-4\pi e^{-ik(d-\omega)\cdot c}(F_D-F_K)(\omega,d)\). Uniformly for every nested pair of the stated class, including every choice of the two directions, we obtain
\[
 \Re Z\ \ge\{1-\tfrac{61}{3}x^2-O(x^4)\}\,\Delta\operatorname{cap},
 \qquad
 \Re Z\ \ge(1-32x^2)\,\Delta\operatorname{cap}\quad(0<x\le1/20).
\]
No smaller coefficient of \(x^2\) can hold uniformly. In particular the power and the leading constant both have one-receiver physical examples. These are one-sided estimates.

**A positive part of the angular response.** Put a concentric comparison guard of radius \(S>R\), scale it to one, and write \(t=kS\). Denote the zero-frequency operators by \(V_0,P_0\), the real positive transmission operator at \(t\) by \(V_t\), and set \(f=P_0 1\), \(u=\langle f\rangle\). Thus \(0\le f\le1,\ 0\le u\le1\), and \(h=V_0[1]=1-p_J\) inside the guard.
For any positive input \(\rho\) on the unit sphere,
\[
 V_t[\rho]\,(x)\ \ge\ \tfrac18\langle f\rho\rangle V_t[1]\,(x)
 \qquad(x\in B_1\setminus J).
 \tag{1}
\]
To see this, let \(\eta\) range over the unit sphere and use the exterior Poisson representation of \(G_J^0(v,\eta)\) for \(|v|=3\). Its boundary trace has an integrable Newton singularity and sphere average \(f(\eta)/(4\pi)\) by reciprocity. The exterior Poisson kernel on \(|v|=3\), relative to normalized sphere area, is at least \(\frac13(1-1/3)/(1+1/3)^2=1/8\). The representation follows also by moving \(\eta\) slightly inward and taking a limit of the integrable traces. Since \(h\le1\) on \(|v|=3\), both functions vanish on \(J\), and the Green pole is positive, maximum comparison in \(B_3\setminus J\) gives \(4\pi G_J^0(x,\eta)\ge h(x)f(\eta)/8\). Integrate in \(\eta\), then apply the positive volume resolvent of §2 to obtain (1). Taking normal derivatives into the fluid transfers (1) to the wall. At every fluid point, and also for every wall conormal, \(\mathcal T\rho=V_t[\rho]/V_t[1]\) (respectively the ratio of normal derivatives) is consequently a positive probability functional with \(\mathcal T\rho\ge\langle f\rho\rangle/8\) for \(\rho\ge0\).

**The first two physical coefficients.** Analyticity of the source \(\sigma(t)\) at the origin and uniform bounds on its Taylor remainders are justified below. The equations in §§2–4 give
\[
 \sigma(t)=1+it\,a+t^2 b+\cdots,\qquad
 a=3s-1+u,\quad
 b=-\tfrac12-\tfrac53 P_2(s)+Af-3w+u(1-u),\quad w=\langle fs\rangle .
\]
Here \(s=d\cdot\eta\) and \(A\) is the real angular multiplier of §3. In fact \(g=1+it(3s-1)+t^2[-1/2-(5/3)P_2]+O(t^3)\), \(P(t)=P_0+O(t^2)\), and \(\langle P_0a\rangle=\langle fa\rangle=3w-u+u^2\). For a nonnegative \(f\) there is a pointwise lower bound \(Af\ge-Bu\), where \(B=(1+\pi)/2\). Write \(\mathcal P_\lambda\) for the unit-ball Poisson operator of radius \(\lambda\). The harmonic multipliers give
\[
 Af=\int_0^1\frac{\mathcal P_{z^2}f-u}{z^2}\,dz .
\]
The minimum of the Poisson kernel at radius \(z^2\) is \((1-z^2)/(1+z^2)^2\). Integrating the resulting negative bound yields \(B=\int_0^1(3+z^2)/(1+z^2)^2\,dz\). The integrand defining \(Af\) stays uniformly bounded near zero by the ordinary Poisson kernel expansion. Consequently
\[
 -\mathcal T b\le C(u,w)=13/6+Bu+3w-u(1-u).
\]
Elementary spherical rearrangement gives \(|w|\le u(1-u)\). The cruder estimate \(|\mathcal T a|\le4-u\) always holds. Applying (1) to \(1+s\) and \(1-s\) also gives
\[
 -(4-u)+3(u+w)/8\ \le\ \mathcal T a
 \ \le\ 2+u-3(u-w)/8 .
\]

**Combining the two phases.** At each point of the integral use \(u,w,\mathcal T\) for one body and \(v,z,\mathcal S\) for the other. It suffices to bound \(C(u,w)+C(v,z)+|\mathcal Ta|\,|\mathcal Sa'|\). The cruder bounds give
\[
 \frac{61}{3}+(B-2)(u+v)-2u^2-2v^2+uv
 \ \le\ \frac{61}{3}+(B-2)(u+v)-\tfrac34(u+v)^2 .
\]
Thus the claimed coefficient holds if \(u+v\ge1/10\), since \(B-2<.071\). For \(u+v<1/10\) the negative endpoint dominates the positive one, hence \(|\mathcal Ta|\le I(u,w)=4-u-3(u+w)/8\) and similarly for the second body. The upper bound \(C(u,w)+C(v,z)+I(u,w)I(v,z)\) increases in each of \(w,z\), because the respective slopes are at least \(3-(3/8)4>0\). Set \(w=u(1-u),\ z=v(1-v)\). This improves the crude product by at least \(2(u+v)\): each factor \(4-u\) drops by \(3u(2-u)/8\ge .7125u\), and both the old and new factors exceed 3. The possible excess \((B-2)(u+v)\) is smaller. This proves the bound \(61/3\) at every point, for both sets of wall data. Multiplying back by the positive \(V_t[1]\) and its conormal, then using §4 and \(V_t[1]\ge h\), proves the assertion whenever the lower multiplicative factor is positive.

**Uniform fourth-order control.** Complexify the scalar parameter to \(|t|\le r=.3\). The Newton volume resolvent shows \(\|P(t)\|_{\infty\to\infty}\le(1-r^2/2)^{-1}\), an even analytic operator. The Hankel recurrence gives \(|d_l|\le |t|^2/(2l-1-r)\) and \(|d_1-t^2|\le |t|^3/(1-r)\); for \(l\ge2\) the second bound from §3 becomes \(4.77|t|^4/(2l-1)^3\). The squared row estimate there now gives \(\|D-it\Pi_0-t^2A\|\le2.5|t|^3\). Since \(\|A\|\le1.712\), the norm of \(DP(t)\) is bounded by \((r+1.712r^2+2.5r^3)/(1-r^2/2)<.55\). The series defining the remainder is analytic as a bounded angular operator by uniform convergence in the row \(L^2\) norm. The analytic forcing coefficients have
\[
 |b_l|\le(2l+1)r^l\Big/\prod_{j=1}^l(2j-1-r),
\]
by their Hankel recurrence. Summing this majorant times \(e^r\) for \(g\), followed by the source Neumann estimate, gives \(\|\sigma\|<7.574\) on the disk. The portable checker verifies all constants. Real-frequency conjugation takes \(t\) to \(-t\), so the even source coefficients are real and the odd ones imaginary. For \(0<t\le .05\) the Cauchy geometric tails give the pointwise errors
\[
 |\Im\sigma-ta|\le C_3t^3,\qquad
 |\Re\sigma-1-t^2 b|\le C_4t^4,\qquad
 C_3=\frac{7.7}{r^3[1-(.05/r)^2]},\quad C_4=C_3/r.
\]
The same estimates hold after applying either probability functional. Each leading real lower estimate is positive in this range: \(C(u,w)\le13/6+B+3/4<5\), and its possibly negative values can also be avoided by replacing it with \(13/6+Bu+3u(1-u)-u(1-u)>0\) for that individual positivity check. In the product bound the real coefficient \(C(u,w)\) itself is nonnegative since \(C\ge13/6-4u(1-u)>1\). Dropping the positive real cross term gives the uniform quadratic-constant upper bound
\[
 \frac{61}{3}+(2C_4+8C_3)t^2+C_3^2t^4<32 \quad(0<t\le .05).
\]
Use \(S\downarrow R\) for each fixed pair to recover \(x=kR\). The same analytic estimates hold slightly beyond .05 with that cutoff in the Cauchy denominators replaced by .051, so the limit also includes the endpoint. Alternatively keep \(1-(t/r)^2\) in the error until taking the limit.

**Sharpness test.** For the centered outer sphere at its back pole, the same Wronskian gives \(Rq_d=1-4ix-(13/6)x^2+O(x^3)\). Hence \(\Re[(Rq_d)^2]=1-(61/3)x^2+O(x^4)\) by frequency conjugation. At fixed \(x\), first shrink the positive inward deformation of §5 to zero and then concentrate its speed at that pole. The ratio \(\Re Z/\Delta\operatorname{cap}\) approaches \(\Re[(Rq_d)^2]\) by the two Hadamard formulas and the constant static conormal \(1/R\). Thus
\[
 \inf_{D,K,d,\omega}\frac{\Re Z}{\Delta\operatorname{cap}}
   =1-\frac{61}{3}x^2+O(x^4)
\]
over strict capacity increments in a common prescribed enclosing ball.

**What worked.** The static Green function gives a common positive fraction of the angular response at every interior point, including points behind arbitrarily narrow passages. Using this small fraction only for nearly filled guards closes the gap between the uniform second-order estimate and the explicit back-pole example. Keeping only the minimum of the Poisson-kernel correction \(A\) without (1) gave the slightly larger coefficient \(61/3+(\pi-3)^2/12\).
