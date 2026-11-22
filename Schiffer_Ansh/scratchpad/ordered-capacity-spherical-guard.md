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
