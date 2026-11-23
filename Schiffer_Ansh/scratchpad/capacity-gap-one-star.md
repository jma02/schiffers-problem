# The sharp relative capacity order if either nested obstacle is star-shaped

Fix the center of an enclosing ball at zero, \(K\Subset D^\circ\subset B_R\), with both solids smooth and sound-soft in three dimensions and each exterior connected. Put \(t=kR\), \(\delta={\rm cap}(D)-{\rm cap}(K)\), with \({\rm cap}(B_r)=4\pi r\). **It suffices for one of \(K,D\) to be star-shaped about some point.** Uniformly in all such geometries and all independent incident and receiver directions,
\[
  \frac{4\pi(F_K-F_D)}{\delta}
       =1+O(t^2)+iO(t)\quad (t\downarrow0),\qquad
  \frac{4\pi|F_K-F_D|}{\delta}=1+O(t^2).
\]
The first \(O(t^2)\) is real. Both powers in the magnitude estimate and the \(O(t)\) complex error are attained by concentric spheres, as in the [folded-passage and sphere controls](capacity-gap-folded-passages.md). For the outer-star case the upper magnitude factor can be taken \(1+107t^2\) for \(t\le1/20\). With neither shape condition there is no finite uniform upper factor even at a single small positive \(t\). All normalized statements apply at a nonzero enclosure center after the usual translation rephasing.

## Difference of the radiating fields as an interface source

On a spherical truncation \(B_s\) with \(s>R\), let \(V_J\) be \(H^1(B_s)\) functions vanishing in \(J\). Give \(V_J\) the energy \(E\) of the full-space extension which is harmonic, tending to zero, outside the sphere. Thus
\[
 a_0(v,v)=E(v)=\int_{B_s}|\nabla v|^2-\langle\Lambda_0 v,v\rangle,
\quad
 a_k(v,w)=\int_{B_s}(\nabla v\cdot\nabla\bar w-k^2v\bar w)
                                      -\langle\Lambda_k v,w\rangle.
\]
Here \(\Lambda_k\) is the outgoing exterior Dirichlet-to-Neumann operator. In this norm \(a_k=a_0+B+iC\), where \(B,C\) are forms with real kernels, with norms \(O((ks)^2)\), \(O(ks)\), respectively, when \(ks\le1/2\). Explicitly \(\Re a_k(v,v)\ge(1-7(ks)^2/6)E(v)\). The static trace multiplier is \(-(\ell+1)/s\); its outgoing correction is \(d_0=ik\) and \(|d_\ell|\le k^2s\) for \(\ell\ge1\). The volume term is real and \(\int_{B_s}|v|^2\le(2/3)s^2 E(v)\). These estimates hold on the entire ball before imposing inner Dirichlet constraints. [Spherical recurrence and mass estimates](finite-shape-column-separation.md)

In the following \(U_J^e\) denotes the total plane wave, zero-extended through \(J\), and \(H_J\) its zero-frequency counterpart of value one at infinity. Put \(w_e=U_K^e-U_D^e\), \(w_0=H_K-H_D\). Integration by parts through the outer interface gives
\[
 a_k(w_e,v)=\int_{\partial D}q_D^e\,\bar v,\qquad
 a_0(w_0,v)=\int_{\partial D}q_D^0\,\bar v\qquad(v\in V_K),
\]
where \(q_D^e=\partial_{\nu_D}U_D^e\), \(q_D^0=\partial_{\nu_D}H_D\). In particular \(w_e\) is \(a_k\)-orthogonal to \(V_D\), and \(w_0\) is \(a_0\)-orthogonal there. The static energy is exactly \(E(w_0)=\int q_D^0 H_K=\delta\) by the Newton equilibrium identity. Because \(w_d\) agrees with \(U_K^d\) on \(\partial D\), the ordinary single-column difference is
\[
                    4\pi(F_K-F_D)=a_k(w_{-\omega},\overline{w_d}).
                                                                    \tag{1}
\]
The second input is conjugated to recover a bilinear product on the reciprocal scattering traces.

## Star-shaped outer obstacle, arbitrary inner obstacle

The [radial Green comparison](capacity-gap-folded-passages.md) and the [outer equilibrium estimates](nested-capacity-relative-lower.md) imply the following normalized wall bounds for every star-shaped \(D\), with
\[
 P(t)={1\over1-8t^2/3},\qquad M(t)=
 P(t)\sqrt{(1+20t^2)^2+(7.36t)^2} .
\]
For \(t\le1/20\), \(|q_D^e|\le M(t)q_D^0\), \(|\Re q_D^e-q_D^0|\le C t^2 q_D^0\), and \(|\Im q_D^e|\le C t q_D^0\). These require no properties of \(K\). A complex load bounded in modulus by \(m q_D^0\) has \(V_K^*\)-norm at most \(m\sqrt{\delta}\): apply the positive load to \(|v|\), whose norm is at most that of \(v\). This last contraction follows by taking the modulus of the full-space harmonic extension, then minimizing anew outside the sphere. The weak source identity and the real coercivity bound therefore give
\[
 |4\pi(F_K-F_D)|\le {M(t)^2\delta\over 1-7(ks)^2/6}.
\]
The enclosing truncation radius can tend to \(R\); the true wall estimates continue to use the larger guard. The displayed rational factor at \(s=R\) is at most \(1+107t^2\) for \(0<t\le1/20\). Together with the unrestricted \(1-95t^2\) signed lower bound this controls the signed real and magnitude. For completeness the imaginary error is also \(O(t)\delta\): in the interface equation use \(a_0\) to compare \(w_e\) with \(w_0\). Their loads differ by \(O(t)\sqrt{\delta}\) in \(V_K^*\), and \(\|a_k-a_0\|=O(t)\), so \(\|w_e-w_0\|_E=O(t)\sqrt{\delta}\). Substitute into (1).

## Star-shaped inner obstacle, arbitrary outer obstacle

Use the fixed reporting sphere \(s=3R\). Write \(h=H_K\); it is positive on the entire exterior of \(K\). The same physical bounds for the star-shaped inner solid, now in the whole reporting ball, imply
\[
 |\Re U_K^e-h|\le C t^2 h,\qquad |\Im U_K^e|\le C t h.               \tag{2}
\]
In detail, the real part lies between \((1-20t^2)\) and \((1+20t^2)\) times the positive Helmholtz lift with boundary data \(h\); that lift lies between \(h\) and \(P(t)h\). Its imaginary bound is \(7.36t P(t)h\). These comparisons use the star center of \(K\) even if it differs from the outer reporting sphere's center. No wall properties of \(D\) enter (2).

On the full exterior of \(K\) let \(\phi=w_0/h\), with \(H_D\) extended by zero through \(D\). Then \(0\le\phi\le1\), \(\phi=1\) in \(D\setminus K\), and \(\phi=O(1/r)\) at infinity. The positive harmonic ground state gives
\[
       \int h^2|\nabla\phi|^2 =\int|\nabla w_0|^2=\delta .
\]
Indeed the difference is \(\int\nabla h\cdot\nabla(h\phi^2)=0\). The test vanishes on \(K\), is smooth piecewise away from its wall and decays quadratically at infinity. Strict burial in particular makes \(\phi=1\) throughout an inner fluid collar of \(K\). The zero extension of \(w_0\) through \(K\) belongs to homogeneous \(H^1(\mathbb R^3)\), so Sobolev and Hölder give \(\int_{B_{3R}} w_0^2\le C R^2\delta\). Choose a smooth real cutoff \(\chi=1\) on \(B_R\), zero outside \(B_{2R}\), with \(|\nabla\chi|\le C/R\), and let \(\psi=\chi\phi\). Hence
\[
       \int h^2|\nabla\psi|^2\le C\delta,\qquad
       \int h^2\psi^2\le C R^2\delta .                              \tag{3}
\]

Use the trial \(z_e=w_0+\psi(U_K^e-h)\in V_K\). It agrees with \(w_e\) everywhere in \(D\). Its real correction has energy norm \(O(t^2)\sqrt\delta\), and the imaginary correction \(O(t)\sqrt\delta\). To see this, let \(v=\Re U_K^e-h\), so \(-\Delta v=k^2\Re U_K^e\), and test with \(\psi^2v\). The exact identity is
\[
 \int |\nabla(\psi v)|^2=\int v^2|\nabla\psi|^2+
                                  k^2\int \psi^2v\,\Re U_K^e .
\]
Apply (2) and (3) to get \(O(t^4)\delta\) on the right. For \(v=\Im U_K^e\) the last factor is \(v^2\), and the same calculation gives \(O(t^2)\delta\). The support of the correction misses the reporting sphere. These tests and identities extend by smooth approximation, or by splitting across \(\partial D\), where \(\phi\) is continuous with bounded one-sided gradients for each fixed pair.

Now \(r_e=w_e-z_e\in V_D\). On this space \(a_k(r_e,v)=-a_k(z_e,v)\), while \(a_0(w_0,v)=0\). The norm of the right side is \(O(t)\sqrt{\delta}\), by the trial estimates and the form bounds; hence \(\|r_e\|_E=O(t)\sqrt{\delta}\). For real \(v\in V_D\),
\[
 (a_0+B)(\Re r_e,v)=-a_0(\Re(z_e-w_0),v)
                      -B(\Re z_e,v)+C(\Im(z_e+r_e),v).
\]
The right side has norm \(O(t^2)\sqrt{\delta}\) and \(a_0+B\) is coercive there. We conclude
\[
 \|\Re w_e-w_0\|_E\le Ct^2\sqrt{\delta},\qquad
 \|\Im w_e\|_E\le Ct\sqrt{\delta}.
\]
In (1), two real factors produce \(\delta+O(t^2)\delta\). Products of two imaginary corrections cost \(O(t^2)\delta\), and every real contribution from \(iC\) contains at least one imaginary factor, so it also costs \(O(t^2)\delta\). Imaginary parts in (1) are \(O(t)\delta\), proving the assertion.

For inclusions with contact, the same estimates follow by strict approximation that preserves the designated star-shaped solid: for inner-star \(K\) use smooth outward offsets of \(D\); for outer-star \(D\) use inward offsets of \(K\). Compactness of the walls gives tubular offsets for each fixed pair. The limits of the capacities and far fields follow by smooth domain convergence.

## A necessary and sufficient positive-lift criterion, without any star condition

Keep \(t=kR\le1/20\). Let \(K\subset B_{R/2}\) be any smooth admissible solid, and let \(h=1-p_K\). In \(B_{3R}\setminus K\) let \(P\) solve the positive Helmholtz problem with outer data \(h\) and wall data zero. Define the dimensionless geometric quantity
\[
 M_K=\sup_{x\in B_R\setminus K}P(x)/h(x)\ge1 .
\]
For any prescribed \(d,\omega\), with absolute positive constants independent of \(K,R,k,d,\omega\),
\[
 c M_K^2\ \le\
 \sup_{K\Subset D^\circ,\ D\Subset B_R}
  {\Re[4\pi(F_K(\omega,d)-F_D(\omega,d))]\over {\rm cap}(D)-{\rm cap}(K)}
 \ \le\
 \sup_{K\Subset D^\circ,\ D\Subset B_R}
  {4\pi|F_K(\omega,d)-F_D(\omega,d)|\over{\rm cap}(D)-{\rm cap}(K)}
 \ \le C M_K^2 .                                                     \tag{4}
\]
The ranges of \(D\) consist of admissible smooth soft solids. The extra enclosure clearance \(K\subset B_{R/2}\) makes the constants absolute, including if \(D\) occupies most of the containing ball. Thus testing insertions of single small balls at fluid points of one inner reference already detects its worst possible relative enhancement up to universal factors.

On the common guard the two real quadratures \(\Re U_K^e\pm\Im U_K^e\) are between constant multiples of \(h\), by the [uniform enclosing-sphere bounds](nested-capacity-relative-lower.md). Indeed their lower factor is at least \(1-20t^2-7.36t>1/2\). By Helmholtz comparison, their lower bounds throughout the guard are the same constant times \(P\), and \(|U_K^e|\le C P\) there. A ball inserted at a fixed \(x\in B_R\setminus K\) therefore gives a limiting signed ratio at least \(c[P(x)/h(x)]^2\) for every pair \(d,\omega\), by the two monopole insertion identities and the product cone. A final arbitrarily small outward offset supplies strict nesting. Take the supremum over \(x\) for the lower inequality. These choices of \(D\) can be made connected when \(K\) is connected using the same thin wire as in the [folded-passage construction](capacity-gap-folded-passages.md).

For the upper inequality, on \(B_R\setminus K\) we have \(|U_K^e|\le C M_K h\). On \(B_{2R}\setminus B_R\), \(h\ge1/2\) by enclosure comparison, and the ordinary global small-body Yukawa bound gives \(|U_K^e|\le C\). Thus \(|U_K^e-h|\le C M_K h\) throughout the support of \(\psi\) in the preceding proof. For \(v=U_K^e-h\), test the complex equation against \(\bar v\psi^2\) and take the real part. Using (3),
\[
 \int|\nabla(\psi v)|^2
   =\int|v|^2|\nabla\psi|^2+
                         k^2\Re\int\psi^2\bar v\, U_K^e
   \le C M_K^2\delta .
\]
Hence the same trial \(z_e\) has norm \(\le C M_K\sqrt\delta\). Boundedness and coercivity of \(a_k\) give the same estimate on \(w_e\) from \(w_e-z_e\in V_D\) and orthogonality. Apply (1) to finish. A family of inner obstacles in the stated enclosure thus admits a uniform relative upper bound for all its outer competitors precisely when \(M_K\) stays bounded. This is a condition on one positive scalar Dirichlet problem per inner obstacle, independent of incident and receiver directions.

**What worked.** For an outer star-shaped solid the only loads in the resolvent are its own two conormals. For an inner star-shaped solid, the harmonic quotient \(w_0/H_K\) lifts both incident traces with energy controlled by exactly the static capacity gap. Thus one uniformly controlled member suffices in either position.

**What failed.** A uniform bound on the unweighted total wave or on the resolvent alone cannot compare this small interface energy to its static value. The folded examples have bounded absolute fields but an unbounded ratio when both members have long interior passages.
