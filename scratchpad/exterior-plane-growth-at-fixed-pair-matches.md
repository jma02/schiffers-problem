# Exponential exterior near fields at a high-frequency one-wave match

Fix two distinct bounded smooth sound-soft solids in \(\mathbb R^n\), \(n\ge2\), each with connected boundary and exterior. There are finitely many compact plane disks \(P_j\), each assigned to a source obstacle \(K_j\) and at positive distance from its **convex hull**, and constants \(c>0,k_0<\infty\), with the following property. If the full far fields coincide for the single incident wave \(e^{ikd\cdot x}\) at \(k\ge k_0\), some physical scattered field satisfies
\[
                    \|u^s_{K_j}(k,d)\|_{L^2(P_j)}\ \ge\ e^{ck}.
\tag{1}
\]
The disks and thresholds are independent of \(k,d\). Consequently subexponential bounds on these exterior observations suffice for all-frequency finiteness of the matching pairs \((k,d)\), even if the conormals grow faster near a trapped ray. A bounded frequency band contributes finitely many pairs by the fixed discrepancy-domain argument. [Upstream support argument and bounded-band count](upstream-support-point-for-arbitrary-fixed-pairs.md)

## A separating plane facing the incident direction

Assume at least one match exists. Fix a limiting direction \(d_*\), select \(e\perp d_*\) of unit length, and form the convex hull \(H\) of both solids. On \(H\) maximize \(x\cdot e\), then on that maximizing face minimize \(x\cdot d_*\). Choose an **extreme point** \(x_*\) of the resulting face. Successive faces are faces of \(H\), so \(x_*\) is extreme in \(H\) and belongs to one of the two original solids. A joint support point of the two solids would give same-side contact accessible from infinity and force coincidence of their connected boundaries. Thus one solid \(D\) owns \(x_*\). For the other solid \(K\), extremality rules out \(x_*\in\operatorname{conv}K\) by finite convex representation. Every \(x_*-s d_*\) with \(s>0\) remains at maximal \(e\)-height and lies strictly earlier than the minimum. The entire closed upstream ray and \(\operatorname{conv}K\) are therefore disjoint. [Same-side contact theorem](../Schiffer_Ansh/scratchpad/contact-audit.md)

The two convex sets have positive distance by compactness of \(\operatorname{conv}K\). Strict separation gives a normal \(\nu\) pointing from \(K\) toward the ray, with \(\nu\cdot d_*\le0\). A small perturbation toward \(-d_*\) preserves the strict support gap at \(x_*\). After normalization choose any real \(a\) such that
\[
  \nu\cdot d_*<0,\qquad h_K(\nu)< a<\nu\cdot x_*,
       \qquad H_a=\{y:\nu\cdot y=a\}.
\tag{2}
\]
The support height \(h_K\) is the maximum of \(\nu\cdot y\) on \(K\). Write \(w=u_K^s(k,d)\). In the open upper half-space the outgoing Dirichlet representation is
\[
                 w(x)=2\int_{H_a}\partial_{\nu_y}\Phi_k^+(x-y)\,w(y)\,dS_y .
\tag{3}
\]
Here \((-\Delta-k^2)\Phi_k^+=\delta_0\). Green's identity in a half-ball with the source reflected across \(H_a\) gives (3), since both fields are outgoing and the image Dirichlet Green function vanishes on the plane. For each fixed \(k\) the plane integral converges absolutely. The normal factor \(\nu\cdot(x-y)/|x-y|\) contributes an extra inverse distance at infinity. [Half-space representations for real wavenumber](https://arxiv.org/abs/2111.06793)

The analytic-patch argument gives a short analytic wall curve \(x(s)\) through a nearby regular point, with unit tangent as close to \(d_*\) as desired. Its patch lies above \(H_a\) and bounds the common unbounded exterior on its upper side. A single existing match supplies the curve, and every matching field vanishes there after the incident wave is added. For \(y\in H_a\), the vector \((x(0)-y)/|x(0)-y|\) is in the open upper unit hemisphere. The supremum of its scalar product with \(d_*\) over the **closed** upper hemisphere is \(\sqrt{1-(d_*\cdot\nu)^2}<1\). Thus at \(Z=x(-i\tau)\) for small fixed \(\tau>0\),
\[
     \operatorname{Im}\big(\sqrt{(Z-y)\cdot(Z-y)}-d\cdot Z\big)\ge \eta>0
                     \qquad (y\in H_a,\ d\text{ near }d_*).
\tag{4}
\]
The Taylor remainder is uniform on this unbounded plane because the real distances have a positive lower bound and the first two spatial derivatives of the distance are bounded on a common complex collar, taking the branch positive on the real slice.

The differentiated Hankel expansion and \(\nu\cdot(Z-y)=\nu\cdot Z-a\) give
\[
 \left|e^{-ikd\cdot Z}\partial_{\nu_y}\Phi^+_k(Z-y)\right|
       \le C k^{(n-1)/2} e^{-\eta k}\langle y\rangle^{-(n+1)/2}.
\tag{5}
\]
The same algebraic majorant, with a \(k\)-dependent constant, holds on a smaller complex chart, justifying continuation of (3) by dominated convergence. On \(|y|>R\) for sufficiently large fixed \(R\), \(|w(y)|\le C k^{(n-1)/2}|y|^{-(n-1)/2}\). This follows from the polynomial-norm compact source representation furnished by the distant, two-sided Cardoso–Vodev annular resolvent estimate. The product in (3) then decays as \(|y|^{-n}\), integrable on \(H_a\). At a match \(e^{-ikd\cdot Z}w(Z)=-1\). Equations (3)–(5), splitting at \(R\) and applying Cauchy–Schwarz inside, give (1) with \(P=H_a\cap\overline B_R\). A finite cover of \(S^{n-1}\) fixes all disks, exponents and thresholds. [Distant source and uniform real exterior bound](two-directions-confine-unrestricted-trapping-rivals.md) · [Hankel asymptotics including derivatives](https://dlmf.nist.gov/10.17)

## A bounded band of evanescent observation directions

Use the far-field normalization \(B(\theta)=\int e^{-ik\theta\cdot z}\,d\mu(z)\), where \(d\mu\) is the signed conormal single-layer source of \(w\) on \(\partial K\). The measured far pattern is a fixed nonzero dimensional factor times \(k^{(n-3)/2}B\). For each disk selected above there are \(0<t_0<T<\infty\) such that at the matches to which (1) applies there is a unit \(\omega\perp\nu\) and \(t\in[t_0,T]\) with
\[
       e^{-kta}|B(\sqrt{1+t^2}\,\omega+it\nu)|\ge e^{c'k}.
\tag{6}
\]
Only the observation direction has been analytically continued.

Indeed write the Weyl representation of \(w\) on \(H_a\) by tangential Fourier inversion of the single layer. Its propagating part is bounded by \(Ck^{n-2}\sup_{\theta\in S^{n-1}}|B(\theta)|\), using spherical measure on the upper hemisphere. The distant source \(g\) is supported in a fixed \(B_A\), has \(\|g\|_1\le Ck\), and gives precisely the same \(B\) on the real sphere and by analytic continuation on the complex quadric. Thus the propagating part is polynomially bounded. On the evanescent part put \(\theta=\sqrt{1+t^2}\omega+it\nu\). The absolute integrand including its Jacobian is, up to a dimensional constant,
\[
       k^{n-2}(1+t^2)^{(n-3)/2}e^{-kta}|B(\theta)|\,dt\,d\omega .
\]
This formula follows by substituting tangential Fourier variable \(k\sqrt{1+t^2}\omega\) and outgoing normal wavenumber \(ikt\). For \(0<t<t_0\) the distant source bounds \(e^{-kta}|B|\) by \(Ck\exp(k(A+|a|)t_0)\). Choose \(t_0\) so this exponent is less than half the exponent in (1). For \(t>T\) the **physical** source bounds the same quantity by \(C\exp(C_K k-kt(a-h_K(\nu)))\). Here the standard exponential cutoff-resolvent bound for smooth Dirichlet obstacles, applied to a cut-off incident wave and followed by local \(H^2\) and trace bounds, gives \(\|\mu\|_{\mathrm{TV}}\le C e^{C_Kk}\) uniformly in \(d\). Increase \(T\) until the tail is exponentially small. The real \(L^2(P)\) lower bound, the finite area of the disk and the finite measure of the remaining \(t,\omega\) set now give (6), with a smaller \(c'>0\). [Weyl integral and its all-dimensional Jacobian](../Schiffer_Ansh/scratchpad/large-capacity-data-only.md) · [Exponential obstacle bound, Bony–Petkov introduction](https://www.numdam.org/item/SEDP_2005-2006____A2_0.pdf)

## The local spectral density outside the convex hull

Let \(R_K^+(k)=(-\Delta_K^D-(k+i0)^2)^{-1}\) and take the imaginary part as an operator. Each disk in (1) can be thickened to a compactly supported real smooth cutoff \(\chi\) a positive distance from \(\operatorname{conv}K\), such that at the corresponding high-frequency matches
\[
            \big\|\chi\,\operatorname{Im}R_K^+(k)\,\chi\big\|_{L^2\to L^2}
                        \ \ge\ e^{c''k}.
\tag{8}
\]
Both spatial cutoffs in (8) are the same. The quadratic form on the left is positive and measures radiation to infinity by sources supported entirely in this open fluid region.

Take a relatively compact open neighborhood \(V\) of the disk with \(\chi=1\) on its closure and with \(\operatorname{supp}\chi\) disjoint from the hull. Local trace and interior Caccioppoli estimates give \(\|U\|_{L^2(P)}\le C(1+k)\|U\|_{L^2(V)}\) for the total \(U=U_K(\cdot;k,d)\). Adding the incident wave costs at most \(|P|^{1/2}\) on the disk. Thus for \(f=\mathbf 1_V\overline U/\|U\|_{L^2(V)}\) we have \(\|f\|_2=1\) and \(|\int fU|\ge e^{c_1k}\). Let \(B_f\) be the far pattern of \(R_K^+(k)f\) normalized by the same free fundamental-solution factor as \(B\). Green's bilinear identity gives mixed reciprocity
\[
              B_f(\theta)=\int f(y)U_K(y;k,-\theta)\,dy .
\]
Indeed apply the identity to the volume solution and this total in a large truncated exterior. Both vanish on the obstacle, the contribution of the two outgoing terms vanishes at infinity, and pairing with the incident plane wave extracts the outgoing far amplitude. Equivalently this is the far-field formula for the outgoing Dirichlet Green kernel, obtained by point-source reciprocity and then integrated against \(f\). In particular \(|B_f(-d)|\ge e^{c_1k}\).

Here one pointwise large value yields an exponentially large \(L^2\) norm on the real observation sphere. Cut off \(R_K^+(k)f\) to its exterior beyond a ball containing \(K,V\). Its free compact commutator source \(g_f\) is supported in some fixed \(B_L\) and satisfies \(\|g_f\|_1\le e^{C_1k}\), by the global exponential cutoff bound and interior Caccioppoli. Thus \(B_f(\theta)=\int e^{-ik\theta\cdot y}g_f(y)\,dy\) for real \(\theta\). Truncate the exponential Taylor expansion at degree \(p=\lceil A k\rceil\). The uniform absolute remainder after integration is at most \(e^{C_1k}(kL)^{p+1}/(p+1)!\le e^{-k}\) for sufficiently large fixed \(A\). The resulting polynomial restricted to the sphere has supremum norm at most \(C(1+p)^{(n-1)/2}\) times its \(L^2\) norm. This follows from the constant diagonal of the orthogonal projection onto the spherical harmonics of degrees through \(p\), whose dimension is \(O((1+p)^{n-1})\). Hence \(\|B_f\|_{L^2(S^{n-1})}\ge e^{c_2 k}\) after shrinking the exponent. Green's outgoing flux identity now gives \(\langle\operatorname{Im}R_K^+(k)f,f\rangle=C_n k^{n-2}\|B_f\|_2^2\) with \(C_n>0\). Because \(\chi f=f\), this proves (8).

## An exactly unitary plane-wave example with exterior exponential growth

A lossless **penetrable** disk illustrates the limitation of a flux-only argument. Its center is at the origin, its radius is \(R\), its constant interior wavenumber is \(Nk\) with fixed \(N>1\), and the field and normal derivative are continuous across the rim. For each fixed \(1/N<b<1\) there are \(k_m\) with \(k_mR/m\to b\) such that, on any fixed annulus \(R<r_0<r<r_1<R/b\),
\[
                    \|u^s(k_m,d)\|_{L^2(r_0<r<r_1)}\ \ge\ e^{c k_m}
\]
for every incident plane wave and large \(m\).

Write \(s=kR\). In angular mode \(m\) suppress the unimodular incoming coefficient \(i^m e^{-im\arg d}\). The exterior field is \(J_m(kr)+c_mH_m^{(1)}(kr)\), and the interior is a multiple of \(J_m(Nkr)\). Look for \(s\) satisfying
\[
      N J_m'(Ns)Y_m(s)-J_m(Ns)Y_m'(s)=0 .
\tag{7}
\]
For large \(m\), on an \(O(1)\) interval around \(mb\), \(Y_m(s)\) has constant nonzero sign by the evanescent Debye expansion. There are consecutive zeros of \(J_m(Ns)\) within \(O(1)\) of \(mb\). For example \(\sqrt{x}J_m(x)\) solves \(v''+[1-(m^2-1/4)/x^2]v=0\), with coefficient bounded below by a positive constant near \(Nmb>m\). Sturm comparison bounds the zero spacing there. The left hand side of (7) has opposite signs at consecutive zeros, whose derivatives have opposite signs. A root \(s_m=mb+O(1)\) lies between them. At this root the exterior total \(-iY_m=J_m-H_m^{(1)}\) matches the interior because (7) is precisely the Cauchy-vector proportionality condition. Thus \(c_m=-1\). Each partial scattering eigenvalue \(1+2c_\ell\) has modulus one by flux conservation for real transmission data.

For \(r\in[r_0,r_1]\), \(k_mr/m\) lies in a fixed compact subinterval of \((0,1)\). With \(k_mr=m\,\operatorname{sech}\beta\), the Debye exponential for \(|Y_m(k_mr)|\) is \(\exp(m(\beta-\tanh\beta))\) up to factors of order \(m^{-1/2}\). Its exponent has a positive lower bound after division by \(m\). Angular orthogonality retains the single outgoing mode in the annular norm. This proves exponential growth for the individual physical plane-wave columns of a fixed scatterer. Related semiclassical exterior-resolvent lower bounds for fixed radial wavespeeds concern operator norms. The Dirichlet case in (1) still requires an estimate specific to its wall condition to deduce unconditional finiteness. [Debye expansions](https://dlmf.nist.gov/10.19) · [Datchev and Jin, exterior lower bounds](https://arxiv.org/abs/1705.03976)
