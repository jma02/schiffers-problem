# The sound-hard disk and even-dimensional ball at every frequency

**Theorem.** In every even dimension \(N\ge2\), one prescribed plane wave at any positive frequency and its complete complex far field identify a true sound-hard ball among all admissible bounded \(C^2\) sound-hard rivals with connected exterior. In particular the planar disk has no size or frequency restriction. No rotational invariance of the planar rival is assumed.

The proof uses angular traces on the log-radius plane, both Neumann gradient tangencies, and the monodromy specific to integer Hankel orders. The notation below always differentiates \(U_r,U_s\) with respect to independent coordinates \(r,s\), where \(s=d\cdot x\). We scale \(k=1\) and translate/phase-normalize the known field to the actual ball center solely in the proof. Write \(b=s/r,\ \ell=\log r,\ r=e^\ell,\ p=(N-1)/2,\ \alpha=(N-2)/2\).

## 1. Entire divisor and a closed tangent curve

Let \(U_+=U\), \(U_-=U^\#\) be the hard ball field and its conjugate reflection on the whole \((\ell,b)\)-plane. On the physical radial sheet write

\[
 U_\sigma=e^{\sigma i s}+r^{-p}e^{\sigma i r} A_\sigma,\quad
 \zeta=s-r,\quad E_\sigma=e^{\sigma i\zeta},\quad \sigma\in\{+1,-1\}.
\]

All the \(A_\sigma\) are entire in \((\ell,b)\), the preceding display defining them on every log sheet. Put

\[
 d_\sigma=\partial_b A_\sigma,\quad
 c_\sigma=(\sigma i-p/r)A_\sigma+(\partial_r A_\sigma)_b-(b/r)d_\sigma,\quad
 B_\sigma=\sigma i E_\sigma+r^{-p-1}d_\sigma .
\]

Then \(e^{-\sigma i r}(U_\sigma)_r=r^{-p}c_\sigma\) and \(e^{-\sigma i r}(U_\sigma)_s=B_\sigma\). In a fixed complex sector near the physical positive radius, uniformly for large \(|r|\),

\[
 |A_\sigma|+|c_\sigma|+|d_\sigma|\le C\exp(C(1+|b|)).
 \tag{1}
\]

On compact angular sets \(A_\sigma\to F_\sigma(b)\) with a full finite-order asymptotic expansion in \(1/r\), including any fixed number of derivatives there. Here \(F_+=F,\ F_-=F^\#\). For the outgoing sign alone the estimates and expansions apply on each closed sector strictly in \(-\pi<\arg r<2\pi\), on its indicated log sheet. The incoming sign has the reflected range.

These facts follow from the hard-ball expansion of [hard-sphere-algebraic.md](hard-sphere-algebraic.md), and admit a short uniform-degree verification. The Neumann mode ratios are the ratios of the derivatives of \(a^{-\alpha}J_{n+\alpha}(a)\) and \(a^{-\alpha}H^{(1)}_{n+\alpha}(a)\); at fixed \(a>0\) they are \(O(C^{n+1}(n+1)^b/(n!)^2)\) for a fixed exponent \(b\). Angular polynomials (Chebyshev in the plane, Gegenbauer otherwise) have size at most \([C(1+|b|)]^n\) times a harmless polynomial. For the normalized outgoing Hankel \(h_\nu=e^{-ir}e^{i\pi\nu/2}\sqrt r H_\nu^{(1)}(r)\), its degree recurrence is exactly \(h_{\nu+1}=2i\nu q h_\nu+h_{\nu-1}\), \(q=1/r\). Thus every degree is a combination of \(h_\alpha,h_{\alpha+1}\) with polynomial coefficients in \(q\) bounded by \(C_Q^{n+1}n!\) on \(|q|\le Q\), by induction. The incoming recurrence is conjugate. Consequently \(A_\sigma\) is a sum of the two fixed-order radial factors multiplied by functions entire in \((q,b)\) with the exponential bound (1) on compact \(q\)-sets; fixed constants in the normalizations just alter these factors. Fixed-order Hankel Poincaré expansions now give all finite-order sector expansions, with differentiated remainders on smaller sectors by Cauchy's estimates. Growth at compact \(\ell\) follows by the same recurrences and local boundedness of the fixed-order factors. [Fixed-order Hankel expansions](https://dlmf.nist.gov/10.17.E5) · [Degree recurrence](https://dlmf.nist.gov/10.6.E1)

The forward amplitude \(F(1)\ne0\). This follows either by the strict optical identity or by the partial waves: after a fixed phase, the forward sum of the Neumann ratios has positive angular weights, and \(\Re q_n=|q_n|^2\ge0\), with strict positivity for sufficiently high \(n\). These facts apply for all sizes.

At any off-axis point where the rival wall intersects its meridian plane transversely, the one-dimensional intersection is a real hard meridian. Both zonal gradients lie in that plane and are tangent to the rival wall, hence tangent to their intersection. This holds directly in dimension two; Section 6 handles points of nontransverse plane intersection in higher dimensions without any symmetry assumption on the rival. Rellich and unique continuation identify the continued ball field with the rival throughout its exterior punctured at the center, hence up to each wall patch away from the center. The meridional coordinate transformation is nonsingular off-axis. On the patch the entire normalized determinant

\[
 P=E_+(c_+B_--c_-B_+)
   =-ic_+-i E_+^2 c_-+E_+ r^{-p-1}(c_+d_--c_-d_+)
 \tag{2}
\]

vanishes. This is not the zero function: fix a real \(b_0>1\) close enough to one that \(F(b_0)\ne0\). As \(r\to\infty\) in any fixed sector \(0<\gamma_1\le\arg r\le\gamma_2<\pi/2\), \(E_+\to0\) exponentially at \(b=b_0\), so \(P(\ell,b_0)\to F(b_0)\).

Choose a regular physical subarc of a global reduced irreducible component \(C\) of \(P=0\) containing the proposed hard-wall patch. The singular points of the reduced zero divisor are locally discrete; a nonconstant smooth arc has a regular subarc. The actual ball wall can be disposed of separately. The two first-order gradient tangencies extend as holomorphic one-form identities to the normalization of \(C\), by analytic continuation from the real arc. In particular wherever a relevant denominator is nonzero the following slope formulas hold for either sign \(\sigma\), on writing \(c=c_\sigma,\ B=B_\sigma\):

\[
 \frac{dr}{ds}=\frac{r^{-p}c+bB}{br^{-p}c+B},\quad
 \frac{d\zeta}{d\ell}=\zeta\frac{r^{-p}c-B}{r^{-p}c+bB},\quad
 \frac{d\eta}{d\ell}=\eta\frac{r^{-p}c+B}{r^{-p}c+bB},\quad \eta=s+r,
 \tag{3}
\]

\[
 \frac{dr}{d\zeta}=-1-\frac r\zeta-
       \frac{(1+b)r^{1-p}c}{\zeta(B-r^{-p}c)} .
 \tag{4}
\]

They follow by applying \(\nabla U_\sigma\) to the two coordinates of each slope, using \(\nabla r\cdot\nabla s=b\) and both individual gradients of unit squared length. When (3) or (4) has a nonzero denominator its holomorphic vector field is locally transverse to the base coordinate. The original analytic curve there coincides locally with its unique ODE integral graph, also at a putative ramification point, by a holomorphic flow box and the normalized one-form identity. ODE continuation on compact paths therefore stays in \(C\). At a finite endpoint use closedness of \(C\), the nonzero denominator and the same local flow box. The exceptional identically axial lines cannot contain a physical off-axis arc. If \(\ell\) is already constant, proceed to Section 6.

**What worked.** A single entire determinant supplies angular fiber counts; both differential Neumann identities survive on each continued component.

## 2. No bounded non-grazing angular limit at large radius

Suppose \(r_j\to\infty\) in modulus on the principal log sheet with \(|\arg r_j|\le\pi/3\), along points of \(C\) with \(b_j\to b_*\) finite, \(b_*\ne\pm1\). Pass to subsequences fixing \(r_j/|r_j|\) in the limit and choosing \(\sigma\) for which \(|E_\sigma|\ge1\) at all initial points. On the local continuation use the scaled independent variable \(u=(s-s_j)/r_j\) and unknown \(h=r/r_j\), so \(b=(b_j+u)/h\). The first equation (3), uniformly while \(|E_\sigma|\ge1\), \(h\) near one and \(b\) near \(b_*\), gives

\[
 dh/du=b+O(|r_j|^{-p}).
\]

Choose a complex direction \(v\), \(|v|=1\), giving \(\Re[\sigma i (r_j/|r_j|)v(1-b_*)]>c>0\) for large \(j\). On \(u=v\tau,\ 0\le\tau\le\tau_0\), \(\tau_0>0\) fixed small, the derivative of \(\log|E_\sigma|\) is at least \(c|r_j|/2\), since it equals \(\Re[\sigma i r_j v(1-dh/du)]\). The bounded ODE slope keeps \(h,b\) in their specified neighborhoods for this entire segment. A first-exit bootstrap and the ODE continuation rule justify the construction, including an initial value \(|E_\sigma|=1\). All sector estimates hold on a slightly larger compact sector.

The scaled solutions converge along this interval to \(h'=(b_*+u)/h,\ h(0)=1\), by the uniform ODE error. The angular limit \(b(u)=(b_*+u)/h(u)\) is nonconstant since \(db/du(0)=1-b_*^2\ne0\). For each interior \(\tau>0\) one exponential grows at least \(e^{c |r_j|\tau/2}\). In the determinant \(c_\sigma B_{-\sigma}-c_{-\sigma}B_\sigma=0\), the coefficients remain bounded and hence \(c_{-\sigma}\to0\). Taking the far limit gives \(F_{-\sigma}(b(v\tau))=0\) on a nonconstant arc. This contradicts its nonzero forward value.

**What worked.** Transport over a fixed scaled distance moves the angle by a nonzero amount even if the original angle was a zero of both scattering amplitudes. No lower bound on the far-field amplitude at a general angular direction is needed.

## 3. Exclude backward grazing even at a backscatter zero

Use a fixed tilted log strip, for example \(\pi/8<\Im\ell<\pi/4,\ x=\Re\ell\to+\infty\), and suppose \(b\to-1\). Then \(|E_+|\ge e^{c|r|}\). By (1) and (2), \(c_-=O(e^{-c'|r|})\). Write \(m\ge0\) for the finite vanishing order of \(F_-\) at \(-1\), and \(\xi=b+1,\ \eta=r\xi\). We detail the finite jet needed when \(m>0\); if \(m=0\) the nonzero leading \(c_-\) already contradicts its bound.

For a pure radiated field \(e^{\sigma i r}r^{-p}A\) satisfying Helmholtz, the sector coefficients \(A\sim\sum_{j\ge0}r^{-j} F_j(b)\) satisfy

\[
 F_{j+1}=\frac{\Delta_S+p(1-p)+j(j+1)}{2\sigma i(j+1)}F_j,\qquad
 \Delta_S=(1-b^2)\partial_{bb}-2p b\partial_b .
 \tag{5}
\]

This follows by substitution into \(A_{rr}+2\sigma i A_r+r^{-2}(\Delta_S+p(1-p))A=0\) with \(b\) fixed; the arbitrary-order uniform expansions from Section 1 justify coefficient comparison. At \(b=-1\) the leading coefficient of \(\Delta_S\xi^j\) is \(2j(j+p-1)\xi^{j-1}\). Thus if \(F_0=f_m\xi^m+\cdots\), the leading coefficients in \(F_j\) for \(0\le j\le m\) are \(C_j\xi^{m-j}\), with

\[
 C_0=f_m,\qquad C_j/C_{j-1}=(m-j+1)(m-j+p)/(\sigma i j).
\]

If \(|\eta|\to\infty,\ \xi\to0\), the \(j>0\) terms and the \(r^{-1}\partial_b A\) part of \(c_-\) are lower order relative to \(\xi^m\), so \(c_-\sim-i f_m\xi^m\). The finite-order remainder \(O(|r|^{-m-1})=o(|\xi|^m)\) makes this uniform; \(|\xi|\gg |r|^{-1}\), so this cannot be exponentially small. Therefore \(\eta\) stays bounded. Along such bounded \(\eta\), with \(P_m(\eta)=\sum_{j=0}^m C_j\eta^{m-j}\),

\[
 r^m c_-=\sigma i P_m(\eta)+P'_m(\eta)+o(1),\qquad \sigma=-1 .
\]

The polynomial on the right has constant term \((1+p/m)C_{m-1}\ne0\). The bounded \(\eta\) sequence must consequently approach its finite set of nonzero roots. At any such subsequential limit \(\eta_0\ne0\), integrate the third equation (3) on \(\ell=\ell_j+v\) for real \(0\le v\le v_0\) small fixed. The initial \(\eta\) is bounded; the exponentially dominant \(E_+\) and \(b=-1+O(1/r)\) keep the ODE regular, with \(\eta'/\eta\to-1\). Thus \(\eta\to e^{-v}\eta_0\) along the sequence, for each such \(v\). All of these limits would have to be roots of the same nonzero polynomial. Contradiction.

**What worked.** A far amplitude zero of any finite order leaves a nonzero constant term in the scaled directional derivative polynomial. Tangency would move its bounded roots continuously, which the polynomial forbids.

## 4. Exclude forward grazing through a second logarithmic sheet

Suppose \(b\to1\) on the same tilted strip. Since \(F(1)\ne0\), both \(c_\pm\) tend to nonzero limits. The quadratic (2) first bounds \(E_+\) above and away from zero, then gives

\[
 e^{2i\zeta}\longrightarrow F(1)/\overline{F(1)} .
\tag{6}
\]

In particular \(\Im\zeta\) stays bounded and \(\zeta\) is at distance \(o(1)\) from a fixed lattice of real phases modulo \(\pi\). A finite nonzero subsequential limit \(\zeta_0\) is impossible: integrate the second equation (3) on a small fixed real increment \(u\) of \(\ell\). Since \(b\to1\) and \(E_+\) stays nonzero bounded on a sufficiently small fixed interval, its limit there is \(\zeta(u)=e^{-u}\zeta_0\), contradicting (6). If \(|\zeta_j|\to\infty\), instead use \(u=v/|\zeta_j|\) with \(v>0\) fixed small. The change in \(\zeta\) stays bounded so \(E_+\) stays bounded above and below. Uniformly there \(\zeta'/\zeta=-1+o(1)\), so the change tends to \(-v\lim \zeta_j/|\zeta_j|\) along a subsequence, a nonzero number of modulus less than \(\pi\); it cannot be a difference of limiting lattice phases. All boundedness/continuation statements use (3) on compact neighborhoods in the indicated scaled variable. The only remaining possibility is \(\zeta_j\to0\).

Continue the **outgoing** equation for \(d\zeta/d\ell\) around the upper side of complex radial infinity, keeping \(|r|=|r_j|\), from the original angle to \(\arg r=5\pi/4\). The outgoing estimates alone are uniform on this whole compact subsector of \((-\pi,2\pi)\). For \(\zeta\) close to zero, \(b=1+\zeta/r\), \(B_+=ie^{i\zeta}+o(1)\), and the denominator \(r^{-p}c_++bB_+\) stays bounded away from zero. The outgoing equation gives \(|d\zeta/d\ell|\le C|\zeta|\) on a path of uniformly bounded length. By Grönwall it continues on \(C\) to the final ray with \(\zeta\to0\). Both tangencies still hold on the resulting logarithmic sheet.

At the endpoint \(\Im r=-|r|/\sqrt2\). Compare the incoming field \(U_-\) there with its principal determination \(\ell-2\pi i\), where \(\arg r=-3\pi/4\). For every integer order a positive winding sends \(H_\nu^{(2)}\) to \(H_\nu^{(2)}+4J_\nu\). Since \(r^{-\alpha}\) is single valued for our integer \(\alpha\), and \(4J_\nu=2H_\nu^{(1)}+2H_\nu^{(2)}\) on the principal sector, the continued \(U_-\) is its incoming incident wave plus a purely incoming principal scattered sum and a nontrivial purely outgoing principal scattered sum \(M=e^{ir}r^{-p}A_M\). Its leading amplitude \(G(b)\) is not identically zero: the outgoing part carries a fixed nonzero multiple of each original incoming scattered coefficient with nonzero angular basis normalization, and infinitely many high-degree Neumann ratios are nonzero. Thus \(m=\operatorname{ord}_{1}G\) is finite. [Integer Hankel logarithm](https://dlmf.nist.gov/10.8.E1)

At these points the analytic outgoing conormal relation gives

\[
 (U_-)_r-L (U_-)_s=0,\qquad L=(U_+)_r/(U_+)_s=O(|r|^{-p}).
\]

Divide by \(e^{ir}r^{-p}\). All incoming terms on the principal sector, and \(e^{-is}\) with \(s=r+o(1)\), are exponentially small in this expression because \(\Im r< -c|r|\). Their fixed first derivatives are controlled by the same sector expansions. What remains is

\[
 c_M-Lr^{-1}\partial_b A_M=O(\operatorname{poly}(|r|)e^{-c|r|}).
\tag{7}
\]

Here \(c_M=(i-p/r)A_M+(\partial_r A_M)_b-(b/r)\partial_b A_M\), and the notation for \(M\) uses the principal argument of the final ray; any fixed phase difference between the two powers \(r^{-p}\) is absorbed in its nonzero mode coefficients. Apply (5) now at \(b=+1,\ \xi=b-1=o(1/r)\), with \(\sigma=+1\). For \(m=0\) one gets \(c_M\to iG(1)\ne0\). For \(m>0\), the leading coefficient of \(\Delta_S\xi^j\) has the opposite sign, so \(C_j/C_{j-1}=-(m-j+1)(m-j+p)/(ij)\). The \(r^m c_M\) limit is \(i C_m-C_{m-1}=-(1+p/m)C_{m-1}\ne0\). In this regime \(\partial_b A_M=O(|r|^{1-m})\) for \(m>0\), by the same finite expansion, and it is bounded for \(m=0\). The correction \(Lr^{-1}\partial_b A_M\) is of strictly smaller order than \(r^{-m}\). This contradicts (7) in all cases. Hence **every angular fiber point on this tilted strip escapes to \(|b|\to\infty\) as \(\Re\ell\to\infty\)**, uniformly in the strip.

**What worked.** The outgoing Neumann slope continues even if the forward amplitude is real. On the new sheet the opposite field acquires an outgoing component without its own growing incident plane wave; its finite forward jet contradicts the transported conormal. No loop on the curve or winding hypothesis is required.

## 5. The angular fibers escaping to large angle have a common phase cone

We claim that for every sufficiently far point of \(C\) on the tilted strip,

\[
 |\Im\zeta|\le M(1+|b|)
\tag{8}
\]

for a fixed sufficiently large \(M\). Otherwise take \(x_j\to\infty\) violating the desired fixed bound, with \(|b_j|\to\infty\) by Sections 2–4. Set \(\zeta_j=r_j(b_j-1)\) and select the sign with \(|E_\sigma|=e^{|\Im\zeta_j|}\). Integrate (4) along the horizontal segment \(\zeta=\zeta_j-u,\ 0\le u\le c|\zeta_j|\), with \(c>0\) a fixed small number, say \(1/100\). The imaginary part and the chosen exponential magnitude are constant. In a bootstrap region with \(\Re r\ge c_1(|r_j|+u)\), \(|r|\le2(|r_j|+u)\), \(|\arg r|\le\pi/3\), one has \(|b|\le C(1+|b_j|)\), \(|r/\zeta|\le 3c+o(1)\) after decreasing \(c\) if necessary. By (1), choosing the fixed \(M\) sufficiently large makes \(|B_\sigma-r^{-p}c_\sigma|\ge |E_\sigma|/2\). The last term in (4) is \(O(|r|^{-p}\exp(C(1+|b|)-|\Im\zeta_j|))\), since \(|1+b|/|\zeta|=O(1/|r|)\) in this region. Thus \(dr/du=1+O(c)+o(1)\), with error of modulus less than \(1/5\). Starting with \(\pi/8<\arg r_j<\pi/4\), this improves the bootstrap estimates, choosing for instance \(c_1=1/2\), and keeps \(r\) within the designated principal sector. The ODE continues on \(C\) through the entire segment.

At its endpoint \(|r|\) is between positive fixed multiples of \(c|\zeta_j|\), whereas \(|\zeta|\) lies between \((1-c)|\zeta_j|\) and \((1+c)|\zeta_j|\). Hence \(b=1+\zeta/r\) lies in a fixed compact ring with \(|b-1|\ge(1-c)/(3c)>3\). These points have \(|r|\to\infty,\ |\arg r|\le\pi/3\) and a subsequential bounded angular limit different from \(\pm1\), contradicting Section 2. This proves (8).

**What worked.** Horizontal phase transport bounds the exponential along the entire probing path while the radius moves to a previously excluded finite-direction regime.

## 6. The angular trace forces a constant-radius meridian

Take \(b_0>1\) fixed as in Section 1. The nonzero entire divisor \(P(\ell,b)\) has angular positive log growth at most \(C_K(1+|b|)\) over each compact log-radius base \(K\), by the mode estimates and the explicit exponential in (2). Its anchor \(P(\ell,b_0)\to F(b_0)\ne0\) on the tilted far strip. Thus \(Z=\{\ell:P(\ell,b_0)=0\}\) is closed discrete and misses the sufficiently far strip. For a nonvertical component \(C\), each trace \(S_q=\sum_{b\in C_\ell}(b-b_0)^{-q}\), \(q\ge2\), with local projection multiplicities, is holomorphic off \(Z\). This follows exactly as in [soft-disk-angular-fibers.md](soft-disk-angular-fibers.md) Section 2, by the normalized angular divisor's Jensen counts and rescaled \(O_K(R)\) area/current estimate. On the far strip the angular count in \(|b-b_0|\le R\) is \(O(e^x R)\) for \(R\ge1\), by (2), (1), \(|E_+|\le e^{C e^x(1+|b-b_0|)}\), and the nonzero anchor bound.

Put \(F_b=r(b-b_0)\). Since \(\inf_{b\in C_\ell}|b|\to\infty\) uniformly on the far strip, (8) implies

\[
 \sup_{b\in C_\ell}\frac{|\Im F_b|}{|F_b|}
 \le C e^{-x}+ \sup_{b\in C_\ell}\frac{C|b_0-1|}{|b-b_0|}
 =o(1).
\]

The holomorphic trace \(T=e^{-2\ell}S_2=\sum F_b^{-2}\) lies in a cone of aperture \(o(1)\) about the positive real axis, uniformly across the strip. Its absolute value is \(O(e^{-x})\) by the angular Jensen count and separation \(|b-b_0|\ge1\). If it were nonzero, then \(\Re T>0\) on the sufficiently far strip by the minimum principle, and \(\arg T=o(1)\) uniformly there. On fixed-radius disks centered on its horizontal midline, the harmonic gradient estimate gives \(|d\log|T(x+i y_0)|/dx|=o(1)\). Integrating gives \(\log|T(x+i y_0)|\ge-o(x)-O(1)\), inconsistent with \(O(e^{-x})\) decay. Thus \(T=0\). Each summand, when present, has strictly positive real part, so every fiber on the open far strip is empty. All even traces then vanish on the connected complement of \(Z\). The meromorphic resolvent \(\sum[(b-b_0)^2-z]^{-1}\) has those Taylor coefficients and negative-integer residues at every possible pole, hence all its fibers off \(Z\) are empty. A nonconstant \(\ell\) on the normalized curve would have open image. This proves that every such physical hard meridian lies on a constant-radius component.

A constant-radius physical subarc imposes \(\partial_r U=0\) with the angular variable held fixed on the sphere, first on an open interval in \(b\) and then everywhere by analyticity. If its radius differed from \(a\), integrate each radial mode equation between the two Neumann radii. For \(n(n+N-2)\) exceeding the squares of both radii the two positive terms \(r^{N-1}|R_n'|^2\) and \(r^{N-3}[n(n+N-2)-r^2]|R_n|^2\) cannot integrate to zero unless the mode is identically zero, contradicting its nonzero incident regular part and the regular/outgoing Wronskian. In dimensions \(N\ge3\), at any off-axis point with \(r\ne a\) the meridian plane must be contained in the wall tangent plane. Otherwise that meridian plane intersects the wall transversely, and an open smooth meridian subarc with \(r\ne a\) gives the contradiction just proved. Consequently \(x\in T_x\partial D'\) wherever \(r\ne a\): off-axis points are dense in every open piece of a smooth hypersurface of dimension at least two, and tangency persists by continuity. Each compact connected wall component has a positive maximum radius. At a maximizer the nonzero position vector is normal, so that maximum must be \(a\). If any smaller radius occurred on the same component, connectedness and compactness give a sequence with \(r<a\) approaching a maximizer at \(r=a\), forcing its nonzero position vector to be tangent there as well. This contradiction gives constant radius. This also covers a component through the origin. For \(N=2\), every off-axis local arc is already a meridian, so the preceding exclusion places each connected wall in \(S_a\cup L\), where \(L\) is the incidence axis. These two curves meet transversely at the two axial points of the circle. A regular \(C^1\) wall cannot switch from the circle to the axis there, by continuity of its tangent and the distinct tangent lines. Thus each connected wall lies entirely in one of them; a compact smooth one-dimensional component without boundary cannot be contained in a line. In every dimension, a compact smooth connected hypersurface contained in the true sphere equals it by invariance of domain. One-sided regularity and connected exterior give the true ball. The empty rival cannot have the same data by the directional support point of the ball.

**What worked.** Angular traces handle arbitrary branching or fiber multiplicity, and the new logarithmic sheet removes the last forward phase exception specific to the same-sheet test.

**Where it stops.** This monodromy adds no standing wave at half-integer Hankel orders. The new-sheet step therefore does not independently settle the remaining phase-exceptional odd-dimensional hard balls. The proof uses the exact ball continuation and does not treat general smooth true obstacles.

**Restart note.** Sections 1–6 give the claimed even-dimensional theorem. The ingredient unique to this parity is the second logarithmic sheet in Section 4. If revisiting the proof, check the two finite-jet signs at opposite angular endpoints, the compact-sector ODE continuation in Sections 2 and 5, and the \(o(1)\) rather than integrable cone aperture in Section 6.
