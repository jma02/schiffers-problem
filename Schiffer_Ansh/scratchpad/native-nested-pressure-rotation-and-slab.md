# One real native far-field reading controls the Coulomb pressure difference on nested soft walls

In \(\mathbb R^3\) fix a plane \(I=e^{ikd\cdot x}\), sound-soft solids \(K\subset D\) with connected exteriors, and their native physical columns \(F_K,F_D\) in the normalization \(e^{ikr}F/r\). Write \(\sigma_J=\partial_\nu U_J\,dS_{\partial J}\), taking the normal from material into fluid, and \(\delta=\sigma_D-\sigma_K\), \(\Delta=F_D-F_K\). The Coulomb norm is \(\|\delta\|_N^2=\langle N\delta,\delta\rangle\), \(N(x)=1/(4\pi|x|)\), and the Hermitian pairing is linear in its first variable. All measurements below use the original prescribed incidence. The receiver can use a computed reference column for the known outer obstacle.

## 1. Sign, conjugation, and intersections of the physical walls

For \(S=S_k\) the full outgoing single-layer potential, extended through both walls, use its trace when pairing with wall distributions. Then
\[
 P_D(\Delta)=-4\pi\Delta(d)+2ik\!\int_{S^2}\Delta\overline{F_D}
   =\langle S\delta,\delta\rangle,\qquad
 \Im P_D(\Delta)=k\|\Delta\|_2^2. \tag{1}
\]
With this convention \(\langle\delta,S\delta\rangle=\overline{P_D(\Delta)}\). There is no sign ambiguity if the energy is written \(\int(S\delta)\bar\delta\). In fact the zero-extended total field satisfies \(S\sigma_J=I-U_J\) everywhere and \(\widehat\sigma_J(k\omega)=-4\pi F_J(\omega)\). Thus \(S\delta=U_K-U_D\) is zero on \(\partial K\), including contacts, and \(S\sigma_D=I\) on the support of \(\delta\). Reciprocity gives
\[
 \langle S\delta,\delta\rangle=\langle S\delta,\sigma_D\rangle
 =\langle\delta,S\sigma_D\rangle+2i\langle\delta,(\Im S)\sigma_D\rangle.
\]
Since \((\Im S)(x-y)= k(16\pi^2)^{-1}\int_{S^2}e^{ik\omega\cdot(x-y)}d\omega\), this is (1). In particular the imaginary identity holds even for arbitrary pairs by the two optical theorems, whereas the real energy identity uses nesting. Swapping two native columns gives \(P_K(-\Delta)+P_D(\Delta)=2ik\|\Delta\|^2\), so strict unrotated positivity orients any nonidentical nested pair in the class where it holds.

## 2. Capacity comparison is valid on all charges inside the known solid

Put \(a=\mathrm{cap}(D)/(4\pi)\). For every finite-energy distribution supported in \(\bar D\), with \(m>0\), \(Y_m=e^{-m r}/(4\pi r)\), one has
\[
 N\preceq e^{ma}Y_m,\quad \Re S\succeq(1-\rho)Y_m,\quad
 \rho=(1+k^2/m^2)(e^{ma}-1).
\]
When \(m=k\) and \(ka<\log(3/2)\), this yields the unrotated single-scalar estimate \(\Re P_D(\Delta)\ge(3e^{-ka}-2)\|\delta\|_N^2\) at any diameter. The same surface proof works for any finite union of disjoint interfaces: its equilibrium potential is one on all of them, including strictly buried ones, with capacity that of the exterior filled support. The following extension also handles touching supports without requiring a smooth joint interface. [Original Yukawa comparison, §§1–2](prolate-capacity-born-all-foci.md)

Take the Hilbert space of \(H^{-1}(\mathbb R^3)\) charges supported in \(\bar D\) with the Yukawa energy. The differences \(\Re S-Y_m,N-Y_m\) have locally \(H^3\) potentials on bounded source sets (apply the free resolvent identity to the \(H^1\) Yukawa field). Their relative forms are compact selfadjoint operators: multiply the potential difference by a smooth cutoff identically one near \(\bar D\), then use compactness into \(H^1\) and energy duality. For a nonzero relative eigenvalue \(\lambda\) the potential \(V=Y_m\sigma\) on \(D\) equals \(1/\lambda\) times the continuous potential difference, by testing against all compactly supported interior charges. The common \(H^1\) trace gives the same boundary values to the exterior Yukawa field. The equilibrium charge \(\mu_D\) has \(N\mu_D=1\) on all of \(\bar D\). At each point there \(N(x-y)d\mu_D(y)\) has mass one and mean distance \(a\), so Jensen gives \(Y_m\mu_D\ge e^{-ma}\). Hence \(|V|\le e^{ma}\|V\|_{L^\infty(D)}Y_m\mu_D\) everywhere, using the exterior Yukawa maximum principle outside \(D\). The complex-valued comparison follows by rotating real projections. Convolution by \(|\Re G_k|\le N\) and \(m^2N*Y_m=N-Y_m\) gives the same bounds as the surface proof at every point inside. Applied to each nonzero eigenvalue this proves the form bounds. No regularity of a hypothetical inner geometry enters.

## 3. One rotated real receiver below the first Dirichlet eigenvalue

For every fixed \(D\) with \(k^2<\lambda_1(D)\) there are \(t=t(D,k)\ge0\), \(c=c(D,k)>0\) such that
\[
 E_t=\Re P_D(\Delta)+t\Im P_D(\Delta)
     =\Re[(1-it)P_D(\Delta)]\ge c\|\delta\|_N^2. \tag{2}
\]
This is still one real-linear native receiver. In particular \(ka<\pi\) suffices for *some* rotation by the three-dimensional isocapacitary inequality and Faber–Krahn, which give \(\lambda_1(D)\ge\pi^2/a^2\). Large capacities also qualify if the actual spectral gap holds.

To prove this, use the full space \(H_D\) of Newton-energy charges supported in \(\bar D\). On this fixed bounded support its energy is equivalent to the Yukawa norm by §2. The relative real form is \(I+\text{compact}\) by the local kernel-difference argument above. The radiation operator \(T\sigma=\widehat\sigma(k\cdot)/(4\pi)\) is compact and \(\Im\langle S\sigma,\sigma\rangle=k\|T\sigma\|^2\). If \(T\sigma=0\), Rellich makes \(W=S\sigma\) compactly supported in \(\bar D\); it belongs to \(H^1_0(D)\) after restriction, by zero exterior, the standard Lipschitz wall and local \(H^1\) regularity. Its energy is \(\|\nabla W\|^2-k^2\|W\|^2\), strictly coercive in \(\|\nabla W\|\). The distribution \(\sigma=(-\Delta-k^2)W\) has Newton norm bounded by \(C_{D,k}\|\nabla W\|\) by Sobolev duality on the bounded support and Dirichlet Poincaré. This gives a positive bound on \(\ker T\).

If no rotation yielded, for example, half the smaller of one and that kernel coercivity constant, one could take Newton-unit charges \(\sigma_j\) with \(t_j\to\infty\) violating it. The real form is bounded below, so \(T\sigma_j\to0\); pass to a weak limit in \(\ker T\). Compactness of the perturbation shows the limiting lower bound for the real form is the kernel bound on the weak limit plus the weakly lost squared norm with coefficient one. This contradicts the chosen test level. A sufficiently large finite angular projection of \(T\) already suffices by norm approximation, although (1) supplies the full radiative norm through the single complex pairing.

In a known containing ball \(B_R\) with \(kR<\pi\), the sharp all-charge rotation threshold is explicitly \(t> -\cot(kR)\). Split the potential in the ball into its regular interior Helmholtz lift of the boundary trace and a zero-trace remainder. The latter has strictly positive Dirichlet energy minus \(k^2\) mass. On each round degree the boundary lift contributes \((t-y_l(kR)/j_l(kR))\Im\Lambda_l\) times the squared trace, by the spherical Wronskian, with \(\Im\Lambda_l>0\). All \(j_l(kR)>0\) since at \(l=0\) the first zero is \(\pi\) and the regular centrifugal Dirichlet ground energy increases with degree. The neighboring ratios obey \(y_{l+1}/j_{l+1}-y_l/j_l=-1/[(kR)^2j_lj_{l+1}]<0\); their maximum is \(-\cot(kR)\). Strict positivity is coercive by compact perturbation of the identity. The sphere monopole surface charge realizes zero at equality and a negative value below it. In particular an unrotated estimate holds for all charges supported in a given ball of radius \(kR<\pi/2\), and this bound for a fixed ball is sharp.

## 4. Arbitrary capacitary radius in a slab, with explicit coercivity

Suppose the known support lies in a slab of width \(0<h<\pi/k\). For **any**
\[
 t>\tan(kh/2),\qquad m>0,
\]
the following uniform single-receiver estimate uses the slab width and the capacitance of \(D\), with no lateral diameter:
\[
 E_t\ \ge\ \frac{e^{-ma}}{\max(1,C_0+\max(C_+,C_-))}\|\delta\|_N^2,
\quad
 C_0=\frac{(1+k^2 h^{3/2}/(\pi\sqrt{2m}))^2}{1-(kh/\pi)^2},
\quad C_+=\frac{k\sec^2(kh/2)}{m(t-\tan(kh/2))},\quad C_-=\frac{kh}{\sin(kh)}.\tag{3}
\]
Choosing \(m=1/a\) gives a constant bounded below by \(c(kh,t)/(1+ka)\) for all positive capacities, since \((1+u)^2\le2(1+u^2)\).

Take the Fourier transform in the two lateral coordinates, let \(p=|\xi'|\), and let \(\beta=(p^2+m^2)^{1/2}\). For \(p>k\) the outgoing normal kernel is the real Yukawa kernel with mass \((p^2-k^2)^{1/2}\); by its scalar Fourier multiplier it dominates the mass-\(\beta\) kernel. For \(p<k\) put \(q=(k^2-p^2)^{1/2}\). The outgoing kernel in the normal variable is \(ie^{iq|z-z'|}/(2q)\). Decompose its potential on \([0,h]\) into \(W_0\), zero at both endpoints, and the two regular Helmholtz lifts of its even and odd endpoint data in the normalized basis \((1,1)/\sqrt2,(1,-1)/\sqrt2\); call their scalar coordinates \(f_+,f_-\). Outside the slab the field consists of outgoing exponential tails. Direct one-dimensional integration by parts gives the rotated quadratic energy as the sum
\[
 E_0=\|W_0'\|_2^2-q^2\|W_0\|_2^2,\quad E_+=q(t-\tan(qh/2))|f_+|^2,\quad E_-=q(t+\cot(qh/2))|f_-|^2.
\]
The cosine and sine Dirichlet lifts in this formula have real interior DtN eigenvalues \(-q\tan(qh/2)\) and \(q\cot(qh/2)\); each outer DtN eigenvalue is \(iq\). Thus their source charges consist only of two endpoint measures, of normalized amplitudes \(q(-\tan(qh/2)-i)f_+\) and \(q(\cot(qh/2)-i)f_-\). Even and odd endpoint charges are orthogonal for the Yukawa norm; their unit norms squared are \((1\pm e^{-\beta h})/(2\beta)\). Dividing the resulting Yukawa energies by \(E_+,E_-\) gives upper bounds \(C_+,C_-\) in (3). For the odd term use \(1-e^{-\beta h}\le\beta h\) and \(qh/\sin(qh)\le kh/\sin(kh)\).

The source \(\sigma_0=(-\partial_z^2-q^2)W_0\) of the zero extension acts by \(\int W_0'\bar\phi'-q^2 W_0\bar\phi\). In the one-dimensional Yukawa test norm \(\|\phi\|_\beta^2=\int(|\phi'|^2+\beta^2|\phi|^2)\), point evaluation is bounded by \(1/\sqrt{2\beta}\) by the free Yukawa kernel. Also \(\|W_0\|_1\le h^{3/2}\|W_0'\|_2/\pi\) and \(E_0\ge[1-(kh/\pi)^2]\|W_0'\|^2\). This proves \(\|\sigma_0\|_{Y_\beta}^2\le C_0 E_0\). Triangle inequality between this source and the orthogonal sum of the two endpoint charges, followed by scalar Cauchy–Schwarz, bounds the total Yukawa energy by \((C_0+\max(C_+,C_-))(E_0+E_++E_-)\). Plancherel and §2 finish (3). One may start with smooth compact sources and the limiting-absorption tangential kernels; the singularity at \(p=k\) is locally integrable in the tangential plane. For general charges approximate in \(H^{-1}\) by mollification, use the slightly enlarged slab, and send its width down to \(h\); the strict rotation margin permits this and the fixed-support form bounds imply convergence. Apply the capacitance comparison to the original support after this passage.

The threshold is sharp *uniformly over all compactly supported charges in the slab*. Take the same smooth profile \(L^{-1}\phi(x'/L)\) on both faces with nonzero integral. As \(L\to\infty\) its tangential Fourier mass concentrates at zero; there the real/imaginary ratio of the even face-source energy is \(-\tan(kh/2)\). After tangential scaling, the contributions close to the grazing circle vanish by rapid Fourier decay and the integrable square-root kernel there. Any smaller rotation permits negative energy for large finite \(L\). The rotated energy remains bounded for fixed \(t\), while its Newton energy grows proportionally to \(L\) by the static even-face multiplier \((1+e^{-ph})/(2p)\). The capacitance of a fixed-shape plate of lateral scale \(L\) is of order \(L\) by monotonicity, scaling and the positive capacity of the planar footprint. Thus the large-capacity order in (3) cannot be improved on the all-charge slab class. This control uses exact source-distribution countertests; it makes no assertion that every extremizing charge is the physical pressure of a single plane.

## 5. What finitely many negative directions require

For arbitrary \(D,k\), let \(p\) count the Dirichlet eigenvalues of \(D\) at or below \(k^2\), including multiplicities, and \(\phi_1,\ldots,\phi_p\) be corresponding orthonormal eigenfunctions. On \(\ker T\), adding a sufficiently large fixed multiple of \(\sum_{j\le p}|\int_D(S\sigma)\bar\phi_j|^2\) to the real form makes it coercive by the remaining Dirichlet gap. These are bounded linear source moments since \(S:H_D\to H^1_{\rm loc}\). The same compactness proof as §3 now gives whole-space coercivity after a finite rotation. Fewer than \(p\) additional complex linear functionals cannot suffice, even if arbitrary far measurements are supplied: the charges \((-\Delta-k^2)\sum_{j\le p} a_j\phi_j\), with functions extended by zero, form a \(p\)-dimensional space of nonradiating charges with nonpositive real form. Their interior potential moments are not determined by far-field measurements on general sources.

The obstruction also occurs for actual two-wall charge supports: at any \(kR>\pi\), take \(b=R-\pi/k>0\) and \(W=\sin(k(r-b))/r\) in \(b<r<R\), zero elsewhere. Its nonzero source consists only of smooth monopole charges on \(S_b,S_R\), its entire far field vanishes and its quadratic trace energy is zero. This mode is even present in the physical *monopole sector* of the single-plane pair of soft spheres, since \(j_0(kb)/h_0(kb)=j_0(kR)/h_0(kR)\). In that sector \(S\delta\) is a nonzero constant multiple of \(W\) by its nonzero inner conormal. Other plane-wave sectors distinguish the spheres; this is not full physical nonuniqueness. At \(k^2=\lambda_j(D)\) the zero-extended Dirichlet eigenfunction likewise supplies an invisible nonzero charge just on the known wall.

## 6. Data-dependent recovery distance at every outer-wall point

For \(p\in\partial D\) set \(L(p,r)=\|\sigma_D|_{B_r(p)}\|_{H^{-1}_0(B_r(p))}\), meaning the dual of \(H^1_0\) with gradient norm. Its square is the double integral of the known conormal against the Laplace Dirichlet Green kernel of that ball. If \(K\cap B_r(p)=\varnothing\), any test supported there sees only \(\sigma_D\), hence \(L(p,r)^2\le\|\delta\|_N^2\). In each of the preceding coercive regimes a single real reading \(E_t<cL(p,r)^2\) therefore proves that \(K\) meets this ball. Every open wall patch has nonzero native conormal somewhere, by the zero Dirichlet trace and Cauchy uniqueness, so \(L(p,r)>0\) for *every* \(p,r>0\). Its dependence on \(p\) is lower semicontinuous: a smooth compactly supported test witnessing a strict lower bound in one ball remains an allowed test after a sufficiently small translation of its center. Thus \(\inf_{p\in\partial D}L(p,r)>0\) by compactness. This yields a uniform one-sided wall-distance modulus, including at zeros of the conormal.

At a point where \(|\sigma_D(p)|\ge s>0\), choose a common phase giving a real lower bound \(s/2\) on a small chart. The tent test \((1-|x-p|/r)_+\) has squared gradient norm \(4\pi r/3\), and its patch integral is \(\gtrsim s r^2\) by the local smooth area bound. Thus \(L(p,r)\gtrsim s r^{3/2}\) for small \(r\), giving a cube-root distance bound in the squared energy reading. On an analytic wall with complex conormal vanishing to exact tangential order \(m\) at the test point, the leading homogeneous polynomial has a small sector where one rotated real part has size \(\gtrsim r^m\). A tent on a smaller ball of comparable radius in this sector gives \(L(p,r)\gtrsim r^{m+3/2}\), with distance exponent \(1/(2m+3)\). These are local constants of the known reference. A wall estimate cannot in general locate every point in the filled material: thin almost-closed inner spherical shells can approximate an outer ball's native column while their own material stays a fixed positive distance from its center, by Dirichlet-screen convergence below the first cavity frequency. [Nearly closed physical shells](soft-nonresonant-shells-arbitrary-exterior.md)

**What worked.** Nesting identifies the native rotated receiver exactly with the outgoing pressure energy, with a conjugation if the slot order is reversed. Below the first Dirichlet eigenvalue one complex calibration always has a coercive real rotation, and in a thin slab both its angle and quantitative lower constant are explicit at arbitrary diameter. The test uses the known outer wall to turn that scalar bound into local distance information, even at its pressure zeros.

**What failed.** A finite collection of further far receivers cannot detect genuinely nonradiating interior source modes above the Dirichlet ground threshold. The correction moments that fix all supported charges involve the interior potential. The radial shell and broad-plate countertests constrain all-charge methods and do not establish failure of prescribed-plane uniqueness for a geometric pair.

## 7. The ground-frequency threshold is sharp on actual nested physical pressures

Let \(D\) be a fixed bounded connected \(C^2\) sound-soft solid with connected exterior, and fix the actual plane \((k,d)\). If \(k^2\ge\lambda_1(D)\), there exist smooth admissible \(K_j\Subset D\) such that
\[
 F_{K_j}(\cdot,d)\longrightarrow F_D(\cdot,d)\quad\text{uniformly},\qquad
 \liminf_{j\to\infty}\|\sigma_D-\sigma_{K_j}\|_N>0. \tag{4}
\]
Here \(D\) denotes its filled interior in strict inclusions. Thus the absence of a uniformly coercive receiver in this entire regime already occurs for genuine native plane-wave pressures. Any continuous function of the fixed-frequency far data that tends to zero at the identical column fails to control that pressure norm with a modulus tending to zero. Formula (4) concerns stability; it constructs no exactly equal native columns for unequal solids. In combination with §3 it gives the precise ground threshold for this uniform pressure control at a fixed outer \(D\).

First arrange a connected bounded chamber \(\Omega\subset D\) with outer wall \(\Gamma=\partial D\), all additional wall components homogeneous soft, and simple ground energy exactly \(k^2\). At equality take \(\Omega=D\). Above equality pack finitely many mutually disjoint closed interior balls whose removal leaves volume below that of the radius-\(\pi/k\) Dirichlet ground ball. Such a packing follows from the Vitali covering theorem using all admissible interior balls, finite truncation, then a slight shrink to make all separations positive. The remaining fluid is connected: any path in the original connected domain can be locally diverted around each of finitely many positively separated interior balls. Scale the hole radii simultaneously by \(s\in(0,1]\). The ground eigenvalue varies continuously for \(s>0\) by a smooth diffeomorphism in separated collars, and tends to \(\lambda_1(D)\) as \(s\downarrow0\) by finite point-capacity cutoffs. At \(s=1\) it exceeds \(k^2\) by Faber–Krahn. Select an intermediate \(s\) and keep its hole union \(K_0\) fixed. Let \(\phi>0\) be the normalized real ground mode of \(\Omega=D\setminus K_0\), with outward conormal \(h\) on \(\Gamma\), nowhere zero by Hopf. Fix one point \(p\) with the native exterior conormal \(q_D(p,d)\ne0\), which exists by Cauchy uniqueness.

Open a single geodesic cap \(A_\epsilon\) of radius \(\epsilon\) at \(p\) in the otherwise soft screen \(\Gamma\). The interior obstacles are \(K_0\). Denote by \(X_\epsilon\) the supported \(H^{1/2}(\Gamma)\) trace space on the cap. The exterior solution is \(U_D+Z_\Gamma g\); the interior solution is \(c_\epsilon\phi+Vg\), where \(V\) is the reduced interior Dirichlet solution orthogonal to \(\phi\), with zero trace on all holes. The compatibility equation is \(\langle g,h\rangle=0\). For general boundary values \(g\), \(Vg\) is defined with its interior equation projected off the one-dimensional kernel (a multiple of \(\phi\) on the right); compatibility makes that multiple zero. The reduced map is bounded from \(H^{1/2}\) to \(H^1\) by the spectral gap above the simple mode. Flux matching on the aperture therefore reads
\[
     g=P_\epsilon(q_D-c_\epsilon h),\qquad
     c_\epsilon=\frac{\langle P_\epsilon q_D,h\rangle}{\langle P_\epsilon h,h\rangle},\qquad
     P_\epsilon=[(\Lambda_{\rm int}^{\rm red}-\Lambda_{\rm ext})|_{X_\epsilon}]^{-1}.
\]
In the ratio the dual interpretation agrees with ordinary integration \(\int(P_\epsilon q_D)\bar h\). Signs correspond to taking the same outward-from-cavity normal on both sides. These formulas are the single-aperture, simple-eigenvalue case of the resonant aperture construction; fixed interior holes add homogeneous components only. [General aperture derivation, §3](soft-many-aperture-multiple-resonance.md)

For clarity, uniform boundedness and coercivity on the supported cap spaces do not require a smooth pseudodifferential symbol at \(p\). The two-sided Yukawa DtN difference is bounded and coercive in \(H^{1/2}(\Gamma)\) by the interior- and exterior-lift energy identities and the trace inequality. Replacing its interior lift by \(V\) and its exterior lift by the outgoing Helmholtz solution changes the boundary form compactly: the interior resolvent identity yields a product of bounded solution mappings with the compact local \(H^1\to L^2\) inclusion, plus the finite-rank kernel projection. For the exterior, localize to a fixed larger free sphere: the volume differences are again compact, and at that sphere the two outgoing and Yukawa DtNs differ by a lower-order compact map \(H^{1/2}\to H^{-1/2}\), or directly use the bounded solution maps and free interior smoothness there. Thus the compact form is uniformly small on \(X_\epsilon\)-unit vectors as \(\epsilon\downarrow0\), since every possible weak limit is supported on one point and an \(H^{1/2}\) function supported on one point is zero. This gives a uniform coercivity and continuity constant for \(P_\epsilon^{-1}\), hence \(\Re\langle P_\epsilon h,h\rangle\gtrsim\|h\|_{X_\epsilon^*}^2\). The same argument works with the fixed holes since they stay a positive distance from the cap.

The two-dimensional surface embedding \(H^{1/2}\hookrightarrow L^4\) gives \(\|b\|_{X_\epsilon^*}\lesssim\epsilon^{3/2}\sup_{A_\epsilon}|b|\). The reverse lower bound \(\|h\|_{X_\epsilon^*}\gtrsim\epsilon^{3/2}\) follows from testing a fixed real smooth bump scaled to the cap, since \(h(p)\ne0\). Therefore with \(A=q_D(p,d)/h(p)\ne0\), continuity suffices to give \(\|q_D-Ah\|_{X_\epsilon^*}=o(\epsilon^{3/2})\). The ratio formula yields \(c_\epsilon\to A\), while \(g\to0\) in \(H^{1/2}\). The actual screen total field tends to the native outer field in the remote collar and to \(A\phi\) on every compact subdomain of \(\Omega\).

Finally choose *strictly interior ordinary solids*. At each fixed aperture first move its remaining screen slightly into \(D\) by a smooth near-identity ambient diffeomorphism supported in a collar of \(\Gamma\), directed strictly inward and fixing all interior balls. The aperture remains open. Fixed-frequency outgoing scattering on the cut domain is continuous under this pullback by bounded invertibility of its unique radiating problem. Now thicken and smoothly round this fixed shifted screen, with thickness less than its distance to the outer wall. Such a thickening converges in the Dirichlet energy-space sense to the fixed open screen (test functions vanishing in a neighborhood of the screen are dense in its zero-trace space, and the complementary weak condition is its two-lip zero trace). The screen with an open cap has connected fluid; its smooth sufficiently thin rounding has connected exterior through the cap and remains separated from \(K_0\). Fixed-screen compactness and uniqueness then imply ordinary far-field and compact free interior convergence. Choose the shift and thickness at each \(\epsilon\) after the aperture limit so as to retain both convergences on a fixed interior test ball and a fixed outer collar, then pass diagonally in \(\epsilon\). These operations can be performed within the strict interior by smoothing before the last choice of tolerances. [Physical rounded-screen convergence](soft-two-aperture-general-shells.md)

For the resulting \(K_j\), outside their material but in a fixed compact ball within \(\Omega\), the pressure-difference potential is \(S(\sigma_D-\sigma_{K_j})=U_{K_j}\), since the outer total is extended as zero inside \(D\). It converges there to the nonzero \(A\phi\). On charges on the common bounded support, \(S\) maps the Newton norm continuously to local \(H^1\) by the Yukawa lift plus the locally smoothing resolvent difference. Thus the Newton norms cannot have a subsequence tending to zero. The far convergence from the outer collar proves (4). For smooth \(D\) one may choose smooth ordinary approximants throughout. In fact, the screen exterior traces \(g\to0\) uniformly over all incident directions by uniform continuity of \(q_D(\cdot,d)\) and the same ratio estimate. At each fixed screen the far kernels of the rounded approximants also converge uniformly on angle pairs by compactness of the incoming plane family. Thus the countersequence can also approximate the *whole* fixed-frequency far-field operator while retaining the positive lower pressure bound at the prescribed \(d\).

**Additional outcome.** The negative sector becomes physically relevant through a nearly closed resonant cavity. Its exterior can converge to the original column even while an interior standing mode of fixed size persists. No assumption on measurement noise is involved.

## 8. Detuning produces divergent native pressures for connected rivals

In (4) one can require the stronger conclusion
\[
 \|\sigma_D-\sigma_{K_j}\|_N\longrightarrow\infty,\qquad
 \sup_{\omega,d'\in S^2}|F_D(\omega,d')-F_{K_j}(\omega,d')|\longrightarrow0,        \tag{5}
\]
with connected smooth \(K_j\Subset D\). The pressure in (5) is that of the prescribed \(d\). The argument uses the real detuning of a single simple interior mode.

Start with the tuned connected chamber \(\Omega\) of §7. Move its entire outer wall inward by the flow of a fixed smooth strictly inward vector field in a thin collar, keeping the inner holes fixed. Write \(D_s\) for the enclosed outer solid, \(\lambda_s\) for the ground eigenvalue of the resulting chamber, \(\phi_s\) for the normalized positive ground state, \(h_s\) for its outward conormal, and \(q_s\) for the native conormal of the filled \(D_s\). The chambers shrink strictly with \(s\), so \(\lambda_0=k^2\), \(\lambda_s>k^2\) for \(s>0\), and \(\lambda_s\) varies continuously. Restrict to a small closed interval of parameters where the next Dirichlet eigenvalue stays separated from \(k^2\). Transport the same open cap of radius \(\epsilon\) by the flow. Pullbacks act in fixed spaces, with their area factors understood in all the integrals. The simple modes and native data depend continuously on \(s\), including their conormals in the uniform topology by boundary elliptic regularity. For instance one may use \(W^{2,p}\) with \(p>3\) in uniformly \(C^{1,1}\) charts. The far solutions also depend continuously on incident direction.

As above let \(V_sg\) be the reduced interior lift perpendicular to \(\phi_s\), whose residual under \(-\Delta-k^2\) lies in the span of \(\phi_s\). Then \(U_{\rm int}=c\phi_s+V_sg\). Green's identity against \(\phi_s\) reads \((k^2-\lambda_s)c=\int g\bar h_s\), including the sign. Flux matching on the opening gives \(g=P_{s,\epsilon}(q_s-c h_s)\). With \(M_{s,\epsilon}=\int(P_{s,\epsilon}h_s)\bar h_s\) this gives the exact formula
\[
 c=\frac{\int(P_{s,\epsilon}q_s)\bar h_s}
             {k^2-\lambda_s+M_{s,\epsilon}}.                    \tag{6}
\]
The denominator cannot vanish for an open cap by uniqueness of the connected radiating problem. Its size will also be bounded below by a direct positive real part at the parameters used below.

Uniformly for the small closed \(s\)-interval, \(\Re M_{s,\epsilon}\asymp\epsilon^3\), \(\Im M_{s,\epsilon}=o(\epsilon^3)\), and \(\|P_{s,\epsilon}\|=O(1)\). For the real bounds use the cap trace comparisons of §7 and the uniform nonzero conormal \(h_s\) at the moving center. For the imaginary bound, the compressed interior and exterior DtN difference differs from its real coercive Yukawa counterpart by an operator of norm \(o(1)\) on shrinking cap spaces. The difference is compact at each parameter, and norm continuous in \(s\) by the fixed-domain pullbacks and separated reduced resolvents. A compact parameter interval then gives uniform smallness on shrinking support by a finite operator-norm net. The inverse differences are uniformly \(o(1)\) as well. The same variational formulas show that \(M_{s,\epsilon}\) is continuous in \(s\) for each fixed \(\epsilon\).

Given \(0<\beta<1/2\), choose \(s=s(\epsilon,\beta)>0\) such that
\[
     \lambda_s-k^2=(1-\beta)\Re M_{s,\epsilon}.
\]
At zero the left side vanishes and the right side is positive. At any fixed sufficiently small positive \(s_0\) the left side is a fixed positive number and the right side is \(O(\epsilon^3)\). Continuity provides a root, and every such root tends to zero with \(\epsilon\) uniformly in \(\beta\). At this root the denominator of (6) is \(\beta\Re M+i\Im M\). The numerator is \((q_s(p_s,d)/h_s(p_s))M+o(\epsilon^3)\) by the local dual trace estimates in §7, uniformly by the common continuity modulus. The limiting ratio is nonzero at the prescribed \(d\). Now take \(\beta_j=1/j\), \(j\ge3\), and choose \(\epsilon_j\downarrow0\) so that \(|\Im M|\le\beta_j\Re M\) and \(\epsilon_j^{3/2}/\beta_j\to0\). Formula (6) gives \(|c_j|\asymp1/\beta_j\). The cap trace \(g_j\) has norm at most \(C\epsilon_j^{3/2}/\beta_j\), tending to zero, which gives exterior far convergence to the filled \(D_{s_j}\) and then to \(D\). The upper bounds are uniform in incident direction because all \(q_s(\cdot,d')\) form a compact family, and only the lower bound for the prescribed \(d\) uses its nonzero numerator. On a fixed interior test ball \(\phi_{s_j}\to\phi_0>0\) in \(L^2\), and \(V_{s_j}g_j\to0\). Thus the interior field diverges in \(L^2\) there. The bounded local map from Newton pressure to field gives the divergence in (5).

Each such perturbed screen already lies strictly inside \(D\). Thicken it and round its edge for each fixed \(j\), as in §7, to accuracy tending to zero on the test ball and in the full far kernel. To obtain connected rivals, join the separated solid components by a finite embedded forest of smooth interior curves, with interiors in the fluid, avoiding the aperture and the test ball. Paths can be chosen successively inside the connected three-dimensional chamber, transverse at their distinct attachment points. Closed smooth finite arcs have zero Newton capacity in three dimensions, as seen from logarithmic tubular cutoff profiles. Adding the arcs to this fixed obstacle leaves its Dirichlet energy space unchanged. Thicken and smooth the arcs one at a time into arbitrarily thin handles with endpoints in distinct solid components. The exterior stays connected, since each handle joins distinct components and has a connected lateral collar along which a fluid path can be diverted. At this fixed stage the zero-capacity approximation, energy compactness and outgoing uniqueness again give convergence of all far data and of the field on the test ball. Choose the final tube thicknesses diagonally, preserving (5). The outer wall of \(D\) is approached by these rivals. Whether all-frequency one-sided wall-distance stability can hold independently of the pressure remains undecided by this construction.

**Arithmetic check.** The accompanying standard-library script tests (1) on 21 pressure modes of three nested sphere pairs, including the silent monopole with spacing \(\pi/k\), and tests the partial-Fourier bound (3) on 216 finite slab sources. The largest discrepancy in the spherical identities was \(3.71\times10^{-14}\) in double precision. The observed slab energy divided by the proved lower bound was at least \(1.150717\). These checks supplement the form and aperture proofs. [Reproduce the checks](native_pressure_slab_check.py)

## 9. The backward receiver controls wall location beyond the pressure threshold

Assume \(D\) connected. If \(k^2<\lambda_2(D)\), the two complex native readings \(P_D(\Delta)\) and \(\Delta(-d)\) give a quantitative one-sided wall-distance estimate for every nested soft \(K\). This includes the entire band \(\lambda_1(D)\le k^2<\lambda_2(D)\) where the pressure can diverge by (5). No change in the physical illumination is required.

In addition to the Hermitian identity (1), symmetry of the outgoing kernel gives the complex *bilinear* identity
\[
 \int (S\delta)\delta=\int (S\delta)\sigma_D
   =\int (S\sigma_D)\delta=\int I\delta=-4\pi\Delta(-d).           \tag{7}
\]
Both identities use nesting. Let \(A=\Re S\) and \(B=\Im S\) denote the operators with real kernels. Then \(B\) is positive and
\[
 \left|\int (B\delta)\delta\right|
 \le\int (B\delta)\bar\delta=k\|\Delta\|_2^2
 =\Im P_D(\Delta).
\]
Indeed, the left bilinear form is a multiple of \(\int\widehat\delta(k\omega)\widehat\delta(-k\omega)\), bounded by Cauchy–Schwarz. Write the real and imaginary parts of \(\delta\) as \(u,v\), and set \(\sigma_\theta=u\cos\theta+v\sin\theta\). In the resulting symmetric real two-by-two energy matrix for \(A\), the trace is \(\Re P_D\) and the trace-free information is \(\int (A\delta)\delta\). Its largest eigenvalue is half the sum of the trace and the modulus of that last complex number. Thus, for every real phase angle,
\[
 2\int (A\sigma_\theta)\sigma_\theta\le
 \Re P_D+4\pi|\Delta(-d)|+\Im P_D,
 \qquad k\|T\sigma_\theta\|^2\le\Im P_D.                         \tag{8}
\]
The second estimate follows from \(T\bar\delta(\omega)=\overline{T\delta(-\omega)}\).

Let \(\phi_1\) be the real first Dirichlet eigenfunction of \(D\). On the real supported charge space use one real linear functional
\[
       \ell(\sigma)=\int_D(A\sigma)\phi_1.
\]
For some \(c=c(D,k)>0\) and \(t=t(D,k)\ge0\), on \(\ker\ell\) one has
\[
 c\|\sigma\|_N^2\le \int (A\sigma)\sigma+tk\|T\sigma\|^2 .
\]
This is precisely the compactness proof of §3, restricted to the closed real subspace. For a nonradiating real charge, \(S\sigma=A\sigma\) is real, belongs to \(H^1_0(D)\), and the single orthogonality forces the positive Poincaré gap at \(\lambda_2(D)\). Choose a phase for which \(\ell(\sigma_\theta)=0\), which always exists. On any missed ball \(B_r(p)\), its dual Dirichlet norm is the localized norm of the same phase of the known outer pressure. Define the computable quantity
\[
 L_{\min}(p,r)=\min_{\theta\in[0,2\pi]}
 \|\Re(e^{-i\theta}\sigma_D)|_{B_r(p)}\|_{(H^1_0(B_r(p)),\|\nabla\cdot\|)^*}.
\]
It is the square root of the smaller eigenvalue of the two-by-two local Green energy matrix in the phases of the reference conormal. It is strictly positive on each wall ball. Vanishing would give one real quadrature of the true field with both Dirichlet and Neumann data zero on an open patch. This quadrature would vanish throughout the exterior, contradicting its nonzero incident traveling quadrature at infinity. It is also uniformly positive for \(p\in\partial D\) at every fixed \(r>0\), by compactness and jointly lower semicontinuous compact-test dual norms. It follows that
\[
 K\cap B_r(p)=\varnothing\quad\Longrightarrow\quad
 2cL_{\min}(p,r)^2\le\Re P_D+4\pi|\Delta(-d)|+(1+2t)\Im P_D . \tag{9}
\]
In particular a sequence of nested rivals approaching the measured column uniformly must approach every point of the known outer wall, even if (5) holds along that sequence. The constants and the Green energy use only the known \(D,k,d\). The bound relies on two real pressure phases and one real excluded spectral direction.

**Explicit angle from a containing ball.** Let \(D\subset B_R\), \(\pi<kR<\xi_1=4.493409\ldots\), the first positive zero of \(j_1\). Then (9) holds with any
\[
     t>y_1(kR)/j_1(kR).
\]
Use the ball rather than \(D\) in selecting the excluded real linear functional. For a real source the imaginary part of its outgoing potential is a regular interior Helmholtz solution. After subtracting the regular interior Dirichlet lift from the total potential, the zero-trace remainder is therefore real. The Dirichlet lift exists because the only eigenvalue below \(\xi_1^2/R^2\) is \(\pi^2/R^2\), excluded by the strict lower endpoint. Impose the single real condition that this remainder be orthogonal to the first ball mode. On this subspace the interior zero-trace energy is nonnegative and vanishes only for the zero function. The full boundary lift contributes the positive terms from §3 whenever \(t>\sup_l y_l/j_l\). Here \(j_0<0\), \(j_1>0\), all higher \(j_l>0\), so \(y_1/j_1>y_0/j_0\), while the neighboring ratios strictly decrease from \(l=1\) onward by the Wronskian. This gives the stated angle and strict positivity on the chosen subspace. The identity-plus-compact form makes strict positivity coercive. At \(kR=\pi\) use any slightly larger ball below \(\xi_1\), and at \(kR<\pi\) the angle in §3 already supplies full pressure control.

**At the second eigenvalue.** Suppose \(k^2=\lambda_2(D)\). The same qualitative wall localization holds if on each nonempty open wall patch no real quadrature of \(\sigma_D\) agrees with the conormal of a real \(\lambda_2(D)\)-eigenfunction (allow either sign). To see this, assume the same two complex readings tend to zero with a fixed missed ball. For each candidate choose \(\sigma_{\theta_j}\in\ker\ell\) as above. If their norms are unbounded, normalize to unit norm and pass weakly to a limit. Their far fields tend to zero by (8). Identity plus compactness of \(A\) relative to \(N\) gives at the limit a nonradiating real potential \(W\in H^1_0(D)\), orthogonal to \(\phi_1\), such that
\[
 0\ \ge\ \|\nabla W\|_2^2-k^2\|W\|_2^2+1-\|(-\Delta-k^2)W\|_N^2.
\]
Both terms are nonnegative. Hence the convergence is strong and \(W\) is a nonzero \(\lambda_2\)-eigenfunction. The normalized wall sources vanish in the missed ball in the distributional limit, because their unnormalized local actions are bounded by the true wall pressure. Their field \(W\) solves homogeneous Helmholtz there and vanishes on the exterior portion, contradicting interior eigenfunction continuation. Thus the chosen phases are bounded. Take a weak limit without normalization and also a convergent phase angle. The same decomposition, using (8) and the spectral gap on the orthogonal complement of the ground space, gives a possibly zero eigenfunction \(W\) and strong convergence. The charge \((-\Delta-k^2)W\) on the missed patch is its outer conormal, which would equal the limiting true phase there. This contradicts the local hypothesis, including the zero case by Cauchy uniqueness. The ground-state endpoint \(k^2=\lambda_1(D)\) already lies in the unconditional strict range of (9).
