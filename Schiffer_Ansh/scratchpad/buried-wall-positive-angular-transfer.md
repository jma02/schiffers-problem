# Normalized angular data exclude buried soft obstacles without symmetry

Fix one physical plane wave at \(k>0\), a known outer reference obstacle \(D\), and its measured angular far field. Suppose a bounded smooth reporting domain \(H\) encloses every proposed buried rival. From the measured native continuation to an outward collar of \(\partial H\), take total trace \(f\) and outward derivative \(g\); agreement with a rival's physical solution must hold there. This last condition is automatic when continuing along a path from infinity known to miss the trial enclosure. A strictly nested search may place \(H\) inside or outside the true \(D\). An inaccessible continuation already rules out any rival which would force it along that path.

Choose a regular Helmholtz comparison \(v\) in \(H\) with trace \(f\). At a non-Dirichlet-eigenvalue of \(H\) this is just the empty-interior Dirichlet solution. Small displacements of a reporting boundary are allowed as part of calculation when its neighborhood is accessible. No new physical illumination is sent. Write the measurable residual
\[
 r(x)=g(x)-\partial_\nu v(x),\qquad x\in\partial H.
\]
Let \(C\subset K\subset L\Subset S\Subset H\) be trial inclusions, where \(K\) is any candidate sound-soft solid with connected exterior, \(C\) may be empty, and the fixed separator \(S\) has smooth boundary and connected surrounding collar. Assume
\[
 k^2<\lambda_1^D(H\setminus \bar C).
\]
For a particular known \(K\) it suffices to use its shell \(H\setminus\bar K\) in this inequality instead. No condition is imposed on \(D\)'s spectrum. A thin known surrounding shell therefore works even when the empty \(H\) has many eigenvalues below \(k^2\).

## Positive transfer with a measured normalization

For any phase \(\alpha\) put \(v_\alpha=\Re(e^{-i\alpha}v)\) and similarly \(r_\alpha\). If \(v_\alpha\ge0\) on \(L\), equal data imply that \(r_\alpha\) is either identically zero or strictly positive everywhere on the outer report. In the latter case it obeys the stronger fixed-domain test
\[
 \frac{r_\alpha}{\int_{\partial H}r_\alpha}
 \ \in\ \overline{\operatorname{conv}}\left\{
 \frac{P(\cdot,s)}{\int_{\partial H}P(x,s)\,dS_x}:s\in\partial S\right\},
 \tag{1}
\]
where \(P\) is computed just once on \(H\setminus\bar S\). It sends nonnegative Dirichlet data on \(\partial S\), with zero data on \(\partial H\), to minus the outward derivative on \(\partial H\) for \(\Delta+k^2\). This kernel is smooth and strictly positive on the product of the disjoint boundaries by the positive Dirichlet Green function and the strong boundary point principle. For a smooth kernel this can also be seen by applying the boundary point principle first in the source variable to the Green function and then in the target variable to its positive Poisson kernel. Both follow from the displayed first-eigenvalue condition. Smoothness of the cuts suffices for the corresponding regularity of the kernel used in each receiver.

Indeed \(w=v_\alpha-\Re(e^{-i\alpha}U_K)\) solves Helmholtz in \(H\setminus\bar K\), with values zero at the report and \(v_\alpha\ge0\) on the buried wall. Domain monotonicity and testing its negative part give \(w\ge0\). If nonzero, it is positive throughout the connected fluid there, and its trace is positive on the separator. Consequently \(r_\alpha(x)=\int_{\partial S}P(x,s)w(s)\,dS_s\). Normalize this positive integral by its measured total mass to obtain (1). More generally, even when no global rotation yields nonnegativity, each \(r(x)\) is an integral of the complex values \(v(y)\), \(y\in\partial K\), against the strictly positive joint-boundary transfer kernel of \(H\setminus\bar K\). This imposes membership in their complex convex cone.

Every real receiver \(h\), including any angular harmonic or numerical eigenfunction of a nonsymmetric reporting wall, therefore satisfies
\[
 \min_{s\in\partial S}\frac{\int hP_s}{\int P_s}
 \ \le\ \frac{\int h r_\alpha}{\int r_\alpha}
 \ \le\ \max_{s\in\partial S}\frac{\int hP_s}{\int P_s}.
\]
Unlike a coefficient estimate with an unknown buried conormal norm, the normalizer is part of the one measured column. Choosing joint vector-valued receivers gives the full ordinary convex hull of their normalized response vectors. For two distinct outer marks the analogous ratios are between the minimum and maximum of \(P(x,s)/P(x',s)\), since the denominator is positive. These statements apply to actual arbitrary-shaped sound-soft candidates in the specified enclosure.

## A bounded complex convex set when the comparison wraps all phases

There is also a sign-independent test. Suppose the fixed cuts \(C,L\) are smooth (omit \(C\) if empty), with the relevant guard connected. Solve \((-\Delta-k^2)\chi=0\) in \(H\setminus\bar C\) with constant boundary data one. The known spectral gap gives \(\chi=1+k^2(-\Delta_D-k^2)^{-1}1\ge1\). In \(H\setminus\bar L\) solve
\[
 \nabla\cdot(\chi^2\nabla a_L)=0,\qquad a_L|_{\partial H}=0,\quad a_L|_{\partial L}=1.
\]
Define the compact convex subset of the complex plane
\[
 V=\operatorname{conv}\big(\{0\}\cup\{v(y)/\chi(y):y\in\bar L\setminus\operatorname{int} C\}\big).
\]
At each separator point there is the *complex*, simultaneous restriction
\[
 (v-U_K)(s)\in \chi(s)a_L(s)V. \tag{2}
\]
Indeed \(w=(v-U_K)/\chi\) satisfies \(\nabla\cdot(\chi^2\nabla w)=0\) in \(H\setminus\bar K\), with zero outer values and boundary data \(v/\chi\) on the buried wall. In this real uniformly elliptic Dirichlet problem evaluation is integration against a positive measure of total mass one over both boundaries. Equivalently its positivity, constant preservation and boundedness give this representation by the Riesz theorem. The portion of its mass on \(\partial K\) equals the solution \(a_K\) with inner data one and outer data zero. On \(H\setminus\bar L\), comparison shows \(0\le a_K\le a_L\), since \(a_K\le1\) everywhere. The positive integral of the complex values lies in \(a_K V\subset a_L V\), proving (2). Only elliptic comparison is being used.

For a complex receiver \(\psi\) put \(P^*\psi(s)=\int_{\partial H}P(x,s)\psi(x)\,dS_x\) and \(h_V(z)=\max_{u\in V}\Re(\bar z u)\). Then
\[
 \Re\int_{\partial H}\bar\psi\,r\,dS
 \le\int_{\partial S}\chi(s)a_L(s) h_V(P^*\psi(s))\,dS_s. \tag{3}
\]
All factors are fixed by the measured column, auxiliary empty guard, and known trial brackets. Maximizing over a constant phase gives a modulus estimate; retaining the support function tests full complex amplitude and any finite bank jointly. In the concentric planar case below this implies, without any positivity hypothesis on \(v\),
\[
 |\widehat r(n)|\le\frac{2}{\pi R b_{|n|}(s)},\max_{u\in V}|u|\,\frac{1}{2\pi}\int_0^{2\pi}\chi(s,\theta)a_L(s,\theta)\,d\theta.
\]
In particular its high-mode exponential coefficient includes no unknown interior norm. For any \(kR\), concentric \(C=B_c\subset H=B_R\) satisfy the planar spectral assumption if \(\pi^2/(R-c)^2-1/(4c^2)>k^2\), by the one-dimensional Dirichlet bound after conjugating the radial mode by \(\sqrt r\). Neither the actual candidate nor the true outer wall need have that symmetry. One can also let the separator approach \(\partial L\) in (3), although an intermediate cut can make the convex bound and numerical kernel easier to evaluate.

## An explicit circular angular filter and joint moment test

For planar concentric reporting cuts of radii \(s<R\), let
\[
 b_n(s)=J_n(ks)Y_n(kR)-Y_n(ks)J_n(kR),\qquad n\ge0.
\]
At the given subcritical collar all \(b_n(s)>0\): each radial solution with endpoint value zero and derivative \(-2/(\pi R)\) at \(R\) is positive down to \(s\) by separation and the lowest annular eigenvalue. The Fourier multiplier of the transfer is \(2/[\pi R b_n(s)]\) with circle-average Fourier conventions; this follows from the Bessel Wronskian at \(R\). If \(r_\alpha\ne0\), the moments
\[
 m_n=\frac{b_{|n|}(s)\,\widehat r_\alpha(n)}{b_0(s)\widehat r_\alpha(0)}
\]
are precisely the normalized moments of the positive separator trace \(w(s,\cdot)\). In particular each finite Hermitian Toeplitz matrix \((m_{i-j})_{0\le i,j\le N}\) is positive definite by integration of the squared modulus of a nonzero polynomial. Even one harmonic gives
\[
 \frac{|\widehat r_\alpha(n)|}{\widehat r_\alpha(0)}
 \le \frac{b_0(s)}{b_n(s)}
 = \pi b_0(s)n(s/R)^n[1+O_{k,s,R}(1/n)]\qquad(n\to\infty).
\]
The asymptotic follows from fixed-argument Bessel expansions at order \(n\). No rotational invariance of the obstacle or its illumination is used here; only the two virtual reports are circles. Arbitrarily large \(kR\) is allowed when the known mandatory core \(C\) gives the spectral gap above. [Bessel fixed-argument expansions](https://dlmf.nist.gov/10.19), [Wronskians](https://dlmf.nist.gov/10.5)

## A genuine nonsymmetric soft example in which positivity alone passes

At any prescribed \(k\) take the fixed centered planar reporting disk \(H=B_R\) with \(kR<1\), \(C=\varnothing\). Start with a true concentric soft disk \(D=B_a\), \(a\) sufficiently small and positive. The true far field and its values and derivatives on the report tend to zero after subtraction of the incident wave as \(a\downarrow0\) by the cylindrical partial-wave formula. The regular comparison \(v\) thus tends uniformly to the physical plane wave on compact subsets of \(H\). For every sufficiently small \(|\alpha|\), \(v_\alpha>0\) on the whole small true disk and on a neighborhood of its center. Applying the preceding maximum principle directly with the *true* obstacle gives \(r_\alpha>0\) on the reporting circle. The unnormalized sign test passes with strict margin.

Some arbitrarily small choice of \(\alpha\) makes the dipole coefficient of \(r_\alpha\) nonzero. Indeed the complex physical residual for the incident angular cosine dipole has nonzero coefficient. The true disk scatters this mode with factor \(-J_1(ka)/H_1^{(1)}(ka)\ne0\) at sufficiently small positive \(ka\). The report's outgoing-minus-regular derivative factor is nonzero by the radial Wronskian, since \(J_1(kR)\ne0\). A nonzero complex cosine coefficient can have real projection zero at only two phase angles modulo \(2\pi\). Fix a small \(\alpha\) avoiding these angles. For \(s\downarrow0\), \(b_0(s)/b_1(s)=O_{k,R}(s|\log s|)\to0\) because both \(J_0(kR)\) and \(J_1(kR)\) are positive. Choose and fix \(s<a/2\) sufficiently small that the measured positive residual strictly violates the normalized first harmonic bound. Therefore **every** candidate compactly contained in \(B_{s/2}\) is excluded by this angular test. The true obstacle strictly encloses this entire trial region.

The strict positivity and strict first-harmonic margin persist under sufficiently small smooth analytic perturbations of the true wall by continuity of the physical exterior Dirichlet problem, boundary data on the fixed disjoint report, and the regular interior comparison. Such perturbations include strictly convex nonsymmetric ovals with no reflection or rotational symmetry, for instance a sufficiently small nonzero radial graph with both \(\cos2\theta\) and \(\cos(3\theta+\pi/7)\) and an arbitrarily small generic additional smooth analytic perturbation. An explicit way to guarantee trivial Euclidean symmetry, if desired, is to prescribe the support function \(a[1+\epsilon(\cos2\theta+\cos(3\theta+\pi/7))]\): its first harmonics vanish, so its Steiner point is the origin and any symmetry fixes that point. The unequal Fourier degrees rule out nonidentity rotations, and their phases admit no common reflection axis. Its positive radius of curvature follows from \(h+h''>0\) at small \(|\epsilon|\). For each of these true ovals the same \(H,S,L,\alpha\) and scalar angular certificate work. This is a class of analytic examples, with no asserted numeric value of the perturbation radius or of \(s\).

## An explicit three-dimensional physical gap

In units \(k=1\), use the reporting sphere \(R=1\), the true soft sphere \(a=1/4\), the test separator \(s=1/1000\), and quadrature \(\alpha=1/8\). Define
\[
 M=\frac{\int_{S^2}(d\cdot\omega)r_\alpha(\omega)\,d\omega}{\int_{S^2}r_\alpha(\omega)\,d\omega}.
\]
The true measurement has \(M>0.005\); every matching candidate compactly inside \(B_s\) would have \(|M|<0.004\). Pure positivity on the reporting sphere passes strictly. The following elementary estimates establish both bounds and their signs.

First the true scattered trace on the report has modulus less than \(0.292\). Its monopole has exact magnitude \(\sin a\). For the higher degrees, \(|j_n(a)|\le a^n/(2n+1)!!\) by the positive-weight integral for \(j_n\). Also \(|h_n(a)|\ge(2n-1)!!/a^{n+1}\) by the leading positive coefficient of \(z^2|h_n(z)|^2\), and \(|h_n(1)|\le e(2n-1)!!\) by the finite Hankel expansion. For the last bound the absolute ratio of coefficient \(n-l\) to the leading coefficient is bounded by \(1/l!\), using \((n-r)/(2n-r)\le1/2\). The outgoing response of degree \(n\) is proportional to \(j_n(a)h_n(1)/h_n(a)\); with its \(2n+1\) multiplicity and \(|P_n|\le1\) the tail is bounded by \(ea\sum_{n\ge1}a^{2n}/(2n-1)!!\le ea(e^{a^2}-1)\). Adding \(\sin a\) proves the assertion. On the report the incident quadrature is at least \(\cos(1+1/8)>0.43\). Since \(1<\lambda_1(B_1)=\pi^2\), its regular comparison therefore satisfies \(v_\alpha>0\) all over the ball. Both the true case and any hypothetical contained rival must have positive residual by the maximum principle. [Spherical Hankel formulas](https://dlmf.nist.gov/10.49), [positive finite modulus polynomial](sphere-transport-radius.md)

For the true sphere, expansion of the incident plane wave gives the Legendre coefficient of the full complex residual at \(R=1\) as \(-i(2n+1)i^n T_n/[j_n(1)]\), where \(T_n=j_n(a)/h_n(a)\). This follows by subtracting the regular interior multiplier from the outgoing radial derivative and using \(j_n h_n'-j_n'h_n=i\) at one. With \(B=(\sin a-a\cos a)/(\cos a+a\sin a)\), direct substitution gives
\[
 M=\frac{B^2\cos\alpha+B\sin\alpha}{1+B^2}\frac{\sin1}{j_1(1)\sin a\cos(a+\alpha)}.
\]
Indeed \(T_0=i e^{-ia}\sin a\) and \(T_1=(B^2+iB)/(1+B^2)\). For the lower bound, \(1/210<B<1/100\): bound the numerator \(\int_0^a t\sin t\,dt\) between \((1-a^2/6)a^3/3\) and \(a^3/3\), and the denominator between \(1-a^2/2\) and \(1+a^2\). Now use \(\sin\alpha>1/9\), \(\sin1>5/6\), \(0<j_1(1)\le1/3\), and \(\sin a<a\) in the displayed moment to obtain \(M>0.005\).

For a rival inside \(B_s\), repeat the annular transfer argument using spherical \(b_n(s)=j_n(s)y_n(1)-y_n(s)j_n(1)\). The average and first directional moment transfer by the respective factors \(1/b_0,1/b_1\), and a nonnegative port trace has absolute first moment at most its mean. Here \(b_0(s)=\sin(1-s)/s<1/s\). Also \(j_1(1)>5/18\), \(|y_1(1)|\le2\), \(j_1(s)\le s/3\) and \(-y_1(s)\ge(1-s^2/2)/s^2\). Therefore \(b_1(s)>1/(4s^2)\) and \(|M|\le b_0/b_1<4s=0.004\). Direct evaluation gives \(M\approx0.00790152\) and \(b_0/b_1\approx0.00279222\); the strict bounds used only the inequalities above. For any prescribed \(k>0\), rescale the three physical radii by \(1/k\). The strict true margin and the positive report survive sufficiently small nonspherical analytic perturbations, including convex perturbations having no rigid symmetry. The size of that perturbation neighborhood is unquantified. The measurement tests inclusion in this specific deep core, irrespective of the actual rival's geometry or components.

**What worked.** A real projection with controlled sign on the trial set gives a measured normalization and a positive angular mixture. The positive scalar comparison \(\chi\) gives a second, absolute bound for arbitrary complex phases. These yield an actual candidate exclusion and calibrated exponential harmonic bounds independent of shape and conormal size, including at a high prescribed frequency in a thin subresonant collar.

**What failed.** When the fixed or candidate-filled reporting shell is beyond its first Dirichlet resonance, its Poisson transfer need not be positive. When the empty comparison wraps around zero in complex phase on the trial set, the sign hypothesis may also fail. The receiver bound does not prove all buried rivals impossible for a general analytic reference. A [lossless finite-rank countertest](buried-wall-smoothing-countertest.md) explains why angular asymptotics and reciprocity alone cannot supply this missing local-wall information.
