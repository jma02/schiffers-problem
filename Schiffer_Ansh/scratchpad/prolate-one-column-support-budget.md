# A prolate spheroidal support test from one measured plane wave

Use the three-dimensional far-field convention \(w(r\omega)=e^{ikr}F(\omega)/r+O(r^{-2})\). The data consist of the scattered field's complex pattern for a single incident plane \(I=e^{ikd\cdot x}\), with \(k>0\) and fixed \(d\). A candidate \(K\) may have any finite number of smooth sound-soft components and connected exterior. Translate and rotate the coordinate frame to the proposed foci, normalizing the incident scalar to one at the new origin. For an origin \(z\), the transformed pattern acquires the factor \(e^{ikz\cdot(\omega-d)}\).

## Experiment 1. What the prolate Picard sum detects

Put the two foci at \(\pm f e_3\), \(f>0\), \(c=kf\), \(P(t)=t^2-1\), and
\[
 X(t,\omega)=f\big(\sqrt{P(t)}\omega_1,\sqrt{P(t)}\omega_2,t\omega_3\big).
\]
Write \(E_t\) for the solid bounded by this surface. Its long semiaxis is \(ft\) and its minor semiaxes are \(f\sqrt{t^2-1}\). Use real orthonormal spheroidal angular functions \(\Phi_j\) on \(S^2\), indexed by \((n,m)\) and sine/cosine multiplicity. They diagonalize \(-\Delta_{S^2}+c^2\omega_3^2\), with eigenvalue \(\lambda_j\), and squared axial angular momentum. In particular \(\Phi_j(-\omega)=(-1)^n\Phi_j(\omega)\). Let \(J_j,Y_j\) be the conventional first and second kind prolate radial functions, and \(O_j=J_j+iY_j\). The normalization conditions are
\[
    J_jY_j'-J_j'Y_j=\frac1{cP},\qquad
    O_j(t)\sim(-i)^{n+1}\frac{e^{ict}}{ct}.
\]
Write \(F_j=\int F\Phi_j\), \(b_j=k i^{n+1}F_j\). Then \(w=\sum_jb_jO_j(t)\Phi_j\) near infinity. [NIST radial functions, asymptotic and Wronskian](https://dlmf.nist.gov/30.11) · [NIST coordinates and separated Dirichlet spectrum](https://dlmf.nist.gov/30.13)

For every \(t>1\), including interior Dirichlet eigenfrequencies of \(E_t\), the exact criterion for an outgoing Helmholtz continuation to the exterior of \(E_t\) with locally finite \(H^1\) energy up to its wall is
\[
             \sum_j (1+\lambda_j)^{1/2}|b_j O_j(t)|^2<\infty.                 \tag{1}
\]
Necessity follows from \(H^{1/2}\) trace and separation in the exterior. Conversely the indicated coefficients define an \(H^{1/2}\) trace since the smooth angular elliptic operator defines equivalent Sobolev norms. Solve the exterior Dirichlet problem with that trace. Each outgoing radial factor has nonzero boundary value by the Wronskian, so each mode of the solution has its prescribed far coefficient. The far-field remainder vanishes by orthogonality. Rellich identifies the resulting field with the measured germ. If a soft \(K\subseteq\overline E_t\) realizes the data, its exterior solution provides such a continuation. Divergence therefore excludes every such \(K\), including geometries unrelated to spheroids. Convergence supplies a continuation and by itself does not identify a physical wall.

The plain far map of a monopole layer with density \(\Phi_j\,d\omega\) multiplies by \(ikJ_j(t)\) before the outgoing radial mode. In fact the coordinate derivative jump obeys \(-fP[\partial_t w]=\Phi_j\) and continuity plus the Wronskian gives the factor. A single-layer-only inversion would discard any mode with \(J_j(t)=0\); (1) avoids that artificial obstruction. This is the prolate diagonal realization of the single-pattern range test. The earlier theorem characterizing an actual confocal ellipsoid assumes a stronger factorial-squared pattern decay, a separate hypothesis. [Potthast, Sylvester and Kusiak on the range test](https://sites.math.washington.edu/~sylvest/papers/rangetest.pdf) · [Earlier ellipsoid characterization](ellipsoidal-data-test.md)

## Experiment 2. A necessary finite-dimensional budget for an arbitrary hidden solid

Fix a test size with \(k^2<\lambda_1(E_t)\). In \(E_t\), compare one real projection \(u=\operatorname{Re}(e^{-i\theta}(I+w))\), extended by zero across the candidate \(K\), with the unconstrained Helmholtz solution \(u^0\) with the same outer trace. The difference in Dirichlet energies equals the quadratic form of \(u-u^0\in H^1_0(E_t)\). It is strictly positive if \(K\) is nonempty. Equality would give \(u=u^0=0\) on an open part of \(K\), hence \(u^0=0\) throughout by unique continuation, while the physical \(u\) continues in the connected exterior to an incident cosine with nonzero amplitude at infinity. If a candidate wall touches the boundary of the test region, apply the argument on a slightly larger confocal region and pass inward, or use zero extension before integrating; the finite exclusions below also follow by an outer limit.

The regular plane coefficients are \(a_j=4\pi i^n\Phi_j(d)\), so \(I=\sum_j a_jJ_j(t)\Phi_j\). To verify the normalization project the incident plane onto one real angular mode: the regular radial equation leaves a multiple of \(J_j\); the outgoing and incoming stationary-phase terms on sending \(t\) to infinity determine that multiple. The displacement \(X(t,\omega)-ft\omega=O(t^{-1})\) with all angular derivatives only changes the stationary-phase remainder. The projected real field is
\[
 u=\sum_j(p_j J_j+q_jY_j)\Phi_j,\qquad
 p_j=\operatorname{Re}[e^{-i\theta}(a_j+b_j)],\quad
 q_j=-\operatorname{Im}[e^{-i\theta}b_j].
\]
The unconstrained interior Dirichlet-to-Neumann map has coordinate multiplier \(J'_j/J_j\). Using \(dS\,\partial_\nu=fP\,d\omega\,\partial_t\), Green's identity gives
\[
 Q_\theta(t)=\frac1k\sum_j\left(p_jq_j+\frac{Y_j(t)}{J_j(t)}q_j^2\right)>0.       \tag{2}
\]
For strict containment \(u\) is analytic in the full collar, giving smooth Cauchy traces and validating the formula by truncation. Monotonicity also gives a useful partial-mode subtraction. If \(t<s\) and \(k^2<\lambda_1(E_s)\), then \(J_j\) has no zero on \([t,s]\). Whenever the field extends across the whole exterior with the indicated Cauchy traces,
\[
 k[Q_\theta(s)-Q_\theta(t)]
       =\sum_j q_j^2\int_t^s\frac{d\xi}{c(\xi^2-1)J_j(\xi)^2}.               \tag{3}
\]
Every discarded mode on the right has nonnegative contribution. Given \(Q_\theta(s)\), a finite partial sum greater than \(kQ_\theta(s)\) rules out every \(K\subseteq\overline E_t\). In applying (3) one may suppose such a \(K\) exists for contradiction and use a strictly intermediate radius, so its native traces are smooth.

Even when \(kf\) is large, a fixed pair of foci admits \(s>1\) with \(k^2<\lambda_1(E_s)\), by a one-dimensional Dirichlet interval bound in any transverse direction. If (1) fails there, a hidden obstacle inside any smaller member is already impossible. If it passes, use a slightly larger still-subcritical radius to evaluate the smooth Cauchy data in (3). Some \(b_j\ne0\) since a vanishing scattered field leaves the nonzero incident plane on the soft wall. Select \(\theta\) with \(q_j\ne0\). The integral in (3) diverges as \(t\downarrow1\): the plane projection formula at an incident direction maximizing \(|\Phi_j|\) gives \(|J_j(\xi)|\le1\) for all real \(\xi>1\). Thus the data exclude all sufficiently slender confocal guards of any fixed focal length, using only one measured incidence. The maximizing direction is used in an identity about the known special function; its scattered pattern is never requested.

## Experiment 3. A forward-only waist bound and its stronger phase-resolved version

For \(kR<\pi/2\) the real fundamental kernel \(\cos(k|x-y|)/(4\pi|x-y|)\) is positive definite on real smooth surface charges supported in \(B_R\). To check this, let \(v\) be the real potential. Outside \(B_R\) its spherical harmonic of degree \(l\) is proportional to \(y_l(kr)\), by the real part of the outgoing addition formula. For \(0<x<\pi/2\) write \(g_l=-x y_l(x)\). Then \(g_0=\cos x>0,\ g_1/g_0=1/x+\tan x>x\). Inductively \(g_{l+1}/g_l=(2l+1)/x-g_{l-1}/g_l\ge(l+1)/x\ge x/(l+1)\) for \(l\ge1\). Therefore \(x y_l'/y_l\le-1\) by the spherical derivative recurrence, including \(l=0\) directly. Integrating the potential against its own charge controls from below the real Robin form
\[
 \int_{B_R}(|\nabla v|^2-k^2v^2)+R^{-1}\int_{\partial B_R}v^2.
\]
This is strictly positive on nonzero \(v\), since the first Robin eigenvalue is \((\pi/(2R))^2\), with positive radial ground state \(\sin(\pi r/(2R))/r\). A nonzero charge gives a nonzero potential by the distributional Helmholtz equation.

Apply this to the charge \(\Phi_j\,d\omega\) on \(\partial E_s\) for \(1<s<\pi/(2c)\), with \(fs<R<\pi/(2k)\). The layer diagonal found above then has real part \(-kJ_j(s)Y_j(s)>0\). Thus every \(Y_j(s)/J_j(s)<0\), without an angular-order cutoff. Set
\[
 C_\theta=-\tfrac12\operatorname{Im}\{4\pi ikF(d)+e^{-2i\theta}
                [\,4\pi ikF(-d)-k^2\textstyle\int_{S^2}F(\omega)F(-\omega)\,d\omega\,]\}.
\]
This equals \(\sum_jp_jq_j\): expand the real and imaginary parts using
\(\sum_j\overline a_jb_j=4\pi ikF(d),\
 \sum_j a_jb_j=4\pi ikF(-d),\
 \sum_j b_j^2=-k^2\int F(\omega)F(-\omega)\).
Those relations use round-measure orthonormality, angular parity and the real angular basis. For \(1<t<\pi/(2c)\) the finite exclusion test is
\[
        \sum_{j\in L}\frac{-Y_j(t)}{J_j(t)}
               [\operatorname{Im}(e^{-i\theta}b_j)]^2<C_\theta             \tag{4}
\]
for every finite set \(L\) and real \(\theta\) if the obstacle is strictly inside \(E_t\). Strict violation excludes even closed containment by perturbing \(t\) outward. All weights and projections are available from angular integrals and scalar radial functions. The phase optimization is a two-by-two real symmetric matrix test.

The same Wronskian and \(|J_j|\le1\) yield a uniform lower bound for all the weights. For \(t<s<\pi/(2c)\),
\[
          -Y_j(t)/J_j(t)>L(t,s):=\frac1{2c}\log\frac{(s-1)(t+1)}{(s+1)(t-1)}.
\]
Therefore \(C_\theta\ge L(t,s)\,k^2[\|F\|^2+
\operatorname{Re}(e^{-2i\theta}\int F(\omega)F(-\omega)\,d\omega)]/2\) is necessary for closed containment. Taking orthogonal phases and letting \(s\uparrow s_*=\pi/(2kf)\) gives the forward-only condition
\[
          L(t,s_*)\le\frac{-4\pi\operatorname{Re}F(d)}{k\|F\|^2}
                    =-\frac{\operatorname{Re}F(d)}{\operatorname{Im}F(d)}.             \tag{5}
\]
The last step is the optical theorem for a sound-soft obstacle in the stated far convention. Since \(F(d)\) does not change under translations of the obstacle, (5) applies at every center and axis. If \(H=-\operatorname{Re}F(d)/\operatorname{Im}F(d)\) is nonnegative and \(kf<\pi/2\), define \(A=(s_*-1)e^{-2cH}/(s_*+1)\). Then every prolate guard containing a realization has \(t\ge(1+A)/(1-A)\), equivalently minor semiaxis at least \(2f\sqrt A/(1-A)\). For \(t\ge s_*\) that bound is automatic. If \(H<0\) every such guard with \(t<s_*\) is excluded. It is the finite weights in (4) which can exploit the orientation of the proposed foci; (5) is a weaker orientation-independent consequence.

## Experiment 4. A finite angular test which strengthens the forward-only bound

Use the plane-wave expansion from Experiment 2 on two round angular spheres. The kernel \(\exp(ikd'\cdot X(\xi,\omega))\) has unit modulus, and in the two variables its expansion is \(\sum 4\pi i^nJ_j(\xi)\Phi_j(\omega)\Phi_j(d')\). Its squared Hilbert–Schmidt norm is \((4\pi)^2\). Parseval therefore gives \(\sum_j J_j(\xi)^2=1\) at all real \(\xi>1\). It follows for every finite angular set \(L\) that
\[
 \sum_{j}\frac{q_j^2}{J_j(\xi)^2}\ \ge\ \left(\sum_{j\in L}|q_j|\right)^2.
\]
The same applies with \(|b_j|\) after summing the two phase energies. Therefore for \(1<t<s_*=\pi/(2kf)\), plus the preceding definitions,
\[
 L(t,s_*)\left(\sum_{j\in L}|F_j|\right)^2
                \ \le\ -4\pi\,\operatorname{Re}F(d)/k.                       \tag{6}
\]
This retains the center and axis. The bound \(\sum_{j\in L}|F_j|\) can be replaced by the sum of any collection of disjoint invariant block \(L^2\)-norms, using arbitrary finite projections within each block. In particular squared axial angular momentum, real cosine/sine and inversion parity produce blocks common to the ordinary and spheroidal harmonics. Thus ordinary spherical moments can supply the entire left side estimate. This also avoids numerically dividing by small radial functions. One can recover the phase-specific version by replacing \(|b_j|\) by \(|q_j|\) and the total budget by \(C_\theta\). In all cases the supremum over finite sets is justified by positivity.

There is also an all-centers, all-orientations improvement using intensities. Set \(S=\int |F|^2,\ A=\int |F(\omega)||F(-\omega)|\), and \(T=\int\omega |F(\omega)|^2\). If \(g_\pm\) are the norms in the two parity blocks at any shifted center, then
\[
 (g_++g_-)^2\ge S+\sqrt{S^2-A^2}\ge S+|T|.
\]
Indeed \(g_+^2-g_-^2=\operatorname{Re}\int F_z(\omega)\overline{F_z(-\omega)}\) has absolute value at most \(A\), and \(g_+^2+g_-^2=S\). For every real unit \(e\), write \(2e\cdot T=\int(e\cdot\omega)(|F(\omega)|^2-|F(-\omega)|^2)\) and apply Cauchy–Schwarz to the factors \(|F(\omega)|\pm|F(-\omega)|\). Consequently the forward-only denominator \(S\) may be replaced by \(S+|T|\) or the stronger expression \(S+\sqrt{S^2-A^2}\) in an exclusion uniform over all test poses.

For a physical example set \(k=1\), illuminate the unit soft ball, and test focal half-length \(f=1.2\). The Mie formula is \(F(\omega)=\sum (2l+1)h_l P_l(d\cdot\omega)\), \(h_l=i j_l(1)/(j_l(1)+i y_l(1))\). The recurrence bound above gives \(|y_l(1)|\ge \cos(1)l!>l!/2\) and the real spherical Bessel integral gives \(|j_l(1)|\le1/(2l+1)!!\). Hence all omitted forward terms beyond \(l=15\) sum in modulus to less than \(4.585\,10^{-27}\). The enclosed forward value is
\[
           -1.16875306681156782692675578+0.84560946240529676640421148i
\]
with real and imaginary errors below \(9\,10^{-27}\). At any center and axis (5) requires the minor semiaxis to exceed \(0.16798887\). Using the measured intensity moment gives \(|T|=3.36592938970459\) to within \(10^{-13}\), and the all-centers, all-axes minor semiaxis bound improves to \(0.25185447\). Here \(d\cdot T=8\pi\sum(l+1)\operatorname{Re}(h_l\overline h_{l+1})\) by the Legendre recurrence; the far angular Taylor tail controls the omitted intensity contributions as in the verifier. At the known center, compute the invariant-block weights from ordinary degrees \(0\) through \(15\). If \(\mu\) is the cosine of the angle between illumination and proposed axis, the degree-\(l\) contribution in real cosine order \(m\), with azimuth chosen to put \(d\) in the principal meridian, is
\[
 4\pi(2-\mathbf1_{m=0})(2l+1)|h_l|^2
    \frac{(l-m)!}{(l+m)!}|P_l^m(\mu)|^2 .
\]
Sum these nonnegative quantities separately for each \(m,l\bmod2\), then add their square roots. For \(\mu=1\) the resulting lower bound on the spheroidal coefficient \(\ell^1\) norm is \(4.29361912\), implying from (6) that the minor semiaxis exceeds \(0.34431609\). For \(\mu=0\) the sum exceeds \(4.41346972\) and the minor semiaxis exceeds \(0.36320098\). The enclosing balls of these guards have radius greater than \(1.2\), larger than the true radius. Moreover the physical soft-ball series extends on every punctured annulus, since its angular coefficients have two factorial powers of decay before inward propagation. Thus (1) converges on every proposed centered prolate guard. The finite budget rejects core sizes which both of those other checks accept. The exact true radius one is larger than each new lower bound. [Directed-interval ball calculation](prolate-forward-waist-ball.py)

## Experiment 5. Where the positivity cutoff can be improved

For a fixed \(f,k\), any \(s>t\) can replace \(s_*\) in (5) and (6) if \(k^2<\lambda_1(E_s)\) and \(Y_j(s)/J_j(s)\le0\) for every angular mode. More generally the explicit ratio bound \(M\ge\sup_jY_j(s)/J_j(s)\) replaces \(L\) by the difference \(L-M\) in the modewise estimate (for the \(\ell^1\) estimate subtract \(M\sum |b_j|^2\) separately in the budget). This sufficient condition uses the radial multipliers of the test pencil. Below the first interior Dirichlet pole the ratio of each mode increases continuously because its derivative is \(1/(cP J_j^2)>0\). The first zero of any second-kind mode is precisely the first obstruction to keeping every ratio nonpositive there, provided every initial ratio is negative. A claim that some specified mode crosses first requires a separate ordering argument.

The simple universal threshold \(kR=\pi/2\) is sharp for the real-layer proof on a whole sphere: at equality its constant surface charge has zero real potential on the sphere, and just above equality the monopole real eigenvalue is negative. Every genuinely prolate test pencil with \(kf<\pi/2\) admits a strictly larger short interval of positive real-layer operators. At \(R=\pi/(2k)\), the real potential of a charge on the prolate boundary in \(\overline B_R\) has zero spherical mean trace on \(\partial B_R\), since the exterior degree-zero coefficient is proportional to \(y_0(kR)=0\). The higher degrees still satisfy \(k y_l'(kR)/y_l(kR)\le-1/R\) by the same recurrence and a limit. Consequently the potential energy controls the previous Robin form, with zero mean wall trace eliminating its one-dimensional radial nullspace. A zero value forces the potential to vanish in \(B_R\), and the distributional equation forces every charge on the part of the prolate surface in \(B_R\) to vanish. Only two tips touch \(\partial B_R\); densities in \(H^{-1/2}\) on a two-dimensional surface have no point-supported distributions, so the charge is zero everywhere. Equivalently this follows first for a null eigenfunction, which is smooth by ellipticity. The real single layer is an elliptic operator of order minus one with the same positive principal symbol as the Laplace single layer; relative to the latter it is identity plus compact. Strict positivity and zero nullspace at this \(R\) imply coercivity in \(H^{-1/2}\). Pulling the operators back to the fixed parameter sphere makes them continuous in \(s\) in the corresponding operator norm. Also \(k^2<\lambda_1(E_s)\) stays strict here by domain monotonicity in \(B_R\), whose Dirichlet threshold is \(kR=\pi\). Thus some nonzero increase of the reference \(s\) beyond \(s_*\) preserves both requirements. The numerical amount of that improvement has not been certified here.

## Experiment 6. An explicit reference beyond the first real-kernel sign change

In the spherical harmonic basis, only finitely many modes lose the real-kernel sign in a larger enclosing ball. Let \(1<t<s,\ R=fs,\ x=kR<\pi\), and let \(P_l\) now denote round spherical harmonic projection of degree \(l\) on the observation sphere. Set \(M_l=[y_l(x)/j_l(x)]_+\). Since \(x<\pi\), all regular \(j_l\) stay positive on \((0,x]\) by the first Dirichlet eigenvalue of the ball. Only finitely many \(M_l\) are positive by the fixed-argument large-order Bessel asymptotics. The following strengthens (6) by allowing \(s\) to vary up to \(\pi/(kf)\), at the price of finitely many round projections:
\[
 L(t,s)\left(\sum_{j\in L}|F_j|\right)^2\ \le\
      -4\pi\operatorname{Re}F(d)/k+\sum_l M_l\|P_lF\|_2^2 .                 \tag{7}
\]
To prove positivity on sources supported in \(B_R\), add the kernel
\[
 k\sum_{l,m}M_l\,j_l(k|v|)j_l(k|w|)Y_{lm}(\widehat v)Y_{lm}(\widehat w)
\]
to \(\cos(k|v-w|)/(4\pi|v-w|)\), with real orthonormal round harmonics. In each angular mode the outside radial factor changes from \(-y_l\) to \(M_lj_l-y_l\). Enlarge \(M_l\) by a positive \(\epsilon\) for the finitely many indices where that factor is zero at \(R\). Integrating the potential against its source gives a sum of radial interior Helmholtz energies minus wall terms. Writing the interior radial potential as \(j_l(kr)v_l(r)\) transforms each into a nonnegative integral of \(r^2 j_l(kr)^2|v_l'|^2\) and a boundary term with coefficient
\[
 R^2 k\left(\frac{j_l'(x)}{j_l(x)}
       -\frac{M_lj_l'(x)-y_l'(x)}{M_lj_l(x)-y_l(x)}\right)
   =\frac{R^2k}{x^2j_l(x)(M_lj_l(x)-y_l(x))}>0.
\]
Let \(\epsilon\) decrease to zero. One may use a slightly larger ball and pass to its limit if the charge touches it at the two tips. The same argument applies sesquilinearly to complex charges.

Apply the modified kernel to a finite prolate surface density \(v=\sum_{j\in A}b_j\Phi_j/J_j(s)\) in round parameter measure. Its unmodified quadratic form is \(-k\sum_{j\in A}(Y_j(s)/J_j(s))|b_j|^2\) by the jump formula. Its far pattern as a monopole layer is \(ikF^{(A)}\), where \(F^{(A)}\) keeps the same finite prolate indices. The spherical-moment addition from the modified kernel is \(k^3\sum_lM_l\|P_l F^{(A)}\|^2\): the Fourier transform of a surface density on the observation sphere has degree-\(l\) moments \(4\pi(-i)^l\) times its regular spherical source moments, and the outgoing layer uses \(1/(4\pi)\) times that Fourier transform. If a candidate is within \(\overline E_t\), its field has smooth Cauchy traces at \(s\), and the unmodified sum converges there by (2) and the absolutely convergent \(p_jq_j\) series. The finite spherical addition converges as \(A\) exhausts the basis by \(L^2\) convergence of \(F^{(A)}\). This bounds the full signed term at \(s\). Insert that estimate in (3), sum orthogonal quadratures, and use the Hilbert–Schmidt bound. Since \(E_s\) lies in \(B_R\), it too is Dirichlet subcritical. This proves (7). The finite comparison can also retain the exact measured radial weights from the Wronskian integral.

For \(\pi/2<x\le2\), only \(l=0\) needs correction, with \(M_0=-\cot x\). Indeed \(g_1=\cos(x)/x+\sin x>0\) there, \(g_0\le0\) and \(g_2/g_1\ge3/x\). The recurrence proves all higher \(g_l>0\) and \(g_{l+1}/g_l\ge x/(l+1)\) inductively. In the ball benchmark the improved certified minor semiaxis bounds from (7) are \(0.36915137\) for an axial candidate at reference \(x=1.836\), and \(0.39314129\) for a transverse candidate at \(x=1.858\). These two references were selected on a finite grid and each inequality was evaluated with directed intervals. They supply individual valid certificates without an assertion of continuous optimality. [Reproducible calculation](prolate-forward-waist-ball.py)

The pose-independent intensity variant can use the same larger reference. A 1,024-cell midpoint enclosure in \(\omega\cdot d\), with the Legendre derivative bound \(l(l+1)/2\) and the uniform far-pattern tail above, gives \(A<9.098431\) in this ball example. This alone gives an all-poses minor semiaxis bound of \(0.29860792\). At \(x=1.711\) simply bound the unknown rephased monopole power by \(S\) in (7). The guaranteed minor semiaxis then exceeds \(0.30609384\) for **every center and every axis**. Only the far intensity distribution and complex forward value enter this all-poses bound.

The full radial test also has an exact sharpness example. If the true wall is \(\partial E_a\) with \(kfa<\pi/2\), its measured trace is zero there and \(Q_\theta(a)=0\). For any \(1<t<a\), pick a quadrature with an active \(q_j\). The actual separated continuation exists at every such \(t\), and (3) gives \(Q_\theta(t)<0\). At \(t\) all weights in (4) are positive, so some finite truncation strictly violates (4). This rules out every sound-soft realization within that smaller closed guard, regardless of its geometry, even though the continuation sum (1) passes there. The full boundary trace at \(a\) saturates the infinite radial identity. The forward-only and grouped finite measurements in the ball example are relaxations and do not have this sharpness assertion.

**What worked.** The Wronskian counts the inward growth in each measured quadrature with a fixed sign. For short focal separation the weights have one sign in all angular modes. A finite spherical correction extends the explicit test to \(kf<\pi\), and the continuation-plus-energy test handles any fixed focal length. These tests allow arbitrary soft rival geometry. **What remains.** Scattering support can be strictly smaller than the physical obstacle. An actual spheroid's field continues outside its focal segment, so (1) alone passes on each smaller confocal guard. General equality of an arbitrary pair of nested obstacles requires additional information.
