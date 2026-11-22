# Measured amplitude on every translated family of parallel cuts

Let two bounded admissible sound-soft obstacles \(K_1,K_2\subset\mathbb R^n\), \(n\ge2\), produce the same far column for a single traveling plane. Use their connected exteriors \(E_i\), their unbounded common exterior \(G\), and \(\Omega_i=E_i\setminus\overline G\). The \(\Omega_i\) can overlap. Every integral below counts each physical field on its own side. Write \(q_i=\partial_{\nu_{K_i}}U_i\), with normal into the fluid. Fix the constant and sign by defining \(P(e)=\int_{\partial K_i} e^{-ike\cdot x}q_i(x)dS(x)\); the used far-field convention gives \(P=F/c\) with known nonzero \(c\). Extend this linear functional \({\cal P}(v)=\int q_i v\) to finite sums of plane waves, or to their complex directions by analytic continuation. We first handle the case in which the two walls intersect in zero surface measure.

## 1. The positive endpoint measure includes every wall density

For \(b_i=|U_i|\) in \(\Omega_i\) and zero elsewhere, \(\mu_i=(\Delta+k^2)b_i\) is a finite nonnegative measure supported on \(\overline{\Omega_i}\). In fact \(U_i\) vanishes on its entire discrepancy boundary. At a point of \(\partial\Omega_i\cap E_i\), take a sequence from \(G\) and use continuity on the other physical soft wall. At its own wall this is its prescribed trace. The zero extension is continuous, bounded, compactly supported and Lipschitz. Inside the open set \(b_i>0\) it satisfies \((\Delta+k^2)b_i=b_i|\nabla\arg U_i|^2\). For \(\epsilon>0\), \((b_i-\epsilon)_+\) has compact support inside this same open set. Convex truncation gives \((\Delta+k^2)(b_i-\epsilon)_+\ge-k^2\epsilon\,1_{b_i>\epsilon}\) in distributions. Passing to the limit proves positivity, including at common zeros of the two real phases. Testing with a smooth cutoff equal to one near the support gives \(\mu_i(\mathbb R^n)=k^2\int b_i\).

At any point of an unshared \(j\)-wall, choose a ball missing the other wall. If the exterior collar of that wall belongs to \(G\), the ball lies in the other physical exterior. The discrepancy for the other field occupies the interior side of the \(j\)-wall there. The common field extends to the wall with the same physical gradient. Otherwise the own exterior collar belongs to \(\Omega_j\), including if that ball lies inside the other solid. Thus precisely one of the two discrepancy measures receives the one-sided surface density \(|q_j|\,dS\) from this wall. To see the density without regularity of interior zeros, restrict first to neighborhoods of \(q_j\ne0\). There \(b=|q_j|r+o(r)\), its one-sided gradient converges to \(|q_j|\nabla r\) and \(r\) is the positive distance into the occupied side. Integrating by parts across parallel walls gives the density; the remaining points carry zero claimed density. This proves
\[
 \sum_i \mu_i\ \ge\ \sum_j |q_j|\,dS_{\partial K_j}
   +\sum_i 1_{\Omega_i\cap\{U_i\ne0\}}\ b_i|\nabla\arg U_i|^2\,dx. \tag{1}
\]
There is no double counting between the displayed surface measure and the volume term. Possible extra positive mass at interior common zeros has been retained as an inequality. In particular \(k^2\sum_i\int b_i\ge 2\max_e|P(e)|+\sum_i\int_{U_i\ne0}b_i|\nabla\arg U_i|^2\), with the last integrals on the respective discrepancies. The last term is strictly positive whenever either discrepancy is nonempty, since a locally constant phase would continue to a fixed global real phase of the total field, incompatible with the incident traveling wave at infinity.

**Experiment outcome.** The positive zero extension avoids any regularity assumption on the pocket boundaries, and interior common nodal sheets may add further mass. Counting both wall endpoints requires distinguishing the physical side of a buried wall from the other field's side of a visible wall.

## 2. Real standing-wave probes measure slices instead of bulk

For any entire Helmholtz probe \(v\), \(\nu_v=(\Delta+k^2)|v|\) is a positive measure and
\[
   \int |v|\,d\mu_i=\int b_i\,d\nu_v.                                      \tag{2}
\]
This follows by convolving \(|v|\) with a smooth symmetric approximate identity, first restricting with a cutoff identically one near the compact support of \(b_i,\mu_i\). The continuity of \(b_i,|v|\) yields both limits, even if their nodal sets coincide. From (1) the sum of (2) is at least \(2|{\cal P}(v)|\) for each far-field test \(v\), plus the interior phase term in (1) weighted by \(|v|\).

For \(v(x)=\sin(ke\cdot x+\beta)\), put \(\Pi_m=\{x:ke\cdot x+\beta=m\pi\}\). Its measure is exactly \(2k\sum_{m\in\mathbb Z}dS_{\Pi_m}\). Consequently
\[
 2k\sum_{i,m}\int_{\Omega_i\cap\Pi_m}|U_i|\,dS\ \ge\
 |e^{i\beta}P(-e)-e^{-i\beta}P(e)|
 +\sum_i\int_{\Omega_i\cap\{U_i\ne0\}}|\sin(ke\cdot x+\beta)|\,b_i|\nabla\arg U_i|^2dx .       \tag{3}
\]
In particular, if the two antipodal intensities differ, every translated comb in that direction carries discrepancy amplitude at least \(||P(-e)|-|P(e)||/(2k)\). If a bounded search enclosure meets just one of these planes, the estimate applies on that one plane. Even when the intensities agree, the directional interference term stays positive except at the aligned offsets, unless both values vanish. The possible extra positive phase cost does not require any condition on antipodal intensities.

There is a two-real-quadrature refinement. Replace each \(b_i\) by \(|u_i^\alpha|\), \(u_i^\alpha=\operatorname{Re}(e^{-i\alpha}U_i)\). Its interior measure includes \(2|\nabla u_i^\alpha|dS\) on the *regular* interior nodal hypersurface. Its endpoint density is \(|\operatorname{Re}(e^{-i\alpha}q_j)|\). For real \(v\), the right-hand far term is \(2|\operatorname{Re}(e^{-i\alpha}{\cal P}(v))|\). This yields simultaneous slice inequalities for every \(\alpha,\beta\), with the weighted regular nodal flux of the chosen quadrature added to that right-hand side. One may choose \(\alpha=\arg {\cal P}(v)\) to preserve the full measured term while estimating one real phase alone.

For \(v(x)=\exp((-i\eta+\xi)\cdot x)\), \(\eta,\xi\) real, \(\eta\perp\xi,\ |\eta|^2=k^2+|\xi|^2\), equation (2) gives the exponential-moment version
\[
 (k^2+|\xi|^2)\sum_i\int_{\Omega_i}e^{\xi\cdot x}|U_i|dx
 \ \ge\ 2|P((\eta+i\xi)/k)|
 +\sum_i\int_{\Omega_i\cap\{U_i\ne0\}}e^{\xi\cdot x}b_i|\nabla\arg U_i|^2dx .
\]
The fixed-frequency complex quadric is connected for \(n\ge2\), and its real sphere is maximally totally real locally, so the integral continuation is determined by the physical column.

**Experiment outcome.** The nonnegative modulus defect of a standing wave is supported on its nodal planes. This converts angular far-field interference into amplitude bounds on specified physical slices and, after projecting to a real component, into an additional weighted nodal flux. The inequalities constrain a proposed pair and its physical continuations. By themselves they give no measured upper bound on every possible hidden slice.

## 3. Shared walls and the mixed boundary correction

For arbitrary same-label soft intersections, let \(C=\partial K_1\cap\partial K_2\cap\overline G\). Shared points outside \(\overline G\) have a whole neighborhood in which \(\Omega_i=E_i\); each measure there receives its own entire boundary density, even when both walls coincide on a set of positive measure. The two common physical gradients extend continuously to \(C\) and agree there by taking sequences from \(G\). Where the tangent planes differ they must both vanish. Where the walls have the same exterior normal one gets \(q_1=q_2\). At tangencies with opposed exterior normals, the value of that common gradient is again zero. Indeed put both walls in one vertical graph chart. The common exterior in the chart lies between the two graphs. Take a sequence from \(G\) tending to the contact; each corresponding vertical open interval between the graphs belongs to \(G\) because it is connected and contains a point in \(G\). Its two endpoint values are zero. A nonzero common normal gradient at the contact would give a real projection with strictly monotone vertical values throughout these intervals by continuity in the first physical exterior, which is impossible. Thus \(q_C=q_1=q_2\) on \(C\). This uses continuous normals, with arbitrary critical or positive-measure contact sets allowed.

Equations (1)–(3) hold after restricting the right-hand wall densities to \(\partial K_i\setminus C\) and replacing \({\cal P}(v)\) there by \({\cal P}(v)-\int_C q_Cv\,dS\). In (3) apply this replacement to the two plane-wave terms separately. The correction is determined from the common exterior continuation on a proposed shared accessible set. For identical solids it cancels the full column, as required by their empty discrepancies.

For mixed boundary conditions the jump in the zero-extended amplitude on a hard wall prevents (1). There is still a comparison with a signed hard-wall correction. Take zero-area wall intersections, with arbitrary interlocking and arbitrary homogeneous labels assigned per component. Each physical wall is allocated as in §1. Write \({\cal H}_i\) for the hard faces of \(\partial\Omega_i\) so allocated, \(n_i\) for the outward normal from \(\Omega_i\). On such a face the physical boundary trace is \(U_i\) from that discrepancy side. For smooth entire \(v\), \(a=|v|\), assume the zero set of \(v\) on the hard faces has surface measure zero. Then
\[
 2|{\cal P}(v)|\ \le\ \sum_i\int_{\Omega_i}|U_i|\,d\nu_v
  +\sum_i\int_{{\cal H}_i}|U_i|\bigl(|\partial_{n_i}v|-\partial_{n_i}a\bigr)\,dS .       \tag{4}
\]
Here \({\cal P}(v)=\int_{\partial K_i}(v\partial_{\nu_{K_i}}U_i-U_i\partial_{\nu_{K_i}}v)dS\) includes the hard double layer, with the same far-field convention as before. Write \(L=\Delta+k^2\), \(b_\epsilon=(|U_i|^2+\epsilon^2)^{1/2}\), \(a_\delta=(|v|^2+\delta^2)^{1/2}\). Green's identity on \(\Omega_i\) gives
\[
 \int_{\Omega_i} b_\epsilon La_\delta
 =\int_{\Omega_i}a_\delta Lb_\epsilon+\int_{\partial^*\Omega_i}b_\epsilon\,\partial_{n_i}a_\delta .
\]
Indeed \(\Omega_i\) has finite perimeter since its topological boundary lies in the two compact \(C^2\) walls. The reduced boundary away from the null intersection consists of the smooth faces allocated above, and \(\partial_{n_i}b_\epsilon=0\) on both labels. One may extend the original physical \(W^{2,p}\) field across its own wall for \(p>n\), then approximate the resulting flux in \(W^{1,p}\) and uniformly. [Finite-perimeter details](hard-nonaxial-common-axis.md)

For fixed \(\delta\) the nonnegative interior density satisfies \(Lb_\epsilon\ge\epsilon^2|\nabla U_i|^2/(|U_i|^2+\epsilon^2)^{3/2}\). On a soft face with \(q\ne0\), rescale its inward normal distance by \(r=\epsilon s\) and apply Fatou on disjoint tubular subpatches. The limiting normal integral is \(\int_0^\infty |q|^2(1+s^2|q|^2)^{-3/2}ds=|q|\). Exhaust the regular unshared face. The boundary integral converges to its hard part and the other interior terms are nonnegative. Next send \(\delta\downarrow0\). The positive \(La_\delta dx\) converge weakly to \(\nu_v\). The compact zero extension of \(1_{\Omega_i}|U_i|\) is continuous off the hard faces and exceptional wall intersections. A jump at a nonzero \(v\) causes no contribution there since \(La_\delta\) converges smoothly in that neighborhood to the ordinary local density. The remaining possible discontinuities have \(\nu_v\)-measure zero: locally \(\nu_v(B_r)\le C r^{n-1}\) by a cutoff and the bounded gradient of \(|v|\). The hard boundary derivatives of \(a_\delta\) are bounded and converge surface-almost everywhere. The resulting inequality is
\(\int_{\Omega_i}|U_i|\,d\nu_v\ge\int_{\mathrm{soft}}a|q|+\int_{{\cal H}_i}|U_i|\partial_{n_i}a\). Triangle inequality in the physical representation now gives (4). In particular for the constant-modulus receiver plane \(v=e^{-ike\cdot x}\) the hard correction is precisely \(k\sum_i\int_{{\cal H}_i}|U_i||e\cdot n_i|\). For a real standing wave it is \(2\sum_i\int_{{\cal H}_i}|U_i|[-\partial_{n_i}|v|]_+\); probes satisfying homogeneous Neumann conditions on these faces cost zero. For a flat hard face with standing-wave zero coincident with that whole face, normal derivatives of \(|v|\) must be interpreted from the chamber, with any face mass handled separately. Formula (4) as stated avoids this ambiguity.

**Experiment outcome.** Removing only the shared source accessible from infinity suffices in the soft result. Shared hidden walls continue to count twice. For mixed labels arbitrary receiver waves impose an additional trace cost on hard faces. The soft proof cannot discard that cost.

## 4. A physical receiver pair with a strict all-offset lower bound

Use the 3D sound-soft ball with \(x=ka=1/2\), direction \(d\), and standard far field \(r^{-1}e^{ikr}F\), so \(|c|=1/(4\pi)\). The zonal series of \(kF\) at \(\pm d\) has even-order sum \(E\) and odd-order sum \(O\), giving \(E+O,E-O\). Each forward coefficient \(A_\ell=(2\ell+1)i j_\ell(x)/h_\ell^{(1)}(x)\) has negative real and positive imaginary parts. The previous Bessel series proof gives \(-\operatorname{Re}A_0>2/5\), and \(|E\pm O|\le16/21\). For the dipole, \(13/80\le j_1(1/2)\le1/6\), \(7/2\le-y_1(1/2)\le5\), by the alternating series and \(-y_1=(\cos x+x\sin x)/x^2\). Hence
\[
 -\operatorname{Re} A_1\ge \frac{3(13/80)(7/2)}{25+1/36},\qquad
 k\big(|F(d)|-|F(-d)|\big)
 =\frac{4\operatorname{Re}(E\overline O)}{|E+O|+|E-O|}>\frac1{16}.
\]
The numerator bound follows from the common coefficient quadrant, including every omitted partial wave. Therefore an equal-column rival of this ball with zero-area wall intersection would require \(\sum_{i,m}\int_{\Omega_i\cap\Pi_m}|U_i|\,dS>\pi/(8k^2)\) for *every* offset normal to the incident direction. This is an exact physical-data test, independent of any numerical phase unwrapping or angular continuation. [Partial-wave sign and tail estimates, §5](soft-screen-strict-projection.md) · [Rational control](soft-amplitude-comb-check.py)

**Experiment outcome.** The physical ball has sufficient forward/backward intensity imbalance to make the planar slice bound uniform in the offset. A weakly scattering data set with equal antipodal moduli can lack such a uniform measured margin.

## 5. Mixed labels at positive-area shared contacts and joint receiver optimization

Formula (4) extends to arbitrary \(C^2\) intersections, including positive-area contacts of opposite labels. Retain \(C=\partial K_1\cap\partial K_2\cap\overline G\) and define each shared source
\[
 C_j(v)=\int_C \big(v\partial_{\nu_{K_j}}U_j-U_j\partial_{\nu_{K_j}}v\big)dS.
\]
Replace the left-hand side of (4) by \(|{\cal P}(v)-C_1(v)|+|{\cal P}(v)-C_2(v)|\). The hard correction on the right then includes only allocated hard faces outside \(C\); it counts both copies of any shared *hidden* hard wall. Assume as before that the zeros of \(v\) on all hard walls have surface measure zero. The physical value and physical gradient common to the two fields on \(C\) follow by approaching from \(G\), so these corrections require only the common trace and the proposed walls.

The extra point in the proof is cancellation of the regularized Green boundary terms on \(C\) when the two chambers are added. Vector boundary measures satisfy \(D1_{\Omega_i}=D1_{E_i}-D1_G\), since \(\partial G\) has zero Lebesgue measure. At a same-normal common accessible contact use one chart with both exteriors above their graphs. The local common exterior is an epigraph of their maximum, connected in a sufficiently small graph box and contained in \(G\) since it accumulates at the point from \(G\). Its tangent half-space and oriented normal agree with those of both physical exteriors. At an opposite-normal contact \(G\) lies in the gap between two tangent graphs, so has density zero and contributes no reduced-boundary measure there. The two physical exterior normals then cancel. Contacts with different tangent planes have zero surface measure. It follows that
\[
   (D1_{\Omega_1}+D1_{\Omega_2})\big|_C=0 .
\]
Since \(b_{\epsilon,1}=b_{\epsilon,2}\) there, the terms \(b_\epsilon\partial_n a_\delta\) cancel, including where a hard wall has nonzero trace. The normal derivative of \(b_\epsilon\) vanishes on each possible remaining reduced face by its own homogeneous condition or its matching field on the common side. Away from \(C\), each hidden shared point has a whole neighborhood disjoint from \(\overline G\); both physical exterior boundary measures count independently there. The Fatou estimate for soft faces and the two individual triangle inequalities for the remaining layers now give the assertion. The dominated convergence of the probe measure at the common set uses the zero-set assumption on hard walls, and continuity by zero extension at soft/soft contacts.

For the soft bulk result in (1), arbitrary *joint* complex receiver weights can be optimized on an enclosure \(B\) containing the wall densities. Define
\[
 {\cal N}_B(P)=\sup\left\{\left|\sum_j z_jP(e_j)\right|:\,
                 \sup_{x\in B}\left|\sum_j z_j e^{-ik e_j\cdot x}\right|\le1\right\}
\]
over all finite receiver lists. For zero-area common walls (and more generally when \(C\) has zero source),
\[
 k^2\sum_i\int_{\Omega_i}|U_i|
 \ \ge\ 2{\cal N}_B(P)+\sum_i\int_{\Omega_i\cap\{U_i\ne0\}}|U_i|\,|\nabla\arg U_i|^2 .
\]
For compact \(B\), this data functional is exactly the minimum total variation of a complex measure on \(B\) with the specified Fourier values on \(kS^{n-1}\). The physical wall density shows that the functional on restricted finite plane-wave sums is well defined. Hahn–Banach extends it to \(C(B)\) preserving its norm, and Riesz representation attains that norm by such a measure. The opposite inequality is immediate from integration. A given finite superposition provides a rigorous lower certificate once its modulus is bounded on \(B\), for example using a finite spatial net and the explicit Lipschitz constant \(k\sum|z_j|\). The same argument applies to the two residual columns after removing accessible shared sources. This optimization permits all receiver correlations retained by total variation on the proposed enclosure.

**Experiment outcome.** The two chamber boundary terms cancel on the full accessible shared set even when the individual hard traces do not vanish there. Receiver optimization recovers the exact minimum source mass consistent with the far column and its enclosure. Converting that number into a universal upper obstruction still requires independent control of the hidden amplitudes or hard boundary traces.

## 6. Orthogonal receivers carried by the nonradiating positive measure

Return to pure soft walls, with arbitrary shared contacts. Put \(b=\sum b_i,\ \mu=Lb,\ M=\mu(\mathbb R^n)=k^2\int b\); let \(T\) be the unweighted interior phase-energy term in (1). Put \(\sigma=\sum_i q_i 1_{\partial K_i\setminus C}dS\) and denote the common accessible-source-subtracted column by \(P_*\). We have \(\widehat\sigma(ke)=2P_*(e)\), \(|\sigma|\le\mu\), and \(\|\sigma\|_{\rm TV}\le M-T\). Crucially \(\widehat\mu(ke)=0\) for all receivers because \(b\) is compactly supported and \(L=\Delta+k^2\). Take any unit directions \(e_1,\ldots,e_s\) with \(|e_j-e_l|=1\) for \(j\ne l\). The exponentials \(e^{ike_j\cdot x}\) are pairwise orthogonal in \(L^2(\mu)\), each of squared norm \(M\). For \(h=d\sigma/d\mu\), the facts \(|h|\le1\) and \(\int|h|^2d\mu\le M-T\) now give
\[
      M(M-T)\ \ge\ 4\sum_{j=1}^s |P_*(e_j)|^2 .                        \tag{5}
\]
There are \(n\) such directions in dimension \(n\), since the \(n\times n\) Gram matrix with unit diagonal and off-diagonal \(1/2\) is positive definite. Arbitrary rotations give the strengthened isotropic result \(M(M-T)\ge 4n\,\fint_{S^{n-1}}|P_*|^2\). In 3D with uncorrected standard far field the optical theorem \(\int_{S^2}|F|^2=(4\pi/k)\Im F(d)\) thus yields \(M\ge8\pi\sqrt{3\Im F(d)/k}\) from a single real forward reading. These estimates have no enclosure factor. A 3D sound-soft ball of \(ka=1/4\) has all \(k|F|\ge4567/19840\) and all \(k|F|\le128/465\) by retaining its monopole and bounding the higher partial waves as in §4. In this physical example the three-receiver bound exceeds \(7/5\) times the original maximum-receiver lower bound.

**Experiment outcome.** Sixty-degree receiver differences are themselves on the measured characteristic sphere, which enforces exact orthogonality for *every* compatible pair. This supplies phase-independent gains even for nearly isotropic columns.

## 7. A sharp focused-mean amplitude inequality in three dimensions

For each center \(y\) consider the real entire radial wave \(v_y(x)=J_n(k|x-y|)=\fint_{S^{n-1}}\exp(-ike\cdot(x-y))de\). Its scalar far test is the measured shifted mean \(p_y=\fint e^{ike\cdot y}P_*(e)de\). The real radial Bessel function \(J_n\) is normalized to equal one at zero. Its positive simple zeros are denoted \(j_m\). Identity (2) localizes to the spheres \(|x-y|=j_m/k\), with weights \(2k|J_n'(j_m)|\). Their weighted sum of the surface integrals of \(b\) dominates \(2|p_y|+T_y\), where \(T_y=\sum_i\int_{\Omega_i\cap\{U_i\ne0\}}|v_y|\,|U_i|\,|\nabla\arg U_i|^2dx\). In 3D \(J_3(t)=\sin(t)/t\), \(j_m=m\pi\), and the surface weights are \(2k/(m\pi)\). This works for *every* spatial center.

If \(a_n=-\min_{s\ge0}J_n(s)>0\), then \(-a_n\le v_y\le1\) and \(\int v_y d\mu=0\). The secant majorant for absolute value on that interval yields \(\int|v_y|d\mu\le2a_n M/(1+a_n)\). This proves \(M\ge(1+a_n^{-1})(|p_y|+T_y/2)\). It applies in all dimensions without locating the support.

In three dimensions a sharper constant uses the compact nonnegative potential \(b\) itself. Let \(a\in(0,\pi/2)\) be the unique solution of
\[
 \tan a=a+\pi/2,\quad c=\cos a,\quad \tau=(\pi/2)\sin a\cos a,\quad
 \gamma=(\pi/2)\cos^2a .
\]
Then \(a\simeq1.227589719,\ c\simeq0.336508417\) and for \(t>0\)
\[
 \frac{|\sin t|}{t}\le c+\tau\frac{\sin t}{t}+\gamma\frac{\cos t}{t}. \tag{6}
\]
For \(0\le t\le\pi\), set \(w_+(t)=(1-\tau)\sin t-\gamma\cos t\). For \(\pi\le t\le2\pi\) write \(s=t-\pi\) and set \(w_-(s)=(1+\tau)\sin s+\gamma\cos s\). One has \(w_+(a)=ca,\ w_-(a)=c(a+\pi)\) and \(w_+'(a)=w_-'(a)=c\) by the displayed choices. On each half-interval the respective sine combination is concave on its connected positive portion because \(w''=-w\), and elsewhere it already lies below the corresponding positive affine majorant. The tangents prove \(w_+(t)\le ct,\ w_-(s)\le c(s+\pi)\). Repeating periods extends (6).

Let \(t=k|x-y|\). We have \(\int(\sin t)/t\,d\mu=0\) and \(\int(\cos t)/t\,d\mu=-4\pi b(y)/k\), because \(\cos(k|x-y|)/(4\pi|x-y|)\) is the real fundamental solution of \(-L\) and \(\mu=Lb\). This holds also at \(y\) in the support: the compact Lipschitz amplitude gives the local cutoff bound \(\mu(B_r)\le C r^2\), so the Newtonian singularity is uniformly integrable and the potential is continuous. Integration of (6) therefore gives
\[
       M\ \ge\ \frac{2|p_y|+T_y}{c}+
                   \frac{4\pi\gamma}{kc}\,b(y).                         \tag{7}
\]
The coefficient \(2/c\) is approximately \(5.9434\). In the physical 3D ball example of §6 the centered mean satisfies \(k|p_y|=\sin(1/4)/|F/P|\) for the uncorrected column. Thus even the elementary coefficient \(5\) (using \(a_3<1/4\)) more than doubles the original \(2\max|P|\) lower bound. To check \(a_3<1/4\), on \([\pi,4]\) use \(-\sin t\le t-\pi\), and for \(t\ge4\) use \(-\sin t\le1\) with strict inequality at \(4\).

The constant is exact in the positive compact-amplitude relaxation used here. Take \(b(x)=\sin(k|x|-a)/|x|\) on \(a<k|x|<a+\pi\) and zero elsewhere. Then \(b\ge0\), \(Lb=\mu\) is positive on precisely the two bounding spheres by the inward normal derivative jump, and \(b(0)=0\). Put \(d\sigma=\operatorname{sign}(\sin(k|x|))d\mu\) and take its half-column \(P_*=\widehat\sigma(k\,\cdot)/2\). At \(y=0\), \(2p_y=\int |v_y|d\mu\). Both mass spheres have equality in (6), yielding \(M=2|p_y|/c\) in this scalar model. This constructs no traveling-wave collision. It shows precisely where a better coefficient would have to use further physical conditions on the two generators.

**Experiment outcome.** A signed Helmholtz kernel, its real singular companion and positivity give an exact focused constant. The single-shell control attains it in a radial positive-source model. For the physical complex field any nonempty chamber pays the additional phase-energy term.
