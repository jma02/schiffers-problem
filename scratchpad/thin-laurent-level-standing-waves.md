# A prescribed direction and the exceptional frequencies for a second conformal circle

Let the true planar sound-soft Jordan body have an exterior conformal map
\[
 F(\zeta)=a\zeta+a_0+\sum_{j=1}^p b_j\zeta^{-j},\qquad a b_p\ne0,
\]
regular and univalent up to the unit circle. Fix **any** real traveling direction \(d\). The pairs \((k,r)\), \(k>0,\ r\ne1\), for which another regular exterior level \(F(r\mathbb S^1)\) has the same far column are **finite on each compact positive frequency band**, even when the competing level approaches loss of regularity. Thus, outside a locally finite set of positive frequencies, this prescribed direction identifies the true body against **every admissible \(C^2\) semialgebraic rival of arbitrary component count**. This includes nonelliptical, nonseparable, positively curved true bodies. A different frequency can be exceptional for a different chosen direction. [Algebraic arc and generic regularity reduction](algebraic-rivals-are-laurent-levels.md)

The fixed-direction conclusion allows nonconvex bodies with trapped rays. There is a separate uniform thin-shell conclusion. Given any \(M<\infty\), for all sufficiently high \(k\) outside a set of arbitrarily small finite measure there are no such matches in any real direction with \(0<k|\log r|\le M\). For smooth nontrapping exteriors and for star-shaped true obstacles this holds at every sufficiently high \(k\). The thin-shell conclusion uses the conformal chart only on a fixed collar of the true wall and applies on either side to real-analytic Jordan true walls. The first argument proves the result for positive curvature; the last section gives the general case.

## No bounded optical thickness at high frequency

Write \(s=\log|\zeta|\), \(\theta=\arg\zeta\), \(q(s,\theta)=|e^{s+i\theta}F'(e^{s+i\theta})|^2\), and \(\gamma(\theta)=F(e^{i\theta})\). Near the true circle \(q\) is positive. The physical exterior total pulled to the cylinder solves \(U_{ss}+U_{\theta\theta}+k^2qU=0\), with \(U(0,\theta)=0\). At a collision \(U\) continues through the shell to the rival level and is zero there. For an inner rival this follows by pulling the rival's physical exterior total across the shell and matching by Rellich. For an outer rival the shell is already in the true physical exterior.

Suppose \(k_j\to\infty\) and put \(\delta_j=|\log r_j|\to0,\ \epsilon=\operatorname{sgn}\log r_j\), fixing the sign on a subsequence. For \(v_j(x,\theta)=U_j(\epsilon\delta_j x,\theta)\) the shell is \(0<x<1\), with zero traces at both ends, and
\[
 -v_{j,xx}-\delta_j^2 v_{j,\theta\theta}=\mu_j q_j v_j,\qquad
 \mu_j=(k_j\delta_j)^2,\quad q_j=q(\epsilon\delta_j x,\theta).
 \tag{1}
\]
Assume \(k_j\delta_j\le M\). Dirichlet Poincaré on each unit \(x\)-interval gives \(\mu_j\ge\pi^2/\sup q_j\). Pass to \(k_j\delta_j\to L>0\) and \(d_j\to d\).

For this first proof assume positive curvature and use the convex Dirichlet boundary current estimates. For a smooth fixed plane wall of strictly positive curvature, \(\|\partial_\nu U_{k,d}\|_{L^2(\partial D)}=O(k)\). On compact subarcs of the illuminated side \(d\cdot\nu<0\),
\[
    k^{-1}e^{-ik d_j\cdot\gamma}\partial_\nu U_{k,d_j}
           =2i\, d_j\cdot\nu+o(1).
 \tag{2}
\]
The estimates are uniform for directions on the circle in the global bound and in a small neighborhood of \(d\) on each such closed subarc. These are the bounded amplitude and illuminated geometric-optics terms of the convex boundary-current expansion, with the shadow transition included in the global bound. [Boundary current expansion, Theorem 2.1](https://webdoc.sub.gwdg.de/ebook/serien/e/MPI_Math_Nat/preprint2006_137.pdf) · [Illuminated transport and conormal normalization](../Schiffer_Ansh/scratchpad/illuminated-rays.md)

The shell state is bounded in \(L^2\), including its \(x\)-derivative. In fact the known outer Cauchy derivative at \(x=0\) is \(v_{j,x}(0)=\epsilon\delta_j |F'|\partial_\nu U_{k_j,d_j}\) and has bounded \(L^2(d\theta)\) norm. Testing (1) against \(2(1-x)\overline{v_{j,x}}\), taking real parts, and using the ordinary energy identity gives
\[
    2\|v_{j,x}\|_2^2=\|v_{j,x}(0)\|_2^2+
          \mu_j\int (1-x)\partial_x q_j\, |v_j|^2\,dx\,d\theta .
\]
The second term in absolute value is \(O(\delta_j)\|v_j\|_2^2\). Poincaré absorbs it. This bound uses the zero trace at the competing circle; inward analytic continuation of an arbitrary high-frequency Cauchy datum would not by itself give the bound.

Put \(\phi_j(\theta)=d_j\cdot\gamma(\theta)\) and \(w_j=e^{-ik_j\phi_j}v_j\). Extract a weak limit \(w\) in \(H^1((0,1);L^2(\mathbb S^1))\). Both its traces are zero. In the conjugated angular part of (1), test against fixed smooth functions and transfer the angular derivatives to the tests. Terms with one angular derivative after removing the phase are \(O(\delta_j^2 k_j)\) and terms with two are \(O(\delta_j^2)\). The sole order-one term from the angular operator is \(\mu_j(\phi'_j)^2 w_j\). It follows that
\[
       w_{xx}+ L^2\big(q(0,\theta)-(\phi'(\theta))^2\big)w=0,
       \qquad \phi=d\cdot\gamma .
 \tag{3}
\]
Testing once up to \(x=0\), with the test supported away from \(x=1\), retains the known derivative there. By (2) this gives \(w_x(0,\theta)=2i\epsilon L |F'|\, d\cdot\nu\) on every compact illuminated subarc. The limiting equation gives \(w_{xx}\in L^2\), so this derivative has its usual trace and (3) is the scalar ordinary differential equation at almost every \(\theta\).

Define \(N(\theta)=d\cdot(e^{i\theta}F'(e^{i\theta}))=|F'|\,d\cdot\nu\), using the real Euclidean dot product. Because \(\gamma'=ie^{i\theta}F'\), the coefficient in parentheses in (3) equals \(N^2\). With \(w(0)=0\) and \(w_x(0)\ne0\) on the illuminated arc, \(w(1)=0\) forces \(\sin(L |N(\theta)|)=0\) throughout that arc. Hence the real-analytic function \(N\) is constant there and on the whole circle. Its mean is zero since \(\zeta F'(\zeta)\) has zero constant Laurent coefficient, and it is strictly negative on the chosen illuminated arc. The contradiction proves the uniform thin-shell conclusion. The mean-zero assertion also holds for any analytic exterior conformal chart by its Laurent series at infinity.

## A nonisolated branch would have bounded optical thickness

Fix \(d\). A putative accumulation of matches at a finite \((k_*,r_*)\), \(k_*>0,\ 0<r_*\ne1\), supplies a real-analytic branch of joint zero traces on the shell. Here are the details, including a possibly singular limiting level. The pulled-back total of the fixed Laurent body is real analytic in the log radius and \(k>0\) throughout the finite cylinder, even at a zero of \(F'\). Its real analyticity in \(k\) follows from the analytic exterior scattering problem on arbitrarily wide finite outer collars and the locally uniform weighted Fourier continuation estimates. [Laurent cylinder continuation](../Schiffer_Ansh/scratchpad/algebraic.md) · [Parameter dependence of inward evaluations](nonalgebraic-rival-wall-patches.md)

For fixed \(\epsilon\) and \(\delta>0\) put \(q_\delta=q(\epsilon\delta x,\theta)\). The generalized Dirichlet eigenproblem in (1) has locally finitely many real-analytic eigenvalue branches near any finite positive eigenvalue. Indeed the forms \(\int(|v_x|^2+\delta^2|v_\theta|^2)\) on the fixed Dirichlet space \(H^1_0\) (periodic in \(\theta\)) are coercive. In a local fixed energy norm the compact positive self-adjoint operator formed by conjugating the mass form \(\int q_\delta |v|^2\) with the inverse square root of the energy form is real analytic. Its nonzero eigenvalues are \(1/\mu\); finite spectral reduction and the one-parameter self-adjoint Rellich theorem apply. This construction remains valid where \(q_\delta\) has isolated zeros. The common zero trace of the actual continued total on \(x=1\) can be tested by its angular squared \(L^2\) norm, real analytic in \((k,\delta)\). Each match lies on one of the finitely many eigenvalue graphs. Infinitely many matches at the limiting parameters therefore make this scalar trace test identically zero along one such graph, with \(k=\sqrt\mu/\delta\). An accumulation with fixed \(\delta\) alone is impossible by spectral discreteness.

Choose an ordinary physical radius on the resulting branch on the side of the accumulation where regular exterior competing levels occurred. For finite Laurent exteriors the allowed radii form an interval extending to infinity by restriction, and there is a regular univalent annular chart all the way between this radius and 1. Follow the occupied analytic eigenbranch toward \(\delta=0\). On this entire smaller shell \(q_\delta\) stays bounded below by a fixed positive number. For each differentiable normalized eigenfunction on an analytic branch, differentiating the two forms gives
\[
 \frac{\mu'}{\mu}
    =\frac{2\delta\int|v_\theta|^2}
            {\int(|v_x|^2+\delta^2|v_\theta|^2)}
      -\frac{\int(\partial_\delta q_\delta)|v|^2}
                  {\int q_\delta |v|^2}
    \ \ge -C .
\]
This bounds \(\mu\) **from above toward zero** irrespective of angular mode or changing spectral index. The lower Poincaré bound is uniform there as well. At any prospective positive stopping point local finite analytic spectral graphs again extend the occupied graph: on the last small interval the branch agrees with one of these finitely many graphs, and the real-analytic trace identity extends along it. Equivalently, away from zero the same derivative formula also gives a local absolute bound on \((\log\mu)'\), using \(2/\delta\) for its first term. There is thus no finite-parameter escape or termination. Along a sequence \(\delta\downarrow0\) on this branch we obtain \(k=\sqrt\mu/\delta\to\infty\) with \(k\delta\) bounded. Its zero trace contradicts the thin-shell result.

Finally, on a compact positive \(k\)-band all *physical* competing radii lie in a compact subinterval of \((0,\infty)\). Univalence outside radius \(r\) gives \(r\ge\max_{F'(\zeta)=0}|\zeta|>0\). For \(r\to\infty\) the whole level lies at physical infinity, where the fixed true scattered field tends uniformly to zero on the band while the real incident modulus is one. The unit radius is separated from every other matching radius on the band by the lower bound on \((k\delta)^2\). Compactness and the preceding absence of accumulation prove finiteness. For connected \(C^2\) semialgebraic rivals, the previously proved fixed-direction analytic regularity test and reduction to a single regular level apply outside a locally finite set of \(k\); adjoining the finite level exceptions on each band proves the stated consequence.

## Removing the curvature and ray-trapping assumptions for fixed direction

In fact the fixed-direction local finiteness conclusion above holds for **every** regular univalent finite Laurent exterior chart, including a nonconvex true obstacle with trapping rays. Thus for each such body and each prescribed real \(d\), its column distinguishes it from **all connected \(C^2\) semialgebraic Jordan rivals** except at a locally finite set of positive frequencies. In this generality the thin-shell conclusion is uniform over directions at sufficiently high frequencies *outside a set of arbitrarily small finite measure*. If the exterior is smooth nontrapping, or the obstacle is star-shaped, the thin-shell conclusion holds at **all** sufficiently high frequencies. Here star-shaped includes \((x-x_0)\cdot\nu(x)\ge0\) on the boundary. The argument is given below to specify exactly where the choice of high frequencies enters.

Fix a compact cutoff equal to one on a sufficiently large ball containing the obstacle and the test tubes below. For any given positive measure budget the exterior Dirichlet cutoff resolvent on \(L^2\) is polynomially bounded as \(k\to\infty\) outside an exceptional set \(J\subset[1,\infty)\) of at most that measure. This is the most-frequencies theorem for obstacle scattering and places no dynamical condition on a smooth obstacle. Consequently on these frequencies
\[
      \|U\|_{L^2(\mathrm{fluid}\cap B)}+\|\partial_\nu U\|_{L^2(\partial D)}
                 \le C(1+k)^P
 \tag{4}
\]
for some fixed \(P\), uniformly in the real direction. Subtract from \(U\) the incident plane times a cutoff equal to zero near the obstacle and one outside a large ball. The difference is outgoing, has zero Dirichlet trace, and its compact forcing is \(O(k)\) in \(L^2\). Apply the cutoff resolvent on a slightly larger fixed ball, then use local Dirichlet elliptic estimates to bound the \(H^2\) norm on the smaller boundary collar by a fixed polynomial in \(k\) times that local \(L^2\) norm. The trace gives (4). For smooth nontrapping exteriors or star-shaped obstacles the corresponding all-frequency estimates even give \(\|U\|_{L^2(B)}=O(1)\), \(\|\partial_\nu U\|_2=O(k)\). Apply the outgoing Dirichlet estimates to the scattered field with boundary value minus the incident plane, whose weighted \(H_k^1\) norm is \(O(k)\). [Lafontaine, Spence and Wunsch, Theorem 1.1](https://arxiv.org/abs/1903.12172) · [Baskin, Spence and Wunsch, Theorem 3.5 and Corollary 3.6](https://drbaskin.github.io/assets/pdf/bsw.pdf)

**The upstream conormal in a weak test.** Suppose (4) holds and \(k\to\infty,\ d_k\to d\). At a point minimizing \(d\cdot x\) on the obstacle the normal is \(-d\). A short boundary arc there is the first intersection of every parallel incoming ray in a small transverse interval. Indeed it is a graph over the perpendicular coordinate with the obstacle immediately past it, and compactness separates its local neighborhood from all earlier possible obstructions on a sufficiently narrow tube. The same patch, shortened once, works for \(d_k\) close to \(d\). For any family \(a_k\) of smooth boundary amplitudes supported compactly in this patch, with uniformly bounded derivatives of every fixed order, one has
\[
 \frac1k\int_{\partial D}e^{-ikd_k\cdot x}a_k\,\partial_\nu U\,ds
       =2i\int_{\partial D} a_k\, d_k\cdot\nu\,ds+o(1).
 \tag{5}
\]
Here the demodulation is by the actual incident direction even when it varies in the sequence.

To prove (5), write the local graph \(t=g(y)\) in coordinates \(t=d_k\cdot x\), \(y\) perpendicular to \(d_k\). Use the tube \(t<g(y)\) from a distant upstream slab to the wall. Extend \(a_k\) as \(A_0=a_k(g(y),y)\), independent of \(t\). For \(n=1,\ldots,N\) solve \(2i\,\partial_t A_n=\Delta A_{n-1}\) with \(A_n(g(y),y)=0\). These are ordinary integrations along bounded intervals. All coefficients have uniformly bounded derivatives to each fixed order and the same compact transverse support. Multiply \(\sum_{n=0}^N k^{-n}A_n\) by a longitudinal cutoff that is zero before the upstream slab and one from the end of the slab to the wall. On the exterior give this test support only on the incoming side. It extends smoothly as a test near the boundary because a uniform small interval immediately beyond the graph is in the solid, where one may switch the extension off. The resulting modulated test \(\Psi=e^{-ikt}A\) has exactly the desired wall trace. Off the upstream cutoff layer, \((\Delta+k^2)\Psi\) is \(e^{-ikt}O(k^{-N})\) in the fluid.

Green's identity gives \(\int_{\partial D}\Psi\,\partial_\nu U=\int_{\mathrm{fluid}}U(\Delta+k^2)\Psi\), with \(\nu\) outward from the solid. The nonslab term divided by \(k\) is \(o(1)\) by (4) if \(N>P\). On the slab the incident part contributes \(-2i\int a_k(g(y),y)\,dy+O(k^{-1})\) after division by \(k\), using the derivative of the cutoff, which increases from zero to one. This equals the displayed main term by transverse projection. The scattered contribution decays faster than any power before multiplication by its polynomially bounded wall density. Indeed write the true scattered wave as the outgoing single layer of the total conormal with the appropriate fixed sign. The integration in the distant slab has phase \(k(|x-y'|-d_k\cdot x)\) for a source \(y'\in\partial D\). Its \(t\)-derivative divided by \(k\) is at most \(-1\) because the entire slab is strictly upstream of the compact source wall. The Hankel kernel on this separated compact region has its usual oscillatory expansion with smooth symbol bounds to any finite order. Repeated integration by parts in \(t\) gives arbitrary inverse powers, uniformly in \(y'\) and \(d_k\); smooth slab amplitudes and their derivatives have at most one initial \(O(k)\) factor. Pairing the result against (4) proves (5).

**An arbitrarily accurate shell test.** Suppose, on frequencies satisfying (4), there are matched thin shells with \(k_j\to\infty,\ 0<k_j\delta_j\le M\). Use (1) and the same subsequences and notation as before. The Rellich identity and Dirichlet Poincaré still give \(\|v_j\|_2=O(k_j^{P})\), increasing \(P\) harmlessly. We do not take a weak limit of these possibly unbounded states. Instead construct a smooth adjoint test on the fixed strip with residual \(O(k_j^{-N})\) for arbitrary \(N\).

Choose any smooth \(a(\theta)\) supported compactly on the upstream arc and write \(\Psi_j=e^{-ik_j\phi_j(\theta)} A_j(x,\theta)\). Acting on \(A_j\), the conjugated shell operator splits as
\[
 {\cal P}_{0,j}=-\partial_x^2-\mu_j(q_j-(\phi_j')^2),\qquad
 {\cal D}_j= i\delta_j^2 k_j(2\phi'_j\partial_\theta+\phi''_j)
                       -\delta_j^2\partial_\theta^2 .
\]
Let \(A^{(0)}_j\) solve \({\cal P}_{0,j}A=0\) backwards in \(x\) with \(A(1)=0,\ A_x(1)=a\). For \(n\ge1\), let \(A^{(n)}_j\) solve \({\cal P}_{0,j}A=-{\cal D}_jA^{(n-1)}_j\) with both final data zero. On the unit interval these ordinary differential equation solution operators have uniform smooth-coefficient bounds, also after any fixed number of \(\theta\)-derivatives. Since \(\delta_j^2 k_j=O(k_j^{-1})\), induction gives \(A^{(n)}_j=O(k_j^{-n})\) with each fixed number of derivatives. Their transverse supports stay in that of \(a\). Summing through any fixed \(N\) leaves residual \(e^{-ik_j\phi_j}{\cal D}_j A^{(N)}_j=O(k_j^{-N-1})\). The test vanishes at \(x=1\), and its boundary amplitude at zero converges with all derivatives to
\[
             -a(\theta)\,\operatorname{sinc}(L N(\theta)),
       \qquad \operatorname{sinc}t=\sin(t)/t,\quad \operatorname{sinc}0=1 .
\]
This is the backward unit-interval solution of (3) with final derivative \(a\).

Integrating (1) against this complex test *bilinearly* leaves just the known boundary derivative pairing at \(x=0\), since \(v_j\) is zero at both ends. The residual pairing tends to zero by (4) and the polynomial shell bound with \(N>P\). Using \(v_{j,x}(0)=\epsilon\delta_j |F'|\partial_\nu U\) and \(ds=|F'|d\theta\), equation (5) evaluates its limit. As \(k_j\delta_j\to L>0\), it gives
\[
             \int a(\theta) N(\theta)\operatorname{sinc}(LN(\theta))\,d\theta=0
\]
for every such \(a\). Hence \(\sin(LN)=0\) on the upstream arc. The analytic, zero-mean, nonzero-on-the-arc function \(N=d\cdot(e^{i\theta}F')\) used above cannot have that property. This proves uniform thin-shell exclusion on the frequencies satisfying (4).

Finally, along any putative nonisolated analytic level branch from the second section, \(k(\delta)\) is continuous, tends to infinity as \(\delta\downarrow0\), and \(k(\delta)\delta\) is bounded. Its image contains every sufficiently large frequency, regardless of monotonicity. In particular it contains a sequence outside any chosen finite-measure \(J\). Along preimages of that sequence \(\delta\to0\), by boundedness on compact positive \(\delta\) intervals. The last contradiction rules out the branch. The compact-band finiteness and connected semialgebraic-rival conclusions thus hold with the curvature hypothesis removed.

## Disconnected rivals with one algebraic arc per boundary component

At each prescribed real direction the same generic-frequency uniqueness holds against every admissible \(C^2\) rival for which **each boundary component has even one open real-algebraic arc**. There is no condition on the number of components or the degrees of those arcs. In particular this includes every \(C^2\) semialgebraic rival. For \(p=1\) the existing all-frequency ellipse theorem already covers unrestricted rivals, so take \(p>1\).

Outside the locally finite critical-preimage evaluation exceptions, each competing \(C^2\) wall is everywhere real analytic. On each selected algebraic arc the period calculation gives either a reached \(F\)-circle arc or vanishing of the regular Herglotz wave with angular density the measured far column. If the latter held for each selection, analyticity would make this wave zero on *every* rival boundary component. It would then be a transparent incidence on the whole rival. Normality of its far operator puts the nonzero measured column in the orthogonal complement of the kernel, ruling this out. At least one component carries a reached level arc. The birational normalization and analytic propagation along that individual Jordan curve give the full simple regular level \(F(r\mathbb S^1)\). The native parameter at infinity is on the outside of this circle and cannot cross it on its real access through the rival exterior, since its physical image would meet the selected component itself. At the seed the exterior side therefore lifts to the exterior of the parameter circle. The orientation and argument-principle proof supplies univalence of \(F\) on \(|\zeta|\ge r\), irrespective of the other components. [Period, normalization and physical access proofs](algebraic-rivals-are-laurent-levels.md)

The continued true total vanishes identically on this parameter circle by the analytic wall identity. For \(r\ne1\) this is exactly the trace tested above. In fact it also supplies equal data for the individual regular level alone: the native exterior pullback on \(|\zeta|\ge r\) descends to the exterior of that level, is outgoing after the prescribed plane is subtracted, and satisfies the Dirichlet trace there. Hence outside the locally finite second-level exceptions \(r=1\) and the selected component is the whole true boundary. Finally the frequencies at which *any* fixed-direction equal-column rival protrudes beyond the true body are locally finite, by the exterior nodal-wall theorem. Outside them the rival is contained in the true solid. A matching full true boundary and connected rival exterior then fill that solid by Jordan separation, so the rival equals the true body. [Fixed-obstacle exterior nodal-wall frequency theorem](../Schiffer_Ansh/scratchpad/fixed-obstacle-discrete-wall-frequencies.md)
