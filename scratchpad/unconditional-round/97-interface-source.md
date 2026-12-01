# One compulsory source moment at the filled wall, and a passive screen control

At the simple third eigenvalue, a single real test function formed from the **first two filled eigenfunctions** detects every source from a limiting buried match. Its forced moment is bounded below by measured data on one collar ball, in every dimension and at every scale. Separately, a compact connected passive screen with connected complement can scatter the prescribed traveling plane with an exactly conjugate-antipodal column, strictly signed work, and arbitrarily large total cross section. The outer zero wall supplies a genuine extra condition.

## The filled host forces one nonzero source moment

Use the two-cell setting of [92](92-first-pair.md). The bounded connected smooth host \(B\) has connected exterior, \(k^2=\mu=\lambda_3(B)\) is simple, and \(\lambda_2<\mu<\lambda_4\). The limiting physical quadratures, after one constant phase rotation, are \(f,b\) in \(B\). The entire \(f\) is the actual third eigenfunction with its physical amplitude. Write \(Z\) for the closure of its interior nodal interface. The real \(H^{-1}\) source \(\sigma\) of the companion is supported on \(Z\) and has radiation prescribed in (2) of [92](92-first-pair.md). Write
\[
 Q(v,w)=\int_B(\nabla v\cdot\nabla w-\mu vw),\qquad E=-Q(b,b)\ge0.
\]
For tests in \(H^1_0(B)\) the equation is \(Q(b,v)=\langle\sigma,\tilde v\rangle\), with zero extension denoted by a tilde. Indeed \(b\) glues to the exterior companion in \(H^1_{\rm loc}\); a zero-extended test contributes no exterior integral. The work \(E\) can also be calculated using the measured forward amplitude and the real Green quadratic in (5) of [92](92-first-pair.md).

Take real \(L^2(B)\)-orthonormal Dirichlet eigenfunctions \(\phi_i\) for \(\lambda_i\), with \(\phi_1>0\), and put \(\delta_i=\mu-\lambda_i\) for \(i=1,2\). Set
\[
 t_i=\sqrt{\delta_i}\,(|f|,\phi_i),\qquad
 e=\frac{(-t_2,t_1)}{\sqrt{t_1^2+t_2^2}},\qquad
 \psi=\frac{e_1}{\sqrt{\delta_1}}\phi_1+
       \frac{e_2}{\sqrt{\delta_2}}\phi_2 .
\]
Here \(t_1>0\). The sign of \(\psi\) is immaterial. Let \(P\Subset B\) be any ball in a measured free collar in a visible nodal cell. Its companion \(b_P\) is the measured exterior germ continued through the regular wall. Define
\[
 D_P=\operatorname{dist}_{L^2(P)}
    \big(b_P,\operatorname{span}_{\mathbb R}\{\phi_1,\phi_2,f\}|_P\big).
\]
Every sequence of strictly buried exact matches approaching the threshold forces
\[
       |\langle\sigma,\tilde\psi\rangle|^2
                 \ \ge\ E+(\lambda_4-\mu)D_P^2,\qquad D_P>0.       \tag{1}
\]
Both sides remain unchanged on adding a silent hidden-cell source to a representative with the prescribed radiation. Thus failure of (1) excludes all such matches in a neighborhood of the limiting frequency and direction.

To prove this, set \(u=|f|\). Then \(Q(u,u)=0\) since taking absolute values preserves the real Dirichlet energy. Also \(Q(b,u)=0\), since \(u\) has continuous zero trace on \(Z\) and the \(H^{-1}\) source there annihilates every \(H^1\) test zero quasi-everywhere on \(Z\). For the latter step use the usual characterization of \(H^1_0(\mathbb R^n\setminus Z)\) by quasi-continuous representatives. For \(v\in H^1_0(B)\) write \(a_i(v)=\sqrt{\delta_i}(v,\phi_i)\), \(i=1,2\). Subtract \(c u\) from \(b\), with \(c=a(b)\cdot t/|t|^2\). The result \(w=b-cu\) has \(Q(w,w)=-E\) and \(a(w)=(a(b)\cdot e)e\). Testing against \(\psi\) gives \(\langle\sigma,\tilde\psi\rangle=-a(b)\cdot e\). Thus the full spectral expansion gives the identity
\[
       |\langle\sigma,\tilde\psi\rangle|^2
                  =E+\sum_{i\ge4}(\lambda_i-\mu)|(w,\phi_i)|^2.   \tag{2}
\]
On \(P\), \(u\) is a fixed sign times \(f\). Consequently the restriction of the positive spectral tail of \(w\) differs from \(b_P\) by an element of the three-dimensional space in the definition of \(D_P\). This proves the bound. If \(D_P=0\), applying \(-\Delta-\mu\) on \(P\) to an exact representation eliminates its two lower-mode coefficients. Indeed the two lower eigenfunctions cannot be proportional on an open ball, since \(\lambda_1<\lambda_2\). Then \(b_P\) would be proportional to \(f\), contrary to continuation to the independent exterior quadratures of the traveling plane. For the possible silent addition in (2) of [92](92-first-pair.md), the change of \(b\) in \(B\) is in \(\operatorname{span}\{f,u\}\). It leaves \(a(b)\cdot e\) unchanged, and leaves \(Q(b,b)\) unchanged by the same orthogonality.

This gives a geometry-only rejection if \(\psi\) vanishes on \(Z\), including its boundary endpoints by zero extension. More generally the exact radiating source must act on this particular restriction. If \(\sigma\) is a finite signed measure, for example, one can upper bound the left moment by \(\|\sigma\|_{\rm TV}\sup_Z|\psi|\). These tests allow arbitrary sizes and irregular interfaces.

There is a strict cost for every nonnegative capacitary penalty \(m\) realizing the relaxed companion. In the notation of the [two-cell relaxed limit](../the-companion-on-both-sides-of-a-third-mode-nodal-line.md),
\[
                            \int_Z|\psi|^2\,dm>1 .                    \tag{3}
\]
If the integral is finite, \(\psi\) belongs to the form domain. Testing the relaxed eigenfunction equation with \(b\) and \(\psi\) gives \(E=\int_Z|b|^2\,dm\) and \(\langle\sigma,\tilde\psi\rangle=-\int_Zb\psi\,dm\). Equation (1) and Cauchy–Schwarz force \(E>0\) and improve (3) to \(1+(\lambda_4-\mu)D_P^2/E\) as a lower bound. If \(\psi\) has infinite penalty then (3) holds directly. This includes the hard-screen convention of vanishing quasi-everywhere on the hard part. The normalization in (3) comes from the shifted energies \(\delta_i\).

## A connected lossless screen with exact antipodal data

Fix \(k>0\), \(n\ge2\), and incident field \(p=e^{ikt}\) in coordinates \(x=(y,t)\in\mathbb R^{n-1}\times\mathbb R\). For every \(M>0\) there is a real-analytic graph disk \(\Sigma\), with a nonnegative bounded local surface coefficient \(v\) supported on the whole closed disk, such that the outgoing solution of
\[
              (-\Delta-k^2)U+v\,\operatorname{Tr}_\Sigma U\,dS=0,
                    \qquad U=p+U^s                                  \tag{4}
\]
satisfies all of the following:

* \(\operatorname{supp}v\,dS=\Sigma\) and \(\mathbb R^n\setminus\Sigma\) is connected.
* With \(\gamma\) the outgoing Green far coefficient, \(F/(i\gamma)\) is nonzero and Hermitian under \(e\mapsto-e\), and \(\int_{S^{n-1}}|F|^2>M\).
* Writing \(U=f+i b\), \(f\) is real entire and zero on \(\Sigma\), the companion source is real, and \(\langle\sigma,b\rangle=-\int_\Sigma v b^2\,dS<0\). The exact optical law \(\Im(F(d)/\gamma)=k\|F\|_2^2\) holds.
* \(\inf_{\mathbb R^n}|U|>1/2\). In particular there is no enclosing wall of zero total pressure.

Here \(d\) is the positive \(t\)-direction. The real positive surface form is the usual local delta interaction. Its direct outgoing solution is unique in this setting. The imaginary part of the homogeneous Green identity gives zero far field, and Rellich and continuation in the connected complement give zero everywhere in \(H^1_{\rm loc}\). The real surface coefficient acts without absorption. This construction directly verifies (4) weakly. For the general surface-interaction framework see [Behrndt, Exner, Holzmann and Lotoreichik](https://arxiv.org/abs/1512.08658).

### One graph patch

Take a bounded closed base disk \(D\) and a real smooth density \(s\le0\), strictly negative in its interior and vanishing to all orders at its edge. Write \(G=\Phi^+_k\), \(K=\Im G\), and \(t_*=\pi/(2k)\). The kernel \(K\) is a constant times \(\int_{S^{n-1}} e^{ik\theta\cdot x}\,d\theta\), real and entire in position. Its derivatives are bounded on real space and decay at infinity. Prescribe the real measure on a graph \(t=t_*+h(y)\) by pushforward
\[
               \langle\sigma_h,\varphi\rangle
                 =\varepsilon\int_D s(y)\varphi(y,t_*+h(y))\,dy.
\]
The equation which puts the real part of \(U=p+iG*\sigma_h\) to zero on the graph is
\[
       h(y)=-k^{-1}\arcsin\!\left[
           \varepsilon\int_D K(y-y',h(y)-h(y'))s(y')\,dy'\right].    \tag{5}
\]
For small positive \(\varepsilon\) this maps a fixed small sup-norm ball in \(C(D;\mathbb R)\) into itself with Lipschitz constant less than \(1/2\). Use the bounded first derivative of \(K\) and the branch of \(\arcsin\) near zero. At its fixed point the ambient equation \(\cos(kt)-K*\sigma_h=0\) has nonzero \(t\) derivative on the graph, so the unique small graph is analytic through its edge.

The whole outgoing potential \(G*\sigma_h\) has sup norm at most \(C\varepsilon\). Near the graph the Newtonian singularity is integrable in the \(n-1\) base variables, uniformly in the observation point, since the distance dominates \(|y-y'|\). In dimension two use the integrable logarithm. The kernel is bounded at distances bounded away from zero. Take \(\varepsilon\) small enough that the norm is below \(1/4\) and \(\sin(k(t_*+h))>3/4\). The continuous companion \(b=\sin(kt)+\Re G*\sigma_h\) is positive on the full graph. With
\[
              v=-\frac{\varepsilon s}
                    {b\sqrt{1+|\nabla h|^2}}
\]
equation (4) holds because \(L U=i\sigma_h\) and \(\operatorname{Tr}_\Sigma U=ib\). Its column is \(F(e)=i\gamma\widehat{\sigma_h}(ke)\), giving exact antipodal symmetry. It is nonzero, for instance since \(\widehat{\sigma_h}(kd)\) is a nonzero weighted sum of phases in a small common angular interval. Testing \(\bar q\) against \(U=p+G*q\), \(q=i\sigma_h=-vU\,dS\), gives \(\langle\bar q,U\rangle=-\int v|U|^2\in\mathbb R\). The outgoing flux identity gives the stated optical law with its physical normalization.

### Arbitrarily large cross section on one connected support

Keep this weak patch and its single-patch column \(F_1\) fixed. For a fixed integer \(N\) translate \(N\) copies in a base direction by \(jL\), \(j=1,\ldots,N\). On their disjoint base disks solve (5) simultaneously. The off-diagonal kernel and its first derivative tend uniformly to zero as \(L\to\infty\). Hence contraction persists, and on each recentered disk the graph tends uniformly to the single-patch graph. The angular column is therefore, in \(L^2\),
\[
       F_L(e)=F_1(e)\sum_{j=1}^N e^{-ik e\cdot c_j}+o(1),
\]
with \(c_j\) the transverse translation vectors. The cross terms in its squared norm tend to zero by Fourier decay on the sphere for the \(L^1\) density \(|F_1|^2\). Thus \(\|F_L\|_2^2\to N\|F_1\|_2^2\).

To get connected support, take one large closed base disk containing all the copies. First solve (5) on this entire disk with the same densities on the copies, zero elsewhere. Its restriction to the copies is the preceding solution. Uniform contraction still holds for sufficiently large \(L\): at any observation base point at most one patch center is within \(L/3\), and the other contributions and their first \(t\)-derivatives are \(o(1)\) for fixed \(N\). The single-patch sup and Lipschitz estimates were uniform over all observations. The same nearest-center argument keeps the global outgoing potential below \(1/3\), using the integrable near singularity and far decay of \(G\). Now add a sufficiently small smooth negative density strictly negative in the entire large disk's interior and flat at its edge. For this fixed disk, contraction and uniform convergence of graphs persist as the added coefficient tends to zero. The direct bound on the added potential is its coefficient times a finite disk-dependent constant, and the nearest-center estimates for the old terms persist for the small graph displacement. Thus \(b>0\) on the graph and \(\sup|G*\sigma|<1/2\) still hold. The far field depends continuously on the base weights and graph heights. Choosing \(N\), then \(L\), then the added coefficient gives \(\|F\|^2_2>M\). The final continuous graph disk has connected complement, by extending the height continuously off the disk and straightening the graph by a vertical homeomorphism.

This control separates the restrictions imposed by the compact passive interface from the measured outer zero wall. Even an arbitrarily large scattering cross section is compatible with the antipodal condition and strictly negative work on a connected screen. For an actual strict buried match (1) still requires a definite projection on the first two modes of its specific enclosing host. The argument leaves open whether a positive surface interaction can meet all those wall conditions, or whether any such interaction can arise from exact smooth matching solids.
