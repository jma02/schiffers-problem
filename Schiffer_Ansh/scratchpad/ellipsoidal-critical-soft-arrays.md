# One-wave uniqueness for soft particle arrays through all three capacity regimes

Fix a filled ellipsoidal screen \(S=\{x_1=0,\ \sum_{i=2}^n x_i^2/a_i\le1\}\) in \(\mathbb R^n\), \(n\ge2\), and \(K<\infty\). On the plane put
\[
             \beta(y)=\left(1-\sum_{i=2}^n y_i^2/a_i\right)^{-1/2}.
\]
Use a square grid of mesh \(\ell\), retaining cells \(Q'\) a distance at least \(2\sqrt n\,\ell\) from the relative rim and contained in \(S^\circ\). Put one ball \(B_r\) at each cell center. Write \(b=\ell/4\), and choose its radius \(0<r<b\) by
\[
                \operatorname{cap}_{B_b}(\bar B_r)
                    =t\int_{Q'}\beta(y)\,dy,\qquad 0<t<\infty .
\]
These concentric condenser capacities strictly increase from zero to infinity, so every \(t\) specifies disjoint smooth particles. There is \(\ell_0(S,K)>0\) such that for every \(0<\ell<\ell_0\), every \(t>0\), every direction and \(0<k\le K\), their union is identified by one plane-wave far field against all admissible bounded smooth sound-soft rivals with connected exterior. The number of balls diverges as \(\ell\) decreases. This uses the [ellipsoidal Dirichlet screen zero-set proof and porous screen limit](ellipsoidal-soft-screens-and-porous-arrays.md).

## Experiment 1. The limiting penetrable screen also excludes a complex-zero wall

For \(t>0\) consider the self-adjoint delta screen whose variational term is \(t\int_S \beta\,Tu\,\overline{Tv}\) in addition to the ordinary Helmholtz form on the ambient \(H^1\) space. In signed confocal coordinates denote reflection \(\omega_1\mapsto-\omega_1\) by \(\sigma\). The surface density in either hemisphere is \(dy=h_*(0)|\omega_1|\,d\omega\), whereas \(\beta=1/|\omega_1|\). The \(L^2(d\omega)\)-valued radial trace from the companion experiment therefore proves continuity of this positive quadratic form on ambient \(H^1\), even at the rim. The outer radiating problem is Fredholm: add a sufficiently large mass to the real form to obtain coercivity, using the usual outer boundary Gårding inequality. The added mass is compact in the truncated \(H^1\) space. Kernel uniqueness follows from the reality of the surface term, outgoing flux, Rellich and continuation in the connected complement of \(S\).

Continuity of \(U\) gives \(U_{\rm odd}(0)=0\). In the relative screen interior its jump condition is \(\partial_1U(0^+)-\partial_1U(0^-)=t\beta TU\); thus
\[
                  \partial_\xi U_{\rm even}(0)=\tfrac t2U_{\rm even}(0)
\]
since each lip normal derivative has factor \(\omega_1\) in \(\partial_\xi\). Equivalently this follows directly from integration in the separated variational form using \(h_*(0)\) as the radial boundary coefficient and counting both hemispheres. Both angular parity spaces are invariant under the confocal commuting family, so choose the joint angular eigenbasis also diagonal in parity. The incident trace \(I(0)\) is even with angular factorial coefficient decay, while \(\partial_\xi I(0)\) is odd. The outgoing scattered field is even by uniqueness. Its separated Robin forcing is \(t I(0)/2\) in \(\partial_\xi-t/2\) convention.

A unit mode Robin forcing is a bounded functional on ambient \(H^1\) by the same unweighted radial trace bound. The fixed-screen resolvent consequently has polynomial unit-mode energy (indeed bounded energy with spherical unit-norm forcing) for fixed \(k,t\). The separated scalar radial solutions and their derivatives at zero are polynomially bounded by the regular ODE as in the companion Dirichlet case. The fixed auxiliary enclosing ellipsoid gives the same far-sector estimates using the physical layer at positive confocal radius. Thus the proper meridian projection and holomorphic angular trace proof again forces any real exterior hypersurface of complex zeros onto a whole radial level \(\xi_*>0\).

For a sufficiently high total mode with a zero at \(\xi_*\), integration between zero and \(\xi_*\) gives
\[
  0=\int_0^{\xi_*} h_*\left(|R'|^2-B_j|R|^2\right)d\xi
       +{\bf1}_{\rm even}\,\tfrac t2 h_*(0)|R(0)|^2 .
\]
The angular high-mode \( -B_j>0\) estimate on this interval is unchanged. Hence the real far traces would lie in a fixed finite-dimensional angular span, contradicting the weakly vanishing, nonvanishing-norm plane wave at infinity. The limiting delta screen has no exterior hypersurface of complex zeros in any direction at any positive \(k\). Its nonzero physical exterior is connected. At \(t=0\) the physical field is simply the incident plane wave.

**What worked.** The inverse-square-root edge density exactly cancels the elliptic-coordinate lip Jacobian, preserving separation with a constant radial Robin coefficient. Both the Dirichlet odd modes and the positive Robin even modes retain the coercive radial contradiction. **Limit.** A general face density introduces angular coupling on the screen.

## Experiment 2. Derive the critical limit without a homogenization assumption

Let \(\ell_j\to0\) and \(t_j\to t\in(0,\infty)\). For each ball use its concentric radial harmonic corrector \(w_j\), zero in \(B_r\), harmonic between \(r\) and \(b\), one outside \(B_b\). Patch over all disjoint outer balls. Its energy is \(\sum_Q\mu_Q\), where \(\mu_Q=t_j\int_{Q'}\beta\). This is bounded since \(\beta\) is integrable. The correctors converge strongly to one in \(L^2\) and weakly in \(H^1\), since their supports of deviation from one are in a shrinking plane tube and \(0\le w_j\le1\).

Let \(u_j\) vanish in the true solid and be uniformly bounded in \(H^1\) on a fixed measuring ball. Take a weak limit \(u\), with strong \(L^2\) convergence. For any fixed smooth \(\psi\) put \(v_j=\psi u_j\). Annular Green's formula gives, with a linear rather than conjugate test convention,
\[
       \int\nabla w_j\cdot\nabla v_j
            =\sum_Q\mu_Q\fint_{\partial B_b}v_j .
\]
The inner boundary terms vanish by the Dirichlet traces. The radial outer normal derivative is constant on each sphere and its integral is the condenser capacity. Let \(Q\) be the \(n\)-cube with equator \(Q'\) and side \(\ell_j\). Fixed-cube trace bounds, Poincaré modulo the constant mean and scaling give
\[
 \left|\fint_{\partial B_b}v_j-\fint_{Q'}Tv_j\right|
           \le C\,\ell_j^{(2-n)/2}\,\|\nabla v_j\|_{L^2(Q)}.
\]
After summing with \(\mu_Q\) the error is bounded by
\[
 C\|\nabla v_j\|_2\left(\sum_Q\mu_Q^2\ell_j^{2-n}\right)^{1/2}
 \le C'\|\nabla v_j\|_2\big(\ell_j[1+|\log\ell_j|]\big)^{1/2}\to0 .
\]
Indeed Jensen's inequality gives an upper bound \(C\ell_j\int_{\mathrm{dist}(y,\partial_{\rm rel}S)>c\ell_j}\beta^2\) for the squared factor. The smooth rim makes that integral \(O(1+|\log\ell_j|)\).

The plane-cell sum equals the integral of the trace against \(t_j\) times the piecewise cell average of \(\beta\), set to zero on the trimmed edge strip. These weights converge strongly to \(t\beta\) in every \(L^p(S)\), \(1<p<2\), by density and contraction of cell averaging. On the fixed plane the bounded \(H^1\) functions have strongly convergent traces in \(L^q(S)\) for some \(q>2\) by the compact Sobolev trace embedding. Choose conjugate \(p=q/(q-1)\). The limit of the annular Green formula is therefore \(t\int_S\beta T(\psi u)\).

Test the actual exterior weak equation on the fixed measurement ball with \(w_j\psi\); this is an admissible Dirichlet test for all balls. The product rule term is \(\int\psi\nabla w_j\cdot\nabla u_j=\int\nabla w_j\cdot\nabla v_j-\int u_j\nabla w_j\cdot\nabla\psi\), whose second summand tends to zero by \(u_j\to u\) strongly in \(L^2\) and \(\nabla w_j\rightharpoonup0\). All other terms pass to the ordinary limiting Helmholtz form by boundedness, weak convergence and \(w_j\to1\) in \(L^2\). The fixed outgoing boundary is undisturbed. Thus the weak limit satisfies exactly the delta-screen equation of Experiment 1 on smooth tests and then, by continuity, on all \(H^1\) tests.

Possible unbounded physical energies are eliminated by dividing the solution by its diverging norm and applying the same limit argument with normalized data tending to zero. Exterior uniqueness and the \(H^1\) Gårding inequality for the prelimit Dirichlet problem give a contradiction to normalization. For bounded solutions the limiting physical field is unique. Free-region elliptic estimates give smooth convergence on compact subsets away from \(S\); exterior layer representation gives uniform decay at large radius.

**What worked.** Relative capacity determines the total outer flux of each corrector exactly. The logarithmic growth of the squared edge weight still gives a vanishing error after replacing the small spheres by face averages. **Limit.** This proof treats balls on a planar grid with the displayed capacity prescription. It does not identify the effective surface potential of every critically porous arrangement.

## Experiment 3. Uniformity through dilute, critical and dense arrays

For \(t_j\to0\), the sum of the disjoint concentric capacitary tests bounds the relative capacity of the entire solid by \(t_j\int_S\beta\to0\), giving the free plane-wave limit and one-sided uniqueness. For \(t_j\to\infty\), use the local capacity criterion in the companion note. For a concentric enclosing radius \(C\ell_j\) containing \(3Q\), monotonicity and the explicit concentric formula give
\[
  \frac1{\operatorname{cap}_{3Q}(\bar B_r)}
     \le \frac1{\mu_Q}+
       \begin{cases} C'\ell_j^{\,2-n},&n\ge3,\\ C',&n=2.\end{cases}
\]
On every retained cell \(\mu_Q\ge t_j\ell_j^{n-1}\) since \(\beta\ge1\), so the local capacity ratio tends to zero. The limiting field is the Dirichlet screen field of the companion proof.

If uniform uniqueness were to fail there would be a sequence with \(\ell_j\to0\), positive \(t_j\), wavenumbers \(0<k_j\le K\) and directions converging along a subsequence. The bounded enclosure gives uniform small-capacity uniqueness after rescaling if \(k_j\to0\). Otherwise pass to \(k_*>0\) and \(t_j\to t\) in the compactified interval \([0,\infty]\); the preceding cases give a limit field with connected nonzero exterior outside \(S\) up to a measure-zero subset. All matching rivals are confined to a fixed ball by uniform outgoing decay and the farthest-point test. The nonzero-path argument in the companion note now makes the filled joint region shrink to zero volume. A distinct equal-data pair requires a discrepancy component of volume bounded below at \(k_j\le K\), a contradiction.

**What worked.** The sparse, finite-density and saturated limits all have connected wave-accessible exteriors. This yields a single mesh threshold for all positive capacity scale factors \(t\). **Limit.** The threshold is qualitative and depends on the prescribed upper frequency and the screen semiaxes.
