# Frequency separation uniform over the direction of the single incident wave

Fix a pair of distinct admissible obstacles. Write \(A(k,d,\omega)=F_1(\omega,d;k)-F_2(\omega,d;k)\) and

\[
h(k)=\min_{d\in S^{N-1}}\|A(k,d,\cdot)\|_{L^2(S^{N-1})}.
\]

The minimum exists by continuity and compactness. The two candidates may carry separate fixed componentwise choices of Dirichlet or Neumann condition, and smooth fixed real Robin coefficients work under the direct regularity hypotheses in [the frequency audit](frequency-transversality-audit.md). All constants below depend on the pair.

## 1. Audit of the linear rate

At any positive zero \(k_*\) there are constants \(0<c<C\) and \(\delta>0\) such that

\[
 c|k-k_*|\le h(k)\le C|k-k_*|
 \qquad (|k-k_*|<\delta).
\]

Near every \((k_*,d_*)\) the field difference \(A(k,d,\cdot)\) is real analytic with values in \(L^2\). In local real analytic sphere coordinates the incident wave and its traces on any fixed smooth truncation are analytic in \(k,d\) with uniform bounds on a small complex parameter neighborhood. The fixed-domain variational inverse is analytic in \(k\), locally about each positive real frequency. The exterior integral on the truncating sphere gives the joint analytic dependence in the observation direction as well. Therefore \(f=\|A\|_2^2\) is a scalar real analytic function of the finite-dimensional parameters: take the continuous real quadratic form of the Hilbert-valued analytic map. The upper bound follows by holding one direction with \(A(k_*,d_*,\cdot)=0\) fixed.

If the lower bound failed, use minimizing incident directions and their compactness to pass to a limit direction \(d_0\). Then \(A(k_*,d_0,\cdot)=0\). In a local coordinate chart around \(d_0\), the semianalytic set

\[
 \{ (k,d,b): k\ne k_*,\quad b>0,\quad f(k,d)<b(k-k_*)^2\}
\]

accumulates at \((k_*,d_0,0)\). Real analytic curve selection supplies an arc approaching this point from the set, analytic also at its endpoint. Write its components as \(k(t),d(t),b(t)\). The nonconstant frequency difference has a first nonzero coefficient, \(k(t)-k_*=c_0t^p+O(t^{p+1})\). The inequality gives \(\|A(k(t),d(t),\cdot)\|_2=o(t^p)\). [Analytic curve selection, Appendix, Lemma 5.1](https://arxiv.org/pdf/1410.3312)

Let \(P=P_1-P_2\) map entire incident solutions at the fixed frequency \(k_*\) to their far-field differences. In the order \(p\) coefficient of the last far field, all terms involving a change of frequency consist of \(c_0H\), where \(H=\partial_k A(k_*,d_0,\cdot)\). This follows by subtracting \(A(k_*,d(t),\cdot)\) and integrating \(\partial_k A\) along the frequency segment. The order \(p\) coefficient of the fixed-frequency term is \(P I_p\), where

\[
 I_p(x)=[t^p]\exp(ik_* d(t)\cdot x).
\]

This coefficient is an entire homogeneous Helmholtz solution. Differentiation at fixed wavenumber commutes with the equation on every compact spatial set. It also commutes with the continuous, linear fixed-frequency scattering map on boundary traces. Vanishing of the order \(p\) coefficient in \(L^2\) now gives \(c_0H+P I_p=0\). Both sides are continuous in the observation direction, so the identity holds everywhere. This contradicts [the entire-incident range obstruction](frequency-transversality-audit.md). This argument includes arcs on which the frequency speed vanishes to high order while the incident direction changes to first order.

**What worked.** The entire incident Taylor coefficient accounts for all higher angular derivatives along the selected arc. No tangent rank or smoothness assumption on the set of colliding directions is needed. **Where it stops.** The constants and the neighborhood can change with the underlying obstacle pair. The linear lower bound is zero exactly at a collision.

## 2. A bounded number of observation directions

For this fixed pair, a fixed compact positive frequency band, and any nonempty open observation cap, **at most \(N+1\) observation directions in the cap** can be chosen so that, for every incident direction and every frequency in the band,

\[
 c_1\|A(k,d,\cdot)\|_2
 \ \le\ \max_j |A(k,d,\omega_j)|
 \ \le\ C_1\|A(k,d,\cdot)\|_2 .
\]

The same receiver locations thus detect all collisions and give the linear rate of Experiment 1 after minimization over incidence. Their existence is deterministic. They may be selected from any prescribed countable sequence dense in the cap.

Here is a more general sampling lemma. Let \(K\) be a compact semianalytic subset of a real analytic parameter manifold of dimension \(n\), \(Y\) a connected compact real analytic observation manifold with smooth positive measure, and \(A(p,\omega)\) a jointly real analytic complex function near \(K\times Y\). The same estimate holds with \(n+1\) evaluations. Components where \(A\) vanishes identically contribute only zero and can be discarded. On the others \(f(p)=\|A(p,\cdot)\|_2^2\) is a nonzero nonnegative real analytic scalar function.

Resolve the divisor of \(f\) over a neighborhood of \(K\). The proper analytic resolution \(\pi\) is onto and is locally a finite composition of smooth blowups over the compact set. In coordinates around each point over \(K\), one has \(f\circ\pi=x^{2\alpha}v(x)\) with \(v>0\) an analytic unit. Normal crossings give monomial times unit. Each exponent is even because one can change the sign of its coordinate across the smooth divisor away from the other divisors in a full real chart, and \(f\circ\pi\) is nonnegative everywhere. [Bierstone and Milman, canonical desingularization](https://arxiv.org/abs/alg-geom/9508005)

The pulled-back numerator \(A(\pi(x),\omega)\) is jointly divisible by \(x^\alpha\). For each coordinate \(x_j\) fix the remaining parameters in the chart. Its \(L^2(Y)\) norm is \(O(|x_j|^{\alpha_j})\). All transverse derivatives of orders below \(\alpha_j\) vanish at \(x_j=0\) as \(L^2(Y)\) functions and, by angular continuity, vanish pointwise. Joint analytic Taylor division gives each coordinate factor, hence their product. The quotient

\[
 B(x,\omega)=\frac{A(\pi(x),\omega)}{x^\alpha\sqrt{v(x)}}
\]

is real analytic and satisfies \(\|B(x,\cdot)\|_2=1\) even on the exceptional divisors, by continuity. A different chart can change the sign of this normalization, which leaves the absolute values invariant.

Cover \(\pi^{-1}(K)\) by finitely many compact semianalytic chart pieces, for example intersections with closed coordinate boxes whose interiors cover it. Treat these copies as a finite disjoint union of parameter sets. Start with all the pieces as the residual set. Stratify this compact semianalytic set into finitely many connected real analytic strata. Choose one parameter point in each nonempty stratum. Each corresponding angular profile \(B\) is nonzero and analytic on the connected \(Y\), so the directions where it is nonzero form a dense open subset of the chosen cap. Select one direction from the prescribed dense sequence in the finite intersection of these open sets. On each stratum the new evaluation is an analytic function nonzero at its selected point. Its zero set there has strictly smaller dimension, and zero-dimensional strata disappear. The residual after this evaluation is compact semianalytic. Repeat. After at most \(n+1\) evaluations the residual is empty. Compactness and continuity now give uniform positive lower and finite upper bounds for \(\max_j|B(x,\omega_j)|\). Multiplication by \(\sqrt{f\circ\pi}\) proves the inequalities, including at points of exact equality. For scattering parameters \((k,d)\), \(n=N\). The same dimension bound holds for any fixed finite list of pairs by taking disjoint copies. [Semianalytic geometry and stratification](https://www.numdam.org/item/PMIHES_1988__67__5_0/)

**What worked.** Resolving only the scalar squared norm controls all observed data jets, including arbitrarily close approach to exact equality. The sampling construction repeatedly excludes a lower-dimensional residual set. **Where it stops.** Receiver locations depend on the prescribed compact family. The argument neither computes conditioning constants from noisy data nor supplies the receiver locations for an unknown unrestricted obstacle pair.

## 3. Fixed frequency and incidence on an analytic shape family

Let \(K\) be a compact semianalytic set of parameters in a \(q\)-dimensional analytic family of obstacles with jointly analytic far fields. At one fixed \(k,d\), apply Experiment 2 to the differences over \(K\times K\). At most \(2q+1\) fixed receivers in any open cap retain the full \(L^2\) separation, up to constants, for every pair in the family. Wherever the full one-wave map is known to identify the geometry in this family, these receivers suffice as well. For example a compact bounded set of nondegenerate planar ellipses can be parameterized by the two center coordinates and the three entries of a positive definite symmetric matrix specifying its shape. The analytic dependence follows by truncating outside a common ball, locally pulling the ellipse back to a fixed domain by an affine change of coordinates extended smoothly to be the identity near the outer sphere, and using analytic inversion. Eleven receivers suffice for either fixed wall condition by [the one-column ellipse theorem](phase-ellipses.md). Compact semianalytic bounds on centers and on the minimum and maximum semiaxis exclude degeneration. Any subset inside that compact search class uses the same receivers.

There is an exact obstruction to extending this counting statement to arbitrary \(C^2\) shapes. Given any fixed \(M\) receivers, vary a smooth sound-soft ball by small disjointly supported normal bumps with \(2M+1\) independent amplitudes. Restrict the amplitude vector to a small sphere \(S^{2M}\). The measured complex samples define a continuous map \(S^{2M}\to\mathbb R^{2M}\). Borsuk–Ulam gives identical samples for two antipodal amplitude vectors. They specify distinct smooth obstacles. The seed ball and bumps can be made small enough to put every shape in one known ball with first Dirichlet eigenvalue greater than \(k^2\). Full-aperture single-wave uniqueness there follows from the Dirichlet discrepancy argument, so the entire patterns of this indistinguishable sampled pair do differ.

**What worked.** The number of receivers depends only on parameter dimension once the compact analytic search family is fixed. **Where it stops.** The topological example distinguishes finite-dimensional shape restrictions from the entire admissible class and leaves full-aperture Problem 1 intact.
