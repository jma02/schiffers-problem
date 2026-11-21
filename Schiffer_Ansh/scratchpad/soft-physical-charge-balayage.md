# A diameter-free bound on the charge induced by one plane wave

Let \(K\) be a bounded smooth sound-soft solid in three dimensions with connected exterior. It may have several components. Use \(N(x)=1/(4\pi|x|)\), \(G(x)=e^{ik|x|}N(x)\), and let \(I(x)=e^{ikd\cdot x}\). Write \(\mu\) for its Newtonian equilibrium measure, \(C=\mu(K)=\operatorname{cap}(K)\), \(a=C/(4\pi)\), and \(\kappa=ka\). Then the physical surface measure \(q=(\partial_{\nu_K}U)\,dS\) satisfies

\[
 \frac{\|q-I\mu\|_{\rm TV}}{C}=O\big(\kappa\log(1/\kappa)\big)\qquad(\kappa\downarrow 0)
\]

with an absolute constant for every such solid and every direction. The phase retained on \(\mu\) can vary arbitrarily across the conductor. An explicit bound proves that if \(\kappa\le119/400=0.2975\), then this one plane wave determines \(K\) against **every admissible sound-soft rival**. There is no diameter, separation, component count or topology parameter.

## 1. An all-frequency certificate from the physical charge

The exterior Green representation gives \(I-U=G*q\). For distinct equal-data obstacles let \(H\) be the filled union of both closed solids, obtained by adding every bounded complementary component. The two totals agree in the unbounded common exterior and extend continuously to its frontier, where one of the solids has a Dirichlet wall. Thus \(|G*q|=1\) on \(\partial H\), using the true obstacle's physical charge alone. The positive superharmonic function \(N*|q|\) dominates \(1\) there, hence on all of \(H\) by the minimum principle. Testing its inequality against the equilibrium measure of \(H\) and using its potential \(p_H\le1\) gives

\[
 \operatorname{cap}(H)\le\int p_H\,d|q|\le\|q\|_{\rm TV}. \tag{1}
\]

The argument also applies to a finite equivalent source compactly supported in the interior of the true obstacle that produces the same outgoing field. For the true wall itself it gives \(C\le\|q\|_{\rm TV}\) at every frequency. Equilibrium measures here refer to the energy normalization with kernel \(N\).

For clarity, one of the two physical fields has a nonempty bounded discrepancy component \(W\) in its own exterior inside \(H\), with zero boundary values: take a component of \(\operatorname{int}H\setminus K_j\) for whichever obstacle fails to fill \(H\). On the true wall of \(K_j\) the field vanishes by its boundary condition. On \(\partial H\) it vanishes by exterior equality and continuity (at a contact lying outside \(K_j\), its field is regular). Each real rotated part on \(W\) belongs to \(H^1_0(W)\): truncating its positive and negative parts at \(\epsilon\) gives interior-supported approximants, convergent in energy. Its two real parts are independent by continuation in the connected physical exterior and the linearly independent incident phases at infinity. On this connected component a nonzero real combination orthogonal to the first Dirichlet mode changes sign, since the eigenvalue cannot be simple and first. Each sign part obeys the Rayleigh quotient \(k^2\) and Faber–Krahn on its open sign set, whence

\[
 |H|\ge |W|\ge 2(4\pi/3)(\pi/k)^3.
\]

The isocapacitary inequality \(|H|\le(4\pi/3)(\operatorname{cap}(H)/(4\pi))^3\) implies the collision test \(k\|q\|_{\rm TV}/(4\pi)\ge2^{1/3}\pi\). Strict inequality is unnecessary for everything below.

## 2. Sweeping sources onto a conductor

Write \(p=N*\mu\), which equals one in \(K\). For an ambient finite source \(\nu\), let \(\Pi\nu\) be its sweep onto \(\partial K\) using interior harmonic measure in each solid component, exterior harmonic measure with zero value at infinity in the exterior, and the identity on the wall. Its mass bound is

\[
 \|\Pi\nu\|_{\rm TV}\le\int p\,d|\nu|. \tag{2}
\]

For a smooth wall test density \(\psi\), the harmonic lift of its Newtonian single-layer trace is \(N*\psi\) on both sides. Consequently \(\int (N*\psi)\,d\Pi\nu=\int (N*\psi)\,d\nu\). In particular the sweep preserves the Newton trace. These tests identify wall measures uniquely: every smooth wall datum is a Newton single-layer trace of the jump of the normal derivatives of its interior and decaying exterior harmonic lifts. These densities are bounded by ordinary smooth-wall Dirichlet regularity (\(C^2\) wall suffices); the same identity holds for such densities by approximation. Thus if \(w\) is compactly supported with \(-\Delta w\) a finite measure of the type below, the boundary charge for its trace \(f=w|_{\partial K}\) is \(\sigma_f=\Pi(-\Delta w)\). Indeed \(w=N*(-\Delta w)\) distributionally, and the potentials used here have continuous traces. No Helmholtz interior solvability is required.

For regular \(0<t<1\) choose \(w=f(p-t)_+/(1-t)\) for a globally defined test function \(f\). Write \(\lambda_t=|\nabla p|\,dS_{\{p=t\}}\). The flux through each regular equipotential is \(C\), and distributional differentiation gives

\[
 (1-t)\sigma_f=f\mu-\Pi(f\lambda_t)-2\Pi(1_{t<p<1}\nabla f\cdot\nabla p\,dx)-\Pi((p-t)_+\Delta f\,dx). \tag{3}
\]

The last term includes the interior of \(K\). This formula holds for \(f=I\) and for \(f=(G-N)*q\), since \(G-N\) is bounded Lipschitz, the smooth-wall conormal charge has bounded density, and \(\Delta f=-k^2G*q\) distributionally. Convolving in space by a smooth approximate identity justifies the product identity if desired; the potentials and first derivatives of \((G-N)*q\) are continuous by dominated convergence and its Laplacian is locally bounded.

## 3. Shape-free estimates on equipotential shells

The conductor \(L_s=\{p\ge s\}\) has capacity \(C/s\) since its equilibrium potential is \(\min(1,p/s)\). Thus \(|L_s|\le (4\pi/3)(a/s)^3\). The flux identity and coarea give \(\int_{t<p<1}|\nabla p|^2/p=C\log(1/t)\). Put \(l=\log(1/t)\), \(L=\sqrt{l(l+1/3)}\). Layer cake gives \(\int_{t<p<1}p^3\le(4\pi/3)a^3(1+3l)\). Cauchy–Schwarz yields the first inequality below. For the other two, integrate \((2s-t)|L_s|\) or \((2s-t)\int_{L_s}N(x-y)dx\) for \(t<s<1\). Rearrangement about \(y\) gives \(\int_{L_s}N(x-y)dx\le a^2/(2s^2)\) even when \(y\in L_s\).

\[
 \begin{aligned}
 \int_{t<p<1}p|\nabla p|&\le CaL,\\
 \int p(p-t)_+&\le (4\pi/3)a^3[3/(2t)-2+t/2],\\
 \sup_y\int p(p-t)_+N(x-y)\,dx&\le a^2[l-(1-t)/2].
 \end{aligned} \tag{4}
\]

These estimates retain the exterior harmonic-measure mass \(p\) in (2). Discarding that factor loses control as the electrical diameter increases.

## 4. Physical boundary equation and rational threshold

The trace relation is \(N*q=I-f\), \(f=(G-N)*q\), so \(q=\sigma_I-\sigma_f\). Applying (2)–(4) to the plane gives \(\|\sigma_I-I\mu\|\le AC\), where

\[
 A=\frac{2t+2\kappa L+(\kappa^2/3)[3/(2t)-2+t/2]}{1-t}.
\]

The two \(t\)-terms come from renormalizing the wall charge and sweeping the level charge, which carries harmonic-measure mass \(t\). The radial kernel bounds \(|G-N|\le k/(4\pi)\), \(|\nabla(G-N)|\le k^2/(8\pi)\) follow from \(|e^{is}-1|\le s\) and \(1+(is-1)e^{is}=-\int_0^s v e^{iv}dv\). Finally \(|\Delta f|\le k^2 N*|q|\). Equations (2)–(4) now give \(\|\sigma_f\|\le b\|q\|\), with

\[
 b=\frac{\kappa(1+t)+\kappa^2[L+l-(1-t)/2]}{1-t}.
\]

For \(b<1\),

\[
 \frac{\|q\|}{C}\le\frac{1+A}{1-b},\qquad
 \frac{\|q-I\mu\|}{C}\le\frac{A+b}{1-b}. \tag{5}
\]

All right sides are continuous in \(t\), allowing a regular sequence approaching any chosen \(t\). The choice \(t=\kappa\downarrow0\) gives the stated total-variation asymptotic. For the explicit all-rival theorem set \(t=1/6\). Since \(\log6<1.792\) and \(L<1.953\), at \(\kappa=119/400\) one obtains \(b<0.771\) and \(\kappa(1+A)/(1-b)<3.94<2^{1/3}\pi\). Each bound is monotone in \(\kappa\) at this fixed \(t\). The exact arithmetic is reproduced in [the checker](soft-physical-charge-check.py).

**What worked.** The wall trace of an equivalent source gives a capacity bound for the entire filled union of candidates. Sweeping physical rather than separately truncated incident and scattered fields yields a diameter-free perturbation estimate for the complex charge, including its varying incident phase. The resulting explicit radius extends the earlier \(\log(6/5)\) criterion.

**Where the argument stops.** Equations (3)–(5) take absolute values of the oscillatory kernel and several signed volume sources. They do not control \(q\) uniformly when \(b\ge1\). The formula uses the physical charge on a specified true solid; an arbitrary single far-field column need not fix one source distribution before a support is specified. The asymptotic above bounds the physical charge error in total variation; its logarithm has not been shown optimal.
