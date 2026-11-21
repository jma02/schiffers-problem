# A bounded globally univalent natural-boundary map with unbounded negative static continuation

The remaining class in [the maximal-chart theorem](hard-schlicht-maximal-continuation.md) contains examples where even the actual spatial part of the second real static coefficient tends to \(-\infty\). Both the chart parameter and the physical endpoint remain in compact subsets of the true unit disk and true solid, respectively. The parameter chart and the physical image map are globally univalent. Thus the supremum estimate used for rectifiable barriers cannot be inferred solely from boundedness and global univalence of the map. This construction concerns the static coefficient and makes no claim of scattering nonuniqueness.

## Experiment 1. Construct two oppositely spiraling Jordan exteriors

Take \(\beta=1/3\), \(p=1/12\), and a sufficiently large fixed \(L\). On \(|\zeta|<1\) set

\[
 u=L-\log(1-\zeta),\quad X(u)=u^{-p}e^{iu^\beta},\quad Y(u)=u^{-p}e^{-iu^\beta},
 \quad X_0=X(L),\quad Y_0=Y(L)=\bar X_0.
\]

Both maps \(X(u(\zeta)),Y(u(\zeta))\) are univalent and have globally Lipschitz inverse on their images, including their continuous closed-disk parametrizations. Here is a direct check. For \(u=x+iy\) one has \(x>L-\log2\) and \(|y|<\pi/2\). Let \(v\) have \(\Re v\ge x\). If \(\Re v\ge 3x/2\), then the difference of the moduli of the two mapped values is at least \(c x^{-p}\): uniformly the modulus is \((\Re u)^{-p}(1+O(x^{\beta-1}))\). Otherwise set \(D=-p(\log v-\log u)\pm i(v^\beta-u^\beta)\). The derivative of this logarithm along the straight segment has imaginary part of constant sign and size comparable to \(x^{\beta-1}\), with real part \(-p/\Re u+O(x^{\beta-2}+x^{-2})\) pointwise with the current real coordinate in place of \(\Re u\). Hence \(|D|\asymp x^{\beta-1}|v-u|\). When \(|D|\le1\) this gives a mapped difference at least \(c x^{-p+\beta-1}|v-u|\). When \(|D|>1\), \(\Re v-x\gtrsim x^{1-\beta}\) since the imaginary parts lie in a fixed bounded interval. Moreover

\[
 \Re D=-p\log(\Re v/x)+ O(x^{\beta-1})\le -c x^{-\beta},
\]

using \(\beta<1/2\). Thus the moduli differ by at least \(c x^{-p-\beta}\). These polynomial bounds all dominate a constant times \(e^{-x}\min(1,|v-u|)\), an upper bound up to a fixed factor for \(|\zeta(u)-\zeta(v)|\). The boundary point \(\zeta=1\) maps to zero continuously; comparing it with a finite point obeys the same inverse Lipschitz bound. This proves the assertion and injectivity on the boundary as well. Away from one the maps extend regularly through the circle by these formulas. The two arcs spiral into zero at \(\zeta=1\). Their total length diverges, as along the boundary there \(u=x+O(i)\) with bounded imaginary derivative tending to zero and the speed is comparable to \(x^{\beta-p-1}\).

Put \(\gamma=(d/d\zeta)X(u(\zeta))|_{\zeta=0}=X_0(-p/L+i\beta L^{\beta-1})\), \(m=\bar\gamma/\gamma\), and set

\[
 t(\zeta)=\frac{\lambda}{X(u)-X_0},\qquad
 f(t(\zeta))=\lambda m\left[\frac1{Y(u)-Y_0}+\delta P(\zeta)\right],\qquad
 P(\zeta)=\sum_{j\ge1}2^{-3j}\zeta^{2^j}.
\]

Take a fixed sufficiently small \(\delta>0\) and then a fixed sufficiently small \(\lambda>0\). Both unperturbed reciprocal maps remain inverse Lipschitz in \(\zeta\) at all finite pairs: their divided differences are the original divided differences divided by two bounded factors. As \(P'\) is uniformly bounded on the disk, the perturbed physical map remains univalent, including on the closed boundary. The two maps send \(\zeta=0\) to infinity with matching simple pole coefficient, so \(f(t)=t+O(1)\) and \(f'(\infty)=1\) in that normalization. The parameter image is the exterior of a compact Jordan solid \(C\). Its interior contains zero, since the unscaled reciprocal map is bounded away from zero on the entire disk, and scaling by small \(\lambda\) puts \(C\) strictly inside the unit disk. The restriction of \(f\) to \(|t|\ge1\) is therefore the regular analytic exterior conformal map of its own physical hard Jordan true wall. The whole inner parameter ring maps inside that wall by global univalence.

The barrier \(\partial C\) is full natural for this \(f\). At every dyadic root of unity other than one, the third Euler derivative \((\zeta\partial_\zeta)^3 P=\sum_{j\ge1}\zeta^{2^j}\) diverges along the radius, since all late terms are real positive there. These points are dense. Both unperturbed maps extend regularly and analytically there, so any extension of \(f\) through a nonempty barrier subarc would give one of \(P\) through such a point. This also shows why the irregular point at one alone does not produce an artificial continuation barrier. The full true map is bounded on its whole hidden ring.

**What worked.** Opposite spirals have bounded values and globally one-to-one parametrizations, while the added Lipschitz-small analytic function supplies genuine singularities densely on their barrier. **Where it stops.** Geometric bounds near the physical wall alone do not constrain the length of paths entering the hidden spiral end.

## Experiment 2. Compute the actual static coefficient at the spiral end

Approach along \(u\to+\infty\) real, i.e. \(\zeta=1-e^{L-u}\). Then both \(t\) and \(f(t)\) have finite limits \(t_0=-\lambda/X_0\ne0\), \(f_0\). Expanding the reciprocals gives

\[
 t=t_0+A X+O(X^2),\quad f(t)=f_0+B Y+O(Y^2)+O(e^{-u}),\quad
 A=-\lambda/X_0^2,\quad B=-\lambda m/Y_0^2.
\]

Here the error in \(P(\zeta)-P(1)\) is exponential since \(P'\) is bounded. The analytic reflected coordinate \(h(t)=f^*(1/t)\) is regular at \(t_0\). Integrating along the ray,

\[
 \int^t f\,dh=
 ABh'(t_0)\frac{i\beta}{\beta-2p}u^{\beta-2p}
 +O(1+u^{\beta-3p}).
\]

Indeed the \(f_0\) term integrates to bounded \(f_0 h(t)\); the next term is \(ABh'(t_0)\int YX'\,du\), with \(YX'=u^{-2p}(-p/u+i\beta u^{\beta-1})\). All remaining terms are bounded by an integral of \(O(u^{\beta-3p-1})\) or an integrable exponential. Contributions from any fixed access prefix are constant.

The growing coefficient has strictly positive real part when \(\lambda\) is small. Indeed \(h'(t_0)=-f'^*(1/t_0)/t_0^2\) and \(f'^*(1/t_0)\to1\) as \(\lambda\downarrow0\) by the common scaling of the two normalized maps (the unscaled exterior derivative is evaluated at modulus comparable to \(\lambda^{-2}\)). Thus

\[
 iABh'(t_0)\longrightarrow -i\,m/Y_0^2
   =\frac{-i}{|X_0|^2}\frac{\bar q}{q},\qquad
 q=-p/L+i\beta L^{\beta-1}.
\]

Since \(\Re q<0<\Im q\), \(\Im(\bar q/q)>0\). The real part of the displayed limit is positive. For the true Neumann static coefficient the Schwarz formula gives \(Y_{\rm stat}=-|f|^2/4+\Re H\), and

\[
 H=fh/2-\int f\,dh-\int t^{-2}H'_{\rm phys}{}^*(1/t)\,dt+\text{constant}.
\]

The last integral has a bounded local holomorphic primitive at \(t_0\); consequently the physical coefficient \(Y_{\rm stat}\to-\infty\) at order \(u^{1/6}\). The accumulated value is on the uniquely specified continued branch from the true wall. Its leading negative real divergence is unaffected by an additive frequency-dependent constant or the incident direction. In particular an estimate of this static coefficient uniform over compact physical image locations fails even in the globally injective residual class.

**What worked.** In \(\int f\,dh\) the two opposite phases cancel, leaving a nonoscillatory growing real part with explicitly determined sign. **What remains.** This shows the differentiated perturbative coefficient is unbounded. It does not prove that the exact low-frequency field fails the shell sign test, or produce an equal-data rival.

## Experiment 3. Numerical increment check

[The standard-library check](hard_spiral_static_check.py) independently recovers the physical reflected derivative from the exterior inverse by Newton iteration and integrates the actual \(\int(f-f_0)\,dh\) in the phase \(v=u^{1/3}\). With \(L=30\), \(\lambda=10^{-4}\), \(\delta=10^{-6}\), its predicted positive coefficient in front of \(v^{1/2}\) is 0.563651524. The ratios of real increments to predicted leading increments are 0.92959 on \([8,32]\), 0.92455 on \([32,128]\), 0.99775 on \([128,512]\), 1.00102 on \([512,2048]\), and 0.99940 on \([2048,8192]\).

**What worked.** Subtracting the analytically bounded endpoint term stabilizes the quadrature and checks the sign using the recovered physical derivative. **Where it stops.** The program tests asymptotic increments numerically; the meromorphic Schwarz identity and shape assertions are proved in the preceding experiments.
