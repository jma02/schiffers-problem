# A uniform normal-trace error bound for a three-lobed soft wall

Let the wall be \(x=\rho(\theta)e_r\), with \(\rho=1+(7/20)\cos(3\theta)\), and set \(k=6\). Suppose \(w\) solves the outgoing exterior Helmholtz equation with Dirichlet trace \(f(\theta)\). Write \(F_j=\sup_\theta |f^{(j)}(\theta)|\) for \(j=0,1,2\). The normal points into the physical exterior. Then
\[
\|\partial_\nu w\|_{L^\infty(\partial D)}
 \le 15000 F_0+3600 F_1+3.1 F_2 .
\]
The bound applies to the difference of the true field and any radiation-condition-preserving numerical approximation whose point sources are all strictly inside the obstacle. In that use the complex trace residual, up to sign, is \(f\).

## Experiment 1. Bound the unknown derivative on a displaced outer face

The geometric bounds are \(0.65\le\rho\le1.35,\ |\rho'|\le1.05,\ |\rho''|\le3.15\). The perimeter \(L\) is at most \(2\pi\sqrt{1.35^2+1.05^2}<11\), and \(x\cdot\nu=\rho^2/\sqrt{\rho^2+(\rho')^2}>0.34\). Set \(R=1.35,\ \beta=0.34,\ q=\partial_\nu w,\ P=\|q\|_{L^2(ds)}\), and \(f_s=df/ds\) in arclength. Define the multiplier \(Mw=x\cdot\nabla w+(1/2-ik|x|)w\). Direct differentiation on the exterior gives
\[
\operatorname{div}\{2\operatorname{Re}(\overline{Mw}\nabla w)
             +x(k^2|w|^2-|\nabla w|^2)\}
=|\partial_r w-ik w|^2+|\nabla w-e_r\partial_r w|^2 .
\]
On an outer circle \(r=T\) the integral of the vector field's outward normal component tends to zero. Its integrand equals
\(T(|\partial_rw-ikw|^2-|\nabla_Tw|^2)+\operatorname{Re}(\bar w\partial_rw)\), with \(\nabla_Tw\) the tangential gradient there. The differentiated outgoing asymptotic gives \(\partial_rw-ikw=O(T^{-3/2}),\ \nabla_Tw=O(T^{-3/2}),\ \operatorname{Re}(\bar w\partial_rw)=O(T^{-2})\). Hence the integrated normal component at the obstacle, using \(\nu\) pointing into the exterior, is nonpositive. Splitting into its tangential and normal parts yields
\[
 \beta P^2
 \le R\|f_s\|_2^2
 +2\{R\|f_s\|_2+(1/2+kR)\|f\|_2\}P .
\]
From the quadratic inequality, \(P\le(2R/\beta+\sqrt{R/\beta})\|f_s\|_2+2(1/2+kR)\|f\|_2/\beta\). The two trace norms are at most \(\sqrt L F_1/0.65\) and \(\sqrt L F_0\). Thus \(P\le170F_0+51F_1\).

Write \(h(x)=|x|-\rho(\arg x)\). On \(h=\delta=1/12\) the distance to every point \(y\) of the true wall is at least \(\delta/2.2\). When \(|x-y|<\delta\), the segment has radius at least \(0.65-\delta\) and \(|\nabla h|=\sqrt{1+(\rho'/r)^2}<2.2\) there, so the claim follows by integrating \(\nabla h\). The case \(|x-y|\ge\delta\) already satisfies the bound.

The outgoing Green kernel \(\Phi=iH_0^{(1)}(k|x-y|)/4\) obeys \(|\Phi|<0.45,\ |\nabla_y\Phi|<5.3\) at that distance. Indeed, \(k|x-y|\ge 6\delta/2.2>0.2\). Nicholson's integral and positivity and monotone decrease of \(K_0\) show that \(|H_n^{(1)}(t)|\) decreases in \(t>0\) for \(n=0,1\). At \(t=0.2\) use \( |J_0|\le1,\ |J_1|\le0.1,\ |Y_0|\le(2/\pi)\log(2/t),\ |Y_1|=|Y_0'|\le2(1.1)/(\pi t)\). The series checks of these four bounds are given in the [small disk experiment, part 1](hard-disk.md). They yield \(|H_0|<1.8\) and \(|H_1|<3.52\). [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) and [the integral for \(K_0\)](https://dlmf.nist.gov/10.32.E9).

Green representation on this outer face uses a double layer with density \(f\) and a single layer with density \(q\). Taking absolute values gives
\[
 M_\delta:=\sup_{h=\delta}|w|
 \le 5.3L F_0+0.45\sqrt L P
 \le 313F_0+77F_1 .
\]

**What worked.** The star-shaped multiplier controls the \(L^2\) size of \(q\). Moving the evaluation to a positive distance from the boundary makes both layer kernels bounded without a singular quadrature estimate.

**Where it stops.** An \(L^2\) normal-trace estimate alone allows errors concentrated on very short arcs of the wall and does not certify the winding.

## Experiment 2. Recover pointwise normal control

Extend \(f\) throughout \(0\le h\le\delta\) by \(b(r,\theta)=f(\theta)\). For \(\mathcal L=-\Delta-36\), \(|\mathcal Lb|\le36F_0+F_2/0.65^2\). Define \(H=h-6h^2\). It increases from zero to \(1/24\) on this collar. There \(|\Delta h|=|1/r-\rho''/r^2|<9,\ |\nabla h|\ge1\), so
\[
\mathcal L H
=12|\nabla h|^2-(1-12h)\Delta h-36H
\ge12-9-36/24=1.5.
\]
Consequently the collar has the scalar comparison principle for \(\mathcal L\). In detail \(H+10^{-3}>0\) and \(\mathcal L(H+10^{-3})>0\) on the closed collar. A negative interior minimum of a supersolution divided by this positive function contradicts its differential inequality when its boundary values are nonnegative.

Put
\[
 A=24(M_\delta+F_0)+(36F_0+F_2/0.65^2)/1.5.
\]
For every constant \(\alpha\in\mathbb C,\ |\alpha|=1\), the functions \(AH\pm\operatorname{Re}(\alpha(w-b))\) are nonnegative on both collar faces and have nonnegative image under \(\mathcal L\). Comparison gives nonnegativity throughout. Both vanish on \(h=0\), so their derivatives from that wall towards the exterior are nonnegative. There \(\partial_\nu H=|\nabla h|<1.91\) and \(|\partial_\nu b|\le F_1/0.65\). Maximizing over \(\alpha\) gives \(\sup|q|\le1.91 A+F_1/0.65\). Substituting \(M_\delta\) from the previous experiment gives the asserted rounded-up constants.

**What worked.** The strict supersolution upgrades a pointwise bound away from the wall to a bound for the full complex normal derivative at the wall. If a computed normal trace winds and its verified minimum modulus exceeds this error, straight-line homotopy proves the same winding for the exact physical trace.

**Where it stops.** The inputs \(F_0,F_1,F_2\) and the minimum modulus and winding of the approximate trace need bounds over the whole circle. Sampling unvalidated values, including small boundary residuals at collocation nodes, does not by itself establish the certification criterion.

## Experiment 3. Validate the real Green kernels in the numerical estimate

[The Bessel evaluator](winding_bessel.py) takes pairs of binary64 arrays bounding real positive arguments in \([0.4,18]\) and returns enclosing pairs for \(J_0,Y_0,J_1,Y_1\). It assumes round-to-nearest IEEE binary64 for ordinary arithmetic. For each dyadic center \(t_*=j/16\), use the following steps.

1. Compute rational enclosures for \(J_0,J_0'\), the regular series \(S\) in \(\pi Y_0/2=(\log(t/2)+\gamma)J_0+S\), and \(S'\). Sum through series index 64. After that index the absolute successive ratios for the undifferentiated, differentiated and harmonic-number-weighted series are less than \(1/20\) since \(t_*^2/4\le81\). A common bound for the four tails is \(8(66)^2/\min(1,t_*)\) times the absolute first omitted term in the \(J_0\) series. The Machin identity for \(\pi\) uses alternating rational arctangent sums. For \(\gamma+\log(t_*/2)\), the code applies the harmonic-number expansion at \(m=128\) and adds \(\log(t_*/256)\). The first omitted Bernoulli term bounds the expansion error. The logarithm has an exactly representable terminating decimal argument and is enclosed by the neighbors of its correctly rounded 70-digit decimal value. [Integer-order Bessel power series](https://dlmf.nist.gov/10.8) · [digamma expansion and remainder](https://dlmf.nist.gov/5.11) · [decimal logarithm contract](https://docs.python.org/3/library/decimal.html#decimal.Decimal.ln).
2. Expand \(F=J_0,Y_0\) in \(z=t-t_*\). For \(F=\sum a_n z^n\), the Bessel equation gives \(t_*(n+1)(n+2)a_{n+2}=-(n+1)^2 a_{n+1}-t_*a_n-a_{n-1}\), with \(a_{-1}=0\). Rational interval arithmetic gives the polynomial coefficients for both \(F\) and \(-F'\) through degree 24. On \(|z|\le R_*=\min(t_*/2,1/2)\) the first-order system for \(F,F'\) has row norm at most \(1+2/t_*\). Therefore the pair's sup norm is at most \(5B\), where \(B\) bounds its norm at \(t_*\). Indeed, integrating on a straight radius gives amplification at most \(\exp(R_*(1+2/t_*))<5\). For \(d=1/32\), the tails of the two degree-24 series are separately bounded by \(5B(d/R_*)^{25}/(1-d/R_*)\), by Cauchy's estimate.
3. For the stored binary64 coefficients \(c_n\), sum the exact conversion bounds times \(d^n\), plus \(\gamma_{48}\sum |c_n|d^n\), where \(\gamma_{48}=48u/(1-48u)\) and \(u=2^{-53}\). The second term bounds Horner rounding (each of at most 48 arithmetic operations introduces a relative error at most \(u\)). In the subnormal range any additional absolute rounding terms are bounded by \(2^{-1074}\) per operation and the final added margin \(10^{-280}\) covers their amplification, since \(|z|\le1/32\). The table sums conversion, rounding and Cauchy tails, and rounds the result outward. For the chosen sample \(x\), the nearest center is obtained by scaling by 16 and rounding to nearest integer. Subtraction \(x-t_*\) is exact by Sterbenz's lemma, including at ties.
4. Propagate this point bound to the input interval. With \(\epsilon=\max(x-t_{\rm lo},t_{\rm hi}-x)\le0.005\), the same first-order system on the real interval amplifies the center bound by at most \(\exp((1+1/0.4)\epsilon)<1.018\). Thus \(|F'|\) and \(|F''|\) there are bounded respectively by \(1.03 B_x\) and \(1.03 B_x(1+1/t_{\rm lo})\) for the computed upper bound \(B_x\) on \(\max(|F|,|F'|)\) at the sample. The slack in 1.03 covers floating-point rounding of these auxiliary slope bounds. For wider inputs use the constant 13, valid by the preceding Nicholson bounds \(|F|<2,\ |F'|<4\) and the ODE \(|F''|\le2+4/0.4\). The variations and endpoint additions are rounded outward.

**What worked.** The local Taylor scheme keeps all oscillatory kernel evaluations in a regime without large cancellation. Ten test arguments, including one very near the first \(J_0\) root, enclosed the independent direct rational-series intervals for all four functions. The maximum point width on a 1,379-point mesh was \(2.23\times10^{-14}\).

**Where it stops.** The program bounds the real Bessel factors. It does not bound the source positions, collocation weights, angular tails or the winding by itself. An approximate operating-system Bessel call differed from the enclosures at some test points, making direct double-precision agreement an unreliable proof criterion.
