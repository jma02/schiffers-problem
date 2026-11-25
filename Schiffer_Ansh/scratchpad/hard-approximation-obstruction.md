# Analytic approximation on a physical collar does not control the hidden static coefficient

## Experiment 1. A single regular, nonalgebraic true wall with a divergent hidden coefficient

Fix \(r=1/2\), and, for \(|z|<1\), write

\[
 P(z)=(1-z)^{-4}\sin((1-z)^{-1}),\quad
 L(z)=\sum_{j=1}^{\infty}2^{-j}z^{2^j},\quad
 Q(z)=P(z)-P(0)+L(z).
\]

Let \(f(t)=t+\epsilon Q(r/t)\). For any fixed \(\rho\) strictly between \(r\) and one, choose \(\epsilon>0\) small enough that \(\epsilon r\rho^{-2}\sup_{|z|\le r/\rho}|Q'(z)|<1/2\) and \(\epsilon\sup_{|z|\le r/\rho}|Q(z)|<1/16\). The divided-difference estimate for \(Q\) on the convex disk \(|z|\le r/\rho\) makes \(f\) univalent for \(|t|\ge\rho\). Its regular physical true wall lies within \(1/16\) of the unit circle in the given parametrization, so its bounded solid contains \(B_{15/16}(0)\) by winding. The map has a full natural circle at \(|t|=r\). At each dyadic root of unity other than one, \(P\) is regular but the radial derivative of \(L\) diverges, since all sufficiently late terms of \(zL'=\sum z^{2^j}\) have the same real positive phase there. Such points are dense. The singularity at one itself follows also from unbounded \(P\) on the positive real radius and bounded \(L\).

On the positive real parameter path choose

\[
          v_n=n\pi,\qquad t_n=r/(1-v_n^{-1})\longrightarrow r.
\]

Here \(P(r/t_n)=0\), hence for all large \(n\) the images \(f(t_n)\) remain in the fixed physical interior disk \(B_{3/4}(0)\) upon further decreasing the fixed \(\epsilon\) if needed. They converge to \(r+\epsilon(1-\sin 1)\). Despite that, the second, spatially nonconstant real static coefficient \(Y\) of the low-frequency field diverges along these points with alternating sign. To see it, write \(h(t)=f(1/t)\) since all coefficients are real. The reflected physical harmonic derivative extends smoothly through \(r\). Integrating the Schwarz identity for \(H'\), as in [the rational static calculation](hard-rational-low-k.md), gives

\[
 Y(t)=-f(t)^2/4+ f(t)h(t)/2 -\int_1^t f(s)h'(s)\,ds+R(t)           \tag{1}
\]

on the real segment. The remainder \(R(t)\) is bounded as \(t\downarrow r\), because it is a constant plus the real part of the integral of \(-t^{-2}H'_{\rm phys}{}^*(1/t)\). Real parts of all the displayed terms are understood. Formula (1) is valid for any fixed incident direction after its physical coefficient is chosen. The true exterior map is regular at \(1/r\), so \(h'(r)=-r^{-2}f'(1/r)\ne0\).

With \(v=(1-r/t)^{-1}\), one has \(t=rv/(v-1)\), \(dt/dv=-r/(v-1)^2\), and \(P(r/t)=v^4\sin v\). Thus

\[
 \int_1^{t_n} f(s)h'(s)\,ds
   = \epsilon r h'(r)v_n^2\cos v_n+O(v_n).
\]

Indeed the oscillatory amplitude is \(-\epsilon r v^2 h'(r)+O(v)\), whose remainder has derivative \(O(1)\) by its fixed analytic expansion in \(1/v\). Integration by parts bounds the oscillatory integral of that remainder by \(O(v_n)\). The term from \(L\), the subtracted constant, and the linear term in \(t\) are bounded in the integral on the finite segment. All endpoint products in (1) are uniformly bounded at \(t_n\), and therefore

\[
         Y(t_n)=-\epsilon r h'(r)(n\pi)^2(-1)^n+O(n).             \tag{2}
\]

**What worked.** Oscillations of the inner chart create unbounded static continuation while their endpoints stay in a fixed compact subset of the true solid. The obstruction concerns the actual physical Neumann coefficient, including its harmonic correction. **What failed.** Bounding only the endpoint values of the chart, or the location of their physical images, does not bound this coefficient. Equation (2) gives no failure of uniqueness for the true wall. Its full natural circle satisfies [the complementary compact-path theorem](hard-full-natural-boundary.md).

## Experiment 2. Transfer the obstruction to Laurent-polynomial approximants

Take \(Q_M\) to be the degree-\(M\) Taylor polynomial at zero and \(f_M(t)=t+\epsilon Q_M(r/t)\). Then \(f_M\to f\) geometrically in every fixed differentiability norm on each fixed exterior collar \(|t|\ge\rho'>r\), using the Cauchy estimate on any intermediate circle. The analytic exterior maps are uniformly regular and univalent on the fixed physical collar \(|t|\ge\rho\) for all sufficiently large \(M\), by the same divided-difference bound with an arbitrarily small increase of the chosen bound. The physical walls and their static exterior solutions converge in that collar. For the last assertion one can also work entirely with the Schwarz Fourier identity: \(T=tH'\) has known positive Laurent coefficients of orders at most two from the physical incident polynomial and the normalization \(f_M(t)=t+O(t^{-1})\). All negative modes of \(T\) are those of \(t(f'h-fh')/2\) minus the reflected fixed finite positive modes. The real constant mode is fixed by that identity, and the imaginary constant is zero by single-valuedness of the real potential. The incident polynomial coefficients depend continuously on the first exterior Laurent coefficients. This gives locally uniform convergence of \(H'_{{\rm phys},M}\) on the physical exterior right down to the fixed wall. Normalize the irrelevant additive constant in \(Y\) at \(t=1\).

For each fixed \(n\), the points \(t_n\) lie strictly outside \(|t|=r\). On \([t_n,1]\), all factors in (1) for \(f_M\) therefore converge uniformly, so \(Y_M(t_n)\to Y(t_n)\). Choose an increasing \(M(n)\) making the errors in both \(Y_M(t_n)\) and \(f_M(t_n)\) less than one and \(1/32\), respectively. The approximating walls still enclose \(B_{7/8}(0)\) for sufficiently large \(n\). Their hidden physical image points stay in \(B_{7/8}(0)\), and the absolute static coefficients on those points grow at least quadratically. Thus analytic convergence on the physical collar, even through this specified sequence of Laurent-polynomial obstacles, does not give uniform bounds for the continued second-order coefficient over bounded images of the inner cylinder. The argument is about continuation estimates, not a vanishing sequence of actual uniqueness thresholds.

**What worked.** Normal convergence only needs to reach one fixed hidden parameter at a time to transfer the divergent values. **What remains.** This rules out the direct uniform-coefficient approximation proof. It does not rule out a different uniform approximation argument which uses a smaller fixed family of curves or exact fields rather than the second-order coefficient.
