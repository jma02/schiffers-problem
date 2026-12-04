# A lower Fourier cutoff for the buried forward measurement

Keep the \(k=6.3\) asymmetric host, the closed half-radius guard and the one-wave receiver (1) of the [forward-window proof](buried-forward-window.md). Replacing its Fejér degree 1204 by **180** gives a receiver of angular-mean \(L^2\) norm below \(109.136\). A scalar threshold \(0.074\) separates that host from every allowed compact variational rival with additive angular-mean \(L^2(E)\) noise at most \(0.00065\). All constants below are verified by the [128-bit checker](buried-forward-short-window-check.py), using the original disk gap and baseline estimates.

## A form bound for the harmonic lift

For reporting radius \(b=.55\), smooth material radius at most \(a=.501\), let \(\sigma=\log(b/a)\). In the angular probability normalization let \(\mathcal D\) have Fourier multiplier \(|n|\). The fixed-trace Dirichlet principle for the full disk, the unknown obstacle and the entire solid radius-\(a\) disk gives
\[
 0\le L_0-\mathcal D\le L_{\rm annulus}-\mathcal D\le11I .
\]
The last bound follows from the explicit radial harmonic multipliers of the concentric annulus. The constant mode costs \(1/\sigma<11\), and the positive orders have excess \(n(\coth(n\sigma)-1)\le1/\sigma\). Hence the positive form difference extends to a bounded \(L^2\) operator of norm at most 11.

Project the original transmission equation against \(f_H\), the trace modes \(|n|>100\). The normalized reserved ground conormal satisfies \(\|p_H\|_2<.525\). Indeed sum the estimates \(|\widehat p_n|\le .045n/\sinh(.045n)\) from \(n=101\) upwards using ratio at most \((102/101)e^{-.045}\). This bound improves the elementary estimate \(\|p_H\|_2\le1\) used below. The regularized error operator has norm \(<36\), and \(|a_{\rm pole}|\le4+51\|f\|_2\) by the original mean test. Using the real part of \(\mathcal D-T\) on these orders gives
\[
 (202-4)\|f_H\|_2\le8+(11+36+51)\|f\|_2 .
\]
It follows that \(\|f\|_2\le2\|f_{\le100}\|_2+1\). Repeating the reporting-trace argument with \(|H_{100}^{(1)}|\) costs the same prefactors as before. At \(z=3.465\), the negative \(Y\)-recurrence already grows by at least \(50\) per order from \(100\) onward. Thus the relative far tail after order \(N\) is at most \(32(1+\|y_K\|_2)50^{-(N+1-100)}\), in particular less than \(10^{-8}(1+\|y_K\|_2)\) for either degree checked here.

## Leakage outside the forward window

Precisely \(V_N=(\cos(N\theta)-\cos(2N\theta))/(2N\sin^2(\theta/2))\). Set \(h=.4\) and \(F(\theta)=\csc^4(\theta/2)\). The angular-mean squared leakage thus equals \((4\pi N^2)^{-1}\) times the integral of \(F(\cos N\theta-\cos 2N\theta)^2\) over \([h,\pi]\). The square has mean 1 and cosine coefficients \(-1,1/2,-1,1/2\) at orders \(N,2N,3N,4N\). Integration by parts using \(F'\le0\) gives \(|\int_h^\pi F\cos(jN\theta)|\le2F(h)/(jN)\). With \(I=2(\cot(h/2)+\cot^3(h/2)/3)\), the squared leakage is therefore bounded by
\[
 \frac{I+2F(h)(1+1/4+1/3+1/8)/N}{4\pi N^2}.
\]
For \(N=180\) this gives leakage \(<.015835\). The original monotone optical quadratic then gives a rival reading \(>.1461689\) and an absolute true reading \(<.0017462\). The noise changes either reading by less than \(.0709383\). These leave the asserted threshold strictly between the two cases. The original guard approximation applies unchanged, including material touching the radius-\(1/2\) circle or ground resonance. A simpler pointwise bound on the numerator gives noise \(0.00050\) already at \(N=300\).

**What worked.** Domain monotonicity bounds the entire harmonic mixing operator by 11. Projecting before using the sign-controlled resonant load removes the need to absorb all its low-frequency mass in the high trace. **Limit.** The calibrated receiver still uses the specified angular aperture, and its numerical noise floor is for this buried class and this native far-field normalization.
