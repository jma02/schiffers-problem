# One-wave recovery near a disk with a frequency-dependent continuation radius

Normalize the comparison disk to radius one. Let \(b\) be sufficiently large and set
\[
 a_b=\left(\frac{\log b}{10^6 b^3}\right)^{1/5}.
\]
For any \(0<a<a_b\) and \(M<\infty\), every filled smooth planar Jordan host sufficiently close in Hausdorff distance to the disk is identified by **each individual prescribed plane wave** throughout \(0<k\le b\), against all admissible sound-soft rivals, if its normalized exterior conformal map is holomorphic on \(|w|>a\) and bounded by \(M\) on \(a<|w|<3\). The size of the neighborhood and the minimum frequency ceiling are qualitative. This replaces a constant electrical radius by a radius growing like \((k^2\log k)^{1/5}\). The proof keeps the number of angular intervals, their widths and the radial error uniform at this growing radius. [Fixed electrical radius and notation](inner-circle-any-electrical-radius.md) · [Inner-circle variational test](inner-circle-nodal-work.md)

## 1. Relative estimates for the continued wave

For large \(k\) write \(X=(k^2\log k/10^6)^{1/5}\), \(N=k^2/(2X)\), and \(p_n=N^n/n!\). Take incidence along the first coordinate. On the physical circle of radius \(X/k\), let \(u=\Re U\), \(g=X\partial_X\Re U\) for the continued disk total at fixed \(k\). The complex cosine coefficients are \(w_n i^n[J_n(X)-J_n(k)H_n(X)/H_n(k)]\), with \(H_n=J_n+iY_n\), \(w_0=1,w_n=2\) otherwise. Define \(A_n(z)=(z/2)^n/n!\) and \(B_n(z)=(n-1)!(2/z)^n\) for \(n\ge1\). We will prove, with absolute implicit constants,
\[
\begin{split}
\big\|u+ e^{-X}\Re\{\exp(iNe^{i\theta})+\exp(iNe^{-i\theta})\}\big\|_\infty
   &\le C k^{-1/10}e^{N-X},\\
\|\partial_\theta u\|_\infty&\le C N e^{N-X},\\
\|g+Nu\|_2^2&\le C\sqrt N\, e^{2N-2X}. \tag{1}
\end{split}
\]

Take the integer window \(|n-N|\le\sqrt{NX}\log k\). There \(n/N\to1\) uniformly. For \(t\le k\), put \(b_n(t)=n-tJ_n'(t)/J_n(t)\). Bessel's equation gives \(t b_n'=t^2-2n b_n+b_n^2\). Starting with \(b_n(t)\sim t^2/(2n+2)\), the upper barrier \(t^2/n\) has no first crossing for \(t<n\): at a putative crossing the right hand side is negative. The integral formula obtained by multiplying the equation by \(t^{2n-1}\) gives
\[
0\le b_n(t)-t^2/(2n+2)\le t^4/[n^2(2n+4)].
\]
The argument holds up to the first zero of \(J_n\) and the bounds exclude such a zero. Integrating \((\log(J_n/A_n))'=-b_n/t\) gives
\[
J_n(k)/A_n(k)=\exp[-q_n+O(k^2/n^2+k^4/n^3)],\qquad q_n=k^2/(4n).
\]

The Schläfli formula after \(s=ze^t/2\) gives \(-\pi Y_n(z)/B_n(z)\) as the integral of \(e^{z^2/(4s)}\) on \(s\ge z/2\) against \(s^{n-1}e^{-s}/(n-1)!\), up to \(O(1/B_n(z))\). The discarded exponential from the negative sheet has integral at most \(1/n\) in the original variable and the finite oscillatory integral is bounded by \(\pi\). For \(z=k\) restrict first to \(|s-n|\le\sqrt{nX}\log k\). There \(e^{k^2/(4s)}=e^{q_n}(1+O(X^2\log k/k))\). On its complement inside \(s\ge n/2\), the factor is at most \(e^{2q_n}\), and the omitted gamma mass is \(O(\exp[-cX\log^2 k])\). This tail follows by exponential weighting using the exact gamma integral \((1-t)^{-n}\), with \(|t|\) a small constant times \(\sqrt{X/n}\log k\). Below \(n/2\) the mass is exponentially small in \(n\), and the multiplier is at most \(e^{k/2}\) on the integration interval. Both \(1/B_n(k)\) and \(A_n(k)/B_n(k)\) are superpolynomially small by the factorial bounds. Thus \(H_n(k)/(-iB_n(k)/\pi)=e^{q_n}(1+O(X^2\log k/k))\).

For \(z=X\) and all orders \(n\ge2k-1\), the same split at \(n/2\) gives \(H_n(X)/(-iB_n(X)/\pi)=1+O(X^2/n)\). In particular the exact identity \(XH_n'(X)+nH_n(X)=XH_{n-1}(X)\) bounds the left side in modulus by \(C(X^2/n)|H_n(X)|\). Since \(A_n(k)B_n(X)/B_n(k)=p_n\), throughout the window
\[
\frac{J_n(k)}{H_n(k)}H_n(X)
 = e^{-X}p_n(1+O(k^{-1/10})).
\]
Indeed \(|2q_n-X|\le C X^2\log k/k\), and each error above is \(O(k^{-1/10})\) for the stated \(X\).

For completeness the omitted orders remain negligible even relative to \(e^{N-X}\). For every \(n\ge2k\) a fixed positive fraction of the gamma mass in the formula at \(k\) lies above \(k/2\), with positive multiplier at least one. Factorials make \(B_n(k)\) large uniformly there, so \(|H_n(k)|\ge cB_n(k)\). The Poisson integral bound \(|J_n(k)|\le A_n(k)\) now bounds the scattered coefficient by \(Cp_n\) and its radial derivative by \(C(n+1)p_n\). Outside the window the sum of \(p_n\), even with any fixed polynomial in \(n,N\), is \(\le e^N \operatorname{poly}(N)\exp(-cX\log^2k)\). Apply exponential weighting to \(\sum p_n e^{tn}=\exp(Ne^t)\) at \(t=\pm c\sqrt{X/N}\log k\), differentiating for moments. For \(0\le n<2k\) the elementary bound \(|J_n(k)/H_n(k)|\le1\) and the Schläfli upper integral at \(X\) give a combined bound \(\exp(O(k\log k+X))\), also for first derivatives. At order zero the same integral with weight \(s^{-1}\) begins at \(X/2\ge1\). The direct \(J_n(X)\) sums and derivatives are \(O((1+N+X)^2e^{X/2})\) by their Poisson bounds and the derivative recurrence.

Summing the window approximation proves the first two estimates in (1). For the radial error, the window coefficient of \(g+Nu\) from the scattered wave is bounded by \(C(1+|n-N|)e^{-X}p_n\). Use \(\max p_n\le C e^N/\sqrt N\) (Stirling), \(\sum p_n=e^N\), and \(\sum(n-N)^2p_n=Ne^N\), then Parseval. The omitted terms above have negligible squared norm. This proves (1). [Bessel definitions and recurrence](https://dlmf.nist.gov/10.6) · [Integral representations](https://dlmf.nist.gov/10.9)

## 2. Enough regions of alternating sign

The number of Neumann eigenvalues of the unit disk at or below \(X^2\), counting multiplicity, is at most \(3X^2\) for large \(X\). Only angular orders \(n\le X\) can enter by the angular energy. In each order the radial count is bounded by the order-zero count by the variational principle, since the angular potential is nonnegative and the form domain is contained in the radial domain. The latter count is at most \(2+X/\pi\): in addition to zero its levels are the squared positive zeros of \(J_1\). Consecutive positive zeros are at least \(\pi\) apart by the interval Dirichlet inequality applied to \(\sqrt t J_1(t)\), whose potential in the equation \(v''+(1-3/(4t^2))v=0\) is at most one.

Choose \(m=\lceil3X^2\rceil+1\). For \(0\le j<2m\) we have \(j\le8X^2\) and put \(\theta_j=\pi/2+j\pi/N\). In the dominant exponential of (1) the real part of the exponent is at least
\[
N-\frac{(8\pi X^2)^2}{2N}\ \ge\ N-\tfrac1{1000}\log k.
\]
Its imaginary part differs from \(-j\pi\) by \(O(X^6/N^2)=o(1)\). The other exponential is negligible. Thus the true \(u(\theta_j)\) has strictly alternating signs and modulus at least \(k^{-1/100}e^{N-X}\) for large \(k\). By (1) these signs persist, with half this lower bound, on disjoint intervals of half-width \(c k^{-1/100}/N\), for an absolute \(c>0\). On each such interval \(I\),
\[
N^2\int_I u^2\,d\theta\ \ge\ c' N k^{-3/100}e^{2N-2X}
   \ >\ \|g+Nu\|_2^2.
\]
The measured inner-circle test therefore requires at least \(m+1\) independent negative Neumann directions on the full disk if a rival inside it existed. This exceeds the inclusive Neumann count. The test requires only the specified disk field, with one physical incident direction.

For a high-frequency compact band use the [annulus capture](wavelength-depth-near-disk.md) and the [fixed physical circle transfer](inner-circle-nodal-work.md) at each limiting frequency \(\kappa\). The function \(X(k)/k\) decreases for large \(k\), so \(a<a_b\) is strictly inside every such circle. Cauchy data converge on the fixed free circle, preserving the finitely many strict intervals there. Counting Neumann levels inclusively absorbs any threshold at the limiting frequency. On the initial fixed lower band the earlier \(3.82/k\) theorem applies once \(b\) is sufficiently large. Together these give the asserted common neighborhood.

**What worked.** The angular orders giving the large inner-circle trace concentrate near \(N\), while only order \(X^2\) alternating intervals are needed. Estimating each coefficient relative to its actual factor \(e^{-X}\) keeps enough magnitude even at the last marked interval. **Where it stops.** The analytic depth still depends on the frequency ceiling. The constants bounding the size of the near-disk neighborhood are qualitative. The calculation uses continued Cauchy data and does not give a noise tolerance for the original far field.
