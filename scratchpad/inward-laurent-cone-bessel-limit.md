# Two Bessel limits at the inward pole of a finite Laurent chart

Let \(F(\zeta)=a\zeta+a_0+\sum_{j=1}^p b_j\zeta^{-j}\) be a regular exterior chart of a planar sound-soft Jordan obstacle, with \(a b_p\ne0\) and \(p>1\). Consider the real pullback of one plane-wave total, continued through the true unit circle to the punctured parameter disk. For sequences \(k\downarrow0,\ r\downarrow0,\ d\to d_0\) with
\[
                      k|b_p|r^{-p}\longrightarrow y\in(0,\infty)
\]
the continued total cannot vanish on \(|\zeta|=r\) for all members of the sequence. The circles tested here can lie beyond loss of geometric univalence, where their images need not themselves be admissible physical walls. No convexity is needed.

Use the two real quadratures \(V_1=\Re U/\Re c_k\) and \(V_2=(\Im U-\beta_k\Re U)/k\), where \(\beta_k=\Im c_k/\Re c_k\) and \(c_k\) is the low-frequency monopole coefficient from the static expansion with reporting radius \(R\). On compact physical collars their static limits in conformal coordinates are \(R\log|\zeta|\) and \(\Re(\alpha\zeta-\bar\alpha/\zeta)\), respectively, with \(\alpha=a\bar d_0\) in complex notation. Thus their boundary \(\partial_{\log|\zeta|}\)-derivatives converge to \(R\) and \(\alpha e^{i\theta}+\bar\alpha e^{-i\theta}\). Write \(T=\log(1/r)\). The more precise limits, uniform in \(\theta\), are
\[
 \frac{V_1(r e^{i\theta})}{T}\ \longrightarrow -R J_0(y),\qquad
 r V_2(r e^{i\theta})\ \longrightarrow
 -\Re(\alpha e^{i\theta})\,\Gamma(1+1/p)(2/y)^{1/p}J_{1/p}(y).
 \tag{1}
\]
The positive zeros of \(J_{1/p}\) fall strictly between those of \(J_0\): the positive zeros increase strictly with order from 0 to 1 and those of \(J_0,J_1\) interlace. Consequently the two limits cannot both vanish identically in angle. [Static physical quadratures](../Schiffer_Ansh/scratchpad/mixed-laurent-low-frequency-endpoint.md) · [Static conformal profiles](../Schiffer_Ansh/scratchpad/soft-rational-low-frequency-mixed-rivals.md) · [Bessel zeros and interlacing](https://dlmf.nist.gov/10.21)

## Cauchy-data estimates on a growing angular strip

Write \(\ell=\log(1/k)\). Choose \(1/p<\gamma<\min(1,2/(p+1))\), and then \(0<\sigma<1\) sufficiently close to 1 so that \((2\sigma-1)\gamma>1/p\). On the physical collar \(0\le s=\log|\zeta|\le L=\gamma\ell\) one has \(\sup|V_1|\le C(1+\ell)^2\), \(\sup|V_2|\le C(1+\ell+k^{-\gamma})\). To verify the first, the physical total is uniformly bounded there by the compact-source representation and the \(O(1/\ell+k)\) conormal density on the true wall; the real Hankel kernel costs at most \(C(1+\ell)\) away from a fixed wall collar, where the static expansion is already known. Moreover \(\Re c_k\asymp 1/\ell\).

For the second estimate subtract the layer representation evaluated at a fixed exterior point away from the wall, where \(V_2\) is bounded. The real part of the outgoing kernel is a constant times \(Y_0\); it multiplies the bounded density \((\Im-\beta_k\Re)\partial_\nu U/k\). It costs at most \(C(1+\ell)\) for physical points away from the wall with \(|x|\lesssim k^{-\gamma}\). The imaginary part of the kernel is a constant times \(J_0\); its density after the quadrature normalization is \(O((1/\ell+k)/k)\) because \(\beta_k\) stays bounded. Its difference from its value at the fixed exterior point is \(O(k^2(1+|x|)^2)\) uniformly in the compact source. The incident difference costs \(O(1+|x|)\). Since \(k(1+|x|)\) stays bounded, the asserted estimate follows. Normalizing a real quadrature changes the incoming and outgoing coefficients, so this subtraction is made on the original complex physical layer.

If \(M_k\) is either of these physical suprema, the wall conormal Fourier coefficients \(h_n\) in the angular variable satisfy
\[
               |h_n|\le C(1+|n|)^2 M_k\,
                            e^{-\sigma(L-1)|n|}\qquad (n\ne0).
 \tag{2}
\]
Here constants are independent of small \(k\). To see this reflect the field oddly across \(s=0\), reflecting its potential \(V=k^2|e^{s+i\theta}F'(e^{s+i\theta})|^2\) evenly. Its constant angular coefficient is uniformly \(O(k^2 e^{2L})\) on \([-L,L]\); its finitely many nonconstant coefficients of orders up to \(p+1\) are \(O(k^2)\), since the only growing positive radial power is the angularly constant leading term. Thus
\[
 \sum_m e^{\sigma L|m|}\sup |V_m|
       \le C(k^2 e^{2L}+k^2 e^{\sigma L(p+1)})=o(1).
\]
Use the Dirichlet Green kernel for \(-\partial_s^2+n^2\) on \([-L,L]\), bounded for \(n\ne0\) by \(e^{-|n||s-s'|}/(2|n|)\). The homogeneous interpolation of the endpoint values costs at most \(C M_k e^{-|n|(L-|s|)}\), with \(C\) uniform for \(L\ge1\). The weight \(\exp(\sigma(L-|s|)\min(|n|,N))\) transfers through the convolution with cost \(e^{\sigma |n||s-s'|+\sigma L|m|}\). Thus every nonzero mode has weighted supremum bounded by \(CM_k+o(1)H_N/|n|^2\), where \(H_N\) is the maximum over all modes; the zero mode costs at most \(M_k\). Absorb and let \(N\to\infty\). On \(|s|\le1\), the radial mode equation also bounds the second derivative by \(C(1+|n|)^2 M_k e^{-\sigma(L-1)|n|}\), applying the same weighted convolution bound. A first-derivative interpolation estimate on this interval proves (2). [Reflected Fourier estimate for the finite Laurent cylinder](../Schiffer_Ansh/scratchpad/algebraic.md)

## The continued characteristic integral

Set \(A=-T+i\theta,\ B=\bar A\), \(Z(u)=F(e^u),\ \widetilde Z(v)=F^\#(e^v)\), and \(J_k(v)=\sum_{j\ge0}(-k^2v/4)^j/(j!)^2\). With \(H(u)=\sum_n h_n e^{nu}\), either normalized quadrature is
\[
 \frac12\int_{-B}^{A} H(u)\,
 J_k\!\left((Z(A)-Z(u))(\widetilde Z(B)-\widetilde Z(-u))\right)du .
 \tag{3}
\]
The formula has zero trace on \(B=-A\), prescribed conormal \(H\), and satisfies the characteristic equation by direct differentiation. Take \(u=x+i\theta\) with \(x\) decreasing from \(T\) to \(-T\). The kernel is uniformly bounded throughout the integration since \(k(e^{T}+e^{pT}+1)=O(1)\). Moreover except within fixed-width neighborhoods of the two ends, it approaches \(J_0(y)\) in the following averaged sense: along points whose distances to both ends tend to infinity, \(kZ(u)\) and \(k\widetilde Z(-u)\) tend to zero, while the endpoint product \(k^2 Z(A)\widetilde Z(B)\) tends uniformly to \(y^2\). Boundedness and a middle-interval truncation thus give the stated limit for the mean of the kernel. [Characteristic Cauchy integral](nonalgebraic-rival-wall-patches.md)

For the first quadrature, (2) bounds the sum of the nonconstant terms of \(H\) uniformly by \(o(1)\) on the entire integration segment, since \(T=\ell/p+O(1)\) and \(\sigma\gamma>1/p\). Its mean tends to \(R\) by the fixed physical collar expansion. The integral divided by \(T\) therefore gives the first limit in (1).

For the second quadrature, the sum of the orders \(|n|\ge2\) in \(rH\) is \(o(1/T)\) uniformly on the segment. Indeed (2) gives at most a power of \(\ell\) times \(k^{(2\sigma-1)\gamma-1/p}\), whose exponent is strictly positive. The bounded zero mode contributes \(O(rT)\). The two first conormal coefficients tend to \(\alpha,\bar\alpha\). At the positive end put \(x=T-h\). The weight \(r e^x=e^{-h}\) localizes there, and for fixed \(h\ge0\) the kernel tends uniformly in angle to \(J_0(y\sqrt{1-e^{-ph}})\): the small nonnative parameter in \(\widetilde Z(-u)\) now supplies \(e^{-ph}\) times the leading term in \(\widetilde Z(B)\), while \(kZ(u)\to0\) since \(p>1\). At \(x=-T+h\) the conjugate coordinate supplies the same kernel and \(r e^{-x}=e^{-h}\). Dominated convergence and the orientation of (3) give the second limit, because
\[
 \int_0^\infty e^{-h}J_0(y\sqrt{1-e^{-ph}})\,dh
       =\Gamma(1+1/p)(2/y)^{1/p}J_{1/p}(y).
\]
This identity follows by integrating the convergent Bessel series termwise after \(v=e^{-ph}\).

One spectral consequence is that any continued common-trace sequence \(r\downarrow0\) on the shrinking-frequency end must leave every fixed shell eigenvalue index. For a bounded index, set \(t=r/\zeta\) and \(G_r(t)=r^pF(r/t)\). On \(r<|t|<1\) the normalized squared wavenumber \(k^2 r^{-2p}\) is an eigenvalue with weight \(|G'_r(t)|^2\). These weights are uniformly bounded up to both annulus boundaries. On a fixed annulus compactly inside the unit disk away from zero they converge to \(p^2|b_p|^2 |t|^{2p-2}>0\). The min–max principle gives a positive uniform lower bound by unit-disk Dirichlet Poincaré and a finite upper bound for each fixed index by test functions on that interior annulus. Consequently a bounded-index sequence would have a subsequence in exactly the prohibited regime of (1). This leaves open a continued branch of unbounded index with \(k|b_p|r^{-p}\to\infty\).
