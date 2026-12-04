# Central exclusion at every fixed electrical radius for sufficiently high frequencies

Let \(X>0\) be any fixed number. There exists \(K_X\) such that for every \(k\ge K_X\), the analytically continued unit-disk field on the circle of radius \(\rho=X/k\) satisfies the [nodal boundary-work criterion](inner-circle-nodal-work.md) for the real part of a single incident plane. It excludes every admissible equal-data sound-soft rival compactly contained in this circle. Rotations give the same criterion at every incidence. The argument allows \(X\) to be a Dirichlet or a Neumann eigenfrequency of the unit reporting disk.

Consequently, for every fixed \(X>0\) and all sufficiently large \(b\) depending on \(X\), the following full-band result holds. Fix \(0<a<X/b\) and \(M<\infty\). A sufficiently small filled-Hausdorff neighborhood of the closed unit disk identifies each Jordan sound-soft host there by **each single prescribed plane wave**, against all admissible sound-soft rivals, for every \(0<k\le b\), provided its normalized exterior conformal map extends holomorphically to \(|w|>a\) and is bounded in modulus by \(M\) on \(a<|w|<3\). The common neighborhood may depend on \(X,b,a,M\).

## The continued disk coefficients

Write \(H_n=J_n+iY_n\), \(w_0=1,\ w_n=2\) for \(n>0\), and take incidence along the first coordinate. With \(u=\Re U(\rho,\cdot)\) and \(g=\rho\,\partial_r\Re U(\rho,\cdot)\), their real cosine coefficients are
\[
  c_n=\Re C_n,\quad a_n=\Re (X\partial_X C_n),\qquad
  C_n=w_n i^n\!\left[J_n(X)-\frac{J_n(k)}{H_n(k)}H_n(X)\right].
\]
The derivative holds \(k\) fixed. Put \(N=k^2/(2X)\), \(p_n=N^n/n!\), \(A_n(z)=(z/2)^n/n!\), and \(B_n(z)=(n-1)!(2/z)^n\) for \(n\ge1\). We use the convergent identity \(\sum p_n=e^N\) and its first two derivatives, in particular
\[
     \sum n p_n=N e^N,\qquad \sum(n-N)^2p_n=N e^N.
\]
All constants below may depend on \(X\), and all estimates hold as \(k\) grows with \(X\) fixed. The following bounds suffice:
\[
\begin{split}
 \left\|u+e^{-X}\Re\{\exp(iN e^{i\theta})+\exp(iN e^{-i\theta})\}\right\|_\infty
        &\le C_X e^N/\sqrt N,\\
 \|\partial_\theta u\|_\infty &\le C_X N e^N,\qquad
 \|g+Nu\|_2^2\le C_X\sqrt N\, e^{2N}.                   \tag{1}
\end{split}
\]

## Uniform estimates for the Bessel factors

For any real \(z>0\), the cosine integral with positive weight gives \(|J_n(z)|\le A_n(z)\). For \(n\) between \(N/2\) and \(2N\) set \(q_n=k^2/(4n)\), so \(q_n\) is bounded above in terms of \(X\). In the power series for \(J_n(k)/A_n(k)\), the coefficient of \((-q_n)^j/j!\) is \(\prod_{\ell=1}^j(1+\ell/n)^{-1}\). Its difference from 1 in absolute value is at most \(j(j+1)/(2n)\) by the product bound for numbers in \([0,1]\). Summing the absolute errors gives
\[
       J_n(k)= A_n(k)\,[e^{-q_n}+O_X(n^{-1})].
\]
[Bessel power series](https://dlmf.nist.gov/10.2#E2) · [Poisson integral](https://dlmf.nist.gov/10.9#E4)

For the irregular factor the real Schläfli integral gives
\[
 -\pi Y_n(z)/B_n(z)=
 \frac1{(n-1)!}\int_{z/2}^\infty s^{n-1} e^{-s}e^{z^2/(4s)}\,ds
       +O(1/B_n(z)).
\]
Indeed the bounded oscillatory integral and the \(e^{-nt}\)-weighted integral contribute at most \(\pi+1/n\) before normalization. For both \(z=k\) in the central range and \(z=X\) with \(n\) large, \(B_n(z)\ge n^{-1}(2n/(ez))^n\) grows faster than any power of \(n\). The integral of the normalized gamma weight over \(s\le n/2\) is at most \(e^{n/2}2^{-n}\), since \(e^{-s}\le e^{n/2}e^{-2s}\) there. On the part of this interval included in the Schläfli integral, \(e^{z^2/(4s)}\le e^{z/2}\). The contribution at \(z=k=O_X(\sqrt n)\) or \(z=X\) is therefore exponentially small. For \(s\ge n/2,\ z=k\), the mean-value theorem gives
\[
      |e^{k^2/(4s)}-e^{q_n}|\le C_X|s-n|/n.
\]
The normalized integral of \((s-n)^2\) over \([0,\infty)\) is \(n\) by three factorial integrals. Cauchy–Schwarz bounds the absolute first moment by \(\sqrt n\). At \(z=X\) the exponential on \(s\ge n/2\) is \(1+O_X(1/n)\). Finally \(A_n(z)/B_n(z)=nA_n(z)^2\) decays faster than any fixed power in both ranges. We obtain
\[
 \frac{H_n(k)}{-i B_n(k)/\pi}=e^{q_n}+O_X(n^{-1/2})
       \quad (N/2\le n\le2N),\qquad
 \frac{H_n(X)}{-i B_n(X)/\pi}=1+O_X(n^{-1})
       \quad(n\longrightarrow\infty).                         \tag{2}
\]
The adjacent-order derivative recurrence and the second estimate, applied at both \(n\) and \(n+1\), give \(|XH_n'(X)+nH_n(X)|\le C_X B_n(X)\). In fact \(XH_n'+nH_n=2nH_n-XH_{n+1}\), in which \(XB_{n+1}=2nB_n\). [Schläfli integral](https://dlmf.nist.gov/10.9#E7) · [Derivative recurrence](https://dlmf.nist.gov/10.6#E2)

## Summation and radial remainder

Since \(A_n(k)B_n(X)/B_n(k)=p_n\), (2) proves uniformly for \(N/2\le n\le2N\) that
\[
    \frac{J_n(k)H_n(X)}{H_n(k)}
       =p_n\,[e^{-2q_n}+O_X(N^{-1/2})].
\]
In this range \(|e^{-2q_n}-e^{-X}|\le C_X |n-N|/N\), using \(2q_n=XN/n\). For all \(n\ge2k\), the crude lower bound \(-Y_n(k)\ge B_n(k)/\pi-1-2/(\pi n)\) and the factorial estimate give \(|H_n(k)|\ge B_n(k)/4\) at all sufficiently large \(k\), uniformly in \(n\). Indeed \(2n/(ek)\ge4/e>1\). Thus \(|C_n|\le C_X p_n\) for every \(n\ge2k\), using \(|J_n(k)|\le A_n(k)\) and (2) at \(X\). For \(0\le n<2k\), \(|J_n(k)/H_n(k)|\le1\) and the upper Schläfli bound at fixed \(X\) gives \(|H_n(X)|+|XH_n'(X)|\le \exp(C_X k\log(k+1))\), with order zero included by its finite values. This also bounds all low-order coefficient sums, including fixed polynomial factors in \(k,n,N\), after increasing \(C_X\). [Explicit Schläfli bounds](central-guard-large-order-tail.md)

The sum of \(p_n\) with \(|n-N|\ge N/2\) is at most \(4e^N/N\) by the second factorial moment. Also \(\sum |n-N|p_n\le \sqrt N e^N\) and the entire direct \(J_n(X)\) contribution has absolute sum \(\le2e^{X/2}\). Consequently \(u\) differs uniformly from \(-2e^{-X}\Re\sum_{n\ge0}i^n p_n\cos(n\theta)\) by at most \(C_X e^N/\sqrt N\), allowing the harmless constant-mode difference as part of this error. Summing the two exponential series gives the first bound in (1). The derivative estimate follows by the first moment and the bound on low orders.

For \(n\ge2k\) the derivative estimate following (2) and the same lower bound on \(H_n(k)\) give \(|a_n+n c_n|\le C_X p_n\). The direct contribution is also covered because \(|XJ_n'(X)+nJ_n(X)|\le2n A_n(X)+X A_{n+1}(X)\le C_X p_n\) for large \(k\). Hence
\[
       |a_n+N c_n|\le C_X(1+|n-N|)p_n\qquad (n\ge2k).
\]
The maximum of \(p_n\) occurs at \(\ell=\lfloor N\rfloor\), and at least \(\lfloor\sqrt N\rfloor\) subsequent terms are each at least a fixed positive multiple of \(p_\ell\), by the product of the ratios \(N/(\ell+j)\). Thus \(\max p_n\le C e^N/\sqrt N\). Squaring and summing the last display, bounding one factor \(p_n\) by this maximum and using the second moment on the other factor, gives \(C_X\sqrt N e^{2N}\). The low-order squared sum is \(\exp(O_X(k\log(k+1)))\), negligible on this scale. Parseval proves the last assertion of (1).

## Alternating intervals and transfer to all rivals

Choose \(m\) once so that \(m+1\) exceeds the number of Neumann eigenvalues of the unit disk **at or below** \(X^2\), counting multiplicity. For \(j=0,\ldots,2m-1\) put \(\theta_j=\pi/2+j\pi/N\). At such a point \(iN e^{-i\theta_j}=N e^{-ij\pi/N}\). Its real part is \(N+O_m(N^{-1})\) and its imaginary part is \(-j\pi+O_m(N^{-2})\). The other exponent has real part \(-N+O_m(N^{-1})\). The first line of (1) therefore gives \((-1)^{j+1}u(\theta_j)\ge e^{N-X}/2\) for all sufficiently large \(k\). The derivative bound supplies a common \(c_X>0\), with \(c_X<\pi/3\), on whose disjoint intervals \(|\theta-\theta_j|\le c_X/N\) the same signed field exceeds \(e^{N-X}/4\). They alternate also across the last-to-first rim edge. For every such interval
\[
      N^2\int_{I_j}u^2\,d\theta\ \ge c'_X N e^{2N}
                  \ >\ \|g+Nu\|_2^2
\]
eventually by (1). The work criterion, with \(\gamma=N\), forces \(m+1\) independent negative Neumann trial functions in the full guard for any equal-data rival contained in it. This exceeds the variational count at \(k^2\) on \(B_{X/k}\) and proves central exclusion.

Take \(K_X\) sufficiently large for this conclusion, also \(K_X>\max(7,X)\), and take \(b\ge\max(K_X,XK_X/3.82)\). For \(a<X/b\) we have \(a<3.82/K_X\), so the earlier depth theorem gives the entire lower band \(0<k\le K_X\). For the compact upper band argue by contradiction with hosts approaching the disk, \(k_j\to \kappa\in[K_X,b]\) and incidences \(d_j\to d\). Fix the **physical** guard \(\rho=X/\kappa<1\) and \(a<s_0<s_1<\rho\). The annulus-capture proof places the rival in \(B_{s_1}\). Single-valued continuation on a larger physical annulus, agreement with the rival through the free exterior, and interior elliptic estimates give \(C^1\) convergence at the fixed circle to the disk field for \(\kappa,d\), exactly as in the \(k=64\) corollary. Rotate the limiting marked intervals to \(d\). Their inequalities persist for the sequence. Because we counted all levels up to and including \(X^2\), discreteness of the Neumann spectrum ensures the strictly negative count at \(k_j^2\rho^2\to X^2\) is eventually no larger than that count. This contradicts the work test and yields the common positive neighborhood on the upper band. [Annulus capture and lower-band theorem](wavelength-depth-near-disk.md) · [Physical guard transfer](inner-circle-nodal-work.md)

**What worked.** Near the order \(k^2/(2X)\), the coefficients have a deterministic factorial profile. On angular intervals near a transverse direction the boundary work has enough negative excursions to exceed any fixed number of available Neumann directions.

**Where it stops.** The threshold \(K_X\) and the allowable Hausdorff neighborhood are qualitative. The estimates hold separately for each fixed \(X\). They provide neither a prescribed rate for \(X\) growing with \(k\) nor a guarantee of inner-circle stability under noise in the measured exterior far field.
