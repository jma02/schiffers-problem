# A sharp finite jet identifies the point poles of a measured scattering quadrature

In dimension three, suppose the known real-phase combination of a measured far-field column satisfies
\[
 A(\omega)=-\frac{cF(\omega)+\overline{cF(-\omega)}}2
           =\sum_{j=1}^{r}a_j e^{-ik\omega\cdot p_j},\qquad
 p_j\in\mathbb R^3,\quad p_i\ne p_j,\quad a_j\ne0,\quad r\le M .
\]
For the physical real-pole construction the \(a_j\) are real and can all be positive. The uniqueness calculation also permits arbitrary complex weights. A jet of \(A\) at \(n\) uses only the corresponding angular jets of the *same* measured column \(F\) at the two antipodal observation directions \(n,-n\). All derivatives here are on the unit observation sphere.

## 1. One fixed direction, with a sharp worst-case bound

**Theorem.** The jet of \(A\) through total order \(4M-2\) at any one preassigned real direction \(n\) uniquely determines the sites and weights within the class of at most \(M\) atoms. The order cannot be decreased even for positive real weights in both alternatives.

To prove it, first bound the possible order of vanishing of any nonzero sum with \(P\) distinct atoms. Complete \(n\) to an orthonormal basis \(e_1,e_2,n\) and put \(\zeta=e_1+i e_2\). The complex bilinear dot product gives \(\zeta\cdot\zeta=0,\ \zeta\cdot\bar\zeta=2\). Use the local holomorphic sphere chart
\[
 \omega(t,s)=\frac{(1-ts)n+t\zeta+s\bar\zeta}{1+ts}.
\]
It satisfies \(\omega\cdot\omega=1\). The real sphere near \(n\) is recovered by \(s=\bar t\). Consequently its real spherical jet determines every mixed complex chart derivative of the same total order, by polarization in the two real tangent coordinates.

For an atom let \(z=\zeta\cdot p,\ h=n\cdot p,\ b=a e^{-ikh}\). Group the list by its \(J\) different complex transverse coordinates \(z_g\). Within one group the depths are distinct. A Vandermonde matrix in those depths implies that its sums \(\sum_{j\in g}b_j h_j^m\) cannot vanish for all \(0\le m<\#g\). Let \(m\) be the smallest nonnegative index for which any group has nonzero such moment. Then \(m\le P-J\), and *all* lower moments vanish within every group. At \(s=0\) we have \(\omega(t,0)=n+t\zeta\) and \(\partial_s\omega(t,0)=\bar\zeta-2t n-t^2\zeta\). Differentiating one exponential \(m\) times in \(s\) yields \(b e^{-ikz t}\) times a polynomial in the depth \(h\) of degree at most \(m\); the coefficient of \(h^m\) is \((2ikt)^m\). Indeed that highest power uses \(m\) first derivatives of the phase, and all higher derivative partitions contain fewer linear-in-depth factors. Within a fixed group all lower coefficients are common functions of \(t,z_g,\bar z_g\). The vanishing lower moments therefore give the exact identity
\[
 \partial_s^m A(t,0)=(2ik t)^m
       \sum_g e^{-ikz_g t}\sum_{j\in g}b_j h_j^m.
\]
The distinct exponents in this last nonzero sum form another Vandermonde system. Some \(t\) derivative of the sum of order \(\ell\le J-1\) is nonzero at zero. Taking the least such \(\ell\), the mixed coefficient of \(s^m t^{m+\ell}\) in the original chart is nonzero. Its total degree obeys
\[
 2m+\ell\le 2(P-J)+J-1\le 2P-2.
\]
Subtract two representations with at most \(M\) atoms each and merge equal sites. If their difference is nonzero it has \(P\le2M\), so some derivative through order \(4M-2\) distinguishes them. This proves uniqueness without selecting a favorable observation direction.

For sharpness use the \(2M\) sites \(p_j=(2\pi j/k)n\), \(0\le j\le2M-1\). Put binomial masses \({2M-1\choose j}\) on the even sites for the first positive measure and on the odd sites for the second. Each has exactly \(M\) atoms. The difference of their sphere transforms is
\[
 (1-e^{-2\pi i n\cdot\omega})^{2M-1}.
\]
Near \(\omega=n\), \(1-n\cdot\omega\) has vanishing order exactly two with a nonzero definite tangential Hessian. Thus the transform difference vanishes to order exactly \(4M-2\). Jets through \(4M-3\) cannot distinguish these positive alternatives. This sharpness is for the finite-source class. It does not assert the two example sources generate otherwise identical jets of a complete physical far field at finite angles.

## 2. An explicit reconstruction at a transverse viewing direction

When the \(z_j=\zeta\cdot p_j\) are distinct, put \(\lambda_j=-ik z_j\). Along the ruling \(s=0\),
\[
 m_v=\partial_t^v A(0,0)=\sum_j b_j\lambda_j^v .
\]
For \(r\) atoms use \(0\le v\le 2r-1\). The Hankel matrix \((m_{u+v})_{0\le u,v<r}\) factors as \(V\operatorname{diag}(b)V^\top\) with an invertible square Vandermonde \(V\). Solve its system with right side \(-(m_r,\dots,m_{2r-1})\) for \(c_0,\ldots,c_{r-1}\). The roots of \(\lambda^r+\sum_{v<r}c_v\lambda^v\) are the distinct \(\lambda_j\). Recover \(b_j\) from the first \(r\) moments by Vandermonde inversion, and \(z_j=\lambda_j/(-ik)\).

Let \(d_q=\partial_t^q\partial_s A(0,0)\), \(1\le q\le r\). The derivative of the chart used above gives
\[
 \sum_j b_j h_j\lambda_j^{q-1}
  =\frac{1}{2q}\left[
  \sum_j b_j\bar z_j\lambda_j^q
  -q(q-1)\sum_j b_j z_j\lambda_j^{q-2}
  -\frac{d_q}{-ik}\right].
\]
When \(q=1\) omit the term with \(q(q-1)\), including if an exponent vanishes. Solve one more \(r\)-by-\(r\) Vandermonde system for \(b_jh_j\). This recovers the real depths \(h_j\) without a wavelength ambiguity, \(p_j=(\Re z_j)e_1+(\Im z_j)e_2+h_j n\), and \(a_j=b_je^{ikh_j}\). The largest total jet order required is \(\max(2r-1,r+1)\).

If only an upper bound \(M\) is known, choose more than \({M\choose2}\) preassigned pairwise nonparallel real viewing axes. For a particular true atom list at most \({M\choose2}\) axes can be parallel to a site difference, the only way two transverse coordinates coincide. For each direction compute the rank of the \(M\)-by-\(M\) ruling Hankel matrix from the available moments; the largest rank equals \(r\). In fact a rectangular matrix of distinct exponent powers with \(M\ge r\) has full column rank, and merging or cancelling any repeated transverse exponent reduces the rank. Any maximizing axis therefore has all projections distinct. This is a finite deterministic procedure using jets at known directions under the source-count bound.

**What worked.** A complex sphere ruling retrieves both transverse coordinates by a single ordinary moment inversion, and the second chart direction retrieves longitudinal depth. Higher mixed derivatives handle even an exact collinearity along an arbitrarily preassigned observation axis.

**Where it stops.** An arbitrary physical far field need not have an atomic real quadrature. The finite jet reconstructs a source within the declared finite-source class and cannot by itself certify that an unrestricted input agrees with that source on the whole sphere. When the count bound is only a proposed model, the reconstructed transform can be checked against the full measured \(A\). The second measured angular combination is still used for the regular part of the real field and the nodal reconstruction.

## 3. Four-pole reconstruction and the sharp binomial example

The deterministic checker soft-atomic-jet-check.py synthesizes the ruling and mixed derivatives for four positive sources, solves the Hankel and depth systems, and compares the recovered positions and weights. The chosen depths include two separated by two full wavelengths with the same circular phase, and one transverse exponent is exactly zero. The largest coordinate discrepancy was \(5.70\times10^{-14}\) and the largest weight discrepancy was \(2.45\times10^{-15}\) in double precision. Independent exact integer sums verified vanishing of the first \(2M-1\) binomial depth moments and nonvanishing of the next moment for \(M=1,\ldots,8\). This tests the formulas on exact synthetic angular derivatives; it does not estimate derivatives from noisy far-field measurements.
