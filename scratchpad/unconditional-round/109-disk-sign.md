# A certified negative reading of the single-plane boundary work

Let \(W=B_1(0)\subset\mathbb R^2\), \(P=B_{13/20}(c,0)\), \(c=343/1000\), and \(k=j_{1,1}\), the first positive zero of \(J_1\). Illuminate each sound-soft disk by \(e^{ikx_1}\). With the outward radial derivative \(q_W=\partial_rU_W|_{r=1}\), the signed work satisfies
\[
 -0.04377260411930
 < \operatorname{Re}\frac{1}{2\pi}\int_{\partial W}U_P\overline{q_W}\,ds
 < -0.04377260411925.
\]
The disks have clearance \(7/1000\). Moving the center back to zero gives work between \(2.250349761499\) and \(2.250349761501\). Thus one prescribed plane gives both signs at the exact threshold \(k^2=\lambda_2(W)=\lambda_3(W)\). Run `python scratchpad/unconditional-round/109-disk-sign-certificate.py` from the repository root with mpmath installed. [Interval certificate](109-disk-sign-certificate.py) · [Work plotted throughout the translation](109-disk-work.pdf)

**Receiver formula.** Write \(H_m=H_m^{(1)}\), \(a_m(x)=-J_m(x)/H_m(x)\), \(w_m=H_m(k)/\overline{H_m(k)}\), \(b=13/20\) and \(s=kc\). For a centered disk the reduced far-field Fourier coefficients are \(a_m(kb)\), after removing the common factor \(C=\sqrt{2/(\pi k)}e^{-i\pi/4}\). Translation multiplies the pattern by \(e^{is(1-\cos\theta)}\). If \(D_m\) is the reduced far-field difference, the outgoing trace difference at radius one has coefficient \(i^m H_m(k)D_m\). The reference total vanishes there and its radial derivative has coefficient \(-2i\,i^m/(\pi H_m(k))\) by the Wronskian. Hence the real work equals the real part of
\[
 \frac{2i}{\pi}\left[e^{is}\sum_{l,p\in\mathbb Z}
 w_{l+p}\,a_l(kb)\,(-i)^p J_p(s)
 -\sum_{l\in\mathbb Z}w_l\,a_l(k)\right].
\]
This formula uses no angular quadrature. [Jacobi–Anger expansion](https://dlmf.nist.gov/10.12) · [Bessel Wronskian](https://dlmf.nist.gov/10.5)

**Omitted modes.** Truncate each independent index at \(N=20\). For \(x=k,kb\) the certificate checks \(Y_N(x)<Y_{N-1}(x)<0\) and \(Y_N(x)<-1\). Since \(2n/x>2\) for \(n\ge N\), the recurrence propagates both inequalities. Thus \(|a_n(x)|\le |J_n(x)|\) throughout the tail, while \(|a_n(x)|\le1\) at every order. For positive real \(x\), \(|J_n(x)|\le(x/2)^n/n!\) for integer \(n\ge0\). This bounds each two-sided Bessel tail by
\[
 T(x)=\frac{2(x/2)^{N+1}}{(N+1)!\,[1-x/(2(N+2))]}.
\]
Also \(\sum_p|J_p(s)|\le2e^{s/2}-1<5\). Use \(|w_m|=1\), first discard \(|l|>N\) for all \(p\), then discard \(|p|>N\) for the retained \(l\). The whole complex tail has modulus at most \((2/\pi)[5T(kb)+(2N+1)T(s)+T(k)]<2.33\times10^{-14}\). [Bessel bound](https://dlmf.nist.gov/10.14.E4) · [Order recurrence](https://dlmf.nist.gov/10.6.E1)

**Interval evaluation.** The program checks opposite signs of \(J_1\) at the rational endpoints \(3.83170597020751231561443588630815\) and \(3.83170597020751231561443588630817\). For \(0<x\le4\), put \(t=x^2/4\). The alternating series bounds \(2J_2(x)/t\) below by \(1-t/3+t^2/24-t^3/360\), a decreasing cubic positive at \(4\). Thus \((J_1(x)/x)'=-J_2(x)/x<0\) and the bracket contains the first positive zero. The whole frequency interval is propagated through the finite sum. [Bessel series](https://dlmf.nist.gov/10.2.E2) · [Derivative identity](https://dlmf.nist.gov/10.6.E6)

The script uses outward-rounded interval arithmetic for rational operations. It sums 48 terms of the \(J_n\) series with the first omitted term as an alternating error bound. For the \(Y_0,Y_1\) seeds, the extra harmonic-number weights in the DLMF series are at most \(2(m+1)\) at series index \(m\). The resulting absolute majorant has successive ratio below \(1/2\) from index 48 onward. The order recurrence supplies the remaining \(Y_n\). Machin’s formula, the atanh series for logarithms and the digamma expansion at 128 supply enclosures for \(\pi\), logarithms and Euler’s constant. The exponential phase uses its Taylor series with a geometric remainder. The real part of the finite sum lies between \(-0.043772604119275275\) and \(-0.043772604119275273\) before adding the mode tail. [Integer-order Neumann series](https://dlmf.nist.gov/10.8.E1) · [Digamma remainder bound](https://dlmf.nist.gov/5.11.ii)
