# Uniform physical field and gradient error on the exterior of the 2:1 ellipse

Let \(E=\{x^2+4y^2<1\}\), \(k=6.851763375\), and \(U\) be the physical total field for \(e^{ikx}\). Let \(U^a=e^{ikx}+(i/4)\sum_{j=1}^{96}g_jH_0^{(1)}(k|x-s_j|)\) use the frozen dyadic sources and weights. For all points of the closed exterior and all real unit directions \(e\),
\[
        |U-U^a|<9.095\,10^{-10},\qquad
        |\partial_e(U-U^a)|<3.980\,10^{-8}.
\]
In the exterior at distance at least \(1/32\) from \(E\), the respective bounds improve to \(8.734\,10^{-10}\) and \(6.179\,10^{-9}\). These are pointwise errors for the exact outgoing solution. [Exact trial coefficients](ellipse-gradient-transfer-coeffs.json) · [Arb verifier](ellipse-gradient-transfer.py) · [Output](ellipse-gradient-transfer.log)

## Experiment 1. Measure the fixed-frequency Dirichlet residual

Write \(w=U-U^a\), \(f=w|_{\partial E}\), and \(F_j=\|\partial_\theta^j f\|_\infty\) in the parametrization \(p(\theta)=(\cos\theta,\sin\theta/2)\). Arb checks that each source belongs to the confocal ellipse obtained by mapping \(|z|=.71\) through \(z\mapsto .75z+.25/z\), and that \(\sum|g_j|<59.198\). The maximum residual on 1024 equally spaced wall nodes is below \(1.411\,10^{-14}\).

On the parameter annulus \(\rho\le|z|\le1/\rho,\ \rho=.75\), the root factorization of the continued wall-source distance in the [axial conormal proof](ellipse-flux-certificate.md) gives \(|\log |p-s_j||<|\log(.75)|-2\log(1-.71/.75)<7\), with the inner logarithm interpreted by that holomorphic continuation. Each Joukowski factor before subtracting a source has modulus at most \(1.1875\), so \(|k|p-s_j||<16\). The logarithmic Bessel series, bounded by the absolute \(J_0\) series \(e^{16}\) and the harmonic-number series \(8e^{16}\), gives the envelope \(|f|<M=10^{12}\).

Set \(n=300\), \(T=2M\rho^{n+1}/(1-\rho)\), and \(e_0\) equal to the maximum calculated grid residual. Truncating the Fourier series gives a trigonometric polynomial with sup norm at most \(3(e_0+T)\), by the discrete de la Vallée Poussin reproducing kernel since \(1024>3n\). For \(j=0,1,2\), Bernstein's inequality and the explicit tails give
\[
      F_j\le 3n^j(e_0+T)+2M\sum_{m=n+1}^{\infty}m^j\rho^m .
\]
This yields \(F_0<4.231\,10^{-14}\), \(F_1<1.270\,10^{-11}\), \(F_2<3.808\,10^{-9}\). The star-shaped Morawetz estimate on this ellipse yields
\[
  P=\|\partial_\nu w\|_{L^2(ds)}
    \le\sqrt{2\pi}\{2(4+\sqrt2)F_1+30F_0\}<3.477\,10^{-10}.
\]
The derivation uses \(p\cdot\nu\ge1/2\) and \(|p'|\ge1/2\). [Exterior multiplier derivation](../scratchpad/winding-error.md)

**What worked.** Using the fixed frequency removes the frequency-extension terms of the earlier conormal sign test. Freezing the dyadic coefficients makes the validation independent of the optimizer, BLAS and operating-system Bessel routine that chose the trial field. The near-wall derivative requires the second angular residual bound as well.

## Experiment 2. Bound the gradient including on the physical wall

Write \(h=\operatorname{dist}(x,E)\), \(\delta=1/32\) and \(L=2\pi\), an upper bound for the wall length. At \(h\ge\delta\), the kernel arguments of the physical error representation are at least \(k\delta>.2\). For \(H=H_0^{(1)}\), \((|H|^2+|H'|^2)'=-2|H'|^2/z\). Arb checks \(|H|^2+|H'|^2<16\) at \(z=.2\). Hence \(|H|,|H'|<4,\ |H''|<24\) on this green-kernel range, using the Bessel ODE. The value, each first derivative and each mixed second unit-direction derivative of \(\Phi=iH(kr)/4\) have respective absolute bounds \(1,7,294\). For the Hessian, its radial and tangential eigenvalues before multiplication by \(ik^2/4\) are \(H''\) and \(H'/(kr)\). Green representation by the single layer of \(\partial_\nu w\) and double layer of \(f\) therefore gives
\[
       |w|\le M_0=7L F_0+\sqrt L P,\qquad
       |\partial_e w|\le M_1=294L F_0+7\sqrt L P .
\]

In \(0\le h\le\delta\), use the unique normal coordinates \(x=p(s)+h\nu(s)\), with \(s\) arclength. Convexity gives \(0\le\Delta h=\kappa/(1+\kappa h)\le4\). Extend the trace by \(b(p(s)+h\nu)=f(s)\). With \(v=|p'(\theta)|\ge1/2,\ |v'|\le1\), one has \(\kappa=1/(2v^3)\), \(|\kappa_s|\le48,\ |f_s|\le2F_1,\ |f_{ss}|\le4F_2+8F_1\). The normal-coordinate formula gives
\[
    \Delta b=\frac{f_{ss}}{(1+\kappa h)^2}
                -\frac{h\kappa_s f_s}{(1+\kappa h)^3},\qquad
    |(-\Delta-k^2)b|\le B=49F_0+11F_1+4F_2 .
\]
For \(\mathcal L=-\Delta-k^2\), \(H_c(h)=h-8h^2\) has \(\mathcal L H_c\ge10\) throughout the collar. There \(G(h)=1-25h^2\) is positive and \(\mathcal L G\ge50-k^2>0\), giving the comparison principle by division by \(G\). Define
\[
        A=\frac{M_0+F_0}{H_c(\delta)}+\frac B{10}.
\]
For every unit complex \(\xi\), \(A H_c\pm\operatorname{Re}(\xi(w-b))\) has nonnegative boundary values and nonnegative image under \(\mathcal L\). Thus \(|w-b|\le A H_c\) throughout the collar. It follows from \(H_c(0)=0,\ H_c'(0)=1,\ \partial_\nu b=0\) that \(|\partial_\nu w|\le A\) at the wall. This also yields the global field bound \(F_0+A H_c(\delta)\).

For fixed real unit \(e\), \(\partial_e w\) is itself Helmholtz on the collar. Its two boundary faces have modulus at most \(A+2F_1\) and \(M_1\). For each real projection comparison with a constant multiple of \(G\) gives the global bound
\[
          |\partial_e w|\le \max(A+2F_1,M_1)/(1-25\delta^2).
\]
At a physical wall point \(p\), a useful trial for \(U(p+h\nu)\) is the *difference* \(U^a(p+h\nu)-U^a(p)\). The fundamental theorem of calculus bounds its error by \(3.980\,10^{-8}h\). This form remains effective arbitrarily close to the sound-soft boundary, where \(U\) itself tends to zero.

**What worked.** The first barrier turns a boundary residual into a pointwise normal derivative. The second transfers estimates for each Cartesian derivative through the whole collar. A Green-kernel estimate applied directly as \(h\downarrow0\) would diverge. This estimate transfers independent tests of the trial field’s zeros or Jacobian; it does not count its exterior vortices.

## Experiment 3. Exclude physical zeros throughout the far exterior

The same frozen field satisfies **\(|U|>0.010710877\) on \(|x|\ge25/4\)** and **\(|U|>0.065678634\) on \(|x|\ge7\)**. In polar coordinates \(x=(r,\theta)\), \(s_j=(r_j,\phi_j)\), write the outgoing trial part as
\[
(U^a)^s=\sum_{n\in\mathbb Z} a_n H_{|n|}^{(1)}(kr)e^{in\theta},
\qquad
a_n=\frac i4\sum_j g_j J_{|n|}(kr_j)e^{-in\phi_j}.
\]
This is Graf's addition theorem; for a negative index the two Bessel parity factors cancel. Nicholson's integral for \(J_m(x)^2+Y_m(x)^2\) has integrand proportional to \(K_0(2x\sinh u)\cosh(2mu)\). Since \(K_0\) is decreasing on the positive real axis, each \(|H_m^{(1)}(kr)|\) decreases with \(r\). Thus the \(\ell^1\) bound on the angular coefficients of the trial scattered field at \(R\) holds everywhere outside the same circle. [Graf’s addition theorem](https://dlmf.nist.gov/10.23.E7) · [Nicholson’s integral](https://dlmf.nist.gov/10.9.E30) · [Positive integral for \(K_0\)](https://dlmf.nist.gov/10.32.E9)

For \(R=25/4,7\) the verifier encloses the 257 coefficients through \(|n|=128\) using the frozen source weights and Arb Bessel values. The remaining tail is bounded on the circle \(r=R\) by analyticity in \(|\operatorname{Im}\theta|\le1\). Writing \(w=e^{i\theta}\) and identifying \(s_j\) with its complex coordinate, the squared continued distance to the source is
\[
   R^2[1-s_j/(Rw)][1-\overline{s_j}w/R].
\]
The coefficients satisfy \(|s_j|<1\). The factors admit the power-series logarithm because \(e/R<1\). For \(z=k|x-s_j|\) continued through these factors, one has \(|z|\le k(R+e)<67\) and \(|\log(z/2)|\le\log(kR/2)-\log(1-e/R)<5\). The Bessel series bound \(|J_0(z)|\le e^{67}\) and the harmonic-number sum bound \((67/2)e^{67}\) give \(|(U^a)^s|<10^{34}\) on the strip. Therefore the total omitted angular tail at \(R\) is at most \(2\cdot10^{34}e^{-129}/(1-e^{-1})<4\cdot10^{-22}\).

The truncated sums are below \(0.989289122\) and \(0.934321366\), respectively. After adding the angular tail and the physical transfer error \(8.734\cdot10^{-10}\), the complete physical scattered wave is bounded above by \(0.989289123\) and \(0.934321366\) on the two exteriors. The incident plane has unit modulus, giving the stated positive lower bounds for the exact total field. [Multipole verifier](ellipse-exterior-multipoles.py) · [Output](ellipse-exterior-multipoles.log)

**What worked.** Summing by angular Fourier mode keeps the cancellations between the 96 source strengths. The cruder sum of their individual kernel magnitudes requires a larger reporting radius. This exterior reduction leaves the bounded region between the wall and the radius-\(25/4\) circle for a separate zero test.
