# Ten conormal sign reversals for the 2:1 ellipse

Let \(D=\{x^2+4y^2<1\}\). Let \(U_k=e^{ikx}+u_k^s\) be its sound-soft total field with outgoing scattered part, and let \(\nu\) point into the exterior. For every \(k\in[6.85176334,6.85176341]\) and every real \(\gamma\), the function
\[
            \operatorname{Re}(e^{i\gamma}\partial_\nu U_k)
\]
has at least ten strict cyclic sign reversals on the wall. For \(\gamma=0\) it has at least twelve. Here a sign reversal is witnessed by ordered sample points of opposite strict sign. Each sample point belongs to a certified, disjoint arc. This interval contains the first eigenfrequency odd in the transverse coordinate. [Exact spectral enclosure](ellipse-transverse-spectrum.py)

## Experiment 1. Construct the outgoing comparison field

The comparison field is \(U_k^a=e^{ikx}+(i/4)\sum_j g_j H_0^{(1)}(k|p-s_j|)\). Its 96 sources are distributed on an interior confocal ellipse, using the map \(w\mapsto (3w+1/w)/4\) on the circle of radius \(0.7\). Collocation at 192 wall points selects one set of complex weights at \(k_c=6.851763375\). The code treats all computed source coordinates and weights as exact dyadics. It bounds \(A=\sum_j |g_j|<59.198\) and verifies inclusion in the confocal ellipse for \(\rho_s=.71\). The difference of the squared support functions of two confocal ellipses is independent of direction. Their support functions differ by at least the difference of their semimajor axes. In particular \(r_j=|p-s_j|>0.1\) on the wall.

**What worked.** A fixed set of weights gives a sufficiently accurate solution throughout the frequency enclosure. Varying the source radius during exploration identified a tradeoff between the coefficient norm and the sampled wall residual. The raw normal derivative from collocation was sensitive to the small values on the shadow side, so the sign counts below use signed arc averages.

## Experiment 2. Bound the Dirichlet residual and its first derivative

Put \(p(\theta)=(\cos\theta,\tfrac12\sin\theta)\) and \(f_k(\theta)=U_k^a(p(\theta))\). At \(k_c\), Arb bounds \(\max_j|f_{k_c}(2\pi j/1024)|<1.42\,10^{-14}\) in the recorded run. To interpolate, continue \(f_{k_c}\) to \(.8\le|w|\le 1/.8\), \(w=e^{i\theta}\). For the complex source coordinate \(s\), both roots \(r_1,r_2\) of \(3w^2/4-sw+1/4=0\) have modulus \(<.71\). They do at \(s=0\), and a root reaching \(|w|=.71\) maps to the boundary of that ellipse. The distance squared continues as
\[
        (3/4)^2\prod_{h=1}^2(1-r_h/w)(1-\overline{r_h}w).
\]
Use the corresponding four logarithms, with a factor \(1/2\), to continue \(\log r_j\). Its modulus is at most \(|\log(3/4)|-2\log(1-.71/.8)<5\). The product of the original two Joukowski factors, each bounded by \(1.25+1\), gives \(|k_c r_j|<16\). The absolute \(J_0\) series is at most \(e^{16}\). In the \(Y_0\) expansion the absolute harmonic-number series is at most \(8e^{16}\) by \(H_m\le m\) and the power series for \(I_1\). Thus \(|H_0^{(1)}|<10^8\) on the strip, and \(|f_{k_c}|<10^{11}\). [Bessel series](https://dlmf.nist.gov/10.8.E2)

Use Fourier degree \(n=255\), analytic bound \(M=10^{11}\), and \(\rho=.8\). The value and derivative tails are bounded by
\[
        T=2M\rho^{n+1}/(1-\rho),\qquad
        T_1=T[n+1+\rho/(1-\rho)].
\]
Writing \(e\) for the grid residual, the truncated polynomial has sup norm at most \(3(e+T)\). Indeed, the discrete de la Vallée Poussin kernel \(2F_{2n}-F_n\), for \(F_m\) the Fejér kernel of degree \(m-1\), reproduces the truncated polynomial from \(1024>3n\) nodes. Each Fejér kernel is nonnegative with discrete mean one for any translate. Bernstein's inequality now gives
\[
       \|f_{k_c}\|_\infty\le3e+4T,\qquad
       \|\partial_\theta f_{k_c}\|_\infty\le 3n(e+T)+T_1.
\]

For \(H=H_0^{(1)}\), the real-axis identity \((|H|^2+|H'|^2)'=-2|H'|^2/t\) and the checked value at \(t=1/2\) give \(|H|,|H'|<2\) for \(t\ge1/2\). The Bessel equation gives \(|rH''(kr)|\le2r+2/k\). Since \(|r'|\le1,\ 0.1<r<2\), and \(k<7\),
\[
    \|\partial_k f_k\|_\infty\le1+A,\qquad
    \|\partial_k\partial_\theta f_k\|_\infty\le8+8A.
\]
Multiplying by \(|k-k_c|\le3.5\,10^{-8}\) and adding to the central bounds gives \(F_0<2.108\,10^{-6}\), \(F_1<1.687\,10^{-5}\) for the value and angular derivative uniformly in the frequency band.

**What worked.** Analytic oversampling removes the possibility that the residual or its derivative is large between nodes. The simple frequency derivative estimate suffices on the certified spectral interval. Its error grows linearly with interval width.

## Experiment 3. Transfer ordered signs to the actual field

The outgoing error \(U_k-U_k^a\) has wall trace \(-f_k\). For the ellipse, \(\max|p|=1,\ \min p\cdot\nu=1/2,\ 1/2\le|p'|\le1\). The star-shaped exterior Morawetz bound consequently gives
\[
      P=\|\partial_\nu(U_k-U_k^a)\|_{L^2(ds)}
           \le \sqrt{2\pi}\big[2(4+\sqrt2)F_1+30F_0\big]
           <0.000617 .
\]
The multiplier derivation is given in [the exterior trace estimate](../scratchpad/winding-error.md).

Write \(N=(\tfrac12\cos\theta,\sin\theta)=\nu |p'|\), and set \(Q^a(\theta,k)=N\cdot\nabla U_k^a\). For a source use \(r=|p-s|\) and \(v=(p-s)/r\). Then
\[
 Q^a=ikN_x e^{ik\cos\theta}
       +\frac{ik}{4}\sum_j g_j H'(kr_j)(v_j\cdot N).
\]
In the band, \(|\partial_kQ^a|\le8+8A\) by the same Bessel equation estimate. Also \(|\partial_\theta^2 Q^a|<300000\). Here are explicit details for the latter bound. Since \(kr>.68\), we have \(|H''|<5,\ |H'''|<14\) by differentiating \(H''=-H-H'/t\). The normalized direction satisfies \(v'=(I-vv^\top)p'/r\), giving \(|v'|\le10,\ |v''|\le310,\ |r''|\le11\). Indeed differentiation costs at most \(20/r+1/r+1/r^2\) for \(v''\). As \(|N|,|N'|,|N''|\le1\), the first and second derivatives of \(v\cdot N\) are bounded by \(11,331\). For the full angular second derivative this gives
\[
  |Q^a_{\theta\theta}|
  \le 400+\frac{7A}{4}\big(49\cdot14+7\cdot5\cdot11
                    +2\cdot7\cdot5\cdot11+2\cdot331\big)<300000
\]
even for \(A=65\).

Center disjoint intervals of half-width \(h=1/1024\) at \(\theta_j=j\pi/128\), \(1\le j\le127\). Denote by \(\overline Q_j\) the average in the angular variable of the **true** conormal density \(Q=|p'|\partial_\nu U_k\) over the interval. In the mean of \(Q^a\), the linear angular term cancels. Cauchy–Schwarz on \(\int(\partial_\nu U_k-\partial_\nu U_k^a)\,ds\) costs at most \(P\sqrt{2h}\), since \(|p'|\le1\). It follows that
\[
  |\overline Q_j-Q^a(\theta_j,k_c)|
   \le P/\sqrt{2h}+300000h^2/6+3.5\,10^{-8}(8+8A)<.062 .
\]

The verifier computes \(Q^a(\theta_j,k_c)\) by Arb and covers the phase circle modulo \(\pi\) with 128 closed intervals. On each phase interval it retains a sign only if \(\operatorname{Re}(e^{i\gamma}Q^a(\theta_j,k_c))\) has provable margin larger than the displayed mean error. The retained list changes sign at least five times in each phase interval, and at least six times in the first interval \([0,\pi/128]\). Each retained mean forces a point of that sign in its arc. The physical field is even in \(y\) by uniqueness of outgoing Dirichlet scattering. Reflection produces distinct lower-wall witnesses in reverse order, doubling the counts.

**What worked.** Mean values make the exterior \(L^2\) conormal bound sufficient. Symmetric windows cancel the first derivative of the approximate field. Certifying all phases together by interval arithmetic captures the endpoint phase zero as well. The count concerns axial incidence and the indicated frequency band. The proof gives lower bounds and allows additional reversals.

**Reproduction.** Run [ellipse-flux-check.py](ellipse-flux-check.py) with NumPy, python-flint and a system C library supplying \(J_0,Y_0\). The C-library evaluations and least-squares solve only select dyadic coefficients. Arb checks the actual outgoing candidate independently. [Recorded output](ellipse-flux-check.log)
