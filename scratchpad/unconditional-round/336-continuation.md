# Which angular orders detect a failed continuation of the physical plane

At fixed \(k>0\) in three dimensions there are strictly nested analytic balls separated by a distance tending to \(\pi/k\) for which the following hold simultaneously.

* The shell has an exact Dirichlet eigenspace at \(k^2\) of dimension at least \(2N+1\), with \(N\to\infty\). All incident waves of angular degree \(N\) return exactly.
* For every single traveling plane, the difference of the two physical scattering columns tends to zero on **all degrees up to \(N\)** and on **all degrees \(\ell\ge 2kR_{\rm out}\)**, in the full \(L^2\) norm of those two parts. This also holds for the pressure and normal derivative of the two totals throughout the shell after continuing the outer total inward. In particular both real quadratures pass these projected Cauchy comparisons with error tending to zero.
* On the degrees \(kR_{\rm in}/2\le\ell\le 2kR_{\rm in}/3\) the actual inner total on the outer zero wall has normalized \(L^2\) pressure bounded below by an absolute positive constant. Its far-field column differs from the outer ball's on every degree in this interval.

The example identifies a limitation of arguments based on two quadratures, absence of incoming radiation in their complex difference, and high tangential orders. Even for large Dirichlet multiplicity on a connected shell, the defect can persist on a propagating interval of angular orders while both inspected ends have small absolute error. The estimates concern conditioning; the exact high-order coefficients may still distinguish the two solids. Earlier tests exclude concentric balls by full angular continuation and test a general fixed pair by its shell conormals. [Interior-layer test](../finite-list-interior-layer-test.md) · [Incoming-order criterion](331-incoming-trace.md)

## The two quadratures on a reporting sphere

For **any** two obstacles inside a common reporting sphere, subtraction of their physical totals for the same incident plane always gives an outgoing wave \(w\). On that sphere put \(f=w|_\Gamma=u+iv\) and let \(\Lambda^+=A+iB\) be the outgoing Dirichlet-to-Neumann map in real spherical harmonics, with normal pointing out from the ball. Then

\[
             \partial_\nu u=Au-Bv,\qquad
             \partial_\nu v=Bu+Av .
\]

Here \(u,v\) on the left denote the real and imaginary fields. On a sphere of physical radius \(x/k\), the degree-\(\ell\) eigenvalue of \(B\) is \(k/P_\ell(x)\), where

\[
             P_\ell(x)=x^2|h_\ell^{(1)}(x)|^2 .
\]

Indeed this is the imaginary part of \(k h'_\ell(x)/h_\ell(x)\) by the spherical Wronskian. Thus the coupling particular to outgoing radiation is positive at every order. Its size on high orders is estimated below. The same outgoing condition holds for a nonzero column difference. [Spherical Wronskian](https://dlmf.nist.gov/10.50.E1)

## An exact phase estimate

Use distance in units of \(1/k\) and write \(h_\ell=h_\ell^{(1)}\), \(L_\ell=\ell(\ell+1)\). Choose a continuous branch \(\theta_\ell(x)=\arg h_\ell(x)\) on the positive line. The Wronskian gives \(\theta_\ell'(x)=1/P_\ell(x)\). The exact finite expression for \(xh_\ell(x)\) is an outgoing exponential times a polynomial in \(1/x\) with successive powers alternating between real and imaginary coefficients. Thus \(P_\ell(x)=\sum_{j=0}^{\ell} c_{\ell j}x^{-2j}\), \(c_{\ell 0}=1\). The radial ODE for \(y=xh_\ell(x)\) is \(y''+(1-L_\ell/x^2)y=0\). Differentiating \(P_\ell=|y|^2\) three times gives

\[
 c_{\ell,j+1}=\frac{2j+1}{2j+2}\big(L_\ell-j(j+1)\big)c_{\ell j}.
\]

In particular all coefficients are positive through \(j=\ell\). They increase with angular degree and satisfy \(c_{\ell j}\le L_\ell^j\). For \(t=L_\ell/x^2<1\) this proves

\[
       1+t/2\ \le P_\ell(x)\ \le(1-t)^{-1}.
       \tag{1}
\]

The lower bound continues to hold for every \(t\). For all \(\ell\ge 2x\), put \(s=\lfloor\ell/2\rfloor\). In the product for \(c_{\ell s}\), the factors \(L_\ell-j(j+1)\) are at least \(\ell^2/2\). The other factors multiply to \(\binom{2s}{s}/4^s\ge1/(2s+1)\). The single \(s\)-th term therefore gives

\[
              P_\ell(x)\ge\frac{2^{\lfloor\ell/2\rfloor}}{\ell+1}.
              \tag{2}
\]

In particular the imaginary part of the exterior Dirichlet-to-Neumann multiplier, including the coupling of the quadratures, is at most \(k(\ell+1)2^{-\lfloor\ell/2\rfloor}\) on these orders. [Finite spherical Hankel expression](https://dlmf.nist.gov/10.49.E6)

## Tuning a growing exact eigenspace

Take any integer \(N\ge10\) and let \(a=N^2\). Choose \(b>a\) uniquely so that \(\Delta_N=\theta_N(b)-\theta_N(a)=\pi\). This solution exists since \(\theta_N'>0\) and tends to one at infinity. With \(t_N=L_N/a^2\le11/1000\), (1) gives

\[
             \pi\le b-a\le\frac{\pi}{1-t_N}<4 .
             \tag{3}
\]

Use the balls with radii \(a/k,b/k\). In standard free-identity incoming angular coordinates the scattering eigenvalue of the ball is \(S_\ell(x)=-\overline{h_\ell(x)}/h_\ell(x)\). Indeed its unit regular incident partial wave is \(j_\ell=(h_\ell+\bar h_\ell)/2\), and zero total trace fixes the outgoing coefficient. Thus for \(\Delta_\ell=\theta_\ell(b)-\theta_\ell(a)>0\),

\[
            |S_\ell(b)-S_\ell(a)|=2|\sin\Delta_\ell|.
\]

At \(\ell=N\) this vanishes. The real radial combination
\(\Im(\overline{h_N(a)}h_N(x))\) vanishes at \(a,b\) and is nonzero in between by the Wronskian. Multiplication by the \(2N+1\) independent real spherical harmonics of degree \(N\) proves the shell multiplicity.

For \(\ell\le N\), coefficient monotonicity gives \(\pi=\Delta_N\le\Delta_\ell\le b-a\). Consequently

\[
 \sup_{\ell\le N}|S_\ell(b)-S_\ell(a)|
 \le 2\pi t_N/(1-t_N)=O(1/a).
 \tag{4}
\]

For \(\ell\ge2b\), \(P_\ell(x)\) decreases with \(x\) and (2) gives

\[
 |S_\ell(b)-S_\ell(a)|
 \le\frac{2(b-a)}{P_\ell(b)}
 \le 8(\ell+1)2^{-\lfloor\ell/2\rfloor}.
 \tag{5}
\]

In the middle range \(a/2\le\ell\le2a/3\), we have \(L_\ell/a^2\le4/9+2/(3a)<1/2\) and \(L_\ell/b^2\ge (a/(2b))^2\ge(25/52)^2\). By (1) and (3),

\[
      \frac12 < \frac{\Delta_\ell}{\pi}
      \le \frac{1}{(1-11/1000)(1+(25/52)^2/2)}
      <\frac{11}{12}.
\]

Hence \(|S_\ell(b)-S_\ell(a)|\ge2\sin(\pi/12)>1/2\) at every one of these degrees.

## Applying the estimates to the prescribed plane and its Cauchy data

Normalize angular measure to have mass one. The degree-\(\ell\) projection \(g_\ell\) of an incoming atom \(\delta_d\) has \(\|g_\ell\|_2^2=2\ell+1\) for every \(d\), by the spherical addition theorem. Equations (4) and (5) give an \(O((N+1)/a)=O(a^{-1/2})\) bound for the entire low part of the difference column and an exponentially decreasing high tail. The intermediate far-field difference has \(L^2\) norm at least \(\tfrac12(\sum_{a/2\le\ell\le2a/3}(2\ell+1))^{1/2}\). These are statements about an actual plane incidence, with the same origin and phase for both balls. [Plane expansion](https://dlmf.nist.gov/10.60.E7)

At dimensionless radius \(x\in[a,b]\) the degree-\(\ell\) total-field difference is

\[
       \frac{i^\ell}{2}\,g_\ell
                 \big(S_\ell(a)-S_\ell(b)\big) h_\ell(x).
\]

The outer-ball total has a well-defined analytic continuation there: on each positive compact radius interval its scattered series and all fixed-order derivatives converge, by the regular Bessel numerator in its coefficient and the factorial growth of the outgoing denominator at the wall. Equivalently its coefficient for a unit regular partial wave is \(-j_\ell(b)/h_\ell(b)\). At low orders (1) bounds \(|h_\ell(x)|\le (1-t_N)^{-1/2}/a\). At high orders the finite positive polynomial gives \(P_\ell(x)\le(b/a)^{2\ell}P_\ell(b)\). Thus

\[
 |(S_\ell(a)-S_\ell(b))h_\ell(x)|
 \le\frac{8}{a}\frac{(b/a)^\ell}{\sqrt{P_\ell(b)}}
 \le \frac{8\,2^{1/4}}a\sqrt{\ell+1}
          \left(\frac{26}{25}\,2^{-1/4}\right)^\ell .
\]

The parenthesized number is less than one. These estimates also control the physical normal derivative, since the radial recurrence and order monotonicity give \(|h_\ell'|\le (1+(\ell+1)/x)|h_\ell|\), including \(\ell=0\) directly. With the angular norm of \(g_\ell\), both projected Cauchy differences tend to zero uniformly in \(x\) and \(d\). At the outer wall \(x=b\) the outer total vanishes identically, whereas \(|h_\ell(b)|\ge1/b\) gives for the actual inner total

\[
 \big\|\Pi_{[a/2,2a/3]}U_a(b,\cdot;d)\big\|_2
 \ge\frac1{4b}
 \left(\sum_{a/2\le\ell\le2a/3}(2\ell+1)\right)^{1/2}.
\]

The right side has lower limit \(\sqrt7/24\) since \(b/a\to1\).

## The exact limiting pressure on the zero wall

In fact the mean squared inner pressure on the outer wall tends to the squared incident amplitude, and the normalized difference of the scattering columns has an exact limit:

\[
   \lim_{N\to\infty}\|U_a(b,\cdot;d)\|_2^2=1,\qquad
   \lim_{N\to\infty}a^{-2}\|(S_a-S_b)\delta_d\|_2^2=2 .
   \tag{6}
\]

To verify the limits, take any sequence \(\ell/a\to t\in[0,\infty)\) and \(x\in[a,b]\). At any fixed \(j\) the term \(c_{\ell j}x^{-2j}\) converges to \(\binom{2j}{j}(t^2/4)^j\), with terms beyond the finite degree set to zero. For \(t<1\) the terms are dominated by a summable geometric sequence by the upper coefficient bound. The binomial series gives \(P_\ell(x)\to(1-t^2)^{-1/2}\). For \(t\ge1\) the limiting series diverges, and positivity gives \(P_\ell(x)\to\infty\). Thus, uniformly in the radial coordinate along each such sequence,

\[
            \Delta_\ell\ \longrightarrow\ \pi\sqrt{(1-t^2)_+}.
\]

The exact squared pressure norm is
\(b^{-2}\sum_\ell(2\ell+1)P_\ell(b)\sin^2\Delta_\ell\).
The factor \(P_\ell(b)\sin^2\Delta_\ell\le16/P_\ell(b)\le16\) by (3) and radial monotonicity, so it tends to zero even at \(t=1\). For the normalized squared scattering norm the corresponding factor is \(4\sin^2\Delta_\ell\). For both sums apply dominated convergence to the step functions on intervals \([\ell/a,(\ell+1)/a)\) below \(2b/a\), and use (2), (5) for the exponentially small remaining orders. Substitution \(z=\sqrt{1-t^2}\) in the limiting integrals gives, respectively,

\[
  \int_0^1 \frac{2t\,\sin^2(\pi\sqrt{1-t^2})}{\sqrt{1-t^2}}\,dt
     =2\int_0^1\sin^2(\pi z)\,dz=1,\qquad
  8\int_0^1 z\sin^2(\pi z)\,dz=2 .
\]

These limits hold for every direction with normalized angular surface measure. Thus the original plane distinguishes the two balls even though arbitrarily many shell states return. The model uses a common center, separation tending to half a wavelength and increasing electrical size. It leaves open exact equality for a general last pair.
