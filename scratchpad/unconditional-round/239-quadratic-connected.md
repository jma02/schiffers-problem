# A quadratic bound for all connected candidates

Let a bounded planar sound-soft obstacle fit in a disk of radius \(R\). Its exterior is connected and its walls are one-sided \(C^{1,\mathrm{Dini}}\). For a single prescribed incident plane wave at wavenumber \(k\), let \(L_c\) count the connected obstacles giving its full complex far field. The true obstacle may be disconnected and the candidate sizes are unrestricted. With \(A=\max(1,kR)\),
\[
                              L_c\le C A^2.
\]
We bound radial pressure zeros on a direction selected from the data. A fixed ray can have \(\Omega(A^2\log A)\) scalar trace zeros under the same coefficient and flux bounds. [Fixed-ray obstruction](239-fixed-ray-modulus.md)

Scale \(k=1\), let \(U=p+w\), and write the outgoing coefficients as \(b_j\) multiplying \(H^{(1)}_{|j|}(r)e^{ij\theta}\). Set \(c=64A\), \(M=\lceil c^2\rceil\), \(N=16M\), and \(m=4N\). The connected-candidate wall argument supplies a starting circle of radius \(b\in[2048A,2048A+2\pi]\) with \(O(m)\) pressure zeros counted with multiplicity. Beyond a circle of radius \(T_1\asymp m\), with a sufficiently large fixed proportionality constant, its far-ray argument costs \(O(m)\) zeros. That joining circle itself costs \(O(m)\) angular zeros. We prove that the remaining annulus \([b,T_1]\) admits one ray with \(O(m)\) zeros of the complex pressure, with multiplicity. The original wall argument then gives the claimed bound, including the \(O(b^2)\) candidates inside the first circle. [Circle, far-ray and wall-germ arguments](236-connected-wall-count.md)

## The envelope of the radial powers

For \(l\ge1\) let \(v_l=2^l(l-1)!\). Throughout \(r\ge 400A\) use the function
\[
 F(x)=\max\left(0,\sup_{j\ne0}\{\log(|b_j| v_{|j|})-|j|x\}\right),\qquad x=\log r.
\]
Zero coefficients contribute nothing. We show that \(F\) is the maximum of finitely many lines with slopes in \([-C N,0]\), and
\[
                \sum_{j\ne0}|b_j|v_{|j|}r^{-|j|}\le C N e^{F(\log r)}.       \tag{1}
\]

First, for \(z\) in the sector \(|\arg z|\le\pi/4\), \(s=|z|\ge1\),
\[
 |H^{(1)}_l(z)|\le e^{C s}(1+v_l s^{-l})\quad (l\ge1).
 \tag{2}
\]
Orders zero and one are bounded by \(e^{Cs}\) from their fixed-order asymptotics. Up to \(l_0=\lceil4s\rceil+1\) the adjacent-order recurrence has bounded coefficients and gives \(e^{Cs}\). At \(l_0-1,l_0\) the powers \(v_l s^{-l}\) are at least \(e^{-Cs}\) by the factorial lower bound. At higher orders divide the recurrence by \(v_{l+1}s^{-l-1}\). The upper bound on the next normalized modulus is the preceding one plus \(s^2/[4l(l-1)]\) times the one before it. The maximum therefore grows by a total factor at most \(\exp(\sum_{l\ge l_0}s^2/[4l(l-1)])\le e^{Cs}\). This proves (2), including the sharper upper bound \(e^{Cs}v_l s^{-l}\) for \(l\ge l_0\). At positive real \(s\) the adjacent-order Wronskian also gives
\[
 |H_l^{(1)}(s)|\ge \frac{v_l s^{-l}}{\pi(1+s/(2l))}.            \tag{3}
\]
Indeed \(|J_{l-1}H_l-J_lH_{l-1}|=2/(\pi s)\), Nicholson gives \(|H_{l-1}|\le|H_l|\), and Poisson's integral gives \(|J_h(s)|\le(s/2)^h/h!\). [Hankel recurrence and Wronskian](191-all-size-planar-list.md) · [Poisson integral](https://dlmf.nist.gov/10.9.E4)

For (1), use \(F_N\) given by the same maximum restricted to \(|j|\le N\). The measured forcing estimate \(E\le 2\|g_{\mathrm{low}}\|_2\) uses the plane and these low coefficients and derivatives at \(2A\le t\le3A\). The coefficient norm is \(O(\sqrt m)\). By (2) each low Hankel term there is bounded by \(e^{CA}(|b_j|+|b_j|v_l(2A)^{-l})\). Nicholson and the derivative recurrence cost at most \(1+N/(2A)\) in the first derivative for positive orders, and \(H_0'=-H_1\). The cutoff, volume and summation factors are polynomial in \(N\). For \(r\ge400A\) this gives
\[
 E\le N^{C} e^{CA} (r/(2A))^N e^{F_N(\log r)} .
\]
For \(l=|j|>N\) the physical conormal and Wronskian bounds give \(|b_j|v_l r^{-l}\le Cc 2^{2M}E(2c/r)^l/l\). Since \(r/(2c)\ge400/128>3\), for all \(l>C_0N\) with a sufficiently large absolute \(C_0\) this is at most \(2^{-l}e^{F_N(\log r)}\). In fact \((r/(2A))^N(2c/r)^l=64^N(2c/r)^{l-N}\). This proves the claim about the slopes and (1). The same coefficient estimates give \(\sum_j|b_j|=O(m)\) by Cauchy–Schwarz through \(m\) and the geometric factorial tail thereafter. [Measured forcing, conormal and flux estimates](191-all-size-planar-list.md)

## A direction averaged lower bound on the pressure

Take any dyadic shell \([T,2T]\) with \(T\ge b\), \(T\le T_1\). Write \(I_T=[\log(T/4),\log(4T)]\), and let \(V_T\) be the total increase in the slope of the convex function \(F\) there, including endpoint jumps. On each shell select \(r_*\in[3T/2,3T/2+2\pi]\) so that the angular mean of \(U\) has modulus at least \(c_1/\sqrt T\). This is the zeroth-order Hankel test in the circle argument; it holds uniformly in \(b_0\). Write \(x_*=\log r_*\). Choose a maximizing line of \(F(x_*)\) and denote the negative of its slope by \(\nu\); choose the zero line if it is maximal. Then on \(I_T\),
\[
   0\le F(x)+\nu(x-x_*)-F(x_*)\le V_T |x-x_*|.                  \tag{4}
\]
In particular \(\nu\le C(F(x_*)+V_T)\) by taking \(x=\log(4T)\) and using \(F(x)\ge0\).

We claim the normalized angular mean obeys
\[
 \int_0^{2\pi}\log|U(r_*,\theta)|\,\frac{d\theta}{2\pi}
                     \ge F(x_*)- C(T+V_T+\log(2+m)).             \tag{5}
\]
Reflect the angular coordinate if necessary to make the maximizing signed order \(+\nu\). On the periodic strip \(-\delta\le\Im\zeta\le0\) with fixed \(\delta=1/8\), use \(G(\zeta)=e^{-i\nu\zeta}U(r_*,\zeta)\). For \(h=-\Im\zeta\), the incident term costs \(e^{CT}\), including the carrier, whose modulus is \(e^{-\nu h}\). Orders \(|j|\le\lceil4r_*\rceil+1\) cost at most \(O(m)e^{CT}\) by (2) and the low-order recurrence preceding it. For the remaining orders, use the sharper part of (2), the weight \(e^{(j-\nu)h}\le e^{(|j|-\nu)h}\), and (1) at radius \(r_*e^{-h}\). By (4), the logarithm of the resulting total upper bound is at most
\[
                    D=F(x_*)+C(T+V_T+\log(2+m)).
\]
The same absolute bounds on slightly wider strips imply holomorphic continuation to a neighborhood of the closed strip.

At some point on the middle line \(\Im\zeta=-\delta/2\), \(\log|G|\ge F(x_*)-C(T+V_T+\log(2+m))\). Indeed if \(F(x_*)>C_1 T\), the maximizing native Fourier coefficient of \(w\) has modulus at least \(e^{F(x_*)}/[\pi(1+r_*/(2\nu))]\) by (3). The plane coefficient has modulus at most one. This coefficient of \(U\) is the constant coefficient of the tilted \(G\), unchanged on the middle line. For \(F(x_*)\le C_1T\), instead use the zeroth coefficient of \(U\). On the middle line its contribution to the \(-\nu\) Fourier coefficient of \(G\) has modulus at least \(c_1e^{-\nu\delta/2}/\sqrt T\). The bound on \(\nu\) following (4) suffices in this case. A Fourier coefficient on a real period is bounded by the supremum there, proving the interior estimate.

The nonnegative superharmonic function \(D-\log|G|\) dominates its harmonic boundary extension on the periodic strip. Harmonic measure from any point on the middle circle has a density bounded below by an absolute positive constant on the top circle. This follows from the positive continuous Poisson kernel of the fixed annulus, or by periodizing the positive Poisson kernel of the ordinary strip. Apply comparison to the truncations \(\min(D-\log|G|,s)\) and let \(s\to\infty\). At the interior point just obtained, the upper bound on its value bounds the mean of \(D-\log|G|\) on the top boundary by \(C(T+V_T+\log(2+m))\). There \(|G|=|U|\), proving (5).

## Radial zeros and summation

For real \(\theta\) multiply the radial trace by \((z/r_*)^\nu\). On the rectangle \(|\Re(z-r_*)|\le0.65T, |\Im z|\le T/16\), one has \(T/2\le |z|\le 3T\) and \(|\arg z|<\pi/4\). The plane costs \(e^{CT}\) before the tilt. The outgoing sum costs \(C m e^{CT+F(\log|z|)}\) by (1), (2) and the absolute coefficient sum; the same bound includes the plane, since \(F\ge0\). By (4) the logarithm of the tilted supremum is at most \(F(x_*)+C(T+V_T+\log(2+m))\). Multiplying by the tilt preserves all zeros and gives the original seed \(U(r_*,\theta)\).

The real interval \([T,2T]\) lies a fixed scaled distance inside the rectangle. The disk Jensen estimate after conformal mapping gives, with multiplicities,
\[
 Z_{[T,2T]}(U(\cdot,\theta))\le C\{F(x_*)+C(T+V_T+\log(2+m))-\log|U(r_*,\theta)|\}.
\]
The right side is integrable in the angle because the nontrivial analytic seed has an integrable logarithm. By (5) it is a majorant with mean at most \(C(T+V_T+\log(2+m))\).

Choose \(T_1\) to be the first dyadic multiple of \(b\) at least the fixed far-ray threshold. The dyadic intervals \(I_T\) overlap at most five times, while the total increase of the slopes of \(F\) is at most \(C_0N\) by (1). Hence \(\sum V_T\le5C_0 N\). Also \(\sum T=O(m)\), with \(O(\log(2+m))\) shells. The sum of the near-ray majorants has mean \(O(m)\), so one direction realizes this upper bound. Join its endpoint to the earlier far ray using the circle at \(T_1\); that one circle costs \(O(m)\). The complete path and initial circle have \(O(m)\) zeros, proving the result.
