# A translation-independent monotone intensity for a one-wave scale catalogue

Work in three dimensions with the unitary angular normalization \(S=I+A\), normalized sphere measure, and one prescribed incident direction \(d\). Given any \(b<\infty\) with \(b>0\) and any nonempty open receiver aperture \(V\), there are fixed real weights \(\lambda_j\), receiver directions \(\omega_j\in V\), a constant \(c>0\), and a smooth-wall neighborhood of the unit ball with the following property. Fix **any one** template \(B\) in that neighborhood. For \(x=ks\in(0,b]\), let \(a_x\) denote the normalized column for the body \(sB\) at the given frequency \(k\), equivalently \(xB\) at unit wavenumber. Then
\[
  M_B(x)=\sum_j\lambda_j |a_x(\omega_j,d)|^2,\qquad
             M_B'(x)\ge c x .
\]
The same assertion holds with a single smooth real signed intensity weight supported in \(V\). Any independently chosen translations of the scaled bodies leave the reading unchanged. Each fixed orientation of the template is allowed with the same mask and constants. Thus for any one fixed template and orientation a single reading determines its unknown scale, with \(M_B(y)-M_B(x)\ge c(y^2-x^2)/2\) for \(0<x<y\le b\). If its full complex column is available, it subsequently determines the translation: equality at the recovered scale forces the translation phase \(\exp(ik(d-\omega)\cdot z)\) to be one on an open set where the nonzero column does not vanish, hence \(z=0\). The monotone statistic is a fixed nonlinear function of the measured complex column, entirely unchanged by arbitrary position. Independent template shape changes can change the calibration \(M_B\).

## Positive high partial waves give a separating scalar

First take \(B\) to be the unit ball and set \(t=\omega\cdot d\). The entire angular profile is
\[
 f_x(t)=\sum_{l\ge0}(2l+1)(s_l(x)-1)P_l(t),\qquad
 s_l=e^{-i\beta_l},\quad\beta_l(x)=2\int_0^x R_l(v)\,dv,\quad
 R_l=|x h_l^{(1)}(x)|^{-2}.
\]
Here \(0<R_l\le1\), \(R_0=1\), and \(R_l(x)\le x^{2l}/((2l-1)!!)^2\) for \(l\ge1\), by the positive Hankel polynomial. The Wronskian gives \(s_l'=-2iR_ls_l\). These bounds and the exponential-in-\(l\) growth of \(P_l\) on each compact complex \(t\)-set give locally uniform convergence of the series and its \(x\)-derivative for bounded nonnegative \(x\). The intensity \(I_x(t)=f_x(t)\overline{f_x(\bar t)}\) is entire and agrees with the observed intensity on the real interval \([-1,1]\). For real \(T>1\) it is still \(|f_x(T)|^2\). [Normalized partial waves and their derivative](single-wave-shape-action.md)

We claim some fixed finite \(T>1\) satisfies
\[
      \inf_{0<x\le b}x^{-1}\partial_x I_x(T)>0.                 \tag{1}
\]
For \(0<x\le\min(b,\pi/16)\) all \(\beta_l\le\pi/8\), including \(l=0\). Every term \(s_l-1=-2i e^{-i\beta_l/2}\sin(\beta_l/2)\) and \(s_l'=-2iR_le^{-i\beta_l}\) lies in the same closed cone of angular width at most \(\pi/8\). Each \(P_l(T)>0\), for instance by its integral representation as the mean of \((T+\sqrt{T^2-1}\cos\theta)^l\). Consequently \(\Re(\bar f_x f'_x)\) is at least \(\cos(\pi/8)\) times the product of the sums of the term moduli. The two \(l=0\) terms alone give a lower bound proportional to \(x\), uniformly for all \(T\ge1\).

For the remaining compact interval \(\pi/16\le x\le b\), choose \(N\) so \(\beta_l(b)<\pi/8\) for every \(l\ge N\), by the factorial bound. The high parts of both \(f_x(T)\) and \(f'_x(T)\) satisfy the same cone estimates, and their magnitudes are individually at least \(c_N T^N\) for all sufficiently large \(T\), uniformly in \(x\). Indeed the \(N\)-th terms have strictly positive minimum modulus on the compact interval and \(P_N\) has positive leading coefficient. Each low part \(l<N\) is \(O(T^{N-1})\) with a uniform constant. Their relative sizes thus tend uniformly to zero compared to the respective high parts. The positive real cross-product persists for sufficiently large \(T\), yielding (1). It is important here that both high parts occupy a common sector, even as their magnitudes grow far faster than the selected \(N\)-th term.

## A finite aperture realization and perturbation of the shape

There is no measurement at a complex angle. On the ball consider \(H(x,t)=x^{-1}\partial_x I_x(t)\). At \(x=0\) it has the continuous limit 8 uniformly on compact complex \(t\)-sets: \(s_0=e^{-2ix}\), while the entire sum of the terms of positive degree is \(O(x^3)\) with \(x\)-derivative \(O(x^2)\) there. The aperture contains a curve giving a closed nontrivial interval \(J\subset(-1,1)\) of receiver cosines. For any \(N+1\) distinct interpolation nodes \(t_j\in J\), Lagrange interpolation evaluated at the fixed real \(T\) gives real weights \(\lambda_j\) of sum one. Its error on \(H(x,T)\) tends uniformly to zero, since the Cauchy interpolation remainder on \(|\zeta|=R>T+2\) is bounded by
\[
   \frac{R}{R-T}\sup_{x\in[0,b],\,|\zeta|=R}|H(x,\zeta)|
       \left(\frac{T+1}{R-1}\right)^{N+1}.
\]
Thus a finite number of real intensities gives a strictly positive derivative after dividing by \(x\), uniformly in the entire radius interval for the ball. Each point receiver may be replaced by a smooth unit-mass bump in the aperture, supported sufficiently close to that receiver, before taking the same signed sum. Uniform continuity of \(H\) on the real compact set preserves a positive margin. The weights may be large for a narrow aperture; the result states mathematical identifiability and an estimate in the calibrated reading.

For smooth near-ball templates, \(x^{-1}\partial_x |a_x(\omega,d)|^2\) converges uniformly on the same compact \(x\) and angular sets to its ball value as the template tends to the ball in smooth topology. On compact positive \(x\)-intervals, pull back the direct boundary-integral problem to the template wall and differentiate the incident phase and kernel in \(x\); invertibility and smooth dependence give this convergence. Near zero, the scaled three-dimensional single-layer operator on the reference wall is invertible at zero and varies analytically in \(x\), uniformly near the unit sphere. The incident trace is \(1+O(x)\). The normalized outgoing column thus has expansion \(-2i\,c(B)x+O(x^2)\), uniformly with its differentiated remainder \(O(x)\), where \(c(B)\) is capacitance divided by \(4\pi\), giving \(c(B_1)=1\). This follows directly from the Laplace equilibrium single-layer density for constant trace; it also shows the limit of the normalized intensity derivative is \(8c(B)^2\), uniformly in the receiver. Continuity in the template gives the claimed strictly monotone statistic. Rotation preserves the size of a near-sphere normal graph, so the same neighborhood works for any fixed orientation.

**What worked.** The very high angular orders have made only a small initial turn through their eigenphases on any prescribed bounded size range. Positive Legendre values at a continued real angular argument combine these orders into an increasing intensity, and explicit interpolation implements the strict inequality with ordinary aperture readings. This is a monotone scalar for the translated dilates of each template, rather than merely an assertion that some receiver distinguishes a given pair. The all-size two-template theorem separately allows independent poses and shape changes when the full complex column is measured. [All-size comparison around ellipsoids](all-size-one-wave-near-ellipsoids.md)

## The unweighted full-profile error has a false radial minimum

The conventional squared discrepancy from a fixed centered true ball of electrical radius 10 is exactly
\[
          E(x)=\sum_{l\ge0}(2l+1)|s_l(x)-s_l(10)|^2 .
\]
It has a strictly positive local minimum among strictly enclosing concentric analytic balls at
\[
                 13.59698085<x<13.59698091 .
\]
The interval verifier encloses \(E'\) at the endpoints by opposite signs (approximately \(-8.15\times10^{-6}\) and \(8.96\times10^{-6}\)), and establishes \(285<E''<286\) throughout. It sums the lowest 47 partial waves and bounds the omitted derivatives using the positive Hankel coefficient polynomial. The \(l=0\) mode certifies \(E(x)>0\), since \(x-10\) lies strictly between \(\pi\) and \(2\pi\). This is a rigorous stationary minimum under size variation; the calculation makes no assertion of stationarity for all placements or wall deformations. [Reproducible Arb calculation](concentric-sphere-mismatch-check.py)

**Where the extremum attempt stops.** Even for nested concentric analytic spheres, taking the squared distance to the complete target column does not strictly order enlargements. Its positive local minimum is distinct from the physical zero at the true radius. The constructed signed intensity statistic repairs the size order on the stated template classes; it supplies no universal scalar order on arbitrary nested domains.
