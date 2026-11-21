# Factorial estimates for the angular Mathieu projections

Take real \(q\) and \(H=-\partial_\theta^2+2q\cos(2\theta)\) on the circle. Use \(L^2(d\theta/(2\pi))\) and an eigenfunction \(\|\phi_n\|_2=1\) with \(|\lambda_n-n^2|\le M\), \(n\ge0\). Constants below may depend on \(q,M\). Then
\[
 \begin{split}
 \left|\left\langle e^{i(A\cos\theta+B\sin\theta)},\phi_n\right\rangle\right|
     &\le C_{A,B}^{\,n+1}/n!,\\
 |\phi_n(\theta+iy)|&\le C^{n+1}
                     \exp\bigl(n|y|+C e^{|y|}\bigr)
               \qquad(\theta,y\in\mathbb R).
 \end{split}
\]
The first estimate is uniform on bounded complex \(A,B\). It also holds after multiplying the tested function by a fixed trigonometric polynomial. Either parity and arbitrary choices inside degenerate eigenspaces are allowed. The convention using Lebesgue measure in place of normalized circle measure only changes the constants.

## Compress the tridiagonal operator

In Fourier coordinates \(H\) is the diagonal \(\ell^2\) plus the two shifts \(\ell\mapsto\ell\pm2\), each with coefficient \(q\). Its off-diagonal part \(V\) has norm at most \(2|q|\). Let \(P_m\) project to \(|\ell|\le m\), and \(Q_m\) to \(|\ell|\ge m\).

For \(m=n-2s\ge0\) with \(s\ge1\), the largest eigenvalue of \(P_mHP_m\) on its range is at most \(m^2+2|q|\). Thus for \(n\ge M+2|q|+1\) its distance below \(\lambda_n\) is at least \(4s(n-s)-M-2|q|\ge ns\). Project the eigen-equation, and write its inhomogeneous term as \(P_m V(I-P_m)P_{m+2}\phi_n\), using the bandwidth. Hence
\[
 \|P_{n-2s}\phi_n\|_2
     \le \frac{2|q|}{ns}\|P_{n-2s+2}\phi_n\|_2
     \le \frac{(2|q|)^s}{n^s s!}. \tag{1}
\]
For \(m=n+2s,\ s\ge1\), the lower bound for \(Q_mHQ_m\) on its range is \(m^2-2|q|\). Its gap above \(\lambda_n\) is at least \(4s(n+s)-M-2|q|\ge s(n+s)\). Projecting and using the bandwidth from the other side gives
\[
 \|Q_{n+2s}\phi_n\|_2\le
 \frac{(2|q|)^s}{\prod_{j=1}^s j(n+j)}
 \le \frac{(2|q|)^s}{(s!)^2}. \tag{2}
\]
These are estimates on the norm of each complete Fourier block, so they do not require following an individual recurrence through coefficients that might vanish.

## Sum the tails

Write \(i(A\cos\theta+B\sin\theta)=\alpha e^{i\theta}+\beta e^{-i\theta}\). Expanding both exponentials shows its exponential has Fourier coefficient of degree \(m\ge0\) bounded by \(e^{|\alpha\beta|}|\alpha|^m/m!\), with \(\alpha,\beta\) exchanged for negative degrees. For \(m=|\ell|\le n\), put \(s=\lfloor(n-m)/2\rfloor\). By (1) and \(n!/m!\le n^{2s+1}\),
\[
 n!\,|\widehat f_\ell\,\widehat\phi_{n,\ell}|
       \le C^{n+1}\frac{n^{s+1}}{s!}\le C_1^{n+1}.
\]
Here \(n^s/s!\le e^n\). There are \(2n+1\) such terms. For \(m>n\), use \(|\widehat\phi_{n,\ell}|\le1\) and sum the factorial tail using \(n!/(n+j)!\le1/j!\). This proves the projection bound. A fixed finite Fourier shift introduces only a fixed power of \(1+m\) in the coefficient majorant, absorbed by enlarging its exponential constant.

For complex angles put \(Y=|y|\). Degrees \(|\ell|<n\) cost at most \((2n+1)e^{nY}\). Group the higher degrees in pairs \(m=n+2s,n+2s+1\), \(s\ge0\), taking both signs. Equation (2) bounds their total contribution by
\[
 4e^{(n+1)Y}\sum_{s=0}^\infty
             \frac{(2|q|e^{2Y})^s}{(s!)^2}
 \le 4e^{(n+1)Y}\exp(2\sqrt{2|q|}\,e^Y).
\]
The last inequality follows by comparison with the square of the exponential series with nonnegative coefficients. This also gives normal convergence on compact sets of the whole complex angle plane, and the extra \(e^Y\) can be absorbed into \(\exp(Ce^Y)\). For the finitely many low \(n\), start the high projection estimate at a fixed even cutoff shift \(n_0\) above \(\sqrt{M+2|q|}+1\) and sufficiently far above that finite range. Its finite extra \(e^{n_0Y}\) factor is likewise absorbed by \(\exp(C e^Y)\). The first estimate for finitely many \(n\) is bounded directly by Cauchy–Schwarz.

**What worked.** The two Fourier shifts per denominator are offset by the size of the spectral gap and its growth with the number of shifts. The low-mode tail gives exactly enough factorial decay to test the plane wave, while the high-mode tail controls complex angles of arbitrary imaginary part. **Where it stops.** These angular estimates concern the illumination and normalized angular Mathieu functions. Controlling the outgoing radial scattering multiplier away from the physical ellipse is a separate part of the ellipse argument.
