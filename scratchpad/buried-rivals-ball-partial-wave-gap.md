# A high-frequency far-field gap for rivals buried inside a ball

Use the far-field normalization \(u^s(\rho\omega)=e^{ik\rho}\rho^{-(n-1)/2}(F(\omega)+o(1))\), with ordinary surface measure on \(S^{n-1}\). Fix \(n\ge2\) and \(0<b<R\). Write \(\omega_j\) for the volume of the unit \(j\)-ball. For every real incident direction \(d\), the following single-column gap holds uniformly over all smooth star-shaped sound-soft solids \(D\subset\overline B_b(0)\), including shapes and star centers varying with \(k\):
\[
 \liminf_{k\to\infty}\ \inf_{d,D}
 \|F_D(\cdot,d)-F_{B_R}(\cdot,d)\|_{L^2(S^{n-1})}^2
 \ \ge\ 2\omega_{n-1}(R^{n-1}-b^{n-1}).
 \tag{1}
\]
There is no inradius or derivative bound on \(D\). The estimate holds at every sufficiently large frequency up to an arbitrarily small loss on the right. The same bound applies to any buried class with a uniform subexponential exterior annular field bound as specified below.

For arbitrary smooth buried solids with connected exterior, including trapping or disconnected ones, there is an alternative with an explicit exponent. Fix
\[
 b<r<s<t<R,\qquad
 P(s,t)=2\omega_{n-1}(t^{n-1}-s^{n-1}),\qquad
 \Psi(s,r)=s\operatorname{arcosh}(s/r)-\sqrt{s^2-r^2}>0.
\]
Suppose the full far-field errors for the two incidences \(d,-d\) each have norm at most a fixed \(\delta<\sqrt{P(s,t)/2}\). At all sufficiently large \(k\), **every** combination with \(|c_+|^2+|c_-|^2=1\) then satisfies
\[
 \left\|c_+U_D(r\,\cdot,d)+c_-U_D(r\,\cdot,-d)\right\|_{L^2(S^{n-1})}
 \ \ge\ C e^{k\Psi(s,r)}.
 \tag{2}
\]
Here \(C>0\) and the threshold are independent of \(D,d\). One incidence alone gives the same bound for its total when \(\delta<\sqrt{P(s,t)}\). The hypothesis only needs the projection of the far-field errors to orders \(s\le(\ell+(n-2)/2)/k\le t\). Thus even fixed positive measurement errors force exponential growth in free space if the projected patterns are close enough. For arbitrary trapping interiors, the argument gives (2); the uniform gap (1) requires the stated energy control.

## Outgoing continuation from large angular orders

Set \(\beta=(n-2)/2,\ \nu=\ell+\beta\). Write \(\Pi_\ell\) for the spherical-harmonic projection of degree \(\ell\) and \(Z_\ell(\cdot,d)\) for its reproducing kernel. If \(N_\ell\) is the dimension of this harmonic space, rotation invariance and the reproducing property give \(\|Z_\ell(\cdot,d)\|^2=N_\ell/|S^{n-1}|\). Separation of variables gives
\[
 \Pi_\ell e^{ik\rho\omega\cdot d}
   =(2\pi)^{n/2}i^\ell(k\rho)^{-\beta}J_\nu(k\rho)Z_\ell(\omega,d).
\]
This normalization follows from Funk–Hecke, or from integrating the plane wave against a single normalized spherical harmonic. The ball's scattered coefficient is obtained by replacing \(J_\nu(k\rho)\) here by \(-J_\nu(kR)H_\nu^{(1)}(k\rho)/H_\nu^{(1)}(kR)\). The large-argument Hankel amplitude therefore gives
\[
 \|\Pi_\ell F_{B_R}(\cdot,d)\|^2
   =\frac{2(2\pi)^n}{\pi k^{n-1}}
      \frac{N_\ell}{|S^{n-1}|}
      \left|\frac{J_\nu(kR)}{H_\nu^{(1)}(kR)}\right|^2 .
 \tag{3}
\]
For any physical outgoing solution from \(D\subset\overline B_b\), separation on the free region \(\rho>b\) gives the exact norm identity, also valid for every linear combination of incidences,
\[
 \|\Pi_\ell u^s_D(\rho\,\cdot)\|
  =\sqrt{\pi k/2}\,\rho^{-\beta}|H_\nu^{(1)}(k\rho)|\,
      \|\Pi_\ell F_D\| .
 \tag{4}
\]
The radial outgoing branch is fixed for each degree by radiation and its proportionality constant follows by taking \(\rho\to\infty\) at that degree. The argument applies to each projection separately, including frequencies at which the rival response is large. [Hankel far asymptotic](https://dlmf.nist.gov/10.17.E5)

Let \(P_k=\sum_{s\le\nu/k\le t}\Pi_\ell\). In (4), uniformly over the band and \(\rho\) in any fixed closed interval inside \((b,s)\), the multiplier is bounded below by \(c\exp(k\Psi(s,\rho))\). Indeed if \(v=\nu/k\), the evanescent Debye formula gives \(|H_\nu^{(1)}(k\rho)|\asymp k^{-1/2}\exp(k\Psi(v,\rho))\), and \(\partial_v\Psi=\operatorname{arcosh}(v/\rho)>0\). Orthogonality gives the same lower bound multiplied by \(\|P_kF_D\|\) for the norm of the whole scattered field. [Debye expansions, §10.19(ii)](https://dlmf.nist.gov/10.19.ii) · [Uniform expansions, §10.20(i)](https://dlmf.nist.gov/10.20.i)

## Power of the ball in the measured orders

For \(s\le\nu/k\le t<R\), the oscillatory Debye expansions give uniformly
\[
 \left|J_\nu(kR)/H_\nu^{(1)}(kR)\right|^2
 =\cos^2\Phi(\nu)+O(k^{-1}),\qquad
 \Phi(\nu)=\sqrt{(kR)^2-\nu^2}-\nu\arccos(\nu/(kR))-\pi/4.
\]
The derivative \(2\Phi'=-2\arccos(\nu/(kR))\) lies in a compact subinterval of \((-\pi,0)\). The sums of \(e^{2i\Phi(\nu)}\) over consecutive orders are bounded uniformly, since their phase increments are monotone and stay away from \(2\pi\mathbb Z\). In detail, write each term as the difference of two consecutive exponentials divided by \(e^{2i(\Phi(\nu+1)-\Phi(\nu))}-1\); the reciprocals have bounded variation. The same argument works for the phase \(2\Phi(\nu)+\pi\ell\). Hence summation by parts with the slowly varying multiplicity \(N_\ell\sim 2\ell^{n-2}/(n-2)!\) removes the oscillating terms after division by \(k^{n-1}\). In dimension two \(N_\ell=2\) for all positive orders. Formula (3) and the remaining Riemann sum yield
\[
 \lim_{k\to\infty}\|P_k F_{B_R}(\cdot,d)\|^2
 =\frac{2(2\pi)^n}{\pi|S^{n-1}|(n-2)!}\int_s^t v^{n-2}\,dv
 = P(s,t).
 \tag{5}
\]
With antipodal illumination \(Z_\ell(\cdot,-d)=(-1)^\ell Z_\ell(\cdot,d)\). Thus the mixed inner product of the two projected ball columns has the same sum with the factor \((-1)^\ell\). Its constant and oscillatory terms both tend to zero by the preceding summation. The two-column Gram matrix converges to \(P(s,t)I_2\), uniformly in \(d\) by rotational invariance. Under the error bound for (2), the norm of the rival's projected far field for every unit combination is at least \(\sqrt{P(s,t)}-\sqrt2\delta-o(1)>0\). Applying (4) on the band gives (2) after subtracting the bounded incident contribution. [Oscillatory Bessel asymptotics](https://dlmf.nist.gov/10.19.E6)

## Uniformity for star-shaped rivals

Choose a fixed closed radial annulus with nonempty interior in \((b,s)\). A smooth cutoff \(\chi\) equal to zero near \(\overline B_b\) and one beyond a larger fixed ball makes \(w=U_D-\chi e^{ikd\cdot x}\) an outgoing Dirichlet solution with free forcing of \(L^2\) norm \(O(k)\) on a fixed annulus. The star-shaped multiplier centered at a star center gives \(\|\nabla w\|+k\|w\|\le Ck\) in any fixed containing ball for \(k\ge1\). Its wall term has a favorable sign because \((y-c)\cdot\nu_D(y)\ge0\), so the constant depends on the containing radius, uniformly for all star centers \(c\in\overline B_b\). This gives a common \(L^2\) bound on \(u_D^s\) on the chosen annulus. Integrate the band inequality following (4) there to get \(\|P_k F_D\|=O(e^{-ck})\), uniformly in \(D,d\). The same argument works when the annular norm is \(e^{o(k)}\) uniformly on each fixed closed subannulus of \((b,R)\). By the triangle inequality, (5) bounds the limit inferior in (1) below by \(P(s,t)\). Let \(s\downarrow b\) and \(t\uparrow R\) to obtain (1). [All-dimensional multiplier identity](convex-silhouettes-without-curvature-bounds.md) · [Graham, Pembery and Spence, Theorem 2.5 in dimensions two and three](https://arxiv.org/abs/1801.08095)

## A test using two consecutive degrees

For a smaller measurement window take \(\ell_0=\lfloor kR-\beta\rfloor\). At both \(\ell_0,\ell_0+1\) the transition asymptotics give \(|J_\nu(kR)/H_\nu^{(1)}(kR)|\to1/2\). Formula (3) gives norms comparable to \(k^{-1/2}\) in each degree. For every unit antipodal combination, at least one of \(|c_++c_-|,|c_+-c_-|\) is at least one. Thus if the two measured degree projections for each incidence differ from those of the ball by at most \(\epsilon k^{-1/2}\), for a sufficiently small fixed \(\epsilon=\epsilon(n,R)>0\), at least one rival degree has norm \(\gtrsim k^{-1/2}\) for that combination. At any fixed \(b<r<R\), formula (4) and \(\nu=kR+O(1)\) imply
\[
 \|c_+U_D(r\,\cdot,d)+c_-U_D(r\,\cdot,-d)\|
 \ \ge\ c k^{-1/2}\exp(k\Psi(R,r)).
\]
For one incidence the single order \(\ell_0\) suffices. This trades the positive fixed error tolerance of (2) for a fixed number of angular orders and the larger exponent \(\Psi(R,r)\). [Turning-point formulas (10.19.8) and (10.19.9)](https://dlmf.nist.gov/10.19.iii)
