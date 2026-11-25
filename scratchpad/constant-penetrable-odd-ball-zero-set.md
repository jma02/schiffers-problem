# Interior meridian zeros of homogeneous repulsive balls in higher odd dimensions

Fix an interior wave number \(0<\kappa<k\) in a ball, with continuity of field and normal derivative and incident plane wave of wave number \(k\). In every odd dimension \(3+2m\), \(m\ge1\), the entire interior continuation has a discrete real zero set in each signed meridian plane. Together with the three-dimensional and even-dimensional proofs this covers all \(n\ge2\). [Three-dimensional inverse Mehler representation](three-dimensional-bulk-ball-meridians.md) · [Even-dimensional proof](constant-penetrable-even-ball-zero-set.md) · [Consequence for actual sound-soft obstacles](bulk-potentials-and-one-wave-uniqueness.md)

Use \(x\) along incidence, \(y\) a signed transverse variable, and \(L=\partial_x-xD\), \(D=y^{-1}\partial_y\). On even entire functions of \(y\) division at zero is removable. In polar coordinates \(L=r^{-1}\partial_\mu\), \(\mu=x/r\). The \(n\)-dimensional axial Laplacian has angular term \(r^{-2}[(1-\mu^2)\partial_{\mu\mu}-(n-1)\mu\partial_\mu]\). Differentiation shows \(\Delta_{n+2}L=L\Delta_n\) on axial fields, and \(L\) commutes with multiplication by radial potentials. It sends the incident wave to \(ik\) times itself and preserves regularity at the origin and matching of Dirichlet and normal traces at the spherical interface. It sends outgoing axial waves to outgoing waves in the next dimension, by angular differentiation of the spherical outgoing expansion and the extra factor \(r^{-1}\). The expansion and its angular derivatives converge uniformly in a remote annulus and in the far estimate, by the squared-factorial coefficient estimate. Thus the field in dimension \(3+2m\) equals \((ik)^{-m}L^m U_3\); for the conjugate determination use \((-ik)^{-m}\).

In the notation of the three-dimensional proof the leading atom is a nonzero constant times
\[
 \mathcal D_t=C_t\left[\frac{E_A}{\sqrt a}+
            \frac12\int_0^a (E_A-E_{A-h})h^{-3/2}dh\right],
 \quad E_s=e^{sp} I_0(b_s y),\quad b_s=(s^2-\kappa^2)^{1/2}.
\]
Here \(p=i\sigma x\), \(\sigma=\pm1\) is chosen with \(\Re p\ge0\), \(A=\kappa\cosh t\), \(a=A-\kappa\), \(C_t=\sqrt{\kappa/2}\sinh t\), and \(0<t\le t_0=\log(k/\kappa)\). The other terms are a finite \(L^1\) superposition for \(t<t_0\) and a real-direction integrable Herglotz wave. \(L^m\) passes through the compact-parameter integrals by analyticity. For the singular integral cancellation at \(h=0\) follows by boundedness of each differentiated \(s\)-derivative locally in \(x,y\).

## Large real transverse values

Evenness permits \(y=Y\ge1\). Put \(P_s=(L^m E_s)/E_s\), which is defined for all complex \(x\) on this line. The angular integral for \(I_0\) writes \(P_s\) as a normalized average with weight \(e^{b_sY\cos\theta}\) of the polynomial factor in
\[
           L^m e^{sp+b_s y\cos\theta}
       = e^{sp+b_s y\cos\theta}
          \left[(i\sigma s-b_s(x/Y)\cos\theta)^m
                +O((1+|x|/Y)^m/Y)\right].
\]
The formula follows from \(L(x/y)=(1+(x/y)^2)/y,\ L(1/y)=(x/y)/y^2\). All polynomial coefficients, including those of the remainder, are bounded uniformly for \(\kappa\le s\le A(t_0)\), and are polynomials in \(s,b_s,\cos\theta\). Write \(H=(1+|x|/Y)^m\). In particular \(|P_s|\le C H\).

For the normalized angular average at parameter \(z=b_sY\ge0\) one has \(\mathbb E_z(1-\cos\theta)\le C/(1+z)\). For \(z\ge1\) bound the numerator integral using \(1-\cos\theta\asymp \theta^2\) on \([-\pi,\pi]\) and bound the denominator below on \(|\theta|\le1/\sqrt z\); small \(z\) is immediate. At the fixed endpoint \(t_0\) this yields
\[
     P_{A_0}=(i\sigma A_0-B_0 x/Y)^m+O(H/Y),\qquad B_0=b_{A_0}>0.
\]
The factor in parentheses has magnitude at least \(c(1+|x|/Y)\), since its imaginary part has magnitude \(A_0+B_0|\Im x|/Y\) by the sign choice. Thus \(|P_{A_0}|\ge c' H\) for large \(Y\).

Uniformly for \(0<t\le t_0\), on \(A-a/2\le s\le A\) one has \(b_s\asymp t\) and \(|b'_s|\le C/t\). Differentiating the polynomial factor at fixed \(\theta\) costs at most \(CH(1+1/t)\). Differentiating the normalized weight gives a covariance with \(\cos\theta\), multiplied by \(Y b'_s\). For any bounded complex factor \(F\),
\[
  |\operatorname{Cov}_z(F,\cos\theta)|
          \le 2\|F\|_\infty \mathbb E_z(1-\cos\theta).
\]
Hence \(|\partial_s P_s|\le CH(1+t^{-2})\). In \(L^m\mathcal D_t\) freeze the polynomial factor at the upper endpoint \(P_A\). The error is the integral of \(E_{A-h}(P_A-P_{A-h})\). For \(h\le a/2\) its integral after the weight costs \(C H e^{A\Re p}I_0(b_A Y) C_t\sqrt a(1+t^{-2})\). For the remaining \(h\) it costs \(CH e^{A\Re p} I_0(b_A Y) C_t/\sqrt a\). Both factors in \(t\) are bounded since \(a\asymp t^2,\ C_t\asymp t\). Therefore
\[
 L^m\mathcal D_t=P_A\mathcal D_t+
                 O\!\left(H e^{A\Re p}I_0(b_A Y)\right).
\]
The three-dimensional atom has a lower bound \(c e^{A_0\Re p}I_0(B_0Y)\sqrt{1+|p|+Y}\) at \(t_0\), and the analogous uniform upper bound for every smaller \(t\). Thus the raised endpoint has the same lower bound with the additional factor \(H\) for all large \(Y\), and all raised atoms have the corresponding upper bound. The ratio \(I_0(b_A Y)/I_0(B_0 Y)\) tends to zero for every \(t<t_0\), with uniform upper bound one. Dominated convergence and the axial exponent gap bound the correction integral relative to the leading atom by \(o(1)\). The real-direction remainder after differentiation is \(O(H e^{\kappa\Re p})\), by its angular integral on the real meridian. Consequently for all sufficiently large real \(|y|\) no complex \(x\) gives a common zero of the two raised determinations.

## Properness in the transverse coordinate

For \(y\) in a compact complex set, \(L^m E_s=e^{sp}\sum_{j=0}^m x^j F_{j,\sigma}(s,y)\), with \(F_{m,\sigma}=(-1)^m D^m I_0(b_s y)\). All coefficients and their \(s\)-derivatives are bounded uniformly on \([\kappa,A_0]\); near \(\kappa\) use the power series in \((s^2-\kappa^2)y^2\). For each coefficient in the Abel integral replace \(F_{j,\sigma}(A-h,y)\) by its endpoint value, at cost \(O(C_t\sqrt a)\) after division by \(e^{A\Re p}\). The scalar Abel kernel on a constant is \(\sqrt{\pi}\sqrt p+O(a^{-1/2})\), uniformly for \(\Re p\ge0\), as in the three-dimensional proof. It follows, for \(|x|\ge1\), that
\[
  L^m\mathcal D_t
    = e^{Ap} x^m\left[(-1)^m C_t\sqrt{\pi}\sqrt p\,
                  D^m I_0(b_A y)+O(1)\right].
\]
The lower powers of \(x\) are absorbed by the uniform error. The zeros of \(D^m I_0(B_0 y)\) form a discrete set \(Z\) with no real point, since its series in \(y^2\) has strictly positive coefficients. On compact subsets of \(\mathbb C\setminus Z\), if \(\Re p\to\infty\), dominated convergence suppresses the lower-\(t\) terms relative to \(e^{A_0\Re p}|x|^m\sqrt{|p|}\). If \(\Re p\) stays bounded, the leading integrals vanish after the same normalization by Riemann–Lebesgue in \(A(t)\), with the compact parameter family of \(L^1\) densities. Angular symmetrization of the real Herglotz remainder permits its even transverse derivatives at \(y=0\) and bounds it by \(C(1+|x|)^m e^{\kappa\Re p}\) on these compact sets. Thus the common zero set projects properly with finite fibers over \(\mathbb C\setminus Z\). Its image misses an interval of large real \(y\). The proper mapping theorem excludes a curve component over this connected base. The real meridian zeros are discrete, as asserted.
