# Checking the uniform capacitary-radius estimate

The claim in [the source proof](uniform-soft-capacitary-radius.md) is for a **sound-soft** true obstacle in dimension \(n\ge3\), a fixed \(k>0\), and one prescribed traveling plane wave. Let \(b_n=(n-2)|S^{n-1}|\) and \(a=(\operatorname{cap}(\bar D)/b_n)^{1/(n-2)}\). It identifies the true obstacle against arbitrary admissible sound-soft rivals if \(\kappa=ka\le 7/20\). This is a bound on normalized Newtonian capacity, with no common diameter, shape, spacing, or component-count restriction.

## 1. The outgoing sign and the residual disk in three dimensions

In dimension three \(G=e^{ikr}/(4\pi r)\), \(N=1/(4\pi r)\), \(Y=e^{-kr}/(4\pi r)\). Let \(\mu\) denote the positive equilibrium measure of \(K=\bar D\), of mass \(4\pi a\); put \(p=N*\mu\), \(b=(N-Y)*\mu\). Since \(p=1\) on \(K\), the wall residual of the physical outgoing comparison \(w_0=-G*(I\mu)\), \(I=e^{ikx\cdot d}\), is
\[
 Z=(I+w_0)/I,\qquad
 Z(x)/\kappa=\frac1{4\pi a}\int h\,\frac{1-e^{iu}}{u}\,d\mu(y),
 \quad h=1-d\cdot\frac{x-y}{|x-y|},\quad u=k|x-y|h .
\]
The factor \(4\pi a\) appears from converting the true Newton measure into a unit-mass averaging measure. The sign of the exponent is positive for the outgoing kernel. A measure-zero diagonal causes no ambiguity for the smooth wall's equilibrium density. At \(u=0\) the scalar quotient is interpreted as \(-i\).

Every complex integrand lies within distance \(\sqrt3\) of \(-i\). For fixed \(u\ge0\), the segment \(0\le h\le2\) is covered if both endpoints are. At \(h=0\) the distance is one. At \(h=2,\ u>0\),
\[
 \left|i+2(1-e^{iu})/u\right|^2
 =1-\frac{4\sin u}{u}+\frac{8(1-\cos u)}{u^2}.
\]
The upper bound of three is equivalent to \(f(u)=u^2+2u\sin u-4(1-\cos u)\ge0\). Its derivative is \(4\cos(u/2)[u\cos(u/2)-\sin(u/2)]\). On \((0,\pi)\), \(\tan(u/2)/u\) increases strictly from \(1/2\) to infinity, as follows by differentiating and using \(\sin t\cos t<t\). Thus the only interior critical point is a maximum; \(f(0)=0\) and \(f(\pi)=\pi^2-8>0\). On \([\pi,4]\) both factors of the derivative have nonpositive signs. Beyond four, \(f\ge u^2-2u-8\ge0\). This proves \(|Z+i\kappa|\le\sqrt3\kappa\). The required scaled comparison is **\(w_0/(1+i\kappa)\)** since its residual is \(I(Z+i\kappa)/(1+i\kappa)\); its exterior modulus is bounded by \(p/\sqrt{1+\kappa^2}\).

For completeness at each \(x\) normalize \(N(x-y)\,d\mu(y)/p(x)\) to a probability *weight in an integral*. Its mean distance \(|x-y|\) is \(a/p(x)\). Concavity of \(1-e^{-kr}\) then gives \(b\le p(1-e^{-\kappa/p})\). This is a deterministic Jensen inequality for the actual equilibrium measure. The bound increases with \(p\in(0,1]\). The identity \(k^2 N*Y=N-Y\), valid by the free resolvent symbols, gives \(q=b\) in the source's transfer calculation. Hence the trace inverse denominator is at least \(3e^{-\kappa}-2>0\).

At \(p=\kappa/Q_3,\ Q_3=2^{1/3}\pi\), the resulting upper bound for the physical scattered modulus is
\[
 B(\kappa)=
 \frac{\kappa}{Q_3\sqrt{1+\kappa^2}}
 \left(1+\frac{\sqrt3\,\kappa(2-e^{-Q_3})}{3e^{-\kappa}-2}\right).
\]
Both \(\kappa/\sqrt{1+\kappa^2}\) and the parenthesis increase on \(0<\kappa\le.35\). The source's conservative elementary bounds give \(B(.35)<.98\). Direct evaluation at \(.350,.351,.352\) yields \(0.9621262853,\ 0.9837648795,\ 1.0062209908\), respectively. Strictness permits moving the threshold \(p\) slightly upward to obtain the required strict volume enclosure.

**What worked.** The complex residual disk, scaling of the outgoing field, transfer denominator, Jensen normalization and endpoint all agree. **Where it stops.** This explicit majorant itself crosses one between \(0.351\) and \(0.352\), so increasing the claimed constant beyond that interval requires a stronger bound.

## 2. Four-dimensional normalization

With \(n=4\), \(b_4=4\pi^2\) and the free kernels in the outgoing convention are
\[
 N(r)=\frac1{4\pi^2r^2},\qquad
 G_k(r)=\frac{ik}{8\pi r}H^{(1)}_1(kr),\qquad
 Y_m(r)=\frac{m}{4\pi^2 r}K_1(mr).
\]
Both \(G/N\) and \(Y/N\) tend to one as \(r\downarrow0\). Exactly,
\[
 |G|/N=\tfrac\pi2 z|H_1^{(1)}(z)|,\quad Y/N=uK_1(u),
 \qquad z=kr,\quad u=mr .
\]

Nicholson's positive integral and Hölder bound \(|H_1|\) by the geometric mean of the moduli at \(1/2\) and \(3/2\). The corresponding Newton-normalized orders have moduli \(1\) and \(\sqrt{1+z^2}\); converting that geometric mean to order \(1\) multiplies by \(\sqrt{\Gamma(1/2)\Gamma(3/2)}/\Gamma(1)=\sqrt{\pi/2}\). Thus \(|G|/N\le C(1+cz)\) with \(C=\sqrt{\pi/2}<1.254,\ c=1/\sqrt{14}<0.268\). Expansion gives \((1+cz)^4-(1+z^2)=4cz(1-cz)^2+c^4z^4\). Also \((uK_1(u))'=-uK_0(u)\), and \(uK_0(u)\le\sqrt{\pi u/2}e^{-u}\le\sqrt{\pi/(4e)}=:h<0.538\). Hence \(1-Y/N\le h m r\). [Ordinary Bessel integrals](https://dlmf.nist.gov/10.9) · [Modified Bessel integrals](https://dlmf.nist.gov/10.32)

At \(m=k\), the measure bound \((rN)*\mu\le a\sqrt p\) yields \(b\le h\kappa\sqrt p\). Using \(m^2Y_m*(rN)\le rN\) (a positive superharmonic kernel) gives \(q\le C(b+c\kappa\sqrt p)\). The trace inverse denominator exceeds \(0.10419\) for \(\kappa\le.35\), even with the rounded constants. On \(p\le(\kappa/3)^2\) the numerator is bounded by \(p+[(2C-1)h+2Cc]\kappa\sqrt p<0.07419\). These numbers have comfortable strict margin.

**What worked.** The dimension-four Hankel, modified Bessel, and Newton constants recover the same short-distance singularity. Interpolation is applied to the Hankel functions before Newton normalization, producing the required factor \(\sqrt{\pi/2}\). **Where it stops.** The exact three-dimensional identity \(|G|=N\) does not hold in dimension four. Omitting the \(cz\) contribution would invalidate the long-distance estimate.

## 3. Higher-dimensional kernel and volume checks

For \(0\le j\le n-2\), \(N_j=r^j N\) is superharmonic in the distributional sense (constant at the upper endpoint, Newtonian at the lower). The normalized equilibrium measure and concavity of powers give \(N_j*\mu\le a^j p^{1-j/(n-2)}\). The positive Yukawa heat representation gives \(m^2Y_m*N_j\le N_j\). For \(n\ge5\) the positive convolution \(N*N=N_2/[2(n-4)]\) has the correct coefficient by radial differentiation; the convolution is finite off zero by its decay at infinity. These supply precisely the dimension-five denominator \(1-13\kappa^2/4\) and the higher-dimensional bound on \(H\) used in the source.

The half-integer Hankel polynomial in odd dimension \(n=2l+3\) has normalized absolute coefficients \(2^jl!(2l-j)!/[(2l)!j!(l-j)!]\le1/j!\). For intermediate even dimension, both adjacent odd polynomials are bounded by the same degree-\(\lfloor(n-2)/2\rfloor\) majorant. The log-convex interpolation factor decreases with positive integer \(\nu=(n-2)/2\), since concavity of \(\psi=(\log\Gamma)'\) gives \([\psi(\nu-1/2)+\psi(\nu+1/2)]/2\le\psi(\nu)\). So \(1.254\) works throughout. For \(n\ge6\) the rounded worst-case denominator and numerator are respectively greater than \(0.033\) and less than \(0.009\).

Finally the first Dirichlet ball wavenumber \(j_{n/2-1,1}\) is at least \(\pi\), by the radial one-dimensional transformation and nonnegative potential. The associated \(Q_n=2^{1/n}j_{n/2-1,1}>3\). The Newton level-set energy bound \(\operatorname{cap}(\{p\ge t\})\le\operatorname{cap}(K)/t\) and the isocapacitary inequality put every possible discrepancy below twice the first-eigenvalue ball volume after increasing \(t\) slightly past \((\kappa/Q_n)^{n-2}\). The harmonic exterior sublevel has no bounded component by the minimum principle. Every competing wall lies outside this connected sublevel by first contact and the nonvanishing total field there. This verifies the dependence on the true obstacle alone.

**What worked.** Extra powers of distance in the outgoing envelope are all within the superharmonic Riesz range, even in dimension six where the numerical margin is smallest in this higher-dimensional estimate. **Where it stops.** This is a sufficient capacity condition for the sound-soft class. It supplies no uniform Neumann comparison and does not include dimension two.
