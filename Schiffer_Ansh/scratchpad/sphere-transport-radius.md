# A center-independent intensity measurement determines a soft sphere's radius

Fix one wave number \(k>0\) and incident direction \(d\) in three dimensions. Suppose the physical scatterer is a sound-soft sphere of unknown radius \(a\) and unknown center. Its transport cross section
\[
 \sigma_{\mathrm{tr}}=\int_{S^2}(1-d\cdot\omega)|F(\omega,d)|^2\,d\omega
\]
determines \(a\). Only intensity is required. This statement applies to the class of spheres of known soft type. In contrast to a linear coherent weighted receiver, the measurement is invariant under every translation.

## Partial waves and a positive series

Write \(z=ka\), \(h_n=j_n+iy_n\) and \(T_n=j_n(z)/h_n(z)\). Sphere translation multiplies \(F\) by a phase of unit modulus. At the center as phase origin, \(F=(i/k)\sum_{n\ge0}(2n+1)T_n P_n(d\cdot\omega)\). The Legendre three-term recurrence and orthogonality give
\[
 \frac{k^2\sigma_{\rm tr}}{4\pi}
 =\sum_{n\ge0}(n+1)|T_n-T_{n+1}|^2.
\]
The smooth far field has a rapidly decreasing angular expansion at each fixed \(z\), justifying the products and integration. The spherical Hankel derivative recurrence \(h_{n+1}=n h_n/z-h_n'\) and Wronskian \(\Im(\bar h_n h_n')=z^{-2}\) now give
\[
 |T_n-T_{n+1}|^2=\frac{1}{H_n(z)H_{n+1}(z)},\qquad H_n(z)=z^2|h_n(z)|^2.
\]
In fact \(T_n=(1+\bar h_n/h_n)/2\); subtract and apply the Wronskian. The standard finite half-integer expansion of the spherical Hankel function gives \(H_n=\sum_{j=0}^n C_{n,j}z^{-2j}\). The coefficients obey
\[
 C_{n,0}=1,\qquad
 C_{n,j+1}=\frac{(2j+1)(n-j)(n+j+1)}{2(j+1)}C_{n,j}\quad(0\le j<n).
\]
This recurrence follows directly on substitution into \(H_n'''+4(1-n(n+1)z^{-2})H_n'+4n(n+1)z^{-3}H_n=0\), the squared-modulus equation of \(u=zh_n\). In particular \(H_0=1\); all other \(H_n\) are strictly decreasing and positive. [Spherical Hankel explicit formulas](https://dlmf.nist.gov/10.49)

Every summand of \(k^2\sigma_{\rm tr}/(4\pi)\) is strictly increasing. The series is locally uniformly convergent by domination by the convergent series at a larger radius. It is continuous, tends to zero at zero by dominated convergence, and is unbounded at infinity because the first \(N\) summands tend to \(1,2,\ldots,N\). Hence this one scalar is globally invertible. In particular, for \(0<x<y\) the normalized measurement gap is at least
\[
 \frac{y^2}{1+y^2}-\frac{x^2}{1+x^2},
\]
from just the monopole–dipole term, where \(x,y\) are the two scaled radii.

## A failure control for hard spheres

For a hard sphere replace \(T_n\) by \(j_n'/h_n'\). Differentiating the degree recurrence and using the radial equation gives
\[
 h_{n+1}'=(1-n(n+2)/z^2)h_n+(n+2)h_n'/z.
\]
It follows that \(|T_n^H-T_{n+1}^H|=|1-n(n+2)/z^2|/(z^2|h_n'h_{n+1}'|)\). For every \(n\ge1\) the term vanishes at the positive radius \(z=\sqrt{n(n+2)}\) and is nonzero at smaller radii. Thus the summand-wise monotonicity proof is specific to the soft type. This calculation leaves monotonicity of the sum for hard spheres undecided. The companion coherent receiver in `sphere-one-positive-receiver.md` distinguishes both labels for a known center.
