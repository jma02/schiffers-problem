# A fixed analytic asymmetric obstacle near the disk at kR = 8

Take the unit reference disk. Write \(N=32,\ a_0=1/32,\ \varepsilon=10^{-24}\), and let \(D\) be the closed radial solid with boundary
\[
 \rho(\theta)=1-(1-a_0)
 \frac{\varepsilon(1+\cos N\theta)}
 {2\{\varepsilon+(1-\cos N\theta)(2+\cos\theta+\tfrac13\sin 2\theta)\}}.
\]
For **every** filled \(C^2\) planar Jordan obstacle \(W\) satisfying \(d_H(W,D)\le10^{-18}\), every \(7.99\le k\le8.01\), and every single incident direction \(d\), the far field determines \(W\) against all admissible sound-soft rivals. The comparison obstacle can have several components and can be anywhere. Scaling all lengths by \(R\) gives the result at \(7.99\le kR\le8.01\).

The reference \(D\) is star-shaped, has a real-analytic rationally parametrized boundary and has no reflection or rotation symmetry. Its circumradius is one and it occupies more than \(1-2\times10^{-12}\) of the disk's area. The stated neighborhood includes wholly analytic unknown walls. The estimate relies on the depth and spacing of 32 narrow indentations. Filled Hausdorff distance is measured on material, so tall narrow indentations can have a small distance from the filled disk.

## An interior estimate from radial cuts

Suppose \(W\subset\overline B_L\), and for each ray \(\theta=2\pi j/N\) the material misses every point of radius at least \(a\), with \(2a<L\). Set \(E=\int|\nabla v|^2\) for \(v\in H^1_0(W^\circ)\), extended by zero. At every \(r>a\) apply the one-dimensional Dirichlet inequality on the \(N\) angular intervals of length \(2\pi/N\). Starting with smooth compactly supported tests and then taking limits gives
\[
 M_{\rm out}:=\int_{r>a}|v|^2\le 4L^2 E/N^2 .
\]
Let \(\eta\) equal one on \(B_a\), decrease linearly in radius on \(a<r<2a\), and vanish beyond \(2a\). By the first disk eigenvalue, with \(j=j_{0,1}>2\),
\[
 \int_{r\le a}|v|^2\le\frac{4a^2}{j^2}\int|\nabla(\eta v)|^2
 \le\frac{8a^2}{j^2}E+\frac8{j^2}M_{\rm out}.
\]
In particular
\[
                    \|v\|_2^2\le(2a^2+12L^2/N^2)E .                 \tag{1}
\]
This estimate only tests the absent rays, with no radius-parametrization or curvature hypothesis on \(W\). More generally an angular gap bound \(\Delta\) between successive zero points on almost every circle above \(a\) replaces \(4/N^2\) in the first step by \((\Delta/\pi)^2\).

## Both exclusions for the prescribed wave

Let \(h=10^{-18}\). If \(|\theta-2\pi j/N|\le10^{-16}\), then \(z=1-\cos N\theta\le (N10^{-16})^2/2\). With \(g=2+\cos\theta+\sin(2\theta)/3\) we have \(2/3\le g\le10/3\), and the missing radial fraction is \(F=(1-z/2)/(1+zg/\varepsilon)\). Thus
\[
             \rho=a_0+(1-a_0)(1-F)\le a_0+z(1/2+10/(3\varepsilon))<0.032 .
\]
The \(h\)-ball about a point on the central ray of radius at least \(0.04\) misses \(D\). Points in that ball have radius greater than \(0.039\) and angular difference less than \(2h/0.039<10^{-16}\), by the chord estimate. Therefore every allowed \(W\) misses those rays for \(r\ge0.04\) and is contained in \(\overline B_{1+h}\). Formula (1), with \(a=0.04,\ L=1+h\), gives \(\lambda_1(W^\circ)>8.01^2\).

We next bound its distance from the filled disk. For every angle choose one within \(10^{-7}\) whose angular distance to the nearest notch center is at least \(10^{-7}\). On that ray \(1-\cos N\theta\ge 2(N10^{-7})^2/\pi^2\), by the chord inequality for angular distance at most \(\pi/N\). The radial deficit there is less than \(10^{-11}\). Each point in the disk can first be rotated to that ray and then moved inward by at most that deficit. Hence \(d_H(D,\overline B_1)<1.1\times10^{-7}\), and \(d_H(W,\overline B_1)<2.5\times10^{-7}\). The exterior portion of the [disk barrier proof](marked-disk-eight-band.md) now puts every actual rival inside \(W\), without any assumption on the analyticity of \(W\).

If a contained rival \(K\) misses a nonempty open part of \(W\), the physical field of \(K\) on a component of \(W^\circ\setminus K\) vanishes on that component's entire boundary. On a true-wall portion this follows from the exterior agreement and on a rival-wall portion from its own boundary condition. A nonzero real quadrature gives a Dirichlet test with Rayleigh quotient \(k^2\) in \(W^\circ\); cutoff on its positive and negative levels justifies zero extension even at contact points. Unique continuation and the incident plane prevent the field from vanishing throughout the component. This contradicts (1). Regular closedness then gives \(K=W\).

## Area, symmetry and the band extension

**An adjusted profile has a larger numerical neighborhood.** Keep all 32 directions and the same \(a_0,g\), put \(z=1-\cos N\theta\), and replace \(F\) in \(\rho=1-(1-a_0)F\) by
\[
              F_{\rm steep}=\frac{1-z/2}{1+(zg/10^{-12})^{12}}.
\]
Every filled \(C^2\) Jordan truth within **\(6\times10^{-10}\)** in filled Hausdorff distance of this analytic asymmetric solid is unique against all rivals on the same band. The reference occupies more than \(1-2.1\times10^{-6}\) of the disk area. To verify the larger tolerance, within angle \(1.7\times10^{-8}\) of a cut center one has \(z\le(32\cdot1.7\times10^{-8})^2/2\) and
\(\rho\le a_0+z/2+(10z/(3\cdot10^{-12}))^{12}<0.032\).
Every point within \(6\times10^{-10}\) of a cut ray point of radius at least \(0.04\) lies in that angular window. Its angular deviation is at most \(\arcsin(6\times10^{-10}/0.04)\), and \(\arcsin t<1.1t\) for \(0<t<0.01\). Its radius exceeds \(0.039\). Thus the ray exclusion used in (1) holds. Outside the angular windows of half-width \(2\times10^{-7}\), the chord bound gives \(zg/10^{-12}>5.5\), whence \(F_{\rm steep}<2\times10^{-9}\). By displacement onto such a ray the filled distance to the disk is at most \(2.02\times10^{-7}\) before adding the neighborhood radius. The windows occupy at most \(32(2\times10^{-7})/\pi\) of all angles. The lost area fraction is at most this fraction plus \(4\times10^{-9}\). With \(L=1+6\times10^{-10}\), (1) still gives the necessary strict interior gap. Both sets of rational margins are in the [geometry checker](thirty_two_notches_check.py).

For the first profile, the missing fraction of area is the angular average of \(1-\rho^2\), which is at most twice the average of \(F\). Since \(F\le\varepsilon/[\varepsilon+(2/3)(1-\cos N\theta)]\), the tangent half-angle integral bounds that average by \(\sqrt{\varepsilon/(\varepsilon+4/3)}\). This proves the stated area bound. The points at \(\cos N\theta=-1\) give the vertices of a regular \(N\)-gon on the unit circle. Its unique smallest enclosing circle is the unit circle, so every symmetry of \(D\) fixes the origin and permutes these exact maximal points. It therefore preserves \(\cos N\theta\). Away from the extrema the radius formula recovers \(g(\theta)\), which would also have to be invariant. The first Fourier harmonic \(\cos\theta\) permits only the identity or reflection in the horizontal axis. The \(\sin2\theta\) term excludes that reflection. The parametrization is rational in \(e^{i\theta}\) with no pole on the unit circle.

For any prescribed compact positive frequency band, keep this same formula, choose an integer \(N\ge3\) with \(N^2>14 k_{\max}^2\), and set \(a_0=1/N\). The original material has no points along the notch rays beyond \(a_0\); inequality (1) holds by using \(a\downarrow a_0\). Its first interior eigenfrequency therefore lies strictly above the band. As \(\varepsilon\downarrow0\) at this **fixed** \(N\), the materials converge in filled Hausdorff distance and in area to the disk. For Hausdorff convergence fix an arbitrarily short angular displacement from the finite set of notch rays, and observe uniform convergence of the radii to one outside those angular windows. The [exterior containment theorem](../scratchpad/planar-hausdorff-nonzero.md), uniformly over the compact band and incident circle by a convergent subsequence argument, now proves full one-wave uniqueness for every sufficiently small positive \(\varepsilon\). Each resulting reference has a filled-Hausdorff-open neighborhood of connected Jordan truths with the same property: the strict spectral gap persists since every nearby solid is contained in a small outer parallel set of the fixed smooth reference and its Dirichlet levels converge from below.

Earlier constructions already give [dense open families in filled Hausdorff distance plus volume](../scratchpad/soft-band-uniqueness-hausdorff-volume.md) and [analytic connected examples from small-scale cells](../scratchpad/soft-connected-polynomial-sieve-profiles.md). The distinctions here are a single rational radial formula of bounded degree for a prescribed band, fixed notch count as the removed area tends to zero, and a fully numerical neighborhood at frequency eight.

**What worked.** The exterior field sees a solid close to the filled disk. An interior Dirichlet mode must vanish on the radial indentations even when their total removed area is extremely small. These two estimates apply to the same physical obstacle.

**Limit.** The boundary itself is far from circular in boundary Hausdorff distance. The result supplies no interior estimate for a general analytic obstacle without the indicated cuts or another interior spectral bound. The numerical calculations use exact far-field equality and give no noise tolerance.
