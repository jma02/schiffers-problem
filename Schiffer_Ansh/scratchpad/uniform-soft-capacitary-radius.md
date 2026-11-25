# A uniform one-wave capacitary-radius bound in all Newtonian dimensions

Let \(n\ge3\), \(k>0\), and let \(D\) be any bounded sound-soft \(C^2\) obstacle with connected exterior. Normalize Newton capacity by \(\operatorname{cap}(B_a)=b_n a^{n-2}\), \(b_n=(n-2)|S^{n-1}|\). Write \(a=(\operatorname{cap}(\bar D)/b_n)^{1/(n-2)}\) and \(\kappa=ka\). If \(\kappa\le7/20\), one prescribed traveling plane wave identifies \(D\) among all bounded admissible sound-soft competitors. In every dimension \(n\ge4\) these estimates in fact give \(\kappa\le0.365\). Diameter, component count and orientation are unrestricted. The planar logarithmic capacity has a different kernel and is outside these numerical statements.

## 1. Confinement from a screened boundary solve

Let \(N(r)=r^{2-n}/b_n\), \(Y_m=(-\Delta+m^2)^{-1}(x,0)\), \(G_k=(-\Delta-k^2-i0)^{-1}(x,0)\), and let \(\mu\) be the true equilibrium measure with \(p=N*\mu\), equal to one on \(K=\bar D\) and bounded by one everywhere. Set \(b=(N-Y_m)*\mu\), \(H=\sup b\), \(A=1+k^2/m^2\). Define the positive convolution \(q=m^2|G_k|*Y_m*\mu\). For continuous complex trace \(f\), let \(V[f]\) be the continuous lift solving the homogeneous Yukawa equation on each side and decaying at infinity. Scalar comparison at every rotated real phase gives \(|V[f]|\le(p-b)\|f\|_\infty/(1-H)\). Its outgoing transfer is \(W[f]=V[f]+(m^2+k^2)G_k*V[f]\), with the compact interface charge \((-\Delta+m^2)V[f]\). This follows from the resolvent identity, continuity by approximation and exterior radiation uniqueness. The correction has modulus at most \(A q\|f\|_\infty/(1-H)\). Hence if \(D_0=1-H-A\sup_{\partial D}q>0\), Neumann inversion on continuous traces yields the unique physical radiating solution \(w_g\) of any boundary datum \(g\), and
\[
 |w_g(x)|\le \|g\|_\infty\frac{p(x)-b(x)+Aq(x)}{D_0}. \tag{1}
\]
The convolution defining the transferred wave is absolutely convergent, because the Yukawa equation gives exponential decay outside a fixed ball and both free kernels are locally integrable. These constructions are detailed for the exact three-dimensional kernels in the [Yukawa comparison](soft-yukawa-comparison.md).

For \(t>0\) the sublevel \(\{p<t\}\) is connected to infinity by the harmonic minimum principle. If the scattered wave has modulus strictly below one there, a first-contact path excludes all matching obstacles from this sublevel. The capacity of \(L_t=\{p\ge t\}\) is at most \(\operatorname{cap}(K)/t\), by testing the probability normalization with the equilibrium measure for \(L_t\), or by truncating \(p/t\) at one. Let \(Q_n=2^{1/n}j_{n/2-1,1}\), with \(j\) the first positive Bessel zero. If \(t>(\kappa/Q_n)^{n-2}\), the isocapacitary inequality gives \(|L_t|<2|B_{j_{n/2-1,1}/k}|\). Distinct matching obstacles require a bounded discrepancy where two independent real phases of the total field solve the zero-Dirichlet eigenproblem at \(k^2\). A sign-changing eigenfunction and Faber–Krahn on its two sign sets require the opposite volume bound. The full geometry and the weak trace at touching surfaces are in the [capacity-volume enclosure](soft-capacity-volume-enclosure.md) and [discrepancy proof](finitely-many.md). It suffices to obtain a field bound with strict margin at the threshold by continuity. In \(n\ge3\), \(Q_n>3\): the radial first Dirichlet eigenvalue on the unit ball, after multiplying by \(r^{(n-1)/2}\), is bounded below by the one-dimensional Dirichlet eigenvalue \(\pi^2\) on \((0,1)\) since its potential is \((n-1)(n-3)/(4r^2)\ge0\).

## 2. In dimension three, remove an explicit incident-phase charge

Set \(m=k\). Here \(|G_k|=N\), \(q=b\) by \(m^2N*Y_m=N-Y_m\), and \(b\le p(1-e^{-\kappa/p})\) by the equilibrium-measure Jensen inequality. The latter also gives \(H\le1-e^{-\kappa}\). Thus \(D_0\ge3e^{-\kappa}-2\) and the numerator in (1) is at most \(p(2-e^{-\kappa/p})\).

For \(I(x)=e^{ikd\cdot x}\), use the explicit radiating comparison \(w_0=-G_k*(I\mu)\), with \(|w_0|\le p\). On the true wall, where \(p=1\), its relative residual \(Z=(I+w_0)/I\) satisfies
\[
 \frac{Z(x)}{\kappa}=\int h\frac{1-e^{iu}}u\frac{d\mu(y)}{\mu(K)},\qquad h=1-d\cdot\frac{x-y}{|x-y|}\in[0,2],\qquad u=k|x-y|h .
\]
Interpret the integrand continuously at \(u=0\). For all \(u\ge0\), the complex numbers \(h(1-e^{iu})/u\) are in the closed disk centered at \(-i\) with radius \(\sqrt3\). It suffices to test \(h=0,2\) by convexity. The squared bound at \(h=2\) is equivalent to \(F(u)=u^2+2u\sin u-4(1-\cos u)\ge0\). On \([0,\pi]\), its derivative is \(4\cos(u/2)[u\cos(u/2)-\sin(u/2)]\), which changes from positive to negative once, because \(\tan(u/2)/u\) strictly increases. The endpoint values are \(0\) and \(\pi^2-8>0\). The derivative is nonnegative on \([\pi,4]\); for \(u\ge4\), \(F(u)\ge u^2-2u-8\ge0\).

Use \(w_0/(1+i\kappa)\) as the outgoing approximation. Its trace residual is \(I(Z+i\kappa)/(1+i\kappa)\), with norm at most \(\sqrt3\kappa/\sqrt{1+\kappa^2}\). Applying (1) only to this remaining datum gives
\[
 |w(x)|\le \frac{p}{\sqrt{1+\kappa^2}}\left[1+\frac{\sqrt3\kappa(2-e^{-\kappa/p})}{3e^{-\kappa}-2}\right]. \tag{2}
\]
The right side increases with \(p\) wherever the denominator is positive. At \(p=\kappa/Q_3\) the bound increases with \(\kappa\), since each factor \(\kappa/\sqrt{1+\kappa^2}\) and \(\kappa/(3e^{-\kappa}-2)\) increases. At \(\kappa=7/20\), it is strictly below one. For example \(Q_3>3.95\), \(3e^{-7/20}-2>0.1138\), \(\sqrt3<1.733\), and \(\sqrt{1+(7/20)^2}>1.059\) give an upper bound below \(0.98\), even replacing \(2-e^{-Q_3}\) by \(2\). The sharp cutoff of this explicit one-parameter estimate lies between \(0.351\) and \(0.352\). The soft-wall trace of \(w_0\) is continuous, by single-layer potential continuity on a smooth compact surface or uniform integrability of its equilibrium density there.

**What worked.** The delay of a source at \(y\) relative to the incident plane phase is always nonnegative. Its residual therefore lies in a displaced complex disk. Recentring it before applying the inverse trace estimate reduces the error at every wall point, including for far separated components.

## 3. Positive kernel envelopes for higher dimensions

Write \(N_j(r)=r^j N(r)\) for \(0\le j\le n-2\). These kernels are superharmonic, so \(m^2Y_m*N_j\le N_j\) by the heat mean inequality and the positive heat integral for the Yukawa resolvent (including the constant endpoint and distributional Newton endpoint). Probability-measure Hölder for \(r^{-(n-2)}\) gives
\[
                 N_j*\mu\le a^j p^{1-j/(n-2)}. \tag{3}
\]
The \(j=0\) term of \(m^2|G|*Y_m*\mu\) can use the exact resolvent identity to yield \(b\). For \(n\ge5\),
\[
 b=m^2 N*Y_m*\mu\le m^2 N*N*\mu=
 \frac{m^2}{2(n-4)}N_2*\mu\le \frac{(ma)^2}{2(n-4)}p^{1-2/(n-2)}. \tag{4}
\]
The identity for \(N*N\) follows by solving its radial Poisson equation with decay at infinity, or by positive heat integration. No atom appears in the Laplacian of \(r^{4-n}\).

With \(z=kr\), \(\nu=(n-2)/2\), one has \(|G_k|/N=\pi z^\nu|H^{(1)}_\nu(z)|/(2^\nu\Gamma(\nu))\). In odd dimension \(n=2l+3\), this normalized Hankel function equals a constant unit phase times \(e^{iz}\) times a polynomial of degree \(l\). Its coefficient in absolute value at degree \(j\) equals \(2^j l!(2l-j)!/[(2l)!j!(l-j)!]\le1/j!\), since every factor \(2(l-h)/(2l-h)\le1\). In dimension three its modulus is exactly one; in dimension five it is \(\sqrt{1+z^2}\). [Finite spherical Hankel expansion](https://dlmf.nist.gov/10.49.E6)

For even dimension, Nicholson's integral makes \(|H^{(1)}_\nu(z)|\) log-convex in \(\nu\), by Hölder after writing the hyperbolic cosine as the average of two exponentials against the same positive measure. Interpolation between the two neighboring odd dimensions therefore costs a factor \(C_\nu=\sqrt{\Gamma(\nu-1/2)\Gamma(\nu+1/2)}/\Gamma(\nu)\le C_1=\sqrt{\pi/2}<1.254\). The inequality follows since the digamma function is concave, by its positive decreasing trigamma series. [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Trigamma series](https://dlmf.nist.gov/5.15.E1)

### Dimension four

The odd neighbors give \(|G_k|/N\le C_1(1+z^2)^{1/4}\le C_1(1+cz)\), \(c=1/\sqrt{14}<0.268\). The elementary bound follows from \((1+cz)^4-1-z^2=4cz(1-cz)^2+c^4z^4\). Also \(Y_m/N=uK_1(u)\), \(u=mr\), so \(1-Y_m/N=\int_0^u vK_0(v)\,dv\le h u\), \(h=\sqrt{\pi/(4e)}<0.538\). Indeed \(K_0(v)=\int_0^\infty e^{-v\cosh t}\,dt\le\sqrt{\pi/(2v)}e^{-v}\); maximize \(v^{1/2}e^{-v}\) at \(v=1/2\). [Modified Bessel integral](https://dlmf.nist.gov/10.32.E9) · [Derivative recurrence](https://dlmf.nist.gov/10.29)

Choose \(m=k\). By (3), \(b\le h\kappa\sqrt p\), \(q\le C_1(b+c\kappa\sqrt p)\). Thus \(D_0\ge1-h\kappa-2C_1(h+c)\kappa>0.103\) at every \(\kappa\le0.35\). The numerator of (1) is bounded by \(p+[(2C_1-1)h+2C_1c]\kappa\sqrt p\). At \(p\le(\kappa/3)^2\), this upper bound is below \(0.075\). Therefore (1) with \(\|g\|_\infty=1\) confines the rival to a sufficiently small capacitary level.

### Dimension five

Choose \(m=\sqrt2k\), so \(A=3/2\). The exact modulus gives \(|G|/N\le1+z^2/2\), \(q\le b+\kappa^2p^{1/3}/2\), and (4) gives \(b\le\kappa^2p^{1/3}\). Hence \(D_0\ge1-(13/4)\kappa^2>0.60\) at \(\kappa\le0.35\). The numerator of (1) is bounded by \(p+(5/4)\kappa^2p^{1/3}<0.020\) on \(p\le(\kappa/3)^3\).

### Every dimension six and higher

Set \(L=\lfloor(n-2)/2\rfloor\), \(C=1.254\), and again take \(m=\sqrt2 k\). The odd polynomial estimate and even order interpolation give the common pointwise envelope \(|G|/N\le C\sum_{j=0}^L z^j/j!\). Thus
\[
 q\le C\left(b+\sum_{j=1}^L\frac{\kappa^j}{j!}p^{1-j/(n-2)}\right),\qquad
 H\le\frac{\kappa^2}{n-4}\le0.06125.
\]
At the wall, (1) has denominator at least \(1-0.06125-1.5C(0.06125+e^{0.35}-1)>0.033\). Set \(t=(\kappa/3)^{n-2}\). By (4), for \(p\le t\), \(b\le9t/(n-4)\le4.5t\), and the sum of the other terms is at most \((e^3-1)t\). The numerator is therefore at most \([1+1.5C(4.5+e^3-1)]t<0.009\), since \(t\le(0.35/3)^4\). This proves the asserted uniform cutoff through all remaining dimensions.

**What worked.** The higher-dimensional free outgoing field can exceed the Newton kernel at long range. Each additional power of distance in its upper envelope is still a superharmonic Riesz kernel, and the equilibrium measure controls its moment without a diameter bound. **What remains.** The universal number is a sufficient bound. It gives no necessity claim or result for an unrestricted large-capacity true solid. The planar logarithmic analogue requires a separate estimate, since there is no decaying Newton equilibrium potential in dimension two.

## 4. A margin through every dimension above three

In fact the same estimates give \(\kappa\le0.365\) in every \(n\ge4\). In dimension four take \(p\le(\kappa/3.7)^2\), since \(Q_4\ge 2^{1/4}\pi>3.7\). With \(C_1<1.254\), \(h<0.538\), \(c<0.268\), the denominator in (1) exceeds \(0.0658\) and the numerator is below \(0.0632\). In dimension five the corresponding bounds are \(0.567\) and \(0.023\). For even \(n\ge6\), the first relevant order is two, so the decreasing gamma ratio costs at most \(C_2=\sqrt{3\pi/8}<1.086\). This smaller factor also bounds the cost of one in the odd dimensions. With this replacement the denominator for all \(n\ge6\) exceeds \(0.107\) and the numerator is below \(0.009\). Each comparison is monotone in \(\kappa\) over this range. Thus an independent sharpening of the three-dimensional phase-disk test up to any number \(\le0.365\) immediately furnishes the same cutoff in every Newtonian dimension.

The [three-dimensional phase-hull optimization and rational certificate](soft-equilibrium-phase-hull.md) give \(\kappa\le0.360611\). Combining that result with this section gives the same closed cutoff in every dimension \(n\ge3\). For the plane a separate [logarithmic-capacity projection estimate](soft-planar-capacity-projection.md) gives \(k\operatorname{cap}_{\log}(\bar D)\le1/128\).
