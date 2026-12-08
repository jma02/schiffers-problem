# How much area a one-wave discrepancy must leave outside a disk

Fix a planar wavenumber \(k>0\) and one traveling plane. Let \(K,D\) be compact regular-closed sound-soft solids with connected exteriors and identical complex far fields. Write \(v(K)=|\operatorname{conv}K\setminus K|\). If \(D\not\subset K\) and \(D\) fits in a closed disk of radius \(a/k\), where \(0<a<j_{1,1}\), then
\[
 k^2v(K)\ \ge\
 \left(\frac{2}{\pi j_{0,1}^2}+
       \frac{1}{2\pi a}\sum_{1\le m<a}
               \left(-\frac{J_m'(a)}{J_m(a)}\right)_+\right)^{-1}.       \tag{1}
\]
Only the native obstacle \(K\) pays the deficit. Its size and the locations of both obstacles are unrestricted. A rival strictly contained in \(K\) requires a separate test. The bound also holds with \(v(K)\) replaced by the smaller area of its hull deficit outside the particular rival disk. The proof uses the variational Dirichlet condition and does not require differentiability of the physical walls. [Rough-chamber reduction and the qualitative gap beyond \(j_{1,1}\)](334-dipole-gap.md)

| Scaled rival disk radius \(a\) | Necessary \(k^2 v(K)\), strictly greater than |
|---:|---:|
| 2.30 | 7.515 |
| 3.00 | 5.936 |
| 3.50 | 3.827 |
| 3.70 | 2.180 |
| 3.80 | 0.686 |
| 3.83 | 0.040 |

Run the [rational checker](334-disk-area.py) with Python 3. It encloses the Bessel values by consecutive partial sums and uses \(J'_m=mJ_m/a-J_{m+1}\). Positivity through \(3.83\) follows first for \(J_3\) by the first two terms, then for \(J_2,J_1\) by their positive endpoint values and \((x^{-m}J_m)'=-x^{-m}J_{m+1}\). The same argument and the positive tested value of \(J_0(2.4048)\) give \(j_{0,1}>2.4048\). Every displayed area has been rounded down.

## The spectral estimate

Scale to \(k=1\). Let \(B=B_a\), and let \(E\subset\mathbb R^2\setminus\overline B\) have finite area \(\delta\). Suppose \(S\) is a real \(p\)-dimensional space, \(p\ge2\), of compactly supported \(H^1(\mathbb R^2)\) functions vanishing almost everywhere outside \(B\cup E\), with
\(\int |\nabla u|^2\le\int u^2\) for every \(u\in S\). The chamber of the native field supplied by a protruding rival lies in \(B\cup\operatorname{conv}K\) and misses \(K\). Its ground state and its two independent real pressure quadratures supply \(p=3\) by zero extension, taking \(E=C\setminus\overline B\) for that chamber \(C\). Thus \(\delta\le|(\operatorname{conv}K\setminus K)\setminus\overline B|\).

Impose the one real constraint \(\int_Bu=0\) and choose \(P=p-1\) independent vectors satisfying it. For the radial Fourier mode the first positive radial Neumann eigenvalue is \(j_{1,1}^2/a^2>1\), so this mode contributes nonnegative energy minus mass on \(B\). For order \(m\ge1\) the first disk Dirichlet eigenvalue in that angular sector is \(j_{m,1}^2/a^2>1\). Hence at fixed boundary trace the energy minus mass is minimized by the regular Helmholtz solution with radial factor \(J_m(r)/J_m(a)\): subtract the solution and integrate the cross term by parts. Its boundary form is \(J'_m(a)/J_m(a)\) times the squared boundary trace norm. Orders \(m\ge a\) already have nonnegative form because \(m^2/r^2\ge1\) in the disk.

Write \(b_m=(-J_m'(a)/J_m(a))_+\) for \(1\le m<a\), and take the two real circle modes \(Y_{m,s}\), \(s=1,2\), orthonormal in arclength on \(\partial B\). The preceding estimates yield
\[
 \int_B(|\nabla u|^2-u^2)\ \ge\
    -\sum_{m,s} b_m\left|\int_{\partial B}uY_{m,s}\,ds\right|^2.
\]
The corresponding exterior inequality is
\[
      \int_{\mathbb R^2\setminus B}u^2
           \le\alpha\delta\int_{\mathbb R^2\setminus B}|\nabla u|^2,
          \qquad \alpha=\frac{2}{\pi j_{0,1}^2}.
\]
Indeed the relative isoperimetric inequality outside a convex body bounds the free perimeter of every superlevel set below by that of a half disk of the same area. Coarea and Cauchy–Schwarz therefore decrease Dirichlet energy when rearranging \(|u|\) on the half plane into concentric half disks, preserving its mass. Even reflection gives a disk of area at most \(2\delta\) with Dirichlet boundary on its circular part before reflection. Equivalently first rearrange a smooth truncation, then use Sobolev coarea or lower semicontinuity. This estimate allows an arbitrary trace on the test circle. [Choe, Ghomi and Ritoré, relative isoperimetry outside a convex body](https://ghomi.math.gatech.edu/Papers/CGRrelative.pdf)

The exterior gradient norm is definite on the \(P\)-dimensional space. A null vector would vanish on the connected exterior by compact support, and have zero trace on the circle. The radial zero-mean Neumann gap and the Dirichlet gaps of every nonradial order then give energy strictly above mass unless the vector is zero. Choose a basis \(u_i\) orthonormal in exterior gradient. For almost every radial ray the Sobolev restriction is absolutely continuous on bounded radial intervals and vanishes beyond the compact support. Therefore
\[
 \int_{\partial B}u_iY_{m,s}\,ds
      =\int_E \nabla u_i\cdot\left[-\frac ar Y_{m,s}(a n)e_r\right]\,dx ,
 \qquad n=x/r.
\]
The gradient of a Sobolev function vanishes almost everywhere on its zero set. Hence one can restrict the integral to \(E\), even for irregular supports. Bessel's inequality on the basis of exterior gradients and \(\sum_sY_{m,s}(a n)^2=1/(\pi a)\) now give
\[
 P(1-\alpha\delta)
 \le\frac{\sum_m b_m}{\pi a}\int_E(a/r)^2\,dx
 \le\frac{\delta\sum_m b_m}{\pi a}.                                   \tag{2}
\]
Taking \(P=2\) proves (1). A stronger area-only form replaces the integral upper bound \(\delta\) by \(\pi a^2\log(1+\delta/(\pi a^2))\), attained by the exterior annulus adjacent to the circle.

For a finite-list witness with \(h\) disjoint chambers, apply (2) with \(P=2\) separately and sum. If a measured exterior mask \(T\) contains their outside portions up to null sets, then
\[
     h\le \alpha |T|+\frac{\sum_m b_m}{2\pi a}\int_T(a/r)^2\,dx .
\]
The dimensions in this formula are scaled by \(k\). When the disk contains the true solid, one may take the exterior nonzero components of the measured total which cannot reach infinity while staying outside the disk. Every candidate shares the unbounded nonzero chamber, and the remaining exterior analytic zeros have area zero. Thus this last estimate also applies when the finite-list witness differs from the true obstacle. [Measured exterior mask](314-exterior-phase-volume.md)
