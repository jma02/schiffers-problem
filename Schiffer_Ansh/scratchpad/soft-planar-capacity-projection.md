# A planar one-wave certificate from logarithmic capacity and a diameter projection

Let \(D\) be a bounded planar \(C^2\) sound-soft obstacle with connected exterior. Normalize logarithmic capacity by \(\operatorname{cap}_{\log}(\bar B_r)=r\). If
\[
                   k\operatorname{cap}_{\log}(\bar D)\le 1/128 ,
\]
one prescribed incident plane wave at \(k>0\) identifies \(D\) against all admissible planar soft obstacles. The condition involves the true obstacle alone. Both obstacles can have arbitrarily many components and neither requires a diameter bound.

## 1. Uniform Yukawa row for the true boundary

Rescale to \(k=1\), write \(K=k\bar D\) and \(a=\operatorname{cap}_{\log}(K)\). For \(s>0\), let \(Y_s(r)=K_0(sr)/(2\pi)\) and let \(\mu\) be the positive Bessel equilibrium measure for \(-\Delta+s^2\), including the interior density \(s^2\). Thus \(p=Y_s*\mu\) equals one on \(K\); write \(M=\mu(K)\). The derivative identity \((uK_1)'=-uK_0\), the small-argument expansions and \(K_0'=-K_1\) imply
\[
 2\pi Y_s(r)\ge-\log r+\log(2/s)-\gamma_E .
\]
The minimum probability energy of \(Y_s\) on \(K\) is \(1/M\). The minimum of the logarithmic energy is \(-\log a\). Consequently \(M\le2\pi/[\log(2/(sa))-\gamma_E]\) when the denominator is positive. [Logarithmic capacity comparison, §4](capacity-all-dimensions.md)

Let \(G(r)=iH^{(1)}_0(r)/4\) be the outgoing kernel. Nicholson's positive integral comparing orders zero and one half gives \(|G(r)|\le c\,r^{-1/2}\), \(c=\sqrt{2/\pi}/4\). A convolution of two positive radially decreasing kernels is largest at the origin, by layer cake and disk overlap. Thus
\[
 (1+s^2)\sup_x (|G|*Y_s)(x)
 \le (1+s^2)c\int_0^\infty r^{1/2}K_0(sr)\,dr
 =B_s,\qquad
 B_s=\frac{(1+s^2)\Gamma(3/4)^2}{4\sqrt\pi\,s^{3/2}} .
\]
The integral follows immediately from the positive heat formula \(K_0(z)=\tfrac12\int_0^\infty e^{-u-z^2/(4u)}du/u\), giving the two identical gamma factors after integration in \(r,u\). [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Modified Bessel integrals](https://dlmf.nist.gov/10.32)

For continuous true boundary data \(f\) its homogeneous Yukawa lift in the interior and exterior satisfies \(|V[f]|\le p\|f\|_\infty\). On the exterior this is scalar comparison at every phase, on the interior \(p=1\) is a supersolution. The outgoing transfer is \(W[f]=V[f]+(1+s^2)G*V[f]\). Its difference from \(V[f]\) has trace norm at most \(B_s M\|f\|_\infty\). If \(B_sM<1\), invert the continuous trace equation with boundary data minus the incident wave. This gives the physical scattered field \(w\) and the positive pointwise estimate
\[
        (1-B_s M)|w(x)|\le p(x)+(1+s^2)(|G|*Y_s*\mu)(x).
        \tag{1}
\]
Volume-potential convergence and radiation uniqueness are justified as in the [planar Yukawa lift](planar-intrinsic-yukawa-capacity.md).

## 2. Average both kernels along an exposed boundary projection

For a putative rival let \(G_\infty\) be its unbounded common exterior with the true obstacle and \(H=\mathbb R^2\setminus G_\infty\). At every point of \(\partial H\), the true scattered field has \(|w|=1\) from the exterior, by Rellich and the soft trace. If the obstacles differ, a bounded connected discrepancy in \(H\) supports two independent real Dirichlet eigenfunctions at eigenvalue one. A sign-changing eigenfunction and Faber–Krahn give area at least \(2\pi j_{0,1}^2\), including if the discrepancy boundary is nonsmooth. Its containing compact connected component \(C\) of \(H\) therefore has diameter \(L\ge L_0=2\sqrt2\,j_{0,1}\), by the planar isodiametric inequality. [Discrepancy eigenspace and its two nodal sets](finitely-many.md)

Fix a diameter direction \(e\) of \(C\). Orthogonal projection onto its axis covers an interval \(J\) of length \(L\). For each \(t\in J\) choose the point \(x(t)\in C\) of greatest perpendicular height on the fiber. This height is upper semicontinuous by compactness, hence measurable. Each \(x(t)\) belongs to \(\partial H\): an interior ball in \(H\) centered there would belong to the same component and would contain a higher point. For every source \(y\), \(|x(t)-y|\ge|t-e\cdot y|\). Hence
\[
 \frac1L\int_J Y_s(|x(t)-y|)\,dt\ \le\frac{1}{2sL},\qquad
 \frac1L\int_J |G(|x(t)-y|)|\,dt \ \le\frac1{\sqrt{\pi L}} .
\]
The first bound integrates the kernel on the full line: \(\int_{\mathbb R}Y_s(|t|)\,dt=1/(2s)\), by the elementary one-dimensional Yukawa resolvent after integrating the other spatial coordinate, or by integrating the heat formula. The second integrates \(c|t-e\cdot y|^{-1/2}\) over a length-\(L\) interval centered at its possible singularity. Both estimates are uniform in \(y\). In the middle volume variable of the last convolution of (1) the same second estimate applies; the remaining mass of \(Y_s\) is \(1/s^2\).

Integrate (1) along this boundary selector where \(|w|=1\) and apply Tonelli to the positive majorants. A discrepancy requires
\[
                 1\le M\left(B_s+\frac1{2s L_0}+
                           \frac{1+s^{-2}}{\sqrt{\pi L_0}}\right).
                 \tag{2}
\]
If the right side is less than one, the needed trace inversion already holds, so the argument is not circular. Thus every \(s>0\) gives the explicit dimensionless sufficient condition
\[
       a< \frac{2}{s}
           \exp\!\left(-\gamma_E-2\pi\left[B_s+\frac1{2s L_0}
                         +\frac{1+s^{-2}}{\sqrt{\pi L_0}}\right]\right).
       \tag{3}
\]
Taking \(s=9/5\) verifies the closed threshold \(a\le1/128\) by [exact rational arithmetic](soft_planar_log_radius_check.py). The script bounds \(\Gamma(3/4)\) via a Taylor polynomial of even degree under its positive integral and a one-sided exponential tail, proves \(j_{0,1}>2.4\) with alternating Bessel series, and brackets the final exponential using rational numbers.

**What worked.** A diameter projection of a filled discrepancy supplies boundary points over an entire interval, even when the common exterior has trapped cavities or many disconnected solids. Integrating the positive kernel over this interval uses its one-dimensional decay and avoids requiring any Yukawa sublevel component to be accessible. **What remains.** The planar numerical cutoff is smaller than the uniform Newtonian cutoff above two dimensions. The absolute outgoing kernel bound still discards phase information in the boundary inverse.
