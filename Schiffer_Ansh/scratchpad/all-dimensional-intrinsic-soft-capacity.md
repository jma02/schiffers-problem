# Weighted Newtonian capacity of an arbitrary sound-soft obstacle in all dimensions \(n\ge3\)

Scale the given single plane wave to \(k=1\). Let \(N_n=c_n|x|^{2-n}\) be the Laplace fundamental solution, \(Y_n=(-\Delta+1)^{-1}\delta\) the positive Yukawa kernel, and \(G_n=(-\Delta-1-i0)^{-1}\delta\) the outgoing kernel. Use the actual admissible compact true solid's Newton equilibrium measure \(\mu\), with \(p=N_n*\mu=1\) on the solid. Define
\[
 b=(N_n-Y_n)*\mu,\quad \delta=2(|G_n|*Y_n)*\mu,\quad
 B=\|b\|_\infty,\quad D=\|\delta\|_\infty,\quad E=\sup_x(\delta(x)-b(x)).
\]
Here the symbols \(D,E\) in the formulas are scalar quantities. A sufficient explicit geometric condition for identification against every admissible sound-soft rival is
\[
                               3B+D+E<1 .
\]
A simpler sufficient condition is \(3B+2D<1\). All kernels in these tests are fixed functions of ambient dimension, independent of the true or competing obstacle. There is no independent prior enclosing ball, size, volume, capacity or number of components.

## Experiment 1. A proof which keeps both convolution kernels

The identity \(N_n*Y_n=N_n-Y_n\) is valid with \(k=m=1\) by taking Fourier symbols, or solving the two static equations with decay. In particular \(b\ge0\). Let \(V[f]\) be the interior/exterior Yukawa-harmonic extension of a continuous wall trace and let \(\sigma=(-\Delta+1)V[f]\). For the same comparison and compact-distribution arguments as in [the three-dimensional version](intrinsic-capacity-yukawa-independent-audit.md),
\[
 |V[f]|\le\|f\|_\infty\frac{p-b}{1-B},\qquad
 |2G_n*V[f]|\le\|f\|_\infty\frac{\delta}{1-B}.
\]
Here \(p-b=Y_n*\mu\ge1-B\) throughout the true compact solid. The trace equation on \(C(\partial K)\) for the radiating correction \(G_n*\sigma=V[f]+2G_n*V[f]\) is invertible when \(D<1-B\), with \(\|f\|_\infty\le(1-B)/(1-B-D)\). The total scattered modulus is then
\[
                    |w(x)|\le\frac{p(x)+\delta(x)-b(x)}{1-B-D}.
\]
The kernels and the measures are compactly generated and the potentials decay at infinity, so \(E\ge0\). Choose \(2B<t<1-B-D-E\), possible by the asserted hypothesis. The open sublevel \(p<t\) is connected by the harmonic minimum principle and has nonzero total field everywhere. First contact excludes any matching rival from it, and every discrepancy is contained in \(L=\{p\ge t\}\). On \(L\), \(Y_n*\mu\ge t-B\), whence
\[
            \|N_n*\mathbf1_L\|_\infty\le B/(t-B)<1 .
\]
The Schur estimate for the Newton kernel restricted to \(L\), followed by whole-space Dirichlet energy duality, excludes a unit-frequency Dirichlet eigenfield there. This proves the criterion.

**What worked.** Although \(|G_n|\) is larger than \(N_n\) at large distances in \(n\ge4\), the two distinct convolution quantities readily control the trace equation and the hidden volume. **Limit.** Replacing \(|G_n|\) by its absolute value discards all phase cancellation.

## Experiment 2. A single positive geometric kernel with explicit powers

Put
\[
 J_n(r)=
 \begin{cases}
     r^{-(n-1)/2}, & r\ge1,\\
     1, &r<1,\ n=3,\\
     1+\log(1/r), &r<1,\ n=4,\\
     r^{4-n}, &r<1,\ n\ge5 .
 \end{cases}
\]
Then \(N_n*Y_n\le C_nJ_n\) and \(|G_n|*Y_n\le C_nJ_n\) for a finite dimension-only constant. Near the origin each input kernel is bounded in modulus by \(C_n|x|^{2-n}\); this follows from the fixed-order small-argument Bessel asymptotic. For \(|x|=r\le1/4\), split the convolution integral at \(|y|=2r\) and \(|y|=2\). The inner part scales to \(O(r^{4-n})\) because the two isolated power singularities of order \(n-2\) are integrable on a bounded set. The middle part is \(O(\int_{2r}^2 s^{3-n}\,ds)\), and the outer tail is bounded by exponential Yukawa decay. These are the three displayed short-distance cases. On compact radial intervals separated from zero both convolutions are bounded by the same elementary local-integrability splitting.

At \(r\ge2\) split at \(|y|=r/2\). On \(|y|\le r/2\), use the pointwise bounds \(N_n(x-y)\lesssim r^{2-n}\) and \(|G_n(x-y)|\lesssim r^{-(n-1)/2}\) together with the unit \(L^1\) norm of \(Y_n\). Outside, \(Y_n(y)\) decays exponentially. Split further at \(|x-y|=1\) to integrate the origin singularity directly and bound the remaining kernel uniformly. The tail is exponentially small. Since \(r^{2-n}\le r^{-(n-1)/2}\) for \(n\ge3,\ r\ge1\), the asserted uniform comparison follows. [Fixed-order Hankel asymptotic](https://dlmf.nist.gov/10.17) · [Modified Bessel limiting forms](https://dlmf.nist.gov/10.30)

Consequently there is \(\epsilon_n>0\) depending only on dimension such that in the original physical coordinates
\[
      \sup_x k^{\,n-2}\int J_n(k|x-y|)\,d\mu_K(y)<\epsilon_n
\]
implies unique recovery from any one traveling plane wave of frequency \(k\), against all admissible sound-soft rivals. This follows from (isotropic) Newtonian capacity scaling and Experiment 1. When \(n=3\), the [sharper explicit rational original-kernel threshold](intrinsic-capacity-yukawa-independent-audit.md) is available; the genuinely planar analogue uses [a Yukawa equilibrium measure and a planar continuum argument](planar-intrinsic-yukawa-capacity.md).

**What worked.** The local singularity gains two powers relative to the Newton kernel, with the borderline logarithm in dimension four, whereas the long-distance bound pays only the outgoing spherical decay. **Limit.** The simple-power version leaves \(\epsilon_n\) qualitative. Experiment 1 supplies a numerical test using the actual canonical kernels even in higher dimensions.
