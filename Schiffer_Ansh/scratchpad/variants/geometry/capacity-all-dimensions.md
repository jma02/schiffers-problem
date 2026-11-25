# Small capacity without a diameter bound in every dimension

For a compact \(K\subset\mathbb R^N\) define its inhomogeneous Sobolev capacity
\[
 C_{1,2}(K)=\inf\{\|\chi\|_{H^1(\mathbb R^N)}^2:
          \chi\in C_c^\infty,\ \chi\ge1\text{ near }K\},\qquad
 \|\chi\|_{H^1}^2=\int(|\nabla\chi|^2+|\chi|^2).
\]
**Theorem.** For each \(N\ge2\) there is a constant \(b_N>0\) such that every admissible sound-soft obstacle with
\[
                  C_{1,2}(k\,\overline D)<b_N
\]
is determined among **all** admissible competitors by one prescribed incident plane wave of wavenumber \(k>0\) and its full complex far field. This is a whole-space condition. The true and competing diameters, positions and numbers of components are unrestricted. The constant works uniformly in the direction of incidence.

For \(N\ge3\), it suffices that the ordinary Newtonian capacity satisfy \(k^{N-2}\operatorname{cap}(\overline D)<a_N\) for some universal \(a_N>0\). In \(N=2\), it suffices that the usual logarithmic capacity satisfy \(k\,\operatorname{cap}_{\log}(\overline D)<a_2\) for a universal \(a_2>0\). In \(N=3\) the separate Newton-potential calculation gives the explicit threshold \(k\operatorname{cap}(\overline D)/(4\pi)\le1/8\).

## 1. Compare the outgoing and positive-energy kernels

Scale \(k=1\). Put \(K=\overline D\), \(c=C_{1,2}(K)\), and choose a compactly supported real cutoff \(\chi\) equal to one near \(K\), \(0\le\chi\le1\), with \(\|\chi\|_{H^1}\le2\sqrt c\). Truncating near-minimizing smooth trials gives such an \(H^1\) cutoff. Let \(Y=(1-\Delta)^{-1}\delta_0\) be the decaying Yukawa kernel and \(\Phi=(-\Delta-1-i0)^{-1}\delta_0\) the outgoing Helmholtz fundamental solution. Write \(g=\Phi-Y\).

There is a decomposition \(g=n+f\) such that
\[
 \|(1-\Delta)n\|_{L^1}<1/4,\qquad
 \max_{|\alpha|\le2}\|\partial^\alpha f\|_\infty \le M_N<\infty .
\]
To prove it, take a fixed smooth cutoff \(\eta=1\) on the unit ball, zero outside twice that ball. For \(N\ge3\) use \(n=\eta(x/\ell) g\). As \(r=|x|\downarrow0\), the two fundamental solutions have identical Newtonian singular terms, giving \(g=o(r^{2-N})\) and \(\nabla g=o(r^{1-N})\). These limits follow directly from the radial Hankel and modified Bessel formulas and their derivative recurrences. Also \((1-\Delta)g=2\Phi\), which is locally integrable. Thus the \(L^1\) norm of the truncated source tends to zero, and both derivative-of-cutoff terms have \(L^1\) norm \(o(1)\) by the displayed little-oh limits. In \(N=2\), both kernels have the logarithmic singularity \(-\log r/(2\pi)\). After removing the finite constant \(g(0)\), the expansions give \(g-g(0)=O(r^2(1+|\log r|))\), \(\nabla g=O(r(1+|\log r|))\). Use \(n=\eta(x/\ell)(g-g(0))\) in this dimension; the constant subtraction is important for the second cutoff derivative. For sufficiently small fixed \(\ell\), each case has the stated \(1/4\) bound. The outgoing and decaying expansions at infinity give the global bounded derivatives for \(f=g-n\). In the plane \(f\) equals the finite constant near zero. [Small-argument Hankel expansions](https://dlmf.nist.gov/10.7) and [modified Bessel expansions](https://dlmf.nist.gov/10.31)

On the Hilbert completion \(X\) of smooth surface charge densities on \(\partial D\) in \(H^{-1}(\mathbb R^N)\), the Yukawa single layer gives the inner product, since \(Y:H^{-1}\to H^1\) is the Fourier Riesz isometry. For the compactly supported near kernel, the Fourier multiplier bound gives
\[
 \|n*\sigma\|_{H^1}
   \le \|(1-\Delta)n\|_1 \|\sigma\|_{H^{-1}} .
\]
Indeed \((1+|\xi|^2)|\widehat n(\xi)|\le\|(1-\Delta)n\|_1\) in the Fourier convention with no prefactor in the forward transform. For the smooth bounded remainder \(f\), testing \(f(x-\cdot)\) or its first \(x\) derivatives against \(\sigma\) costs only their \(H^1\) norms after multiplication by \(\chi\). The product rule gives
\[
 \|f*\sigma\|_{W^{1,\infty}}\le C_N\sqrt c\,\|\sigma\|_{H^{-1}}.
\]
Testing this output against another charge \(\tau\) costs only \(\|\chi(f*\sigma)\|_{H^1}\|\tau\|_{H^{-1}}\), giving a bilinear form norm at most \(C'_N c\). These identities can all be tested first for smooth charges and then extended by the uniform estimates.

Take \(c\) small enough that the total layer perturbation has form norm at most \(1/2\). Since the trace functional of \(I=e^{id\cdot x}\) costs at most \(\|\chi I\|_{H^1}\le C\sqrt c\), inversion on \(X\) gives a charge \(\sigma\) with \(\|\sigma\|_{H^{-1}}\le C_N\sqrt c\) for which \(I+\Phi*\sigma\) vanishes in trace on the entire wall. More explicitly, the inverted form tests zero against every smooth surface charge, and \(Y*\sigma+n*\sigma\) lies in \(H^1\), while \(f*\sigma\) is Lipschitz. Away from the wall \(\Phi*\sigma\) is a Helmholtz solution outgoing by the kernel expansion and compact support of the distribution \(\sigma\). Exterior uniqueness identifies it with the physical scattered field \(w\).

In particular, the whole-space function \(v=(Y+n)*\sigma\) satisfies
\[
   \|v\|_{H^1(\mathbb R^N)}\le C_N\sqrt c,\qquad
   \|w-v\|_{L^\infty(E_D)}\le C_N c.
\]
On the physical exterior, \(v\) is represented continuously up to the wall using \(w-f*\sigma\).

**What worked.** Splitting the kernel at a fixed small radius makes the singular correction cheap in the energy norm in all dimensions. The difference is bounded pointwise after the remaining smooth convolution. **What failed.** The corresponding unsplit difference in dimension four has a logarithmic singularity, so a direct pointwise test against energy charges loses the bound available in three dimensions.

## 2. Bound the coordinate projections of the filled union

If a rival has equal far field, let \(G\) be the unbounded common exterior and \(H=\mathbb R^N\setminus G\). Equality on \(G\), the zero wall traces and \(|I|=1\) give \(|w|=1\) from \(G\) on \(\partial H\). For \(c\) sufficiently small, \(|v|>1/2\) on that boundary from \(G\).

Fix a coordinate unit vector \(e_i\). For almost every \(z\in e_i^\perp\) the restriction \(s\mapsto v(z+se_i)\) has a continuous \(H^1(\mathbb R)\) representative agreeing almost everywhere with the whole-space one. If \(z\) belongs to the projection \(P_iH\), choose the largest \(s_0\) for which \(z+s_0e_i\in H\). The open ray beyond lies in \(G\), where the continuous physical representation agrees everywhere on that ray with the continuous slice for almost every such \(z\), by Fubini. Thus the slice has modulus at least \(1/2\) at \(s_0\). For any complex \(h\in H^1(\mathbb R)\), \(2|h(s_0)|^2\le\int_{\mathbb R}(|h'|^2+|h|^2)\), by integrating the derivative of \(|h|^2\) on each of the two halflines. Integrating the resulting lower bound \(1/2\) on each relevant line gives
\[
                   |P_i H|\le2\|v\|_{H^1}^2\le C_N c .
\]
The Loomis–Whitney inequality yields \(|H|\le(\prod_i |P_iH|)^{1/(N-1)}\le C'_N c^{N/(N-1)}\). In two dimensions this is just the area bound by the containing rectangle of the two projections, interpreted as the Cartesian product of the projection sets. [Loomis–Whitney inequality](https://doi.org/10.1007/s10474-021-01162-6)

If two obstacles differ, \(H\) contains a bounded discrepancy component on which the physical field restricts to a nonzero Dirichlet eigenfunction at eigenvalue one. The companion capacity experiment proves the stronger two-sign volume bound via the independent real projections. Even the first Faber–Krahn bound \(|H|\ge\omega_N j_{N/2-1,1}^N>0\) contradicts the volume upper bound for small \(c\). This completes the proof after scaling and defines a dimensional threshold \(b_N\).

**What worked.** The energy on a line meeting the filled union has a positive cost regardless of how much of that line lies inside an obstacle or an inaccessible pocket. **What failed.** Extending a trial by one inside \(H\) adds a volume term to an inhomogeneous \(H^1\) energy estimate. A bound only on its exterior gradient would be insufficient in the plane.

## 3. Classical capacities at the prescribed physical scale

For \(N\ge3\) let \(C=\operatorname{cap}(K)\) be the homogeneous Newtonian capacity. With its equilibrium potential \(p\), the compactly supported cutoff \(\chi=\min(1,(4p-2)_+)\) equals one near \(K\) and has squared gradient norm at most \(16C\). The support has Newtonian capacity at most \(4C\) by testing with \((2+\delta)p\) and taking cutoffs at infinity, then \(\delta\downarrow0\). Isocapacity bounds the volume of this support by \(C_N C^{N/(N-2)}\). Therefore \(C_{1,2}(K)\le16C+C_N C^{N/(N-2)}\). Newtonian capacity scales as length to power \(N-2\), proving the stated corollary.

For \(N=2\) the Yukawa kernel is \(K_0(r)/(2\pi)\). The modified Bessel relations \((rK_1)'=-rK_0<0\), \(\lim_{r\downarrow0}rK_1(r)=1\) and \(K_0'=-K_1\) show that \(K_0(r)+\log r\) is increasing from \(\log2-\gamma_{\rm Euler}\). For any probability measure \(\mu\) on \(K\), its Yukawa energy is therefore at least
\[
 \frac{1}{2\pi}\left(\log\frac1{\operatorname{cap}_{\log}(K)}
                      +\log2-\gamma_{\rm Euler}\right),
\]
using the definition of logarithmic capacity through the infimum of the logarithmic energy. To apply this lower bound to Sobolev capacity, take the Yukawa equilibrium potential \(q\) equal to one on \(K\) and solving \((1-\Delta)q=0\) outside. Its weak source \((1-\Delta)q\) is positive: the volume charge inside is one and the surface term \(-\partial_\nu q\) is nonnegative by the maximum principle. It has total mass \(C_{1,2}(K)\) by testing against \(q\), which equals one on its support. Its normalized charge therefore has Yukawa energy \(1/C_{1,2}(K)\). The capacity value \(\|q\|_{H^1}^2\) follows directly by Dirichlet minimization, allowing plateaus near \(K\) by truncation at levels increasing to one. Thus small logarithmic capacity implies small \(C_{1,2}(K)\) without reference to an enclosing radius. Finally \(\operatorname{cap}_{\log}(kK)=k\,\operatorname{cap}_{\log}(K)\) by the energy definition. [Modified Bessel derivative identities](https://dlmf.nist.gov/10.29) and [logarithmic energy and capacity](https://www.sciencedirect.com/science/article/am/pii/S0022247X21006648)

**What worked.** Small classical capacity of the wavenumber-rescaled obstacle is sufficient, even for planar configurations spread over many wavelengths. **Limitation.** This proof does not compute the optimal constants or supply uniqueness for arbitrary capacity.
