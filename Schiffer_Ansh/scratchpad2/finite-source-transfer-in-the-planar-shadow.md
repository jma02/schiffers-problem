# From finite point sources to one physical plane wave in the planar shadow

Let \(D\) be a fixed smooth positively curved Dirichlet obstacle and \(Q\) a compact subset of its open exterior geometric shadow for an incident plane wave in direction \(d\). The following reduction uses a remote source line at a fixed distance independent of frequency. A point-source relative remainder of order \(k^{-\beta}\), \(\beta>1/6\), suffices.

Use coordinates \((z,b)\) parallel and perpendicular to \(d\). Take \(z=0\) as an upstream source line, translating the system so \(D\) and \(Q\) lie in \(0<t_0\le z\le t_1<\infty\). Let \([l,u]\) be the transverse projection of \(D\). The source line can be far enough upstream that every receiver in a neighborhood of \(Q\) is in the geometric shadow for every source \((0,s)\) with \(l-\epsilon\le s\le u+\epsilon\), for some fixed \(\epsilon>0\).

### The finite-source hypothesis

Write \(G_D(x;(0,s))\) for the outgoing Dirichlet Green function. Each of the two ray paths from this source to \(x\) consists of a tangent entry segment, a creeping boundary arc traversed in its propagation direction, and a tangent departure to \(x\). The departure foot is fixed by \(x\). Let \(L_j(s,x)\) be the total length and \(A_j(s,x)\) the integral of \(\kappa^{2/3}\) on the boundary arc. Assume the following leading expression on this fixed compact set of sources and receivers:
\[
 G_D=\sum_{j=\pm} k^{\mu_j}a_j(s,x)
              \exp\{ikL_j(s,x)-\gamma k^{1/3}A_j(s,x)\}+E_k,
\qquad
 |E_k|\le C k^{-\beta}
       \sum_j k^{\mu_j}e^{-(\Re\gamma)k^{1/3}A_j(s,x)}.                \tag{1}
\]
Here \(\Re\gamma>0\), \(\mu_j\) are real, the smooth leading amplitudes are independent of \(k\) and nonvanishing at the incoming plane-wave grazing sources, and \(\beta>1/6\). Smooth factors in the amplitudes which converge in \(C^1\) with nonzero limit work as well. The estimates below require only finitely many bounds on the fixed source interval. Zayaev's primary abstract proves a two-dimensional Dirichlet Green-function expansion for a smooth convex body with source and receiver at arbitrary distances. The exact remainder, uniformity, and leading coefficients in (1) still require checking against the full theorem. [Zayaev, 1985](https://www.mathnet.ru/php/archive.phtml?jrnid=znsl&option_lang=rus&paperid=5360&wshow=paper)

### An incident field exponentially close to the plane wave

Fix \(M>0\) and put \(\delta=M k^{-1/3}\). Let \(I=[l-\delta,u+\delta]\), and convolve its indicator with the centered Gaussian \(g_k(s)=(k/2\pi a)^{1/2}e^{-ks^2/(2a)}\) of variance \(a/k\), \(a>0\) constant. Call the resulting density \(\chi_k\). The outgoing free-space single layer of density \(-2ik\chi_k\) on \(z=0\) differs from \(e^{ikz}\) by
\[
 C_m k^{C_m}\exp(-cM^2 k^{1/3})
 \quad\text{in all fixed derivatives of order up to }m
 \quad(t_0\le z\le t_1,\ l\le b\le u).                                \tag{2}
\]
The convention is \((\Delta+k^2)G_0=-\delta_x\), so the tangential Fourier transform of the layer kernel is \(i e^{izq}/(2q)\), \(q=\sqrt{k^2-\xi^2}\), \(\Im q\ge0\).

Indeed, after extracting \(e^{ikz}\), the Fourier multiplier multiplying \(\widehat{\mathbf 1_I}\) is
\[
 m(\xi)= e^{-a\xi^2/(2k)}(k/q)e^{iz(q-k)}.
\]
The contribution of real \(|\xi|>k/2\) is exponentially small in \(k\). The square-root singularities at \(\pm k\) are integrable. In the central interval write \(\widehat{\mathbf 1_I}\) as the difference of its two endpoint exponentials divided by \(i\xi\), using principal values for the individual terms. The physical distances \(v\) from \(b\) to these endpoints are signed, opposite and at least \(\delta\) in absolute value. Move the two contours to \(\Im\xi=\operatorname{sign}(v)c_0 k\delta\). Their half residues at \(\xi=0\) give 1 in total. In the central strip the identity \((\Re q)(\Im q)=-(\Re\xi)(\Im\xi)\) gives \(|\Im q|\le C|\Re\xi||\Im\xi|/k\). Therefore
\[
 |m(\xi)e^{iv\xi}|\le C\exp\left(-a(\Re\xi)^2/(4k)
                  +C_1(\Im\xi)^2/k-|v||\Im\xi|\right).
\]
Choosing \(c_0\) small gives (2). The vertical ends cost \(O(e^{-c k})\). Derivatives bring polynomial factors and differentiate the plane residue. Bounds on boundary traces and the fixed nontrapping Dirichlet solution operator consequently give the same exponential rate times a polynomial for the total-field difference on \(Q\). The ordinary polynomial solution bound also gives a uniform polynomial bound on \(G_D(x;(0,s))\) over all real \(s\), since the source line is separated from both \(D\) and \(Q\) and the free point-source traces there have polynomial bounds. Thus integrating the Green function outside \([l-\epsilon,u+\epsilon]\) costs \(O(e^{-c_\epsilon k})\), using the Gaussian tails of \(\chi_k\).

### Geometry of the source interval

On branch \(j\), denote its entry point by \(p\) with tangent \(\sigma\) along propagation, exterior normal \(\nu\), and incoming leg length \(\rho\). Since \((0,s)=p-\rho\sigma\), parametrizing \(p\) by arclength \(r\) along propagation gives \(d(0,s)=\sigma(dr-d\rho)+\rho\kappa\nu\,dr\). Differentiation yields
\[
 \partial_s L_j=-\sigma_b,\qquad
 \partial_s^2 L_j=\nu_b^2/\rho,\qquad
 \partial_s A_j=-\kappa^{-1/3}\nu_b/\rho.                              \tag{3}
\]
For the upper branch \(\nu_b\) stays positive and its stationary source is \(s_+=u\). For the lower branch it stays negative and the stationary source is \(s_-=l\). These signs hold uniformly across the fixed source interval by taking the source line sufficiently far upstream. The second derivatives of length are bounded below. On \([l,u]\), \(A_j(s,x)\ge A_j(s_j,x)\), with a positive lower bound on the magnitude of its slope. In particular sources between the original grazing lines have extra attenuation. The minimum on the slightly enlarged interval \(I\) loses at most \(C\delta\).

Put \(c=\Re\gamma\) and \(A_{j,0}=A_j(s_j,x)\). Uniformly on the finite source interval one has
\[
 \int\chi_k(s)e^{-c k^{1/3}(A_j-A_{j,0})}\,ds=O_M(k^{-1/3}),\qquad
 \sup_s\chi_k(s)e^{-c k^{1/3}(A_j-A_{j,0})}=O_M(1).                  \tag{4}
\]
On the interior side this follows from monotonicity. On the exterior side at distance \(t=|s-s_j|\), the bound follows by integrating \(C\exp(Ck^{1/3}t-ck(t-\delta)_+^2)\), using the uniform Gaussian tail bound and a possibly smaller positive \(c\) in the quadratic term. Constants are independent of \(k\) for each fixed \(M\).

### Integration of the two physical rays

The normalized aperture field is \(-2ik\int \chi_k G_D\,ds\). Before multiplication by \(-2ik\), (1) and (4) bound the integrated remainder by
\[
 O_M\left(\sum_j k^{\mu_j-\beta-1/3}e^{-c k^{1/3}A_{j,0}}\right).
\]
The main integral on branch \(j\), before its factor \(k^{\mu_j}\), is
\[
 \frac{e^{i\pi/4}\sqrt{2\pi}\,a_j(s_j,x)}
       {\sqrt{k\,\partial_s^2L_j(s_j,x)}}
 e^{ikL_j(s_j,x)-\gamma k^{1/3}A_{j,0}}
 +o\big(k^{-1/2}e^{-c k^{1/3}A_{j,0}}\big).                          \tag{5}
\]
For the proof put \(v=\sqrt k(s-s_j)\) and extract the exponential at \(s_j\). On every fixed bounded \(v\) interval, \(\chi_k\to1\) since \(\sqrt{k}\delta\to\infty\). The attenuation ratio tends to 1 and the remaining phase tends to \(\partial_s^2 L_j(s_j,x)v^2/2\). Uniformly in \(k\) the normalized amplitude has bounded supremum and bounded total variation on the whole finite source interval. For the derivative of its attenuation use (4) multiplied by \(C k^{1/3}\). For \(\chi'_k\), use its exact expression as the difference of two endpoint Gaussians. Their exponential moments against the attenuation ratio are bounded since \(k^{1/3}\delta=M\) and \(k^{2/3}/k\to0\). Bounded derivatives of \(a_j\) give the last term. On \(|v|>H\) the rescaled phase has first derivative of magnitude at least \(c|v|\) and bounded second derivative. One integration by parts bounds the tail by \(C_M/H\), proving (5) by the Fresnel integral. The same reasoning is uniform in the compact receiver set.

The error bound is little-oh of the sum of the absolute leading branches, since \(\beta+1/3>1/2\). Pick \(M\) large enough in (2) that its decay rate exceeds the largest \(c A_{j,0}\) on the fixed receiver neighborhood. We obtain a physical incident-plane two-ray formula with the relative error needed in the [farthest-point test](two-tangent-rays-at-a-shadow-protrusion.md). The \(x\)-gradient of \(L_j(s_j,x)\) is its outgoing unit tangent by Fermat differentiation. The leading nonoscillatory factors in (5) vary by \(o(1)\) relatively on wavelength balls. Consequently a farthest point of any matching rival cannot lie in \(Q\) for large \(k\) under (1).

## Outcome

The aperture width \(M k^{-1/3}\) outside the grazing lines and the Gaussian smoothing width \(k^{-1/2}\) serve different purposes. The first limits the loss of attenuation when the source moves. The second gives exponential accuracy for the incident field and preserves both stationary contributions. This removes any need to take a uniform large-distance limit of a point-source diffraction theorem. It leaves the finite-source expansion (1) as the precise literature check and leaves the penumbra and the unbounded observation regime outside this reduction.
