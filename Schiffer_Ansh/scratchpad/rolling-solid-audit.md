# Fixed exterior radius for nested planar hard walls

Fix a descending sequence of bounded smooth Jordan solids \(K_j=\bar D_j\) with \(K_{j+1}\subset D_j\), a common enclosing disk and a shared total field \(U\) on the union of their exteriors. Assume every wall has a genuine exterior tangent open disk of radius \(\rho>0\) at every point. Write \(K=\cap K_j\). The following checks concern the extension of the convex conformal proof to this one-sided geometric assumption.

## 1. Normal tubes and physical energy

For an outward unit normal \(n\) at \(p\in\partial K_j\) the tangent disk is centered at \(p+\rho n\). Comparing every \(x\in K_j\) to that disk gives

\[
 (x-p)\cdot n\le |x-p|^2/(2\rho),\qquad
 |p+tn-x|^2\ge t^2+(1-t/\rho)|x-p|^2 .
\]

For \(0<t<\rho\) this proves that \(p\) is the unique closest point to \(p+tn\). Conversely, every exterior point within this distance attains a closest point, and its displacement from the point is a positive smooth-boundary normal. This proves that the solid has reach at least \(\rho\) and gives the globally injective normal tube. The converse follows from the normal-ray extension property for positive-reach sets, applied to the sufficiently short outward segment on which \(p\) is closest. Taking the increasing limit of these disks gives the exterior open disk of radius \(\rho\). The reach here is the reach of the closed *solid*. [Federer, Theorem 4.8](https://doi.org/10.1090/S0002-9947-1959-0110078-1)

With the signed curvature positive on circles, the arclength Jacobian of this chart is \(J(t,p)=1+t\kappa_j(p)\). Taylor expansion of the displayed inequality yields \(\kappa_j\ge-1/\rho\). Thus \(J(t,p)\le2J(s,p)\) for \(0<t<s<\rho/2\), uniformly in all positive curvatures. Fix \(0<h<\rho/4\). For \(0<\delta<h\), apply Cauchy–Schwarz on each normal between \(t\in(0,\delta)\) and \(s\in(h,2h)\), multiply by \(J(t,p)\), and average in \(s\). After integrating in \(p,t\) one obtains

\[
 \int_{0<d_{K_j}<\delta}|v|^2
 \le C\delta\left(h^{-1}\int_{h<d_{K_j}<2h}|v|^2+
 h\int_{0<d_{K_j}<2h}|\nabla v|^2\right).
\]

All integrals are physical area integrals. A fixed sufficiently large \(B\) contains these tubes and the obstacles. Integrating the true Helmholtz field by parts yields
\(\int_{B\setminus K_j}|\nabla U|^2=k^2\int_{B\setminus K_j}|U|^2+C_B\)
with \(C_B\) fixed by the common outer traces. If the mass norms \(M_j=\|U\|_{L^2(B\setminus K_j)}\) diverged, the normalized fields \(U/M_j\) would have unit mass and bounded energy. Outside the fixed \(\delta\)-tube of \(K\), the field is a fixed bounded smooth function, since that compact set is eventually in one initial exterior. In the part of the \(\delta\)-tube where \(U/M_j\) is defined, \(d_{K_j}\le d_K<\delta\). The right-hand side above is \(O(\delta)\) uniformly in \(j\). This contradicts unit mass as \(j\to\infty\), then \(\delta\downarrow0\). Monotone exhaustion gives \(U\in H^1(B\setminus K)\).

For \(K=\{p\}\), logarithmic cutoffs around the point have Dirichlet integral tending to zero. The finite-energy equation extends weakly over \(p\), hence analytically. An entire outgoing scattered field vanishes, so the continued total field is the prescribed plane wave. Its gradient cannot be tangent everywhere to any smooth closed wall, as seen at a maximum of the linear incident phase. This excludes the singleton core.

**Outcome.** The estimate works with uniform exterior reach and allows unbounded positive curvature. A bound on signed curvature alone does not supply the global normal coordinates used in this estimate.

## 2. Uniform conformal derivative on nonpoint cores

The nonempty nested compact sets \(K_j\) have connected intersection \(K\). The increasing union of the spherical exterior disks \(E_j\cup\{\infty\}\) is simply connected, since every compact loop lies in some member. A nonpoint \(K\) excludes at least two points, so its exterior is a proper simply connected hyperbolic domain on the sphere. The normalized charts \(F_j(z)=a_j/z+O(1)\), \(a_j>0\), converge locally spherically to its normalized chart \(F(z)=a/z+O(1)\) with \(a>0\), by kernel convergence. This also proves that the conformal capacity does not collapse.

Let \(g_j=-\log|F_j^{-1}|\) be the exterior Green function with pole at infinity. Domain monotonicity gives \(g_j\ge g_i\) in \(E_i\) for \(j\ge i\). For each tangent disk take its center \(y=p+\rho n_j(p)\). The infimum of \(g_j\) over all such closed half-radius disks has a simultaneous positive lower bound \(b\). Indeed, otherwise take \(j\to\infty\), \(y_j\to y\), in the common compact enclosure enlarged by \(\rho\). Then \(d(y,K)\ge\rho\), so \(\bar B_{3\rho/4}(y)\subset E_i\) for some fixed \(i\). This disk eventually covers \(\bar B_{\rho/2}(y_j)\) and \(g_i\) has a positive minimum on it. Finitely many initial smooth walls have positive minima separately. On each tangent annulus \(\rho/2<|x-y|<\rho\), compare \(g_j(x)\) to \(b\log(\rho/|x-y|)/\log2\). Taking its inward radial difference quotient at the tangency gives \(\partial_n g_j(p)\ge b/(\rho\log2)\). Boundary conformal differentiability on each smooth Jordan wall then yields

\[
 \|f_j\|_\infty\le C,\qquad f_j(z)=z^2F'_j(z),\qquad |f_j(e^{i\theta})|=1/\partial_n g_j(F_j(e^{i\theta})).
\]

The inequality inside the disk is the maximum principle. In particular all \(F_j\) are uniformly Lipschitz on each closed parameter collar \(r_0\le|z|\le1\), and converge uniformly there to the continuous extension of \(F\). A boundary value \(F(e^{i\theta})\) lies in \(K\), since otherwise the interior conformal inverse of \(F\) would map a sequence tending to the boundary back to an interior point. Surjectivity onto the physical boundary follows by approximating boundary points from the exterior. Injectivity on the parameter circle is unnecessary.

## 3. Curvature, argument, and local regularity

Set \(d\mu_j=\kappa_j(F_j(e^{i\theta}))|F_j'(e^{i\theta})|\,d\theta/(2\pi)\). Then \(\mu_j(\mathbb T)=1\), \(d\mu_j^-\le C(2\pi\rho)^{-1}d\theta\), and \(\|\mu_j\|_{\rm TV}\le1+2C/\rho\). The signs follow because increasing \(\theta\) traverses the physical boundary clockwise. Its tangent angle equals \(\pi/2+\arg f_j-\theta\), giving \(\partial_\theta\arg f_j=1-\kappa_j|F_j'|\). The imaginary part of the holomorphic logarithm of \(f_j/f_j(0)\) has this continuous boundary angle up to a constant. Differentiating its Poisson extension proves

\[
 1-zf'_j/f_j=\int\frac{1+ze^{-it}}{1-ze^{-it}}\,d\mu_j(t),\qquad
 \log(f_j/f_j(0))=2\int\log(1-ze^{-it})\,d\mu_j(t).
\]

On interior circles the variation of \(\arg f_j\) is at most \(2\pi(1+\|\mu_j\|_{\rm TV})\), so Stokes gives \(2\int_{|z|<t}|f_j'|^2=\int_{|z|=t}|f_j|^2\,d\arg f_j\le C'\). Consequently \(f=z^2F'\in H^\infty\cap\mathcal D\). The log formula survives passage to a weak-* subsequential limit \(\mu\), with \(\mu^-\le C(2\pi\rho)^{-1}d\theta\). The kernel \(\log|1-e^{it}|\) is in \(L^1\); Fubini for the Poisson kernel shows that \(\log|f|\) is the Poisson extension of its \(L^1\) boundary trace.

The PDE symbol identity from [the convex proof](hard-convex-boundary-symbol.md) supplies a continuous representative of \(g=|f^*|^2\), since the bilinear remainder has absolutely summable Fourier coefficients by the Dirichlet bound. Some open subarc has \(g>0\) as \(f(0)=-a\ne0\). On smaller arcs the outer log extends continuously in its real part to \(\frac12\log g\). An atom of \(\mu\) there would have positive mass and force \(\log|f|\to-\infty\) radially, since the negative measure has bounded density while the positive logarithmic kernel is bounded above. Thus \(\mu\) has no atoms there. The imaginary logarithmic kernel \(\arg(1-ze^{-it})\) is bounded by \(\pi/2\), and tends continuously in \(z\) to each boundary point except at its own \(t\). Dominated convergence with the atomless measure gives continuity of the phase on the open arc. This supplies a continuous, nonzero \(f\) for the [localized bootstrap](dirichlet-multiplier-bootstrap.md).

**Outcome.** The signed curvature argument handles negative curvature without a star center. The positive continuous arc uses the PDE symbol identity, since the purely geometric assumptions allow convex limiting boundaries with dense corners.

## 4. Fixed-cylinder weak formulation and prime ends

Choose \(0<a_0<a_1<1\). On the fixed \(a_0<|z|<1\), the pullbacks \(W_j=U\circ F_j\) have uniformly bounded unweighted \(H^1\) norm: the gradient part follows by conformal invariance, since all image collars are bounded; the \(L^2\) part follows by radial integration from the fixed parameter circle \(|z|=a_1\), on which the physical fields converge uniformly by local interior convergence. After subselection \(W_j\rightharpoonup W=U\circ F\) weakly in \(H^1\) and strongly in \(L^2\). On any slightly narrower collar \(q_j=|F_j'|^2\to|F'|^2\) pointwise inside with uniform bound. Every fixed smooth parameter test supported away from the inner cutoff is admissible for \(W_j\); passage in the Neumann weak equation gives the same homogeneous condition at \(|z|=1\) for \(W\). Thus even reflection works without assumptions on the physical boundary near coincident prime ends.

A determinant ray starting at any parameter boundary point maps continuously to \(K\) and its interior lies in \(E_K\); each late wall must cross it by ordinary planar separation. The same argument remains valid along a regular open parameter arc supplied by the elliptic bootstrap. On a smaller arc its \(C^{1,\alpha}\) conformal derivative is nonzero, making the physical one-sided chart a local \(C^{2,\alpha}\) diffeomorphism up to the boundary; this follows by extending the map with its nonzero first derivatives across the boundary and applying the inverse function theorem. Even if another prime end maps to the same point, the one-sided chart, weak boundary condition and determinant ray from this first copy remain available. Each \(F^{-1}(\partial D_j)\) lies uniformly close to \(|z|=1\) for large \(j\): every compact set bounded away from this circle maps into one fixed prior exterior; near the pole the physical obstacles are uniformly bounded. These facts justify the comparison with late stream surfaces in the fixed cylinder.

**Outcome.** A slit or a whisker in the limiting continuum does not create a new Neumann boundary term. The derivative and variation estimates plus the original nested-wall argument cover every nonpoint continuum under the uniform exterior-disk assumption. This audit concerns the reach-restricted Jordan subclass; the general first-datum uniqueness problem also allows competitors outside this subclass and an arbitrary finite multiplicity.

## 5. A shrinking exterior gate under bounded signed curvature

Suppose instead only \(\kappa_j\ge-C\), where \(C>0\) is fixed. If \(\operatorname{reach}(K_j)\to0\) along a subsequence then the definition of reach gives exterior disk centers \(x_j\) with \(r_j=d(x_j,K_j)\to0\) and at least two closest points. Use \(r_j<1/C\). At any contact the second derivative along arclength of \(|p(s)-x_j|^2/2\) is \(1+r_j\kappa_j(p)>0\). Contacts are isolated nondegenerate minima and form a finite nonempty set \(A_j\) of size \(m\ge2\).

Write \(B=B(x_j,r_j)\), \(X=\mathbb S^2\setminus B\), a closed disk, and \(\Gamma=\partial K_j\subset X\). For any successive pair of contacts along \(\Gamma\), its closed intervening arc \(\gamma\) is a crosscut of \(X\). The rest of \(\Gamma\), minus the endpoints, is connected and avoids \(\gamma\), hence lies on one crosscut side. The opposite side \(P_\gamma\) in the open disk \(X^\circ\) has boundary \(\gamma\) plus one circle arc \(I_\gamma\) between the same endpoints. No other part of \(\Gamma\) enters this side or meets the relative interior of \(I_\gamma\). This side lies outside the solid, since at the relative interior of its circle arc it connects locally to \(B\), disjoint from \(K_j\), and \(P_\gamma\) is connected and avoids \(\Gamma\). It is an entire component of \(X^\circ\setminus\Gamma\), since all its relative boundary in \(X^\circ\) is on \(\Gamma\). Distinct \(\gamma\) give distinct such components, as each has exactly one solid arc in its boundary. At most one contains infinity. Choose a bounded \(P=P_\gamma\) among the \(m\) available. This proof also covers \(m=2\) where the two possible wall arcs share endpoints.

The Jordan region \(P\cup B\cup I_\gamma^\circ\) is contained in the solid's exterior and its boundary consists of \(\gamma\) and the complementary circle arc. Positive orientation traverses the solid arc clockwise and the circular arc counterclockwise. Therefore the former has signed left curvature at most \(C\). With a dilation by any \(C'>C\) its curvature is strictly less than one. The general inscribed-disk theorem for an arc outside a disk then gives this Jordan region an open disk \(V_j\) of radius \(1/C'\). [Abrahamsen and Thorup, Theorem 1](https://doi.org/10.4230/LIPIcs.SoCG.2016.4)

Write \(y_j\) for the center of \(V_j\). It has distance at least \(1/C'\) from \(K_j\), so belongs to \(P\) for all sufficiently small \(r_j\): any point of \(\bar B\) is within \(2r_j\) of a closest contact. All these bounded Jordan regions lie in a common bounded disk (their boundary does), so pass to \(y_j\to y\) and \(x_j\to x\). Then \(d(y,K)\ge1/C'\), while \(x\in K\) by nested compactness and \(r_j\to0\). Take a fixed path from \(y\) to the outside of a large enclosing disk in \(\mathbb R^2\setminus K\). This compact path and a small closed disk about \(y\) eventually lie in one fixed \(E_i\) and are disjoint from the shrinking gate disks. Join \(y_j\) to \(y\) in that disk. The combined path lies in \(E_j\setminus\bar B\) starting at \(y_j\in P\) and ends outside \(P\), contradicting the component property.

**Outcome.** A strictly decreasing sequence of compact Jordan solids with a common lower signed curvature bound has positive uniform exterior reach. Individual exterior gates can be arbitrarily narrow in an unrestricted family. It is nesting that makes a separating gate incompatible with a persistent exterior disk of fixed size. Together with the previously established extraction of strictly decreasing chains, Sections 1–4 therefore cover the one-sided curvature-bounded Jordan subfamily.
