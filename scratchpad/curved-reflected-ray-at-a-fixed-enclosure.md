# A fixed convex enclosure of a nonconvex obstacle at high frequency

Let \(K\Subset D^\circ\) be fixed smooth bounded sound-soft solids in \(\mathbb R^n\), \(n\ge2\), with connected exteriors, and let \(D\) be convex. Suppose the conormal \(q_K\) of the total field of \(K\) for a real plane wave is bounded in \(L^2(\partial K)\) by \(C(1+k)^M\), uniformly in its incident direction. Then there is \(k_0(K,D)\) such that **every individual real plane wave distinguishes \(K\) and \(D\) at every \(k\ge k_0\)**, using the full complex far field. The hypothesis includes smooth nontrapping exteriors and smooth strictly star-shaped obstacles, which can have concave boundary arcs. The proof allows flat parts of \(\partial D\). [Exterior Dirichlet-to-Neumann estimates, Theorem 1.4](https://epubs.siam.org/doi/10.1137/15M102530X)

In particular, only finitely many **pairs of frequency and incident direction** can match this pair of obstacles. Their number is at most the number of Dirichlet eigenvalues of the bounded shell below \(k_0^2\), counted with multiplicity. Indeed at a matching frequency every matching direction gives a shell Dirichlet eigenfunction, and the fields belonging to distinct directions are linearly independent there. An exact linear relation would extend through the exterior of \(K\) by unique continuation. The corresponding combination of distinct incident plane waves would then be outgoing, which forces every coefficient to vanish, for example by the mean square on expanding balls of this entire wave. For strictly positively curved convex \(K\) an earlier argument already excludes all enclosing rivals uniformly at high frequency. The present conclusion allows nonconvex \(K\) and fixes the convex outer wall. [Earlier convex-inner result](homothetic-single-wave-all-frequencies.md)

## Interior measurement of the conormal

Write \(P=e^{ikd\cdot x}\). The outgoing single layer of a solid's physical conormal equals \(P\) in its interior, using the solid's outward unit normal. On a boundary chart \(y(u)\) suppose the backward half-rays beyond the chart for the probe below are free of the solid, with a short forward segment inside. A supporting plane is sufficient. For a smooth real trace phase \(\theta\) with \(|\nabla_\Gamma\theta|<1\), let \(a=\nabla_\Gamma\theta-c\nu\), \(c=(1-|\nabla_\Gamma\theta|^2)^{1/2}\), and set \(X=y+ta,\ \Theta(X)=\theta(y)+t\). Use short positive \(t\) in a fixed compact interval. Set \(J_t=|\det(P_{a^\perp}\partial_u X)|\) in orthonormal target coordinates, with \(J_0=c\,dS_y/du\). For a smooth compactly supported boundary amplitude \(F\), stationary phase gives

\[
 \frac{i}{2k}\int_{\partial K}F e^{-ik\theta}q_K\,dS
 =\int e^{ik(d\cdot X-\Theta(X))}
     F(y)\eta(t)\sqrt{J_tJ_0}\,du\,dt+O(k^{-1}),
 \qquad \eta\ge0,\quad\int\eta=1 .
\]

The same formula holds for \(D\), and uniformly for phases and amplitudes converging smoothly on fixed charts away from glancing. To obtain it, integrate the layer kernel against \(\chi e^{-ik\Theta}\), taking \(\chi=F\eta\sqrt{J_0/J_t}\) in ray coordinates. At the source foot the transverse phase Hessian is \((P_{a^\perp}\partial_u X)^T(P_{a^\perp}\partial_u y)/t\). Its determinant is \(J_tJ_0/t^{n-1}\) and its signature is positive for short \(t\). The outgoing fundamental solution then gives the leading boundary integrand \((i/2k)e^{-ik\theta}F\). Away from the foot the backward-ray condition gives rapid decay. Correct \(\chi\) successively by smooth terms of order \(k^{-j}\) to cancel boundary symbol errors to any fixed order. The leading map \(\chi\mapsto\int\chi\sqrt{J_t/J_0}\,dt\) has the displayed compactly supported right inverse, so the corrected-volume integral differs from the displayed one by \(O(k^{-1})\). The polynomial conormal estimate absorbs the final boundary remainder. For \(D\) the conormal has a polynomial bound as well. Indeed under a match its values equal the exterior normal derivatives of the fixed \(U_K=P-Sq_K\) on \(\partial D\), a positive distance from \(K\), where kernel estimates give that bound. The same representation and local integrability of the kernel give a polynomial volume bound for \(U_K\) across the shell. [Planar stationary calculation and amplitude corrections](thin-normal-shells-beyond-the-first-band.md)

For \(\theta=d\cdot y\) on an illuminated patch, \(a=d\), \(J_t=J_0\), and the right side tends to \(\int F(-d\cdot\nu)\,dS\). If a limiting inward ray differs from a limiting \(d\) throughout a short patch, the right side tends to zero there by nonstationary phase in \(t\), since its phase derivative is \(d\cdot a-1\). If the limiting inward ray equals a constant \(d_*\) throughout the patch, the absolute limiting upper bound is \(\int |F_*|(-d_*\cdot\nu)\,dS\), even if the varying phases have no limit after multiplication by \(k\).

## From the inner wall to the outer wall

Suppose matches occur at \(k_j\to\infty,\ d_j\to d_*\). There are open, strictly supporting patches of \(K\) with positive principal curvatures and normal arbitrarily close to \(-d_*\). In fact almost every normal in any cap is a regular value of the Gauss map by Sard's theorem and has a unique maximizer by differentiability almost everywhere of the support function. At that maximizer the second fundamental form is semidefinite and the Gauss map is regular, hence the form is positive definite. Local strict curvature and compact separation from the rest of the wall preserve strict support on a neighborhood.

Start on such a patch \(y(u)\). Put \(\beta=-d_*\cdot\nu_K>0\) and \(r=d_*+2\beta\nu_K\), the outward reflected unit direction. Each ray \(y+tr\) leaves \(D\) for the first and last time at \(z=y+t(u)r\). If \(\delta=\operatorname{dist}(K,\partial D)>0\), the supporting plane of \(D\) at \(z\) and the ball \(B(y,\delta)\subset D\) give \(r\cdot\nu_D(z)\ge\delta/\operatorname{diam}D\). Choose the original cap close enough to \(-d_*\) that \(-d_*\cdot\nu_D(z)>0\) as well. Transversality gives smooth exit times and footprints.

The reflected rays spread strictly. In a frame of \(r^\perp\) put \(B=P_{r^\perp}\partial_u y\). This matrix is invertible, and \(T=(\partial_u r)B^{-1}\) is symmetric positive definite because

\[
 B^T(\partial_u r)=2\beta\,\mathrm{II}_K>0 .
\]

Here \(\mathrm{II}_{K,ij}=\partial_i y\cdot\partial_j\nu_K\). The transverse Jacobian at distance \(t\) increases by the factor \(G(u,t)=\det(I+tT)>1\) for \(t>0\). In particular the footprint \(u\mapsto z\) is locally a diffeomorphism. On a small patch the entire pencil between the two transverse walls is a ray chart. The inverse function theorem gives this locally along the central ray. A finite cover and further shrinking of the footprint give injectivity throughout, since distinct points on the central straight ray are distinct in space. These properties persist for \(d_j\) near \(d_*\). Convexity of \(D\) and strict support at \(K\) ensure that the pencil meets the two walls only at its ends.

Let the outgoing eikonal have trace \(d_j\cdot y\) on \(K\) and gradient the reflected unit vector there. Test Green's formula in the shell with \(e^{-ik_j\psi} A\). The leading amplitude satisfies \(2\nabla\psi\cdot\nabla A+(\Delta\psi)A=0\), initialized by any fixed smooth bump \(f\) on the patch. Add finitely many transported corrections with zero initial values to make the Helmholtz residual \(O(k_j^{-N})\) in the shell, with \(N\) larger than the polynomial volume exponent. The amplitude is tangentially compact along the pencil and the construction can be continued just beyond each wall. Since \(U_K\) has zero trace on both walls, Green's formula equates the two conormal integrals against this test up to \(o(1)\). The signs agree for the solid outward normals. The leading transported amplitude at \(z\) is \(f/\sqrt{G}\), by the transport equation in ray coordinates.

The interior conormal test at \(K\), normalized by \(i/(2k_j)\), tends to \(\int f\beta\,dS_K\). At the other wall the tangential phase is the trace of the outward eikonal. The inward branch with that trace gradient is \(a_D=r-2(r\cdot\nu_D)\nu_D\) at the limit. Convexity of \(D\) gives the backward-ray condition for its interior test. If \(a_D\ne d_*\) at any footprint point, take \(f\ge0\) supported on a shorter patch there with positive integral. The outer test then tends to zero, a contradiction. Thus throughout the footprint \(a_D=d_*\), hence \(r\) is also the specular reflection of \(d_*\) at \(D\). In particular \(\nu_D(z)=\nu_K(y)\) and \(r\cdot\nu_D=-d_*\cdot\nu_D=:\beta_D\). The transverse Jacobians satisfy

\[
             \beta_D\,dS_D=G\,\beta\,dS_K .
\]

Indeed projection onto \(r^\perp\) removes the derivative of the exit time from \(\partial_u z\).

## Return from the outer wall

Prescribe the exact trace \(d_j\cdot z\) and a smooth nonnegative, nonzero amplitude \(f_D\) on the outer footprint. Choose its outward reflected eikonal at \(D\) and solve the eikonal and transport equations *backwards in ray time* to \(K\). At \(d_*\) these are precisely the same ray segments as before. The compatibility established on the whole patch identifies their smooth direction fields there, hence also their derivatives. Shrinking the support gives a compact pencil with a nonsingular Jacobian all the way to \(K\). Smooth dependence on \(d_j\) gives the same construction and transverse first hit for the varying directions. The leading amplitude reaching \(K\) tends to \(f_D(z(y))\sqrt{G}\). As before, high-order transport and Green's formula equate the normalized integrals up to \(o(1)\).

At \(D\) the prescribed trace gives the exact inward ray \(d_j\), so the limiting integral is \(\int f_D\beta_D\,dS_D\). At \(K\) the limiting inward ray is \(d_*\) throughout the test patch by construction, and strict support gives the interior conormal estimate there. Taking the absolute value bounds the limit superior by

\[
 \int f_D(z(y))\sqrt G\,\beta\,dS_K
       =\int f_D(z)\beta_D\,G^{-1/2}\,dS_D
       <\int f_D(z)\beta_D\,dS_D .
\]

The inequality is strict since the original patch has positive principal curvatures and the outer wall is a positive distance away. This contradicts equality of the conormal integrals and excludes the matching sequence. Taking an absolute upper bound on the return handles arbitrary rates of convergence of the incident directions.
