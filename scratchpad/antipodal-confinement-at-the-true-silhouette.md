# Two antipodal measurements confine protrusions to the true silhouette

Let \(K\subset\mathbb R^n\), \(n\ge2\), be a fixed smooth convex body with positive principal curvatures. Measure the full complex sound-soft far fields for the incident directions \(d,-d\) at one wavenumber \(k\). A rival \(D\) is any bounded regular closed solid with compact \(C^2\) boundary and connected exterior. Write \(p(x)\) for nearest-point projection onto \(K\) in its exterior, \(\nu\) for the exterior normal, and \(\Gamma_d=\{p\in\partial K:\nu(p)\cdot d=0\}\).

For \(0<\eta<1/4\), there is a threshold \(k_\eta(K)\), uniform in \(d\) and the rival, such that every matching \(D\) satisfies
\[
 D\setminus K\ \subset\
 \left\{p+t\nu(p):\ |\nu(p)\cdot d|<\eta,\quad 0<t\le C_K\eta^2\right\},
 \qquad k\ge k_\eta(K).
 \tag{1}
\]
In particular the union of **all** possible protrusions has volume \(O_K(\eta^3)\). For every prescribed incidence axis the maximum protruding volume tends to zero as \(k\to\infty\), with no assumptions on rival curvature, diameter, component count or separation.

If a point of \(\partial K\) with a nonanalytic germ satisfies \(\nu(p)\cdot d\ne0\), then above a threshold for the mark every matching \(D\) contains \(K\) as an entire component. The other components obey (1). Thus all rivals converge to the truth in Hausdorff distance and volume, uniformly over the candidates at a given frequency. In the plane each detached component also has diameter \(o(1)\). In every dimension their number per candidate is \(o(k^n)\), and there are at most \(2^{o(k^n)}\) candidates, including all disconnected ones.

## A transverse reflected ray is free of rival material

For incidence \(b\), reflection from \(y\in\partial K\) with \(\beta=-b\cdot\nu(y)>0\) has direction \(a=b+2\beta\nu(y)\). For every fixed \(\delta>0\), the scattered amplitude satisfies
\[
 |U_K(y+sa;k,b)-e^{ikb\cdot(y+sa)}|<1
 \quad(\beta\ge\delta,\ s>0,\ k\ge k_\delta).
\]
Here all directions \(b\) are allowed. On a closed collar the modulated reflected amplitude is \(-\det(I+sT)^{-1/2}+O(s/k)\), \(T>0\). For bounded ray lengths away from zero the ordinary reflected transport expansion is uniform. It has a unique illuminated critical point since \(d_y(b\cdot y+|x-y|)\) is a strict inward normal there, giving the unique minimum of this convex function over \(K\). The backward incident ray from \(x=y+sa\) lies in the exterior supporting halfspace at \(y\), excluding the direct and glancing branches. [Closed collar and reflected transport](zero-free-cap-on-a-nonconvex-obstacle.md)

At infinity take \(x=rN\). For any fixed \(\gamma>0\) the bound
\[
 |U_K(rN;k,b)-e^{ikb\cdot rN}|\le C_\gamma r^{-(n-1)/2},
 \qquad |N-b|\ge\gamma,\quad r\ge R_\gamma,\quad k\ge k_\gamma
 \tag{2}
\]
is uniform even if \(r/k\to0\). Indeed the outgoing single-layer phase, after removal of \(kr\), is
\[
 k\ell_\rho(y)=k\frac{-2N\cdot y+\rho|y|^2}{|N-\rho y|+1},\qquad \rho=1/r.
\]
The remaining kernel amplitude and each fixed \(y\)-derivative are \(O(k^{(n-3)/2}r^{-(n-1)/2})\). For the physical conormal \(q=\partial_\nu U_K\), the semiclassical wavefront of \(q/k\) is confined to the tangential differential of \(b\cdot y\). Away from glancing this follows from the exterior Dirichlet-to-Neumann parametrix. At glancing (C.41) conjugates the Airy multiplier by a graph operator, and its wavefront relation is diagonal. On open shadow patches the incident wave itself has outgoing normal root, so the scattered solution cancels it there microlocally to all orders. On compact illuminated patches \(q/k\) has a smooth classical amplitude after removal of its incident phase. [Galkowski, Appendix C, Lemma C.27 and (C.41)](https://www.homepages.ucl.ac.uk/~ucahalk/ScatteringByThinBarriers.pdf#page=169)

At \(\rho=0\), \(b\cdot y+\ell_\rho(y)\) has precisely two stationary points, with normals \(\pm(b-N)/|b-N|\). Their incidence cosines have absolute value \(|b-N|/2\), and the surface Hessians are nondegenerate by positive curvature. These facts persist at sufficiently small \(\rho\) over the compact parameter set. Nonstationary microlocal pairing handles all remaining points, including glancing, with rapid decay after division by the kernel prefactor. The shadow stationary point also has rapid decay. Stationary phase gains \(k^{-(n-1)/2}\) on the illuminated patch, canceling the kernel power times the \(k\) from \(q\). This yields (2). On the rays under consideration \(|a-b|=2\beta\ge2\delta\) and \(N=a+O(1/r)\), uniformly since \(K\) is bounded. Choosing one large \(R\) ends the ray estimate. [Simplex argument for the physical layer](simplex-illuminations-for-a-positively-curved-wall.md) · [Explicit three-dimensional ray check](../Schiffer_Ansh/scratchpad/reflected-ray-audit.md)

No point of such an open ray can lie in \(D\). Otherwise the last intersection with \(D\) is a point in the exterior of \(K\) approached along the ray from the unbounded common exterior. Rellich's lemma and unique continuation give equality of the total fields there, and the Dirichlet trace of \(D\) forces the true total to vanish at that point.

## Support planes and the quadratic normal depth

Write \(h(e)=\max_K e\cdot x\). For a unit \(e\) with \(e\cdot b\le-\eta\), take any \(x\) with \(e\cdot x>h(e)\). The backward ray \(x-sb\), \(s\ge0\), misses \(K\). Minimizing \(b\cdot y+|x-y|\) on \(K\) gives a unique illuminated reflection point \(y\). An interior minimizer would lie on the backward ray. Two minimizers would place one in the interior by strict convexity. At the boundary minimizer the nonzero gradient is an inward normal, giving the stated reflection law. Since \(e\cdot(x-y)>0\), its ray direction satisfies \(e\cdot a>0\). The identity \(a=b+2\beta\nu(y)\) implies \(\beta>\eta/2\). The preceding ray exclusion proves \(h_D(e)\le h(e)\). Choosing the sign of \(b=\pm d\) gives this exact bound for every \(|e\cdot d|\ge\eta\).

For \(x=p+t v\in D\setminus K\), \(v=\nu(p)\), testing \(e=v\) shows \(|v\cdot d|<\eta\). Choose \(e\) with \(|e\cdot d|=\eta\) by changing the latitude of \(v\) at fixed longitude. Then \(|e-v|\le C\eta\) and \(e\cdot v\ge1/2\). The positive curvature of \(K\) gives a smooth support function and the support point formula \(p=h(v)v+\nabla_S h(v)\). Hence the function \(e\mapsto h(e)-e\cdot p\) vanishes to second order at \(e=v\), with uniformly bounded Hessian. Therefore
\[
 \tfrac12 t\le t\,e\cdot v\le h(e)-e\cdot p\le C_K\eta^2.
\]
This proves (1). The inverse Gauss map has bounded Jacobian and derivative, so the boundary belt has area \(O_K(\eta)\) and lies within \(O_K(\eta)\) of \(\Gamma_d\). Normal coordinates up to depth \(C_K\eta^2\) have bounded volume Jacobian. Multiplying the two estimates gives the \(O_K(\eta^3)\) bound. In the plane the belt consists of two disjoint arcs of length \(O_K(\eta)\), whose normal collars stay separated.

## Connected competitors and the count of detached additions

At a nonanalytic point strictly illuminated by either sign, take a small compact wall patch with \(\beta\ge\delta>0\). The reflected rays fill an exterior collar and connect it to infinity avoiding both solids. If the rival omits the marked point, its total field extends analytically through a neighborhood and vanishes on the true wall there. The true physical conormal is \(e^{ikb\cdot p}(2ikb\cdot\nu(p)+O(1))\). A real phase of the rival field thus has a nonzero gradient at the mark, and its local analytic zero graph would make the true wall analytic. It follows that the mark belongs to \(D\) and is on \(\partial D\), since the exterior collar is free of rival material. Locally \(D\) is on the inside of the true wall, and the two tangent planes and exterior orientations agree. Same-side contact in the accessible exterior identifies the whole connected true wall with a rival boundary component. Connectedness of the rival exterior fills the inside of this component, and its same-sided boundary neighborhoods separate \(K\) from all other material. This proves that the single illuminating sign already identifies \(K\) against every connected rival. [Same-side contact and propagation](../Schiffer_Ansh/scratchpad/contact-audit.md) · [Earlier marked planar result](../Schiffer_Ansh/scratchpad/illuminated-rays.md)

For the count at fixed \(k\), put \(Z=\{x\notin K:U_K(x;k,d)=U_K(x;k,-d)=0\}\). Each connected component \(H\) of the open set \((\mathbb R^n\setminus K)\setminus Z\) that meets any detached material interior lies wholly in that material. Indeed, since \(K\subset D\) and the exterior of \(D\) is connected, the measured fields agree throughout that exterior. Every detached boundary is contained in \(Z\) and cannot cross \(H\). Each selected \(H\) is bounded and a positive distance from \(K\), even though this distance may vary with \(H\) and \(k\).

On \(H\) the real part of the \(d\)-total is nonzero as a function by analytic continuation and its incident behavior at infinity. It vanishes on \(\partial H\). Its restriction belongs to \(H^1_0(H)\) even for an irregular \(H\). The positive and negative truncations at height \(\epsilon>0\) have compact support in \(H\) and converge in \(H^1\) to the corresponding signed parts. Thus \(k^2\) is a Dirichlet eigenvalue of \(H\), and Faber–Krahn gives \(|H|\ge c_n k^{-n}\). All selected \(H\), even from different candidates, are mutually disjoint or equal and lie in the common region (1). Their total number \(m(k)\) is at most \(C_K\eta^3 k^n\) once \(k\ge k_\eta\). Taking \(\eta\) arbitrarily small gives \(m(k)=o(k^n)\). The joint zero set has empty interior. Regular closedness therefore recovers each candidate from \(K\) and the closures of its selected \(H\), proving the candidate count. Every detached component contains at least one selected \(H\).

## The remaining grazing case

The two closed forward shadows \(K+[0,\infty)d\) and \(K-[0,\infty)d\) intersect exactly in \(K\), since every line parallel to \(d\) intersects a convex body in an interval, a point, or the empty set. Every **fixed** protruding rival is therefore excluded for all sufficiently large \(k\). Uniform exclusion across all protruding rivals would require control as the illuminating reflection points approach glancing.

Indeed, for a fixed incidence margin \(\delta>0\) and \(p_0\in\Gamma_d\), there is a neighborhood of \(p_0\) missed by all open reflected rays with \(\beta\ge\delta\) for either sign. Otherwise use compactness of the source points and bounded ray lengths near \(p_0\) to obtain \(p_0=y+sa\). If \(s>0\), this lies strictly in the exterior supporting halfspace at \(y\), which excludes \(p_0\in K\). If \(s=0\), then \(y=p_0\), contradicting \(\beta\ge\delta\). Arbitrarily small detached balls fit in the exterior portion of this missed neighborhood. These balls illustrate the unresolved geometry of the ray test. No field zeros or physical ambiguity are asserted for them. The all-frequency result with a generically selected second direction is available separately. [Countable exceptional set for the second direction](protruding-rivals-angular-configurations.md)
