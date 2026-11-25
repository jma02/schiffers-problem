# Finitely many exceptional dilations even when the single incidence can vary

Let \(D\) be any nonempty admissible sound-soft obstacle in \(\mathbb R^n\), \(n\ge2\), and fix \(k>0\). Pick any center \(c\) strictly inside the convex hull of \(\bar D\) and write \(D_s=c+s(D-c)\). There is a **finite** set \(S(D,k,c)\subset(0,\infty)\setminus\{1\}\) such that for each \(s\ne1\) outside it, **every individual real incident plane wave** distinguishes \(D\) and \(D_s\). The full complex column on any open observation aperture suffices. The selection of the exceptional scales is independent of the incident direction. The material need not contain \(c\), the obstacles need not be star-shaped, and the material sets can overlap without either containing the other.

In fact there are only finitely many pairs \((s,z)\) with \(s>0,\ s\ne1\) and complex plane-wave direction \(z\in Q=\{z\in\mathbb C^n:z\cdot z=1\}\) at which the columns agree. The result concerns a fixed reference \(D\) and its own scaled copies. It leaves open whether the finite real exceptional set is empty.

## Analytic projection when the convex hulls have positive clearance

Consider first two real-analytic finite-parameter families of admissible shapes \(K_t,D_t\) at fixed \(k\), with \(t\) in a connected real analytic parameter manifold \(T\). In charts it suffices that each obstacle be deformed by its own real-analytic family of \(C^2\) diffeomorphisms. Assume

\[
 \operatorname{conv}\bar K_t\ \subset\
       \operatorname{int}(\operatorname{conv}\bar D_t) .
\]

Then the set of real \(t\) for which there is a coincident full column at **any complex incidence** is locally a real analytic subset of \(T\). If it omits one parameter, it has empty interior, and on a connected parameter interval it is locally finite. This does not require analytic boundaries or a smoothly varying comparison domain.

To see why complex roots cannot escape near any real parameter \(t_0\), let \(e=-\operatorname{Im}z/|\operatorname{Im}z|\), \(\tau=|\operatorname{Im}z|>0\). Choose \(x\) at the outer support of \(D_t\) in that direction. Its distance to \(K_t\) is at least a fixed \(\eta>0\) near \(t_0\), since all support gaps have this common lower bound by compactness and Hausdorff continuity. At a column coincidence, the total field of \(K_t\) vanishes at \(x\): its outward support ray enters the unbounded common exterior, where Rellich gives equality. On the inner wall the incident trace has \(H^{1/2}\) norm at most \(C(1+|z|)e^{k\tau h_{K_t}(e)}\), as follows already by its tangential \(H^1\) bound. At the support points, evaluation of the scattered solution has a uniform bound times the datum norm. For instance truncate on a common sphere, pull back the exterior Dirichlet problem for \(K_t\), use its locally bounded inverse, and use interior estimates in free balls about the separated support points. All the shapes and evaluation points are in a fixed bounded set locally in \(t\). Comparing this bound to the incident modulus yields

\[
       e^{k\tau\eta}\le C(1+|z|),\qquad |z|^2=1+2\tau^2.
\]

Thus the complex directions are in a common compact subset of \(Q\). A sharper support inequality uses the total variation of the exterior Dirichlet Poisson kernel. [Support-point proof](single-complex-root-unitary-model.md)

In a complex neighborhood of \((t_0,z_0)\) the true far-field difference is holomorphic in \(t,z\), including when the two families overlap, by separate fixed-domain pullback and analytic inverse perturbation. Its common-zero set over all receiver evaluations is a complex analytic set there. Explicitly, at a point take finitely many evaluations generating the ideal in the Noetherian ring of holomorphic germs. In a smaller representative, each irreducible branch of their common zero set passes through the point and has connected regular locus. Every other receiver vanishes on its germ, hence on that entire branch by identity continuation. All receivers are defined on a common neighborhood because of the holomorphic forward map into continuous far fields.

The fiber above real \(t_0\) is finite. Indeed at each distinct complex root the physical total of one obstacle restricts to a Dirichlet eigenfunction on a single fixed nonempty comparison component. Finite lists of restrictions are independent by unique continuation and independence of distinct exponential plane waves modulo decaying fields. [Complex direction count](complex-incidence-collision-ideal.md)

Take small disjoint coordinate balls in \(Q\) around the roots with no root on their boundaries. For \(t\) in a sufficiently small *complex* parameter neighborhood no zero meets any such boundary. This follows from compactness of the boundary and local continuity of finitely many nonzero receiver witnesses covering it. Inside each ball the projection of the common-zero set to that neighborhood is proper, since its closure misses the vertical boundary. Its image is a complex analytic set by Remmert's proper mapping theorem. The empty fiber requires no such ball. For real \(t\) near \(t_0\) the finite union of these images accounts for **all** roots: otherwise compactness of the possible directions just proved would give an unaccounted root at \(t_0\). Intersect the finite union with the real slice to obtain the assertion. No compactness of all directions over *complex* shape parameters was used. [Remmert's theorem, §5.3](https://www.math.uwo.ca/faculty/adamus/teaching/9607B2025/CAGI.pdf)

## A small scaled obstacle distinguished at every complex incidence

Take a fixed compact admissible \(K\), an arbitrary \(c\in\operatorname{int}(\operatorname{conv}\bar D)\), and the small obstacle \(c+sK\). The claim is that \(D\) and \(c+sK\) have distinct columns at every complex incidence for sufficiently small \(s>0\). The convex support gap and the distance from all support points \(x\) to \(c+sK\) are bounded below by a constant \(\eta>0\), uniformly in \(e\). At \(z=b-i\tau e\) the scaled incident trace \(f(y)=\exp(ikz\cdot(c+sy))\) satisfies

\[
 \|f\|_{H^{1/2}(\partial K)}
     \le C(1+s|z|)\exp(k\tau h_{c+sK}(e)).
\]

For \(n\ge3\) solve for the outgoing field of the small obstacle using its single layer, in scaled coordinates, at wavenumber \(sk\). The Laplace single layer on the fixed smooth wall is invertible \(H^{-1/2}\to H^{1/2}\), also for several disjoint solid components, by its positive energy and ellipticity. The rescaled Helmholtz layer tends to it in this operator norm as \(s\) tends to zero by its less singular kernel expansion. Thus the density \(\sigma\) is bounded in \(H^{-1/2}\) by \(C\|f\|_{H^{1/2}}\). In physical coordinates the potential at \(x\) uses the separated smooth kernel \(s^{n-2}\Phi_k(x-c-sy)\). Its modulus is at most \(Cs^{n-2}\|f\|_{H^{1/2}}\), uniformly at the supporting points.

For \(n=2\) the rescaled boundary operator is \(S_0+C_s P+R_s\), where \(S_0\) is the logarithmic single layer, \(P\sigma=(\int\sigma)1\), \(C_s=-(2\pi)^{-1}\log s+O(1)\) and \(\|R_s\|_{H^{-1/2}\to H^{1/2}}\to0\). The augmented limiting map

\[
    (\sigma,b)\longmapsto (S_0\sigma+b,\ \int\sigma)
\]

is Fredholm of index zero and injective. In its kernel the bounded zero-charge logarithmic potential tends to zero at infinity and equals the constant \(-b\) on every wall. Kelvin inversion and the maximum principle on the bounded inverted exterior force this constant to be zero. Interior uniqueness and the layer jump give \(\sigma=0\). Thus the nearby augmented system using \(R_s\sigma\) in the first row and \(\int\sigma-b/C_s\) in the second row is uniformly invertible. Its solution for \((-f,0)\) satisfies \(\|\sigma\|_{H^{-1/2}}+|b|\le C\|f\|_{H^{1/2}}\). At a separated physical support point, the layer kernel is \(\Phi_k(x-c)+O(s)\) in \(H^{1/2}\) as a function of the source variable. The first term costs only \(C|b/C_s|\) since it is constant on the whole scaled wall. Hence the outgoing field has modulus \(\le C(|\log s|^{-1}+s)\|f\|_{H^{1/2}}\). [Scaled logarithmic layer and augmented inverse](../Schiffer_Ansh/scratchpad/soft-nested-all-frequency-pair.md)

Write \(g(s)=s^{n-2}\) in \(n\ge3\) and \(g(s)=|\log s|^{-1}+s\) in \(n=2\). Cancellation at the support point would require

\[
         1\le Cg(s)(1+s|z|)e^{-k\tau\eta}.
\]

The factor multiplying \(Cg(s)\) is uniformly bounded over all \(\tau\ge0\) and \(0<s<1\), including the real case \(\tau=0\) where any \(e\) may be used. Since \(g(s)\to0\), the asserted simultaneous distinction follows.

## Applying the projection to all dilations

Translate the center \(c\) to zero. Some \(r>0\) satisfies \(B_r\subset\operatorname{conv}\bar D\). Thus \(h_D(e)\ge r\) in every direction. On \(0<s<1\) the hull of \(D_s\) is strictly inside that of \(D\), and the small-scale result provides an open root-free range. The projected analytic subset of \((0,1)\) is locally finite. On \(1<s<\infty\) exchange the roles of the shapes for the hull comparison. This time at every support point of \(D_s\) one has \(|x|\ge sr\). Its Poisson-kernel total variation for the fixed obstacle \(D\) tends uniformly to zero with \(s\to\infty\). Inequality (2) of the [support-point proof](single-complex-root-unitary-model.md) excludes every complex incidence for all sufficiently large \(s\), so the projected analytic subset of \((1,\infty)\) is locally finite too.

No complex exceptions can accumulate at \(s=1\). For a sufficiently small fixed \(\epsilon>0\), both \(D,D_s\) contain the \(\epsilon\)-erosion of \(D\) and are contained in the \(\epsilon\)-outer parallel of \(D\), for all \(s\) sufficiently close to one. This follows from uniform closeness of the dilation and its inverse on a common enclosing ball. The exterior of the closed outer parallel is connected by the tubular neighborhood theorem for the compact \(C^2\) wall, and thus lies in the unbounded common exterior. Every nonempty comparison component is consequently in the difference of the two parallel sets, whose volume tends to zero with \(\epsilon\). Faber–Krahn makes its first Dirichlet eigenvalue greater than \(k^2\). A matching nonzero complex plane wave would give a nonzero Dirichlet eigenfunction there, contradicting the bound. The small and large scale exclusions and local finiteness now leave only finitely many scales in total. Their individual complex incidence fibers are finite.

There is also a quantitative statement near the identical scale for real incidences. Differentiation under the dilation gives an outgoing field with Dirichlet value \(-p(x)\partial_\nu U_D(x,d)\), \(p(x)=x\cdot\nu(x)\). If its far field vanished, Rellich would force this boundary trace to vanish. The speed \(p\) is nonzero on a nonempty open patch by \(\int_{\partial D}p=n|D|>0\). Vanishing of the conormal there violates Cauchy uniqueness. Thus the far-column derivative is nonzero at every \(d\). By joint continuous differentiation in \(s\) and compactness of the real incident sphere, its norm has a positive minimum at \(s=1\), and uniform Taylor expansion yields a lower bound \(c_1|s-1|\) on the relative far-column norm for all real \(d\) nearby.

More generally take **two different** templates under relative translation, rotation or deformation in a connected real-analytic family meeting the strict hull condition. A single parameter at which the solids have disjoint closures suffices for the root-free anchor whenever their common exterior is connected. Indeed the two total fields then glue to an entire solution on the union of their individual exteriors, which is all of space. Its scattered part is entire and outgoing, hence zero, incompatible with the nonvanishing incident exponential on the wall. This criterion can be used through subsequent tangencies, intersections and changes of topology of the common exterior as long as the support gap persists. It gives all-directions pairwise distinction away from a proper analytic subset, without prescribing the exceptional parameters or proving they are absent.
