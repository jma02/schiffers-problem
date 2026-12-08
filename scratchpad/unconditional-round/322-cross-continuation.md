# Every transverse two-disk threshold has a physical gap

Let two planar closed disks converge, after common rigid motions, to disks \(A,B\) of positive radii whose boundary circles meet transversely at two points. Set \(O=(A\cup B)^\circ\). If \(k^2=\lambda_3(O)\), there is a neighborhood of this limiting disk configuration and wavenumber in which **no two distinct sound-soft obstacles enclosed in their respective disks have the same full far field for one incident traveling plane**. The neighborhood is uniform in the incidence. Bounded regular closed solids with connected exteriors and the variational Dirichlet condition suffice.

The proof uses one bounded native chamber, even when only one side of the comparison supplies such a chamber. The conclusion holds for unequal disks, for a threshold of arbitrary multiplicity, and without classifying its reflection parity. In particular a compact family of transverse minimizing configurations for the geometric three-mode test admits a uniform strict physical gap. The argument does not evaluate the gap. [Earlier simple odd threshold](321-critical-disks.md)

## One uniform margin for all radius ratios

For \(0<q\le1\), define
\[
  T(q)=\min_{0\le d\le1+q}\sqrt{\lambda_3^D(O_{1,q,d})},
\]
where \(O_{1,q,d}\) is the interior of the union of the closed unit disk and a radius-\(q\) disk with centers at distance \(d\). At wavenumber one, \(T(q)\) is exactly the first larger radius at which three modes can fit for this ratio, optimizing over both disk locations. At \(q=1\) the numerical certificate gives \(3.345<T(1)<3.349\). [Equal-disk certificate](322-equal-certificate.md)

**Every distinct planar matching pair obeys the same positive margin.** There is a dimensionless \(\epsilon>0\) such that for any two independently chosen enclosing disks of radii \(0<R_1\le R_2\) about the respective candidates,
\[
                         kR_2 > T(R_1/R_2)+\epsilon .                 \tag{2}
\]
In particular the disks may be the minimum enclosing disks. This comparison concerns the spectral threshold optimized over disk positions. The local theorem above separately controls the actual placement near each transverse threshold.

To see this, scale to \(k=1\) and put \(j=j_{1,1}\). For each \(q>0\) the threshold \(T(q)\) is strictly less than \(j\). A transverse overlap strictly enlarges the unit disk as a connected Dirichlet domain, so its third eigenvalue is strictly less than the unit disk's third eigenvalue \(j^2\), by strict domain monotonicity. When the smaller disk is contained in the larger, the third eigenvalue is exactly \(j^2\). The externally tangent limit also has third eigenvalue \(j^2\): its open disks have independent Dirichlet spaces, and the smaller disk contributes at most one eigenvalue strictly below \(j^2\). Thus every minimizing placement is transverse.

On a compact positive range of \(q\), the first three eigenvalues depend continuously on \(q,d\). For the upper bound approximate a finite test space by smooth compactly supported functions. For the lower bound use normalized eigenfunctions extended by zero, weak \(H^1\) and strong \(L^2\) compactness in a common disk. The limiting union has Lipschitz boundary except at possible external tangency, where a point of zero \(H^1\) capacity can be removed to give the direct sum of the two disk spaces. Containment gives an ordinary disk. Minimizing over \(d=(1+q)t\), \(0\le t\le1\), proves continuity of \(T(q)\).

If (2) failed for every positive margin, matching pairs would have larger radii \(R_{2j}=T(q_j)+o(1)\). The lower inequality \(R_{2j}\ge T(q_j)\) is the three-trial comparison. For all large \(j\), \(R_{2j}<j+1\). The ratios must exceed \(1/3\), since otherwise the smaller native radius is at most \((j+1)/3<2.3006\), where one wave determines that solid even against an arbitrarily large rival. Pass to a convergent subsequence of ratios and rescaled center distances. The limit achieves the spectral minimum for its positive radius ratio, hence is transverse and has \(\lambda_3=k^2\) in physical units. The local theorem excludes such a sequence. Decreasing the resulting uniform margin once yields the strict version (2). [Uniform true-obstacle-only radius](315-native-radius.md)

The numerical size of \(\epsilon\) is unknown. Since \(T(q)\le j\) at every ratio, this argument still allows matching pairs when the larger obstacle is sufficiently large. If three modes are already strictly below the measurement frequency, the min–max step need not select a threshold eigenfunction. In that case a chamber need not fill the disk union, and the proof supplies no circular arc on which to impose its corner test.

## The limiting fields meet along one exposed rim

Suppose a contrary sequence exists and scale its wavenumbers to the fixed limiting \(k\). Pass to a subsequence of directions. Write \(G_j\) for the unbounded joint exterior and \(K_j=\mathbb R^2\setminus G_j\). The exterior of the disk union belongs to \(G_j\). Regular closedness and comparison on \(G_j\) give a bounded complex-nonzero chamber \(C_j\subset K_j\) of one of the two native fields \(U_j\). Choose this side consistently by passing to a subsequence and call its limiting disk \(A\). Indeed one solid contains material in the open fluid of the other. On any connected nonzero component there, the exterior agreement, component projection and division by the nonzero native field give a local Sobolev indicator of \(G_j\), hence a constant. The component meeting an open ball of that material misses \(G_j\). [Rough discrepancy](314-exterior-phase-volume.md)

The quadratures of \(U_j\) and its modulus on \(C_j\), extended by zero, span three independent real Dirichlet trials of energy at most \(k^2\). Normalize a linear combination \(g_j\) to unit squared norm and make it perpendicular to all strict lower modes of \(O\), of which there are at most two. Compactness in a fixed enclosing disk gives strong \(L^2\) convergence to a unit \(g\in H^1_0(O)\), as \(O\) is Lipschitz. The limiting Rayleigh quotient is exactly \(k^2\) by orthogonality, so \(g\) is a real eigenfunction at \(k^2\). In particular \(g\ne0\) almost everywhere in \(O\), and
\[
                        |O\setminus C_j|\longrightarrow0.
\]
Indeed \(\int_{O\setminus C_j}g^2\to0\) by strong convergence. Split off the sets \(\{|g|\le\epsilon\}\) and let \(\epsilon\downarrow0\).

On compact sets outside \(A\), the \(U_j\) converge smoothly along a subsequence to a traveling plane plus an outgoing field \(U\). On an interior ball of \(B\setminus A\) where \(U\) and its current are bounded away from zero the whole ball lies in \(C_j\) eventually. The shifted energy of the modulus is therefore bounded strictly below zero by the integral of the squared current divided by \(|U_j|^2\). The shifted energy of \(g_j\) tends to zero, so the coefficient of the modulus tends to zero. The two quadratures have a positive definite local Gram matrix by their independence at infinity. Their coefficients are bounded, and passage to the limit gives \(g=\Re(cU)\) on the ball for one \(c\ne0\). This identity continues throughout the connected crescent \(B^\circ\setminus A\). These steps use the all-size planar exterior collar bound and the existing quadrature promotion proof. [Collar compactness](191-all-size-planar-list.md#compactness-on-any-fixed-exterior-collar) · [Promotion and modulus identity](321-critical-disks.md)

The common field on \(G_j\) is the variational Dirichlet field of \(K_j\). For the zero trace, localize the two zero-extended totals. Their minimum modulus multiplied by the unit phase of the first is Sobolev and vanishes quasi-everywhere on both solids. This follows also by using \(U_1/(|U_1|+\varepsilon)\), since the multiplier modulus is at most \(|U_1|\). Projection to the component \(G_j\) agrees there with the common total. [Filled joint exterior](../one-chamber-nested-reduction.md)

The exterior Dirichlet spaces for \(K_j\), truncated on a fixed enclosing circle with free outer trace, converge in the variational sense to the corresponding space for \(\overline O\). Every bounded sequence of their zero extensions has a weak \(H^1\), strong \(L^2\) subsequential limit zero on \(O\), since the extensions vanish on \(C_j\) and \(|O\setminus C_j|\to0\). The limiting exterior has a Lipschitz boundary, giving its Dirichlet trace. Conversely smooth tests supported away from \(\overline O\), allowed to reach the truncation circle, eventually miss \(K_j\), which lie in the moving closed disk union. Such tests are dense. With the exact outgoing exterior Dirichlet-to-Neumann operator on the circle, the Gårding inequality and uniqueness on the limiting connected exterior bound the solutions uniformly. A normalized unbounded sequence would converge weakly to a homogeneous radiating solution, and strong interior \(L^2\) and compact outer \(L^2\) trace convergence in the Gårding estimate would contradict unit norm. Passing to recovered tests identifies the exterior limit as the physical union total \(U_O\). In particular it has finite energy up to the two corners. On the exterior of \(\overline O\), \(U=U_O\), by the common exterior values. Thus \(g\) in \(O\) glues to \(h=\Re(cU_O)\) outside \(O\) across the exposed arc \(\partial B\setminus A\), because both there are restrictions of the same free analytic field \(\Re(cU)\). Both functions have zero trace on their respective sides of the other exposed arc \(\partial A\setminus B\).

## Only three angles survive the first corner term

At either intersection point the glued real function is a finite-energy solution on a disk cut along one circular half-arc, with zero Dirichlet values on both lips. The other exposed circular half-arc is an interior zero. A Möbius coordinate \(z\) sends this corner to \(0\), the other to infinity, and both full circles to lines. Choose orientation, rotation and scale so the slit is the positive real ray, the exterior sector is \(0<\arg z<\beta<\pi\) and the image of physical infinity is \(e^{i\delta}\), \(0<\delta<\beta\). Each original disk exterior maps to a half-plane through the origin containing the image of physical infinity. Their intersection is the indicated convex sector. A reflection of the physical coordinates, if necessary, fixes its orientation. The inverse is \(F(z)=x_0+D z/(1-a z)\), where \(a=e^{-i\delta}\) and \(D\ne0\). Put \(z=w^2\). The upper half \(w\)-disk carries a Dirichlet solution \(V\) on a straight diameter with an additional zero ray \(\arg w=\gamma=\beta/2\). It satisfies
\[
      \Delta V+4t |w|^2 |1-a w^2|^{-4}V=0,\qquad t=k^2|D|^2>0. \tag{1}
\]
The lift has finite Dirichlet energy by conformality, and finite squared norm by angular Poincaré from the zero lip traces. The point at the tip has zero capacity, so the weak equation and zero boundary condition extend there. Local Dirichlet regularity first gives smoothness up to the diameter. Analytic boundary regularity there gives a convergent Taylor series on a full neighborhood. This series solves (1) across the diameter by the real-analytic identity theorem. [Slit lifting and removability](119-measured-slit.md) · [Morrey, analyticity at the boundary](https://doi.org/10.2307/2372831)

The first nonzero Taylor term is proportional to \(|w|^l\sin(l\arg w)\) for a positive integer \(l\). Thus \(n=l\beta/(2\pi)\) and \(m=l-n\) are positive integers. The exterior has \(n\) local sign sectors and the interior has \(m\), with \(m>n\). The angular zeros of the leading harmonic are simple, giving \(m-1\) interior nodal half-arcs at this corner. Both boundary zeros and the internal zero ray are exact, so there are no additional roots accumulating in their tangent sectors. The same argument gives indices \(m_+,m_-\) at the two corners.

The finite nodal graph of \(g\) on the Jordan domain \(O\) has at most three sign domains by Courant, placing \(g\) first in its eigenspace. Indeed, from four sign domains one could combine restrictions to three of them to annihilate the at most two strict lower modes. The combination attains the threshold Rayleigh quotient and hence is an eigenfunction, although it vanishes on the fourth open domain. Unique continuation excludes this. The graph's finiteness follows from the preceding corner expansions, interior analyticity, and analytic continuation of the Dirichlet field across the two smooth open arcs. Collapse the boundary to a vertex in the quotient sphere and include a degree-two mark on each vertex-free nodal loop. All interior vertices have degree at least two. Euler's formula gives at least \(1+(m_++m_--2)/2\) complementary domains, since the boundary vertex has at least \(m_++m_--2\) incident half-edges. Therefore one corner has \(m\le3\). At that corner the only pairs \((m,n)\) are \((2,1),(3,1),(3,2)\), giving
\[
             \beta\in\{2\pi/3,\ \pi/2,\ 4\pi/5\}.
\]
In the last case every corner has \(m\ge3\), so both have \(m=3\) and there are exactly three nodal domains. [Nodal-graph count](../../Schiffer_Ansh/scratchpad/soft-conical-contact-leakage.md)

## The local equation excludes the three possibilities

Equation (1) is invariant under \(w\mapsto-w\). Take the component of the analytic extension with the parity of its leading degree \(l\). The whole lines through the diameter and the interior zero ray are zeros by analyticity, so this parity component still vanishes on both rays and has the same leading term.

For \(\beta=\pi/2\), \(l=4\) at the selected corner. The even part descends through \(z=w^2\) to a single-valued finite-energy solution across the punctured plane neighborhood. Its singularity is removable, so in physical coordinates there is a nonzero ordinary analytic Helmholtz solution vanishing on both orthogonally crossing circles. This contradicts the single-positive-order fourth-degree compatibility for two genuine circles. In the straight-circle coordinate it requires \(\partial_{xy}|F'|^2(0)=0\), while \(\Re a\,\Im a\ne0\) gives a nonzero mixed derivative. [Orthogonal circular crossing, Experiments 2–3](../../Schiffer_Ansh/scratchpad/orthogonal-crossings.md)

For \(\beta=2\pi/3\) take \(l=3\) and for \(\beta=4\pi/5\) take \(l=5\). Normalize the leading homogeneous polynomial to \(\Im(w^l)\). At each following degree \(N=l+2,l+4,\ldots,3l\), write the polynomial as \(\sum_p c_p w^p\bar w^{N-p}\). The potential has the convergent expansion
\[
 4t\sum_{b,c\ge0}(b+1)(c+1)a^b\bar a^c w^{2b+1}\bar w^{2c+1}.
\]
A coefficient of \(w^q\bar w^{N-4-2b-2c-q}\) at degree \(N-4-2b-2c\) therefore contributes to the coefficient at \(p=q+2b+2\) at degree \(N\) by the multiplier \(-t(b+1)(c+1)a^b\bar a^c/[p(N-p)]\). This uses \(\Delta=4\partial_w\partial_{\bar w}\) and determines all mixed coefficients. The pure coefficients are conjugates. Zero at angle zero fixes their real part. The trace at \(\gamma\) fixes the imaginary part when \(\sin(N\gamma)\ne0\). At \(N=3l\) that sine first vanishes after the leading degree, so the residual trace must already vanish. The verifier encloses each coefficient of the resulting polynomial in \(t\) separately.

At \(l=3\) the residual is \(t A\), with \(A>0.036\) for the whole \(0\le\delta\le\beta\). At \(l=5\) it is \(t A+t^2 B\), with \(A>0.007\) and \(B>0.00048\) on \(0.37\le\delta/\beta\le0.63\). These positive residuals contradict the additional zero ray.

For \(l=5\) the three nodal domains each have first eigenvalue \(k^2\). Consequently \(k^2|O|\ge3\pi j_{0,1}^2>54.28\) by Faber–Krahn. If \(R\) is the larger radius, disk inclusion and \(\lambda_3(O)=k^2\) give \(kR\le j_{1,1}<3.833\). Write \(d=\min(\delta,\beta-\delta)\), \(d'=\beta-d\). The two exposed arcs have central half-angles \(\pi-d,\pi-d'\), as follows from the inscribed-angle formula at the two circle intersections, or by mapping the positive real ray back under \(F\). More explicitly the tangent argument of \(F'(s)=D/(1-a s)^2\) on that ray varies in magnitude by \(2(\pi-\delta)\), and applying the same calculation to the other ray gives \(2(\pi-\beta+\delta)\). The ratio of smaller to larger radius is \(r/R=\sin d/\sin d'\) from their common chord. Thus
\[
  |O|/R^2=s(d)+(\sin d/\sin d')^2 s(d'),\qquad
               s(v)=\pi-v+\tfrac12\sin(2v).
\]
Here each circular segment is the portion of its disk cut off by the common chord on the exposed side. At fixed \(R,\beta\) the union grows by inclusion as \(d\) increases to \(\beta/2\). In fact \(r/R\) increases and the center separation is \(p(r)=(R^2+r^2+2Rr\cos\beta)^{1/2}\), with \(|p'(r)|<1\). At \(d=0.37\beta\) the formula gives \(3.833^2|O|/R^2<54.14\). It follows that the excluded imbalanced range \(d\le0.37\beta\) cannot accommodate the three nodal domains. Together with the two local checks, this proves the theorem.

## Reproducible interval check

The [corner certificate](322-circular-corners.py) uses the existing outward-rounded interval arithmetic and its Taylor enclosures for trigonometric and Bessel functions. Each vector index encloses one **closed** subinterval, including both endpoints. For the lower root bound \(j_{0,1}>2.4\), the alternating series gives \(J_0(2.4)>0\) and \(2J_1(x)/x\ge1-x^2/8>0\) on \(0<x\le2.4\). The verifier also checks \(J_1(3.833)<0\) to bound its first positive zero from above. The checked lower endpoints of the three compatibility coefficients are 0.03702679, 0.00835492 and 0.00049731. [Interval arithmetic](../soft_disk_cert_ia.py)

To replay from the repository root, run

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/322-circular-corners.py
~~~
