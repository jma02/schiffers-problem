# Willmore energy and wall area of a buried rival at the first ball dipole

In dimension three let \(S=\partial B_1\). Write
\[
     {\cal W}(\Sigma)=\tfrac14\int_\Sigma |\mathbf H|^2\,dA
\]
with \(\mathbf H\) the sum-of-principal-curvatures mean curvature vector. A round sphere has energy \(4\pi\). Consider smooth closed solid rivals \(K_j\subset B_{1+o(1)}\), with embedded boundaries \(\Sigma_j=\partial K_j\). Suppose their Dirichlet spaces converge in Mosco sense to the space for the spherical screen \(S\) and \({\rm cap}(K_j\cap F)\to0\) for each compact \(F\Subset B_1\). Both properties hold for distinct matches of rough two-sided-squeezed hosts at the ball's first dipole frequency. [Screen and capacity theorem](sphere-screen-threshold-audit.md)

**Threshold.** If \(\sup_j{\cal W}(\Sigma_j)<\infty\), every subsequential limit of their boundary varifolds is \(m\) copies of \(S\), where \(m\) is a positive even integer. In particular
\[
     \liminf_j |\Sigma_j|\ \ge 8\pi,\qquad
     \liminf_j {\cal W}(\Sigma_j)\ \ge 8\pi.
\]
The first inequality requires the curvature-energy bound. The second has the same conclusion without that hypothesis, by restricting to any subsequence of bounded energy if the liminf is finite. Thus each fixed Willmore cap \(8\pi-\delta\), \(\delta>0\), gives a uniform one-wave uniqueness neighborhood of the first dipole for all rivals satisfying that cap. A fixed area cap \(8\pi-\delta\) together with any fixed finite Willmore cap works as well. No genus, component-count, star center or minimum wall separation is assumed. The reference squeeze and dimensions are those in the [three-dimensional sign theorem](three-dimensional-signs.md). At sphere radius \(R\) the area threshold is \(8\pi R^2\) and the Willmore threshold is \(8\pi\).

## Compactness and the local estimates

The material volumes tend to zero: use the Sobolev isocapacitary inequality on every fixed concentric inner ball, and then shrink the outer annular volume. This concerns the volume of the **solid** \(K_j\). The fluid that it nearly encloses can occupy almost the entire unit ball. For every \(p\in S\) there are wall points \(p_j\to p\). If a subsequence had no material in a ball about \(p\), a smooth test of nonzero sphere trace supported there would contradict the weak Mosco condition. Thus there are material points approaching \(p\); the outer containment gives nearby points outside the solid, hence nearby wall points.

First variation for each individual smooth compact surface has no boundary term, even if the solid has many components. Testing with the position vector times a fixed cutoff equal to one on the common support gives
\[
   2|\Sigma_j|=-\int_{\Sigma_j}\mathbf H_j\cdot x\,dA,\qquad
   |\Sigma_j|\le (1+o(1))^2{\cal W}(\Sigma_j).
\]
Consequently both mass and total first variation \(\int|\mathbf H_j|\le2\sqrt{|\Sigma_j|{\cal W}(\Sigma_j)}\) are uniformly bounded on the bounded-energy subsequence. Compactness on the position and tangent-plane space and Allard's closure theorem give an integral varifold limit \(V\). The estimate \(|\delta V_j(X)|\le2\sqrt{{\cal W}(\Sigma_j)}(\int |X|^2dA_j)^{1/2}\) passes to the limit for each smooth test, so \(\delta V=-\mathbf H\,\|V\|\) with a mean curvature vector in \(L^2(\|V\|)\). All integrals here are over the full closed surfaces. [Allard, Theorem 6.4](https://www.jstor.org/stable/1970868) · [White, Theorems 3.2 and 3.3](https://arxiv.org/pdf/0805.2003#page=5)

Two first-variation estimates give the support and show the limit is nonzero. On one surface set \(z=x-q\), \(s=|z|\), \(A_r=|\Sigma\cap B(q,r)|\), and \(w_r=\tfrac14\int_{B(q,r)}|\mathbf H|^2dA\).

* For any center \(q\), test with \(X=z/\max(s,r)^2\), cut off outside the compact surface. Inside \(B_r\) its tangential divergence is \(2/r^2\) and outside it is \(2|z^\perp|^2/s^4\). The inner mean curvature term is bounded by \(2\sqrt{(A_r/r^2)w_r}\); in the outer term use \(|\mathbf H||z^\perp|/s^2\le2|z^\perp|^2/s^4+|\mathbf H|^2/8\). With \(2\sqrt{bw_r}\le b+w_r\), this gives \(A_r/r^2\le\tfrac32{\cal W}(\Sigma)\).
* At an embedded wall point \(q\) test with \(X=z(\max(s,\sigma)^{-2}-r^{-2})_+\). Move \(2A_r/r^2\) to the right. The annular square \(2\int |z^\perp|^2/s^4\) absorbs the mean curvature cross term by the same inequality. At this fixed smooth point \(A_\sigma/\sigma^2\to\pi\), and the mean-curvature integral over \(B_\sigma\) tends to zero. One obtains
  \[
                            \pi\le A_r/r^2+w_r/4.                       \tag{1}
  \]
  The tests can be radially smoothed, or used first for almost every radius and passed by monotonicity. No uniform pointwise curvature bound enters.

The first estimate and the mass bound make the Newtonian potentials of the area measures \(\mu_j\) uniformly bounded: with the kernel \(|x-y|^{-1}\), integrate \(\mu_j(B(x,r))/r^2\) in \(r\), splitting at one and using the total mass in the tail. For any compact set \(F\), the restriction of \(\mu_j\) to \(K_j\cap F\) thus has Newtonian energy at most \(C\mu_j(F)\). The variational capacity bound \({\rm cap}(A)\ge\lambda(A)^2/I(\lambda)\) for positive measures carried by \(A\) gives \(\mu_j(F)\le C\,{\rm cap}(K_j\cap F)\). Therefore every limit has zero mass locally inside \(B_1\); outer containment gives zero mass outside the closed unit ball. Its support lies on \(S\).

For nonvanishing, take a weak limit \(\beta\) of the nonnegative curvature measures \(w_j=\tfrac14|\mathbf H_j|^2\,dA_j\). Choose \(p\in S\) without an atom of \(\beta\), with wall points \(p_j\to p\) as above. Pick \(r>0\) small with \(\beta(\overline B(p,2r))<2\pi\). For large \(j\), \(\overline B(p_j,r)\subset\overline B(p,2r)\), so the limiting upper curvature in the former balls is below \(2\pi\) by the weak-measure closed-set bound. Equation (1) yields \(\liminf_j|\Sigma_j\cap B(p_j,r)|/r^2\ge\pi/2\). The fixed larger closed ball therefore has nonzero limiting mass.

## Why the number of sheets is constant and even

An integral two-varifold supported in the smooth two-sphere has the sphere tangent plane at its weight-almost-every point and weight \(\vartheta\,dA_S\), with \(\vartheta\) a nonnegative integrable integer-valued function, extended as zero on any uncovered part. For every smooth tangential vector field on \(S\), extended smoothly off it, first variation gives
\[
            \int_S\vartheta\,{\rm div}_S X
                        =-\int_S \vartheta\,\mathbf H\cdot X.
\]
The right side is an \(L^1\) vector density, so \(\vartheta\in W^{1,1}(S)\). It is constant on the connected sphere. For instance composing with \(s\mapsto\sin(2\pi s)/(2\pi)\) gives an identically zero function whose weak gradient equals that of the integer-valued input. The preceding nonvanishing argument gives a positive constant \(m\).

The mod-two chains of the \(\Sigma_j\) have boundary zero, and their flat norms are bounded by the volumes of \(K_j\), which tend to zero. White's compatibility theorem applies with the uniform first-variation bound proved above. It identifies their flat limit with the mod-two chain of \(V\); thus \([mS]=0\) and \(m\) is even. All mass stays in a fixed compact ball, so \(|\Sigma_j|\to 4\pi m\) along this subsequence. The position-vector estimate gives the Willmore bound at the same limit. A sphere enclosing a fixed positive volume would not have vanishing mod-two flat norm by this argument; interior *material* capacity loss is an essential input. [White, Theorem 3.3](https://arxiv.org/pdf/0805.2003#page=5)

## What the radial measurements imply

Fix \(0<b<1\). For almost every direction \(\omega\), let \(N_{j,b}(\omega)\) count intersections of \(\Sigma_j\) with the ray at radii \(>b\). For a continuous angle test \(f\), the area formula gives
\[
 \int_{S} f(\omega)N_{j,b}(\omega)\,d\omega
 =\int_{\Sigma_j\cap\{|x|>b\}}\!
   f(x/|x|)\frac{|\nu(x)\cdot x/|x||}{|x|^2}\,dA .
\]
The limiting varifold gives zero mass to \(|x|=b\); elsewhere in the collar the integrand is a continuous function of position and tangent plane. Thus the ray counts converge weakly as measures to \(m\,d\omega\). If the shadow \(s_j=|\{N_{j,b}>0\}|\) shrinks, the average number of crossings on hit rays grows as \((4\pi m+o(1))/s_j\). In particular a uniform \(N_{j,b}\le L\) forces \(\liminf s_j\ge4\pi m/L\). For \(L=2\) the shadows occupy asymptotically the entire sphere.

There is a simpler estimate when one knows that most rays meet material in the outer collar, without a curvature bound. Except on rays tangent to the wall or already in \(K_j\) at radius \(b\), each such ray has at least two wall crossings above \(b\). Tangent-ray values have zero spherical area by the area formula or Sard's theorem. The proportion already in \(K_j\) at \(b\) tends to zero by applying the trace bound on that fixed interior sphere to small-capacity cutoffs for \(K_j\) nearby. Hence
\[
 \liminf_j |\Sigma_j\cap\{|x|>b\}|
 \ \ge\ 2b^2\liminf_j
       |\{\omega:\ r\omega\in K_j\text{ for some }r>b\}|.
\]
Taking \(b\uparrow1\) gives the double area bound if those shadows tend to full area. Screen Mosco convergence by itself does not imply that shadow hypothesis.

## An opaque screen made of vanishing area

Take a quasi-uniform \(h\)-net of \(S\) with \(O(h^{-2})\) centers and bounded overlap of their \(Ch\)-balls. Place disjoint material balls of radius \(a=h^{3/2}\) at those centers shifted inward to radius \(1-2a\). They lie strictly inside the unit ball. For a test \(v\) vanishing on a material ball centered at \(y\), the fundamental theorem of calculus on rays from \(y\) and \(\int_a^{Ch}r^{-2}dr\le 1/a\) give
\[
 \int_{B(y,Ch)}|v|^2\le C h^3 a^{-1}\int_{B(y,Ch)}|\nabla v|^2 .
\]
The scaled \(H^1\)-trace estimate on the sphere tile at that center, whose diameter is \(O(h)\), then gives a bound by \(C(h^2/a+h)\int_{B(y,C'h)}|\nabla v|^2\) for its squared \(L^2\) trace. Summing over the net shows the weak Mosco condition for the full screen. Smooth functions supported away from \(S\) give recovery by density. The material is absent from all interior compact sets for large \(j\), and its Newtonian capacity tends to that of the sphere by testing the weak limit of its equilibrium potentials. Yet total area and radial shadow are both \(O(h^{-2}a^2)=O(h)\). For isolated quasi-uniform balls with \(a=o(h)\), the geometric threshold is \(a/h^2\to\infty\): if this ratio stays bounded along a subsequence, independent cutoffs changing from zero on each ball to one at twice its radius have uniformly bounded total gradient energy \(O(h^{-2}a)\) and converge in \(L^2\) to one on a reporting neighborhood. They violate the weak Mosco condition.

Connected examples with the same conclusion result by joining the balls along an embedded spanning tree of the spherical net, drawn on the shifted sphere. An ordinary quasi-uniform triangulation permits using disjoint open edges and bounded valence. For each fixed finite tree the added tubes can be made arbitrarily thin, giving a smooth closed neighborhood of the tree containing smaller concentric balls of radius \(a/2\). Round the tube attachments inside the original balls' neighborhoods. The tree has a regular neighborhood that is a topological ball with connected exterior; the added area can be made \(o(h)\), and the entire solid stays uniformly near \(S\) and strictly inside \(B_1\). The smaller balls still enforce the trace estimate. The radial area formula bounds its shadow by a constant times its vanishing area. Thus bounded area, one connected component, and genus zero together still fail to obstruct a hard-screen limit. These arrays are geometric countertests; they are not asserted to give an exact scattering match.

Known small-isoperimetric-ratio Willmore minimizers provide an independent check on the scale of the threshold: after normalization, the limit consists of a double round sphere joined in the approximants by a catenoidal neck. This comparison concerns variational geometry and supplies no matching traveling wave. [Kuwert and Li](https://epubs.siam.org/doi/10.1137/17M1125996)
