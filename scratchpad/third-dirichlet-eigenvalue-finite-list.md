# A uniform volume gap at a split of the single-wave finite list

Fix one traveling plane wave at wavenumber \(k>0\) and its complete complex far field. Candidates are bounded sound-soft \(C^2\) solids with connected exterior in dimension \(n\ge2\). Let \(V=|B_1|\lambda_1(B_1)^{n/2}k^{-n}\) be the volume of a ball with Dirichlet ground energy \(k^2\). For the unit-volume shape optimization problem put
\[
 \Lambda_{j,n}=\min_{|G|=1}\lambda_j^D(G),\qquad
 W_{n,k}=k^{-n}\Lambda_{3,n}^{n/2}.
\]
The minimization permits quasi-open sets and counts eigenvalues with multiplicity. Then **\(W_{n,k}>2V\)** in every dimension. Every bounded physical nonzero chamber costs at least \(W_{n,k}\). Every nontrivial split in the one-wave comparison tree costs this much volume on either branch. In the plane there is also an explicit bound for each physical charge,
\[
                         |A|>(2+10^{-12})V .
\]
The estimates apply to disconnected, intersecting, and strictly nested candidates. The charged chambers themselves can have irregular boundaries.

## Why the third eigenvalue gives a uniform gap

The minimum defining \(\Lambda_{3,n}\) is attained. The minimum for the second eigenvalue is \(\Lambda_{2,n}=2^{2/n}\lambda_1(B_{\mathrm{vol}=1})\), attained by two disjoint equal balls. If \(\Lambda_{3,n}=\Lambda_{2,n}\), a third-eigenvalue minimizer \(G\) would also minimize the second eigenvalue. The union of two equal balls has exactly two eigenvalues at their ground energy. Its third eigenvalue is strictly larger. [Bucur, existence theorem](https://cvgmt.sns.it/media/doc/paper/1792/lbk-bucur.pdf) · [Brasco and Pratelli, second-eigenvalue rigidity and quantitative stability](https://cvgmt.sns.it/media/doc/paper/1034/brascopratelli_SI_revised.pdf)

One can justify this last contradiction without any regularity hypothesis on the quasi-open optimizer. Enlarge \(G\) to open \(G_m\supset G\) with excess \(H^1\)-capacity tending to zero, as in the definition of quasi-openness. Thus \(|G_m|\to1\). Monotonicity and the second-eigenvalue bound squeeze \(|G_m|^{2/n}\lambda_2(G_m)\) to \(\Lambda_{2,n}\). The quantitative two-ball inequality gives pairs of disjoint equal balls of total volume \(|G_m|\) whose symmetric difference from \(G_m\) tends to zero. Their centers stay bounded since \(G\) has finite measure and each ball has volume approaching \(1/2\). A subsequence gives two disjoint open balls \(B_+,B_-\) of volume \(1/2\), with \(G=B_+\cup B_-\) almost everywhere. Every zero-extended \(H^1_0(G)\) function therefore vanishes almost everywhere outside the two closed balls. On each sphere away from a possible tangency point its interior trace is zero by the exterior trace. The point has surface measure zero in \(n\ge2\). The trace theorem on each smooth ball gives membership in \(H^1_0(B_+)\oplus H^1_0(B_-)\). Min–max now gives \(\lambda_3(G)\ge\lambda_3(B_+\cup B_-)>\Lambda_{2,n}\). This proves the strict inequality for the *minima*, which is what gives a uniform positive gap over all chamber shapes.

On any bounded nonzero chamber \(A\) of a native exterior total field, the two real quadratures restrict to independent Dirichlet eigenfunctions at \(k^2\). Signed truncations give the zero trace on the possibly irregular frontier. Dependence would continue to infinity and contradict the incident traveling wave. The connected chamber has a simple, strictly lower ground state, so \(\lambda_3(A)\le k^2\). Scaling the third-eigenvalue bound gives \(|A|\ge W_{n,k}\). The comparison tree charges each successive decision along a path to a different, disjoint such chamber. A charge on the owner branch can come from the field of a discarded candidate. [Single-wave splitting and disjointness proof](../Schiffer_Ansh/scratchpad/soft-fiber-binary-bound.md)

## Consequences for the complete list and the final pair

If the available hidden region has volume \(H\) after subtracting a certified common material core, the full matching list satisfies
\[
 |\mathcal F|\le 2^{\lfloor H/W_{n,k}\rfloor}.
\]
In particular \(H<W_{n,k}\) certifies a singleton at the original wave. At every positive integer \(j\), the new bound strictly reduces the former depth cap \(\lceil H/(2V)\rceil-1\) on the entire nonempty interval \(2jV<H<jW_{n,k}\). The same depth cap can be used in the recurrence that separately counts material components and bounded chambers. [Two-count recurrence](finite-list-two-counts.md)

For a proposed pair \(D_1,D_2\), let \(P_{12}\) be the union of their joint-fluid components where the analytic fields differ. Each nonempty directional difference of their sets of chamber labels has total volume at least \(W_{n,k}\). Consequently distinct nested candidates satisfy \(\big||D_1|-|D_2|\big|\ge W_{n,k}\). For incomparable candidates **each** \( |D_i\setminus D_j|+|P_{12}|\ge W_{n,k}\). These follow from the exact matched-chamber identity and require no agreement in trapped fluid. Chambers with sufficient volume can still satisfy this test. [Pairwise volume identity](../Schiffer_Ansh/scratchpad/soft-overlap-volume-and-ambiguity.md)

## An explicit planar gap from the two physical phases

Measure area in units of \(V\), so an area-one comparison disk has ground energy equal to the rescaled measurement energy. Write the restriction to a physical chamber as \(u+iv\), with \(u,v\) independent real eigenfunctions. Set \(D_\theta=\{u\cos\theta+v\sin\theta>0\}\subset A\). Every phase changes sign by orthogonality to the chamber ground state. Both sign parts are admissible Dirichlet tests in their own open sign sets with Rayleigh quotient equal to the measured energy. Faber–Krahn gives \(|D_\theta|\ge1\) for every \(\theta\). The zero set of each phase has area zero by analyticity.

Suppose \(|A|\le2+\eta\), where \(\eta=10^{-12}\). Then \(1\le|D_\theta|\le1+\eta\). For every planar open set \(D\) of finite area and the disk \(B\) of that area the quantitative Faber–Krahn inequality gives
\[
 \frac{\lambda_1(D)}{\lambda_1(B)}-1\ge\beta\,\mathcal A(D)^3,\qquad
 \mathcal A(D)=\min_{|B'|=|D|}\frac{|D\triangle B'|}{|D|},\qquad
 \beta=\frac{1}{8\cdot10^5j_{0,1}^2}>2\cdot10^{-7}.
\]
Here \(j_{0,1}^2\le6\) follows by testing the unit disk with \(1-|x|^2\). The deficit for each \(D_\theta\) is at most \(\eta\), since the comparison disk's eigenvalue scales inversely with its area. Shrink an optimal comparison disk concentrically to area one. This gives a disk \(B_\theta\) satisfying
\[
 |D_\theta\triangle B_\theta|\le (1+\eta)(\eta/\beta)^{1/3}+\eta=:h<0.0173 .
\]
The published constant applies to arbitrary open sign sets. [Mazzoleni and Zucco, Appendix A.1, equations (A.3)–(A.4)](https://www.numdam.org/item/10.1051/cocv/2016017.pdf)

The complementary sign sets \(D_0,D_\pi\) give \(|B_0\cap B_\pi|\le2h\). The continuous function \(\theta\mapsto|D_\theta\cap D_0|\) takes the values \(|D_0|\) and zero at the endpoints. Continuity follows from dominated convergence and the null area of every phase zero set. Choose \(\theta\) where it equals \(|D_0|/2\). Then \(D_\theta\) meets both sign sets in area at least \((1-\eta)/2\). Hence
\[
 \min\{|B_\theta\cap B_0|,|B_\theta\cap B_\pi|\}
       \ge(1-\eta)/2-2h>0.46 .
\]
For area-one disks with center separation \(s\) times their common radius, the intersection area is \(f(s)=(4/\pi)\int_{s/2}^1\sqrt{1-x^2}\,dx\) for \(0\le s\le2\), and zero at larger separations. Direct bounds give \(f(0.9)<0.46\) and \(f(1.8)>0.035\). For the first, use \(\sqrt{1-x^2}\ge1-2x^2/3\) on \([0,0.45]\) and subtract this integral from \(f(0)=1\). For the second, use \(\sqrt{1-x^2}\ge\sqrt{1.9(1-x)}\) on \([0.9,1]\). Thus both centers of \(B_0,B_\pi\) lie within \(0.9\) radii of the center of \(B_\theta\). The triangle inequality gives \(|B_0\cap B_\pi|>0.035>2h\), a contradiction.

For planar tree paths the explicit strict charge permits \(\lceil H/((2+10^{-12})V)\rceil-1\) decisions for \(H>0\), including at integral thresholds. For \(H=0\) the count is zero. This numerical estimate uses the two modes at the very same eigenvalue on each actual physical charge. The all-dimensional variational bound above applies even to comparison domains for which only \(\lambda_3\le k^2\) is known.
