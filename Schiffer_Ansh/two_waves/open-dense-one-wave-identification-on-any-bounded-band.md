# Open dense one-wave identification on any bounded frequency band

Use the sound-soft problem in $\mathbb R^n$, $n\ge2$, for bounded nonempty closed solids with $C^2$ boundary and connected exterior. The data are the full complex far field. Let $d_H$ be Hausdorff distance of the **filled solids**, and let $|\cdot|$ denote volume. Fix any finite $B>0$.

**Theorem.** For the metric
$$
                  d(D,K)=d_H(D,K)+|D\mathbin{\triangle}K|         \tag{1}
$$
there is an **open dense** class of true solids such that every member is identified by **any single incident direction at any one wavenumber $0<k\le B$**, against every admissible competitor. This holds also in the relative space with any fixed positive number of components, in particular connected solids. When approximating an arbitrary solid by an interior point of the good class one can keep the same number of components and stay strictly inside the original solid.

* In the plane, on the space with at most $J$ components for any fixed $J$, one can use $d_H$ alone. The same holds with exactly $J$ components.
* In any dimension, among solids inside a fixed $B_{R_0}$ one can use just
$$
                    d_h(D,K)=\|h_D-h_K\|_{L^2(B_R)},\quad R>R_0,  \tag{2}
$$
  where $h_D$ is harmonic in $B_R\setminus D$, zero on $D$ and one on $\partial B_R$. This is a metric since $h_D$ is continuous and its zero set is exactly $D$. One can again fix the number of components, or leave it unrestricted.

Restrictions defining the space of true solids impose no corresponding bounds on the competitors. Each measurement is sufficient separately. The open class can depend on the upper frequency $B$. Neither the assertion nor its proof uses probabilistic hypotheses. In particular it gives a class on which both directions of **every prescribed pair** work separately, opposites included.

## 1. A sufficient condition for a whole neighborhood

Call $K$ a reference for this section if
$$
 \lambda_1(\operatorname{int}K)> B^2,\qquad
   \{x\notin K:u_K(x;k,d)\ne0\}\ \text{is connected for every }
                            0<k\le B,\ d\in S^{n-1}.              \tag{3}
$$
Here $\lambda_1$ is the least Dirichlet eigenvalue of $-\Delta$ and $u_K$ is the total field. The first condition is componentwise because the lowest eigenvalue of a disjoint union is the minimum of those of its components.

Choose any enclosing $B_{R_0}$ with a margin and $R>R_0$. We claim that the conclusion holds on a whole ball about $K$ in (2) within $B_{R_0}$. At low frequencies this follows uniformly over that enclosing ball from the one-sided [planar logarithmic capacity bound](../scratchpad/planar-nicholson-radius.md) and [Newtonian capacity bound in higher dimensions](../scratchpad/uniform-soft-capacitary-radius.md), since capacity is monotone and the corresponding radius of a ball is its ordinary radius. For example it suffices here to use $kR_0\le1/80$ in every dimension.

Otherwise in a sequence violating the claim, pass to limits $k_j\to k\in(0,B]$, $d_j\to d$ with $h_{D_j}\to h_K$ in $L^2(B_R)$. The [reference comparison, Sections 1 and 2](uniform-exterior-exceptions-near-an-arbitrary-solid.md#1-compactness-including-loss-of-material-inside-the-reference) applies with **no volume condition** by (3). If competitors protrude outside $D_j$ along a subsequence, it gives a boundedly supported indicator $Q$ in the reference exterior with positive integral and $Qu_K(\cdot;k,d)\in H^1$ after zero extension. On the nonzero set in (3) division gives a locally $H^1$ indicator, hence a constant by connectedness. Its value is zero at infinity. The zero set within the exterior has measure zero by analyticity. This contradicts positive integral.

For completeness the contained case needs only one eigenfunction here. If a distinct matched competitor $E_j$ is contained in $D_j$, take a component of $\operatorname{int}D_j\setminus E_j$. The field for $E_j$ vanishes on the boundary of this component by its own condition and equality from the exterior of $D_j$. It is nontrivial by continuation and gives a Dirichlet eigenfunction by truncation away from zero. Normalize to unit $L^2$ norm and extend by zero. Its squared gradient norm is $k_j^2$. By compactness a subsequence has a unit $L^2$ limit with gradient energy at most $k^2$. Since $h_K>0$ outside $K$, (2) implies $|D_j\setminus K|\to0$. The limit therefore vanishes outside $K$ and belongs to $H^1_0(\operatorname{int}K)$ by boundary regularity. This contradicts the first part of (3). Both contradictions are uniform over the whole band and all directions by the subsequence argument.

## 2. Comparison of distances

Convergence $D_j\to K$ in (1) implies convergence in (2) once a fixed enclosing ball with a margin has been chosen. Indeed the harmonic functions are bounded in $H^1(B_R)$ by comparison with a fixed cutoff. Any weak $H^1$ and strong $L^2$ subsequential limit is one on the outer sphere and zero almost everywhere in $K$ by $|K\setminus D_j|\to0$ and the bound $0\le h_{D_j}\le1$. It is harmonic outside $K$ by eventual avoidance of exterior compact sets. Thus it equals $h_K$ by uniqueness.

For the planar assertion assume only $d_H(D_j,K)\to0$ and that the number of components is at most $J$. The same argument applies once we show vanishing of the limit on $\operatorname{int}K$. Here are details of why Hausdorff convergence suffices.

After extraction the number of components is constant and each component has a Hausdorff limit by compactness of the space of nonempty compact subsets of a compact ball. These limits are connected and their union is $K$. Extract also a weak measure limit $\mu$ of $|\nabla h_{D_j}|^2\,dx$ on the closed ball. Take a Lebesgue point $x$ of the limiting squared function in $\operatorname{int}K$, avoiding the finitely many singleton component limits and the countably many atoms of $\mu$. It belongs to a nontrivial limiting continuum. For every sufficiently small fixed $t>0$ the corresponding connected component of $D_j$ meets both $B_{t/2}(x)$ and the exterior of $\overline B_t(x)$ for large $j$. Thus $h_{D_j}$ has a zero on every intermediate circle. By the one-dimensional Dirichlet inequality on the circle cut at a zero, for almost every $s\in(t/2,t)$,
$$
 \int_{\partial B_s(x)}|h_{D_j}|^2
            \le 4s^2\int_{\partial B_s(x)}|\nabla h_{D_j}|^2 .
$$
Integrating in $s$ bounds the limiting mean square on the annulus by $16\mu(\overline B_t(x))/(3\pi)$. This tends to zero as $t\downarrow0$. Annular means at a Lebesgue point recover the value, so the limit vanishes almost everywhere inside $K$. This proves the required convergence. The component count in this argument concerns only the approximating true solids.

## 3. Dense references with the original number of components

Fix an arbitrary admissible solid $D$ and an arbitrarily small error in (1). We construct a reference satisfying (3) strictly inside $D$ within this error. The construction has a geometric and then a field condition.

**Small pieces.** Use a cubical grid of side $t$ and the closed cubes contained strictly inside $\operatorname{int}D$. For $t$ small the union misses arbitrarily little volume of $D$, since only a shrinking boundary collar can be lost. It also approximates $D$ in Hausdorff distance. Indeed interior points are dense in the solid, and a fixed finite net of such points is covered for small $t$. Every original component contains some of these cubes. Replace each by a smooth closed convex solid strictly inside the cube, losing as little volume as desired. For example take a slightly scaled $\ell^{2m}$ ball with $m$ large in centered cube coordinates. The pieces are disjoint, their diameters are at most $\sqrt n\,t$, and by domain monotonicity their first Dirichlet eigenvalues are at least $n\pi^2/t^2$. Choose this lower bound strictly above $B^2$. For a fixed fine grid the union is compactly contained in the original interior.

**Join within components.** Each original component has connected interior by the one-sided smooth boundary charts. Join the pieces there one at a time by thin smooth solid tubes, always connecting two different current pieces, until exactly one remains in each original component. Here is a justification that handles both geometry and the eigenvalue.

At any finite step the pieces are disjoint smoothly bounded solids with connected boundaries compactly contained in the original open component. Their complement in it is path connected. Paths crossing a piece may be rerouted on a small connected exterior parallel of its boundary with a collar disjoint from the other pieces. Thus a smooth embedded arc can be chosen between boundary points of two pieces, normal near its ends, otherwise avoiding the pieces and staying strictly inside the original component. For example join nearby exterior collar points by a polygonal path, remove loops and smooth corners, with short end segments in the collars. Take a sufficiently thin embedded tube, filling the joins and rounding the junctions outwards. The resulting piece contains both old pieces, adds arbitrarily little volume and has connected boundary. For $n=2$ two boundary circles have a short interval removed from each and are joined by the two sides of the tube. In higher dimensions two punctured connected boundaries are joined by the lateral surface of the tube. Different current pieces stay disjoint. The same path argument with the whole space as ambient domain proves connected exterior throughout.

For each fixed step, if tubes of arbitrarily small added volume could lower the first eigenvalue of the union to $B^2$ or below, take normalized first eigenfunctions on those unions extended by zero. Compactness in a fixed enclosing ball gives a unit $L^2$ limit with gradient energy at most $B^2$. Because the added volumes tend to zero, it is supported on the old union and thus lies in its Dirichlet space. This contradicts the strict old inequality. Hence the tubes can be chosen successively to preserve it through every step. There are finitely many steps for a fixed grid. Filling only inside $D$ and retaining the original pieces does not increase the error in (1).

**Exterior fields.** Apply the [multipoint perturbation theorem, Sections 2 and 3](../scratchpad/all-waves-soft.md#2-remove-all-degeneracies-on-a-compact-continuum-of-probes-and-wave-parameters) to this smooth configuration. It supplies arbitrarily small $C^2$ graph perturbations for which at every frequency and incident direction the exterior zero set of the total field has local dimension at most $n-2$. This is the part of that argument using simultaneous exterior probes. In brief, a hypersurface would give zeros on a tuple of $n+1$ disjoint coordinate segments selected from a countable family. A shape perturbation excludes this event on a compact band by varying the field values on all segments jointly, with the second shape derivative used for singular first derivatives. Intersecting the countably many open dense conditions covers all bands and segments. The resulting real analytic exterior zero sets cannot disconnect the exterior, by perturbing paths away from the strata on compact sets. Thus the second part of (3) holds.

Take the perturbation small enough to preserve strict interior containment, the component count, connected exterior, the error in (1) and $\lambda_1>B^2$. The last property follows either by comparison of Rayleigh quotients under the near-identity graph diffeomorphism or the compactness argument just given. This yields the reference $K$.

By Section 1 each such reference has an open neighborhood consisting entirely of identifying solids in (2), and by Section 2 also in (1) and in the stated relative planar Hausdorff spaces. Taking unions of the respective neighborhoods proves openness and density in all the claimed spaces.

**What worked.** The high eigenvalue is achieved by dividing the material into small pieces. Thin connections can restore the component count without closing this strict spectral gap. The perturbation step keeps exterior nonzero paths available simultaneously for all waves. These two properties persist in the form of uniqueness on a neighborhood even though individual nearby solids need not have smooth graph descriptions relative to the reference.

**What this leaves.** The construction can change boundary length, curvature and topology. It does not assert density of these neighborhoods in a fixed $C^2$ graph chart. A prescribed obstacle may be in the complement, and density alone gives no conclusion there. The [checks](check_open_dense_band.py) concern the grid estimates, the cut-circle constant and the annular average. They do not compute a guaranteed neighborhood size.
