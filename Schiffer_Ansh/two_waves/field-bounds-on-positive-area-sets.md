# Uniform field bounds on sets of positive area

Fix $k>0$, an enclosing disk $B_R$ in the plane and a positive integer $m$. For any sum $P$ of at most $m$ incident plane waves at $k$ with complex coefficients, let $U$ be the total field of a sound-soft obstacle $D\subset B_R$. Use closed solids with $C^2$ boundary and connected exterior, and extend $U$ by zero. Put $\|P\|_0=\|P\|_{L^2(B_1)}$. There is no lower bound on the angle between directions.

**Theorem 1.** Let $K$ be any fixed compact set with connected complement, possibly empty. Fix a compact set $X\subset\mathbb R^2\setminus K$ and a number $\alpha>0$. There exist $\eta>0$ and $C<\infty$ depending only on the fixed data such that if
$$
    D\subset K\cup\bigcup_{i=1}^N \overline B_{r_i}(x_i),\qquad
    0<r_i,\qquad \sum_i r_i\le\eta,\qquad
    M=\sum_i \frac1{\log(e^2+1/r_i)},
$$
then for **every measurable** $A\subset X$ of area $|A|\ge\alpha$,
$$
       e^{-C\sqrt{1+M}}\|P\|_0
          \ \le\ \|U\|_{L^2(A)}
          \ \le\ |X|^{1/2}\sup_X|U|
          \ \le\ |X|^{1/2} e^{C\sqrt{1+M}}\|P\|_0 .                \tag{1}
$$
The supremum estimate holds also when no such $A$ exists. The disks need not be disjoint. Their number can be arbitrary, and neither the placement of the disks nor the geometry inside $K$ enters the constants. The measured set may intersect the material. Writing $s=\sum_i r_i$ one may replace $M$ by $N/\log(e^2+N/s)$ by concavity as in [the shrinking layer count](how-many-pieces-in-a-shrinking-layer.md), Section 3. An empty sum means zero.

**Theorem 2.** Suppose $D$ satisfies the covering assumption with $K=\varnothing$ and some different admissible $D'$ gives the same full complex far fields for two prescribed incident directions $d_1,d_2$. No enclosure for $D'$ is required. Let $G$ be the unbounded common exterior. In **each** nonempty component $\Omega$ of $(\mathbb R^2\setminus D)\setminus\overline G$ take the two total fields of $D$ for inputs
$$
               e^{ikd_1\cdot x},\qquad
               \frac{e^{ikd_2\cdot x}-e^{ikd_1\cdot x}}{|d_2-d_1|}.
$$
The two eigenvalues of their complex $L^2(\Omega)$ Gram matrix lie in
$$
                  [\,e^{-C\sqrt{1+M}},\, e^{C\sqrt{1+M}}\,] .     \tag{2}
$$
Such a component must exist for small enough $\eta$. Here $\eta,C$ depend only on $R,k$. In particular a bounded $M$ precludes even one normalized combination disappearing in one component. This holds also for opposite directions or a sequence of directions approaching one another. For a nonempty fixed $K$, the lower bound still holds on any such component with $|\Omega\cap X|\ge\alpha$, with the data dependence of Theorem 1.

The idea of (1) is to carry bounds on a grid through holes whose total cutoff energy is locally small. Fine subdivision is allowed at the other locations. We need a bound on the **total** number of subdivisions on certain lines and places to turn from one line to the next. Individual passages may be arbitrarily narrow.

## 1. Real rows and two local estimates

Normalize $\|P\|_0=1$ and choose a phase so that the real and imaginary parts of the rotated $P$ each have norm $1/\sqrt2$ on $B_1$. This is possible by continuity, since another quarter turn interchanges the two squared norms, whose sum is one. Write $v$ for either real row of the correspondingly rotated $U$.

Each sequence of such rows has a subsequence converging smoothly on compact sets sufficiently far outside $B_R$ to a nonzero real solution. Here are details covering possible unbounded coefficients. Combine identical directions and take subsequences so the number of remaining directions is constant and they form clusters with distinct limiting angles. Within each cluster use a local angle parameter and replace the exponentials by their successive divided differences on the first one, first two and so forth of the ordered parameters. These are bases for each finite list by triangularity. They converge to angular derivatives divided by factorials. At each limiting direction the polynomial factor of order $j$ has highest term $(ik d^\perp\cdot x)^j/j!$. Thus the limiting basis is independent: restrict to a line on which all frequencies are distinct and the displayed linear factors are nonzero, and use independence of polynomial exponentials, for example by constant coefficient differentiation. Hence the new coefficients stay bounded by the fixed incident norm, and the limiting real incident row retains its positive norm.

The scattered terms for these divided differences are bounded outside a fixed large disk by the [complex direction estimate](counting-directions-at-one-point.md), Section 1, equation (2), and Cauchy's formula on a fixed small angle circle about each cluster. Indeed in the divided difference formula one integrates the holomorphic response divided by the product of differences from the nodes. Interior estimates give subsequential smooth convergence on compact subsets there. Exterior Green representation from a fixed circle shows that the complex scattered limit is outgoing and decays. A nonzero real polynomial exponential sum of real frequencies cannot decay at infinity. To see this, combine equal frequencies and restrict to a generic ray, then divide by the largest polynomial power. The resulting leading trigonometric sum has strictly positive mean square. This proves the claimed nonvanishing. In particular on a fixed far exterior disk the suprema are uniformly bounded above and the $L^2$ norms bounded below.

Work in any fixed bounded region, with small disks in it. The component count of [doubling through perforated disks](doubling-through-perforated-disks.md), Section 1, and the proof of [(4) of the shrinking layer count](how-many-pieces-in-a-shrinking-layer.md) now give uniform constants $t_*>0,\delta>0,D_0>1$ with the following implication. Write
$$
    E(x,t)=\inf\left\{\int|\nabla g|^2:\ g\in H^1_0(B_{8t}(x)),\
                        g=1\text{ a.e. on } D\cap B_{6t}(x)\right\}.
$$
For $0<t<t_*$ we have
$$
                 E(x,t)\le\delta\quad\Longrightarrow\quad
          \sup_{B_{2t}(x)}|v|\le D_0\sup_{B_t(x)}|v|.             \tag{3}
$$
Indeed that local argument uses just the uniform large-component count and lower diameter from a nonzero exterior limit, the small energy in the displayed disks and an upper bound on the rescaled wavenumber. It imposes no global geometry on the holes in the disks. For uniformity one can argue by contradiction with energy tending to zero and doubling ratios tending to infinity, extracting the nonzero exterior limit above. This also allows the distant counting circle of that proof to be chosen on the subsequence.

For each $\beta>0$, after decreasing $\delta$ if needed, we also have
$$
  \begin{gathered}
   E(x,t)\le\delta,\qquad A'\subset B_t(x),\quad |A'|\ge\beta t^2\\
   \Longrightarrow\quad
                \sup_{B_t(x)}|v|\le C_\beta t^{-1}\|v\|_{L^2(A')}.       \tag{4}
  \end{gathered}
$$
Otherwise rescale to $t=1$ in the spatial variable along a sequence with energies tending to zero, divide by the supremum on the unit disk and take $A'$ in the rescaled coordinates. By (3) the functions are uniformly bounded on $B_2$. Testing with a squared cutoff times the field gives bounded $H^1$ norms on $B_{3/2}$ for the zero extensions. Extract a strong $L^2$ and weak $H^1$ limit there, with the rescaled wavenumbers also converging. It solves the limiting Helmholtz equation, allowing zero wavenumber: test by $\varphi(1-g)$ for smooth compactly supported $\varphi$ and scaled cutoffs of energy tending to zero. The cutoffs tend to zero in $H^1_0(B_8)$ by Poincaré. These tests vanish on the solid and are valid by the trace theorem for each configuration.

The limit is nonzero. The zero extensions satisfy $\Delta |v|\ge-(kt)^2|v|$ after rescaling, by convex truncation off zero. On a sufficiently small fixed disk about a point of $B_1$ with $|v|>3/4$, the mean of $|v|$ is bounded below using (3) and the submean inequality after adding a constant times squared distance. But the rescaled norms on $A'$ tend to zero. Strong $L^2$ convergence implies that each positive sublevel $\{|v_{\rm lim}|\le h\}\cap B_1$ has measure at least $\beta$ in the limit, for every $h>0$. A nonzero analytic solution has a zero set of area zero, a contradiction. This proves (4).

## 2. Counting the subdivisions

Fix a closed square $Q$ of side $l$ whose concentric double misses $K$. Take $l$ small enough for the maximum principle with a positive comparison function on $Q$, for instance $kl<1$. Fix $0<\rho\le1$. We will show that for any measurable $A\subset Q$ of area at least $\rho l^2$,
$$
                   \sup_{\frac12 Q}|v|\le
                     e^{C\sqrt{1+M}}\|v\|_{L^2(A)} .               \tag{5}
$$
In this step the constants and smallness required of $\eta$ can depend on the square and $\rho$. Use (4) with $\beta=\rho/8$. Take a large fixed $B$ and let
$$
           n=\lceil B\sqrt{1+M}\rceil,\qquad h=l/n,\qquad
           w_i=\frac1{\log(e^2+h/r_i)} .
$$
Partition $Q$ into $n^2$ squares of side $h$. Take $B$ large enough that $h<1/4$, $4h<t_*$ and all the local disks used below miss $K$. A useful estimate is
$$
                   h^2\sum_i w_i\le 2h^2 M+\eta
                                \le 2l^2/B^2+\eta .              \tag{6}
$$
For $r_i\le h^2$ we have $h/r_i\ge1/\sqrt{r_i}$, so $w_i\le 2/\log(e^2+1/r_i)$. There are at most $\eta/h^2$ other disks.

Consider all horizontal lines through $Q$, parametrized by height. First exclude the heights whose lines meet a disk enlarged to radius $1000r_i$ about $x_i$. Their total length is at most $2000\eta$. On each remaining line use the $n$ grid intervals of length $h$ as roots of binary trees. In each interval of length $t=h\,2^{-j}$, starting at its left endpoint $x$, use the test
$$
          m(x,t)=\sum_{\substack{|x_i-x|\le7t\\ r_i<t/100}}
                                    \frac1{\log(t/r_i)} .
$$
Test the right endpoint as well. Call the interval bad if $2\pi m>\delta$ at either end. Otherwise (3) is available at both ends at scale $t$. In fact any cover disk meeting $B_{6t}(x)$ has $1000r_i<|x_i-x|\le6t+r_i$. The maximum of radial cutoffs from radius $r_i$ to $t$, linear in the logarithm of radius, has energy at most $2\pi m$, equals one on all the material in $B_{6t}(x)$ and is supported in the closed $B_{8t}(x)$. This proves the assertion.

Split an interval whenever it or any descendant is bad. All trees are finite since the list of positive radii is finite. Write $S$ for the total number of splits on this line. A bad interval at depth $j$ can be charged at most $j+1$ splits, counting all ancestors and itself. Integrating the bad-interval count at depth $j$ over nonexcluded heights gives at most
$$
                      C t\sum_{r_i<t/100}\frac1{\log(t/r_i)} .
$$
Indeed the horizontal grid coordinates are spaced $t$ apart, hence each disk contributes at only boundedly many endpoints, and only on a height interval of length at most $14t$. For $r_i<t/100$ the reciprocal logarithm is at most $(4+j)w_i$, by $h=2^jt$. We conclude
$$
                       \int S\,d{\rm height}\le C h\sum_i w_i ,   \tag{7}
$$
since $\sum (j+1)(4+j)2^{-j}<\infty$. The same proof holds for vertical lines.

Fix $0<\xi<\min(\rho/100,1/1000)$. Retain lines with $S\le\xi n$ among the nonexcluded lines. By (6)–(7), the omitted parameter length for each orientation is bounded by
$$
                    2000\eta+\frac{C}{\xi l}(2l^2/B^2+\eta).
$$
Take $B$ sufficiently large and then $\eta$ sufficiently small to make this less than $\xi l$. Thus in all but at most $\xi n$ rows of grid squares choose one retained horizontal line through the row's interior. Do likewise in the columns. Each chosen line has at most $\xi n$ split roots and at most $(1+\xi)n$ leaves.

We will also require (4) at the center $z$ of a starting square at scale $2h$. This is possible in all but at most $\xi n^2$ grid squares, after the same choices with larger $B$ and smaller $\eta$ if necessary. To see this, discard centers with $|z-x_i|\le 16h+r_i$ for any $r_i\ge h/100$. Their number times $h^2$ is at most $C\sum_{r_i\ge h/100}r_i^2\le C\eta^2$ by covering the corresponding squares with enlarged disks. For smaller disks with $|z-x_i|\le 13h$, use the maximum of cutoffs ending at radius $h$. These account for every disk meeting $B_{12h}(z)$ at a remaining center. They are supported in $B_{16h}(z)$ and their total energy is at most $C\sum_{|z-x_i|\le13h,\ r_i<h/100}w_i$. Each disk occurs at a bounded number of centers. The number of centers failing the energy threshold times $h^2$ is therefore at most $C_\delta h^2\sum_i w_i$, as required by (6).

## 3. Passing from the starting square to the whole middle square

At least $\rho n^2/2$ grid squares have intersection with $A$ of area at least $\rho h^2/2$ by summation. Choose one such square whose center satisfies the preceding energy test, with a retained horizontal line in its row and **unsplit** root there. At most $3\xi n^2$ squares were lost to these three requirements. By (4) the supremum in $B_{2h}(z)$ is bounded by $C h^{-1}\|v\|_{L^2(A)}$. This disk contains the radius-$h$ disks about both endpoints of the selected root.

Here is the propagation along any retained line. A bound on the radius-$t$ disk at one endpoint of a leaf of length $t$ gives a bound with factor $D_0$ on the radius-$t$ disk at the other endpoint, by (3). The latter disk follows by inclusion in the double. On passing to a shorter leaf we restrict. On passing to a longer leaf we double through the intermediate scales at the shared endpoint, using the descendants adjacent to that endpoint in the longer leaf. They are all good by the splitting rule. The total number of additional doublings in a traversal is at most twice the number of splits, by following the binary trees from leaf to leaf. For different roots count the ascents to the preceding root. The rule is symmetric in the two ends. Thus starting from radius $h$ at a root endpoint we can bound the whole line in both directions with a factor at most $D_0^{C n}$. We also obtain bounds on the radius-$h$ disks about the ends of every unsplit root.

At a crossing where the **incoming** line has an unsplit root, take one additional doubling from its nearer endpoint at scale $h$. The radius-$2h$ disk there contains the radius-$h$ disk centered at the crossing. To start the outgoing line at a grid endpoint, choose the nearer endpoint of its root. Its distance from the chosen incoming endpoint is at most $h/\sqrt{2}$, so the same double contains the required radius-$h$ disk also at this endpoint. There is no condition on whether the outgoing root was split.

Propagate along the starting row. All but at most $2\xi n$ columns now admit a vertical traversal from that row. Choose two in opposite outer eighths of the square, using whole columns in those eighths. Use one of their lines in turn to reach two horizontal lines in the opposite outer eighths, again possible since at most $2\xi n$ rows are lost. We take $B$ large enough for these integer choices. The four lines bound a rectangle containing $\frac12 Q$. Each bound took at most three line traversals with two turns. The field vanishes on any material in the rectangle. Compare both signs in the remaining fluid to a multiple of $\cos(k(x_1-x_{Q,1}))$, where $x_Q$ is the center of $Q$. It is positive with a uniform lower bound, and the small-square Dirichlet inequality gives comparison. This proves (5), absorbing $h^{-1}$ into the exponential.

## 4. Propagation in the complement of the fixed set

Use finitely many squares as in Section 2 whose half squares cover $X$ and a fixed closed far exterior disk with the bounds of Section 1. We may require the open half squares to have connected intersection graph by adding finite chains along paths in the complement of $K$. All choices here are fixed before considering the disk cover of the obstacle. If $X$ is empty the assertions are immediate.

For the upper bound start from the exterior disk. Whenever two half squares overlap in an open set, the bound on the first gives an $L^2$ bound on a subset of positive fixed area in the second. Thus (5) propagates bounds along the finite chains. For the lower bound, at least one of the squares contains area at least $\alpha$ divided by the number of squares from the given set $A$. Start (5) there and propagate to the exterior disk. Choose $\rho$ in each application using these fixed area bounds, including the overlap with the exterior disk at the start of the upper-bound argument. The finite products of the constants in (5) have the same exponential form. This proves (1) for each balanced real row using the exterior upper and lower bounds. Recombining the rows proves Theorem 1.

## 5. Every part of the disagreement

For any matched plane wave, the total fields coincide in $G$ by Rellich uniqueness. The [uniform planar enclosure](unrestricted-planar-enclosure.md), Theorem 1 for one direction, puts the competitor and all bounded disagreement regions in a fixed disk depending only on $k,R$. For any component $\Omega$ as in Theorem 2 the total field of $D$ has zero continuous trace on $\partial\Omega$. This follows on the native wall by the boundary condition, and elsewhere by approach through $G$ to the other wall. It is nonzero as a function on $\Omega$ by continuation and radiation. The same statements hold with the two obstacles interchanged.

In particular each such component has area at least $\alpha_0=\pi/(2k^2)$. Here is a direct estimate sufficient even for irregular components. Divide the modulus of the total field in the component by its positive maximum and extend by zero elsewhere. For this function $u$ we have $\Delta u\ge-k^2$ distributionally by applying convex truncations above positive levels before extending, then letting the level decrease. The average of $u$ over the disk of radius $1/k$ about its maximum is at least $1-1/8$ by adding $k^2$ times squared distance divided by four. Since $0\le u\le1$ and $u$ vanishes off the component this gives the asserted lower bound.

If there were no component on the $D$ side, then $D'\subset D$ since otherwise its interior meets the open exterior of $D$. For a proper inclusion the reverse disagreement has a nonempty component contained in $D$, impossible since $|D|\le\pi\eta^2<\alpha_0$ for small $\eta$ when $K=\varnothing$. Thus at least one component exists. Apply (1) with the enclosing disk as $X$ and area threshold $\alpha_0$ to every such component. The two incident inputs have a uniformly positive and bounded Gram matrix on $B_1$. Indeed for separated limiting directions this is ordinary independence, and at coalescence the second input tends on subsequences to $ik(e\cdot x)e^{ikd\cdot x}$ for a unit vector $e$ perpendicular to the limiting direction $d$. The bounds for every complex coefficient vector give (2). For nonempty $K$ the lower estimate follows in the same way on $\Omega\cap X$. $\square$

**What worked.** The small-scale costs are integrated in just one direction at a time. Sparse refinements leave enough crossings of full-length grid intervals to turn twice and enclose a rectangle. The starting set can be irregular, and (1) is uniform over its location and shape within $X$.

**Limits.** The small bound on the sum of covering radii outside $K$ is used to retain most of the lines. We have no assertion that the exponent in (1) is optimal. Nondegeneracy of the two fields on the disagreement is necessary for a match and does not by itself exclude it. [Checks](check_sparse_grid.py) cover the tree traversal, grid selection and weight bounds.
