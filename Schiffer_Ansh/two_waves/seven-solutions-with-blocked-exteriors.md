# Finiteness with seven real solutions, even when the way to infinity is blocked

Fix $n\ge2$, $k>0$ and a nonempty bounded connected open set $C\subset\mathbb R^n$. Suppose the real Dirichlet eigenspace on $C$ at $k^2$ has dimension at most **seven**. Let $D$ range over nonempty bounded sound-soft obstacles with $C^2$ boundary and connected exterior $E_D$. We use closed solids in complements. Write $U_D(d)$ for the total field at incident direction $d$.

**Theorem.** In any fixed enclosing ball there are only finitely many choices
$$
                               (D,\{d_1,d_2\})
$$
with $C\subset E_D$, $d_1,d_2$ distinct unit directions and both total fields zero on $\partial C$ in their continuous exterior values. There is no bound on the number of components, no angle condition, and no assumption on how different exteriors intersect. One can include all competitors $D'$ matching the two full complex far fields, without imposing the enclosing ball on $D'$.

For instance fix arbitrary nested central walls $K\Subset W$ with connected open gap $C$. One can vary the auxiliary material $A$ anywhere in the given ball outside and separated from $W$. For the comparisons $K\cup A$ versus $W\cup A$ satisfying the hypotheses, only finitely many arrays and pairs can work. Thus outside a finite set of angles, a pair selected **before either measurement** rules out the whole family, including its rigid motions. One can use any open interval of angles. For a finite list of gaps one takes the union of the exceptional sets.

**Planar crossing version.** One can instead fix just two transverse real analytic wall germs and their exposed common exterior sector as in [the crossing formulation](finite-realizations-in-five-dimensions.md). Suppose the space of real analytic Helmholtz germs vanishing on both arcs has dimension at most seven. Among all comparisons with those germs giving the same two full patterns there are only finitely many triples $(D,\{d_1,d_2\},D')$ when $D$ is in the enclosing ball. No fixed neighborhood of agreement with the germs is required.

The [previous proof](six-solutions-and-nonparallel-directions.md) and its [opposite-wave extension](six-solutions-including-opposite-waves.md) covered six real solutions under the ball bound, and seven when every pair of experiments has a common passage from $C$ to infinity. The difficult case here has just **one** shared real field and a bounded common fluid component. One equation can have continuously moving zero surfaces. We use all four equations from a third experiment on the common fluid of the first two.

## 1. A local fact about moving zero surfaces

Let $V$ be a space of $b$ real Helmholtz solutions on a connected open set $O$. Fix $r$ with
$$
                              b<2r,\qquad r\le b.                            \tag{1}
$$
On any open rectangular box $L$ with compact closure in $O$, there is a relatively closed nowhere dense set $Z\subset L$ whose complement in $L$ has finitely many connected components, with this property.

> Every relatively open smooth hypersurface patch in $L$ on which $r$ independent members of $V$ vanish lies in $Z$. The members can be chosen separately for each patch.

Here and below $C^2$ suffices for smooth patches. No regularity of the entire family of patches in any parameter is required.

**Proof.** Use coordinates in a fixed real basis of $V$. Consider points $x\in L$ and independent lists $f_1,\ldots,f_r\in V$ satisfying
$$
  f_1(x)=0,\qquad \nabla f_1(x)\ne0,\qquad
  f_2=\cdots=f_r=0\ \text{on the zero set of }f_1\text{ near }x.             \tag{2}
$$
This set of points and coefficient lists is definable in the real field with restricted analytic functions. Indeed the basis and its first derivatives are analytic on a neighborhood of the closed box. The last requirement is a quantifier over a positive radius followed by a condition at all points in the box within that radius. Independence is given by minors.

We use the cell decomposition theorem for restricted analytic functions, for example [Scanlon, Theorems 3.27, 3.32 and Remark 3.33](https://math.berkeley.edu/~scanlon/papers/omaomar16.pdf). In particular a definable set has finitely many connected components, the closure of one of empty interior still has empty interior, and if the projection onto the $x$ coordinates contains an open set then one can choose the coefficients $C^1$ on a smaller open set. For the last assertion decompose into $C^1$ cells with $x$ first, take a cell over an open base and select successively the graph value or a point between the bounding functions, using midpoints or unit offsets.

Suppose there is such an open base. At one point $x_0$ choose the last coordinate transverse to the zero set of its first function. Take $x(t)=x_0+t e_n$ in these coordinates and the chosen lists $f_j(t)$ there. On a fixed smaller cylinder the zero set of $f_1(t)$ is a graph $x_n=g(t,y)$ in the other coordinates $y$, with $g$ continuously differentiable in $t$ and analytic in $y$. Every $f_j(t)$ vanishes on the entire small graph by (2) and analytic continuation in $y$, even if the size of the neighborhood in (2) varies. At the base point $\partial_t g(0,y_0)=1$.

The $r$ derivatives $\dot f_j(0)$ in $V$ are independent modulo the span of the $f_j(0)$. Indeed a combination of these derivatives in that span has zero trace on the graph at zero. Differentiating the trace identities gives, with those same constant coefficients $a_j$,
$$
           \partial_t g(0,y)\,\partial_{x_n}
                   \left(\sum_j a_j f_j(0)\right)(y,g(0,y))=0 .
$$
The first factor is nonzero on a smaller patch. The sum has zero value and zero transverse derivative there. Cauchy uniqueness forces it to vanish identically, so each $a_j$ is zero. One may extend the sum by zero across the patch and use the distributional equation and interior analyticity. This would give $b\ge2r$, a contradiction.

Thus the projection of (2) has empty interior. Take $Z$ to be its relative closure. On any patch in the assertion, the points where the first nonzero function has nonzero gradient are dense by the same Cauchy uniqueness. At such a point the implicit function theorem identifies the patch with the local zero surface. This proves the claim.

**Consequence.** There are only finitely many possible intersections with $L$ of regular open sets whose boundary in $L$ consists locally of such patches. A regular open set is the interior of its closure. On each component of $L\setminus Z$ membership is constant, and these finitely many choices determine the intersection by density and regular openness.

## 2. Reduction to seven dimensions spanned by every two experiments

Suppose the theorem fails. For each $D$ only finitely many directions occur since the distinct complex totals are independent on $C$ by continuation and comparison of the incident terms at infinity. Take a sequence of distinct $D_i$ and their chosen pairs. Let $E_i=E_{D_i}$ and let $V_i$ be the real span on $C$ of the two real and two imaginary parts. These are in $H^1_0(C)$ by truncation away from zero. Each $V_i$ has dimension four by [real independence](two-prescribed-eigenspaces.md), including for an opposite pair. Write $V=\sum_i V_i$.

Let $H_{ij}$ be the component of $E_i\cap E_j$ containing $C$. Each is regular open since the exteriors are regular open, finite intersections preserve this property, and a ball in the closure of a component belongs to the intersection and meets that component. Any nonzero $v\in V_i\cap V_j$ extends by its physical representatives to $H_{ij}$ with the same values by continuation from $C$, and is zero on its whole boundary. Such a $v$ always exists since $4+4>7$.

We use two earlier results to isolate the new case. Color the index pairs by whether $H_{ij}$ is bounded and whether $\dim(V_i\cap V_j)$ equals one or is at least two. Keep an infinite subfamily with constant color, by successively retaining an index and infinitely many of its remaining neighbors of one color, then taking the retained indices with the same forward color.

* The unbounded case is excluded by [Theorem 3 of the six-solution proof](six-solutions-and-nonparallel-directions.md), which permits ambient dimension seven. For an alternative to its last rank-one step see Section 6 below.
* In the bounded case with every intersection of dimension at least two, [Sections 3 and 4 of that proof](six-solutions-and-nonparallel-directions.md) and [the opposite case](six-solutions-including-opposite-waves.md) apply. To clarify the dimension hypothesis, for fixed $i$ the two shared fields give two independent rows on its four real totals vanishing on each $\partial H_{ij}$. This is precisely the input to Section 3 there, which gives only finitely many bounded $H_{ij}$ for fixed $i$ in the given ball. Section 4 needs only a nonzero shared field on each pair to rule out three equal bounded components and hence force a strictly increasing chain at eigenvalue $k^2$. It does not require that the ambient dimension be six once the two rows are available.

We are left with
$$
         H_{ij}\ \text{bounded},\qquad
         \dim(V_i\cap V_j)=1,\qquad V_i+V_j=V,\quad \dim V=7                 \tag{3}
$$
for every two distinct indices. In particular **all seven solutions extend single valuedly to each $H_{ij}$**. Add the physical representatives from $i$ and $j$ for any decomposition. The choice is immaterial by continuation from $C$. We do not assert consistency on other components of the intersection of any two such continuation domains.

For $m\ne i,j$, let $T_{ijm}$ be the component of $H_{ij}\cap E_m$ containing $C$. At a relative boundary point inside $H_{ij}$, a small chart meets just the smooth wall of $D_m$ and its connected fluid half lies in $T_{ijm}$. The four fields of $V_m$ extended on $H_{ij}$ agree with the physical fields in $T_{ijm}$ and vanish on this patch. Section 1 with $(b,r)=(7,4)$ gives
$$
   \{T_{ijm}\cap L:\ m\ne i,j\}\text{ is finite for each } L\Subset H_{ij}
                    \text{ as in Section 1}.                               \tag{4}
$$
All these triple components are regular open. Only the component from $C$ was used, so fluid pockets elsewhere cause no assumption about branches.

## 3. A limiting fluid region and the eigenvalue argument

Pass to a subsequence on which the closed obstacles converge in Hausdorff distance to a compact set $K_0$. Existence follows, for example, by uniform compactness of their distance functions on a common closed ball. The limit misses $C$ since every ball compactly contained in $C$ is free of every obstacle. Write $H$ for the component of $\mathbb R^n\setminus K_0$ containing $C$. Every compact subset of $H$ lies in $H_{ij}$ and in $T_{ijm}$ whenever all the indicated indices are sufficiently late and distinct. Cover the compact set by finitely many closed balls in $H$ and join their centers to $C$ by compact paths there. The enlarged compact set still misses all late obstacles. In particular $H$ is bounded, since the bounded $H_{ij}$ cannot extend beyond the given enclosing ball.

For a fixed pair $i,j$ write $J_{ij}$ for the component of $H\cap H_{ij}$ containing $C$. We claim that
$$
              V\ \text{vanishes on }\partial J_{ij}\cap H_{ij}
                   \text{ in the continuation on }H_{ij}.                   \tag{5}
$$
In addition, at every such point there is a single smooth wall patch through that point belonging to **all sufficiently late** $D_m$.

To see this, take a box $L\Subset H_{ij}$ about the point $x$. Every $y\in J_{ij}\cap L$ belongs to $T_{ijm}$ for all sufficiently large $m$, by a compact path from $C$ in $J_{ij}$. On the other hand $x\in K_0$. Otherwise a ball about $x$ missing $K_0$ and lying in $H_{ij}$ would meet $J_{ij}$ and therefore lie in it. By (4) there are only finitely many possible local open sets $T_{ijm}\cap L$. Each one recurring infinitely often contains $J_{ij}\cap L$ and misses $x$, since containing a ball about $x$ infinitely often would contradict Hausdorff convergence. Thus each recurrent set has $x$ on its boundary. For one realization of each, shrink to a common neighborhood of $x$ in which its boundary is a smooth graph and the open set is its fluid side.

Each of these finitely many recurring open sets in $L$ lies in $J_{ij}$ locally. Indeed any point in the open set has a whole ball missing infinitely many $D_m$, hence missing $K_0$. Its connected fluid half in the chosen neighborhood meets $J_{ij}$ and is therefore in that component. More precisely one can take a separate graph chart for each recurrent set, and then a smaller neighborhood common to all. It follows that in this smaller neighborhood all the recurrent sets agree with $J_{ij}$. Discard the finitely many other occurrences. This gives the asserted common wall. Each late $V_m$ vanishes there, and two late spaces span $V$ by (3). This proves (5).

Take a nonzero member of $V_i\cap V_j$. On $J_{ij}$ it vanishes on the boundary in $H_{ij}$ by (5) and on the remaining boundary by its physical zero values on $\partial H_{ij}$. Its restriction is in $H^1_0(J_{ij})$ by truncation, so $k^2$ is a Dirichlet eigenvalue on $J_{ij}$.

We now have the crucial inclusion
$$
                     H\subset H_{ij}\quad\text{for all sufficiently late
                       distinct } i,j .                                    \tag{6}
$$
Otherwise take pairs tending to infinity for which $J_{ij}\subsetneq H$. These sets eventually contain each compact subset of $H$ by the same finite paths argument. Each fixed ordered Dirichlet eigenvalue of $J_{ij}$ therefore tends to the corresponding one of $H$, by domain monotonicity and approximation of finitely many trial functions in $H^1_0(H)$ by smooth compactly supported ones. The index at which $k^2$ occurs is bounded by the eigenvalue count in the enclosing ball. Choose a subsequence with this index fixed at $p$. It follows that $\lambda_p(H)=k^2$.

But each proper inclusion omits an open subset of $H$. Indeed $H_{ij}$ is regular open and cannot be dense in $H$ without containing it. Thus $\lambda_p(J_{ij})>\lambda_p(H)$. In case of equality a nonzero combination of the first $p$ eigenfunctions of $J_{ij}$ extended by zero, chosen orthogonal to the first $p-1$ on $H$, would minimize the Rayleigh quotient there and be an eigenfunction on $H$. It vanishes on an open set, impossible by connectedness and continuation. This proves (6). No smoothness of the limiting set was used.

## 4. The boundary of the limiting region

Discard the initial indices in (6). Put $X=\partial H$, and let
$$
 R=\{x\in X:\ x\text{ belongs to at most one of the open sets } E_i\}.
$$
Then $R$ is compact. Every point of $X$ lies in the closure of every $E_i$ by (6). Thus each point of $R$ belongs to all but at most one of the actual boundaries $\partial D_i$.

We use [the common-patch lemma, Section 2](../scratchpad/finitely-many.md). If two walls share an open patch approached on the common fluid side from $H$, their entire connected boundary components coincide. The lemma applies here to any nonzero real field from $V_i\cap V_j$ on $H_{ij}$, since it agrees on the common side and has zero trace on both walls. Its proof by boundary doubling and propagation of contact is local, as detailed also in [the bounded-component argument](finite-realizations-in-five-dimensions.md). The unboundedness of the comparison region plays no role in that proof.

If $x\in X\setminus R$, choose $i,j$ with $x\in E_i\cap E_j$. Then $x\in H_{ij}$ by (6) and a small open ball about $x$. Now $J_{ij}=H$, so Section 3 shows that near $x$, $X$ agrees with a smooth patch common to all sufficiently late obstacles. By the common-patch lemma it belongs to a whole connected boundary component $S$ present in all sufficiently late obstacles. Call the distinct surfaces obtained this way $S$. They are compact and pairwise disjoint since any two occur together in a late obstacle. Also $H$ is on the unbounded side of every $S$, by connectedness of the physical exterior of that obstacle.

We will show that $X$ cannot separate a point of $C$ from infinity, a contradiction. Two details matter here because the number of components of the obstacles was not bounded.

**First, a connected subset of $X$ that meets one $S$ is contained in that $S$.** Put $F=X\cap S$. At points of $F\setminus R$ this follows locally from the smooth patch description and disjointness. Also $R\cap F$ is relatively open in $R$. Indeed choose two late obstacles containing $S$ as a boundary component. Near any point of $S$ their only boundary is $S$, and points in $R$ must belong to at least one of those two boundaries.

For a given $y\in X\setminus F$, take a relatively open neighborhood $U$ of $F$ in $X$ whose closure misses $y$ and $R\setminus F$, possible by compactness and the relative openness just proved. Its relative boundary misses $R$ and $F$. It is covered by finitely many other surfaces $S_1,\ldots,S_l$, using the local patch description off $R$. Then
$$
                       U\setminus\bigcup_{j=1}^l S_j
$$
is open and closed in $X$. It is open by compactness of the removed surfaces. Every possible missing limit point would be on a removed surface in $\overline U$, hence outside $R$, where $X$ locally lies in that surface. This excludes the limit point. The partition separates $F$ from $y$ as required.

**Second, $R$ does not separate a point $x_0\in C$ from infinity.** Otherwise let $O$ be the bounded component of $\mathbb R^n\setminus R$ containing $x_0$. It contains $H$ and $\partial O\subset R\subset\partial H$. Choose three of the remaining obstacles. To avoid interior slits take the unbounded component $O'$ of $\mathbb R^n\setminus\overline O$ and put $Y=\partial O'$. We have $Y\subset\partial O\subset R$ and $Y$ still separates $x_0$ from infinity. Every point of $Y$ has points of both $O'$ and $O$ arbitrarily near it.

At each point of $Y$ at least two of the three obstacle boundaries are present. Take a minimal cover of $Y$ by the finitely many connected boundary components of the three obstacles, counting identical surfaces only once. Each selected surface has a point of $Y$ missed by all the other selected surfaces. In a small chart at this point $Y$ lies on that surface alone. Each side of the chart is connected and misses the boundary of $O'$. One side must therefore lie in $O'$ and the other must miss $O'$, since both $O'$ and $O$ approach the point. The whole intervening patch belongs to $Y$.

On that patch the boundaries of the other two obstacles besides its owner give a finite closed cover. One of them contains a relatively open subpatch. Both physical exteriors approach it from $H$ since $Y\subset\partial H$, so the common-patch lemma makes the selected surface a component of at least two of the three obstacles. This holds for every surface of the minimal cover of $Y$. Any two selected surfaces occur together in some obstacle and thus are disjoint. The point $x_0$ is outside them all. Finitely many disjoint compact smooth boundary components cannot separate such a point from infinity. Discard enclosed insides and detour around each remaining bounded inside in its connected outer collar. This contradicts separation by $Y$.

## 5. Finishing the separation argument

A compact set $X$ separating a point from infinity in $\mathbb R^n$, $n\ge2$, has a connected component doing so. Here is a short proof. For two disjoint compact sets use their complements in the sphere. These open sets cover the sphere, so the Mayer–Vietoris sequence and $H_1(\mathbb S^n)=0$ give injectivity on zeroth homology from their intersection to the direct sum for the two sets. If the point and infinity are joined in each complement, their difference is zero in both zeroth homology groups, hence also in the intersection. This gives a path there. The argument iterates for a finite disjoint compact partition.

Partition $X$ by chains in $X$ of steps less than $1/m$, for successive positive integers $m$. These are refining finite open-and-closed partitions by compactness. Retain a nested separating piece at each step. Their intersection still separates, since any compact path avoiding it would miss one of the nested pieces. The intersection is connected, since a separation into two nonempty compact parts of positive distance would put all sufficiently late pieces in disjoint neighborhoods too far apart for their chains. This proves the assertion.

Apply it to $X=\partial H$. By Section 4 each connected component is either contained in one $S$ or contained in $R$. No such $S$ separates $x_0$ from infinity, and neither does $R$. This is the desired contradiction. The [one-wave finite list](../scratchpad/finitely-many.md) now permits inclusion of all competitors for each of the finitely many experiments.

**Adaptation to a planar crossing.** The two total fields extend near the crossing as analytic germs vanishing on both arcs, as in [the transverse crossing argument](../scratchpad2/transverse-crossing-descent.md). Take a basis of the given space of real germs. It extends to a common box about the crossing, shrinking once for this finite basis. For each experiment take the component of the first obstacle's fluid in that box containing the specified sector sufficiently close to the crossing. Its four real fields agree there with their continued germs and vanish on the relative boundary inside the box. On a smaller box about the crossing only finitely many intersections of those components are possible by Section 1, since each is regular open relative to the original box. In any proposed infinite sequence keep one such choice. There is now a single open ball lying in the sector and accessible within it from the crossing for all these experiments.

Use this ball as the starting set in Sections 2–5. The earlier unbounded and two-row reductions explicitly cover the prescribed crossing germs. Every remaining argument needs only the common starting set, the span bound on the germs and the physical zero traces on the individual walls. In particular the truncations on $J_{ij}$ use (5) and the actual walls. This proves the crossing version.

## 6. Another proof of the pairwise mixture step

The following part of the unbounded-passage reduction already follows from [the flux proof](six-solutions-and-nonparallel-directions.md). We give a second argument using the visible boundary. Fix two directions. If every two members of a family agree for some nonzero mixture of these waves, possibly different for every comparison, the family is finite.

Suppose there are infinitely many distinct obstacles. Retain an index $i$ and thin the remaining sequence so the unbounded common exterior $G_{ij}$ is the same $G_i$ for every later $j$, by [finiteness of visible boundaries](finite-visible-boundaries-for-all-mixtures.md). Both total fields of $i$ vanish on $\partial G_i$ since at least two distinct ratios must occur, by [finiteness for each fixed ratio](one-equal-amplitude-measurement.md). Iterate this selection. Then $G_i\subset G_{i+1}$ since $G_i$ misses every later obstacle. Every strict enlargement costs a fixed positive volume. On $G_{i+1}\setminus\overline G_i$ the total of $i+1$ for the mixture shared with $i$ vanishes on both boundaries. It is nonzero by continuation, so Faber–Krahn gives the bound. The difference is nonempty at a strict step by regular openness. All these enlargements lie in the bounded complement of the first $G_i$. Thus $G_i$ is eventually constant. On this common exterior both totals then agree for all remaining obstacles by exterior Dirichlet uniqueness. For a rough inner boundary one uses truncation away from zero in the Green identity on a large ball and the outgoing condition. This contradicts the one-wave finite list.

**What worked.** The deficit of one dimension in (1) prevents an open family of moving zero surfaces. This gives finitely many local choices for the third obstacle. The eigenvalue step converts those local choices into containment of a whole limiting fluid region. The separation argument keeps the conclusion valid with unbounded component counts.

**Where this stops.** The argument uses an enclosing ball and either a fixed region or fixed crossing germs. The result permits isolated matches and does not prescribe a numerical exceptional angle. At eight dimensions two four-dimensional spaces may have zero intersection and the local argument itself can fail. For example in the plane, for $0<\mu_1<\mu_2<k$ take the products of sine and cosine at frequencies $\mu_j$ in the first coordinate and $\sqrt{k^2-\mu_j^2}$ in the second, using all four products for each $j$. These eight independent solutions contain four independent functions vanishing on each vertical line, by shifting the first-coordinate sines.

[Checks](check_seven_solutions.py) verify the dimension thresholds, the eight-dimensional example and the finite cover count in the separation step.
