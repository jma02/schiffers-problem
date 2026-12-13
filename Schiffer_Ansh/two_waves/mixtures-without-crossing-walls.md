# Mixtures of two prescribed waves when component walls do not cross

Fix two distinct unit directions $d_1,d_2$, possibly opposite, $k>0$ and a reference sound-soft obstacle $D$ in $\mathbb R^n$, $n\ge2$. Obstacles are nonempty bounded open solids with $C^2$ boundary and connected exterior. Write $P=e^{ikd_1\cdot x}$, $Q=e^{ikd_2\cdot x}$ and denote by $F_H(I)$ the full complex pattern of $H$ at incident field $I$.

Consider an arbitrary family of competitors $H$, each satisfying

$$
       F_H(P+z_H Q)=F_D(P+z_H Q)                              \tag{1}
$$

for some complex weight $z_H$. Call a weight exceptional for the family if a competitor satisfies (1) there but fails at least one of the two separate measurements. Such a competitor has only one possible weight by linearity. The joint matches are finite by the [one-wave finite list](../scratchpad/finitely-many.md). All competitors fit in one ball $B_R$ by the [uniform enclosure for mixtures, Section 3](one-equal-amplitude-measurement.md).

Here are three results. No condition below is imposed on the position of $D$ relative to the competitors.

1. For **any strictly nested chain** of competitors the number of members is at most $2+\lfloor N/2\rfloor$, where $N$ counts Dirichlet eigenvalues of $B_R$ strictly below $k^2$, with multiplicities. No restriction on the number of components or how their boundaries touch is needed.
2. Suppose that for any two connected material components from the family, the components are identical, their closures are disjoint, or the closure of one is contained in the other. If the number of components per competitor is bounded uniformly, **the family is finite**, including over all amplitudes and phases. For connected competitors the bound is $4+2\lfloor N/2\rfloor$.
3. Keep the component condition in 2 but **drop the uniform bound on the number of components**. The exceptional weights lie on a finite union of circles and straight lines in the complex plane.

In 2, choosing a weight outside a finite set gives precisely the same candidate list in the family as the two separate measurements. In 3, one may choose a circle of amplitudes centered at zero avoiding the finitely many coincident circles. Then only finitely many phases on that circle are exceptional. These are statements for the fixed reference. They do not remove a competitor matching both separate waves.

## 1. The chain bound

Let $H_1\subsetneq\cdots\subsetneq H_L$ and let $u_j$ be the corresponding total fields extended by zero to the material. Use a ball containing all the closures strictly. They belong to $H^1(B_R)$. On an outer collar their germs are $f+z_j g$, where $f,g$ are the total fields of $D$ at $P,Q$, by (1) and Rellich's lemma. We can take the ball large enough to include $D$ as well.

The $2L$ real functions $\Re u_j,\Im u_j$ are independent. For each field separately, if a constant phase made it real on any open fluid set, it would be real throughout the connected fluid. The imaginary part of the phased incident sum would decay and hence vanish by averaging exponentials on balls. Its scattered field would then be real and outgoing, hence zero by the radiation condition and Rellich's lemma. A nonzero sum of the two incident waves cannot vanish on the whole wall. At points of the solid follow a line perpendicular to $d_1-d_2$ to the wall. The ratio $P/Q$ is constant along that line, which would give vanishing on an open set. This proves independence for one field. Now use successively the open differences $H_{j+1}\setminus\overline H_j$ and finally the common exterior to eliminate the coefficients in any relation.

For real functions set

$$
   q(v,w)=\int_{B_R}(\nabla v\cdot\nabla w-k^2vw),\qquad
   a(v,w)=\int_{\partial B_R}\partial_r v\,w .
$$

If $v$ comes from an earlier member and $w$ from a later member, $q(v,w)=a(v,w)$ by Green's formula, since $w$ vanishes on the earlier material. The same holds within one member. The form $a$ is symmetric on the outer data of these functions. Indeed all come from real solutions for the **same reference** $D$ with zero trace on its wall. Thus $q=a$ on the entire span.

The outer data have real dimension at most four. Their kernel in this span has dimension at least $2L-4$, belongs to $H^1_0(B_R)$ and has $q(v,v)=0$. Projection to the ball modes strictly below $k^2$ is injective on the kernel. Otherwise a nonzero vector with zero lower projection must be an eigenfunction at $k^2$ by the spectral expansion. It vanishes on the outer collar, which contradicts unique continuation. Thus $2L-4\le N$.

## 2. Two facts about the component condition

From now on assume the condition in result 2. In any finite comparison all maximal components under inclusion have disjoint closures. Each is a solid with connected exterior, and the complement of their closed union is connected by detouring along disjoint outer collars. The assertion for a single material component follows from connectedness of the exterior of its original obstacle, since other material components are separated from it. Consequently every relation of the total fields holding near infinity continues throughout this common exterior.

**There cannot be three pairwise disjoint competitors with disjoint closures.** Their scattered patterns are in the span of $F_D(P), F_D(Q)$. Continue a nontrivial linear dependence of the scattered fields from infinity. At a member with nonzero coefficient the other fields continue it through all its material. This would give an entire outgoing scattered field, hence the zero field, excluded by the incident-wave argument in Section 1. For connected competitors any three mutually incomparable members would be such a triple. Group a finite family by the length of the longest inclusion chain ending at each member. Members at the same level are incomparable. The bound in result 2 for connected competitors follows from Section 1.

**There is no infinite strictly increasing chain of components** among competitors at distinct weights. Suppose $W_1\Subset W_2\Subset\cdots$ are components of $H_1,H_2,\ldots$, respectively, with the weights pairwise distinct. On the common exterior of $H_1,H_2$ solve the two equations $u_i=f+z_i g$, $i=1,2$, for $f,g$. These are analytic continuations of the reference fields. The real analytic scalar

$$
  J=\left|(g\nabla f-f\nabla g)\wedge
             \overline{(g\nabla f-f\nabla g)}\right|^2
$$

is not identically zero there by the [rank calculation, Section 1](one-equal-amplitude-measurement.md). The squared norm sums over all two by two minors.

For $l\ge3$, $\partial W_l$ lies in that common exterior. A component of either early obstacle containing $W_l$ would contain its own distinct component $W_1$ or $W_2$. Near $\partial W_l$ on the outside, $u_l=f+z_l g$ by the connected common exterior of the three. Thus $f+z_lg$ vanishes on the wall, so $g\nabla f-f\nabla g$ annihilates its real tangent space and $J=0$ there.

Join a point just inside $W_3$ to the outside of the enclosing ball by a finite polygonal path in the common exterior of $H_1,H_2$. Choose all vertices, including the endpoints, where $J\ne0$, possible by density and openness. Each closed segment contains only finitely many zeros by analyticity. But the path meets every $\partial W_l$ for $l\ge3$ at distinct points. This proves the assertion.

## 3. Boundedly many components

If the family were infinite, the [finite list for each weight](one-equal-amplitude-measurement.md) would give a sequence at distinct weights. Pass to infinitely many with the same number $m$ of components and label them $W_i^1,\ldots,W_i^m$ in each $H_i$. Pass again to a subsequence on which the entire table of comparisons of $W_i^a$ with $W_j^b$ is independent of $i<j$. This elementary infinite selection for finitely many colors follows by retaining a first index and infinitely many successors with the same color against it, then repeating. Among retained indices take an infinite subsequence whose colors toward their successors agree.

For each label the components are constant, strictly decreasing or mutually disjoint, since strict increase was excluded in Section 2. Suppose a label $a$ gives mutually disjoint components. Then $W_i^a$ misses every component of every later member, including their boundaries. Indeed, containment of $W_j^b$ in $W_i^a$ for $i<j$ would place one nonempty component in two disjoint ones by taking two earlier indices. Containment the other way would force the components with label $b$ to intersect each other from the second index onward, since all contain $W_1^a$. They are thus constant or decreasing. For $1<i<j$ this gives $W_i^a\subset W_j^b\subseteq W_i^b$, impossible because $a\ne b$ in this case. Equality is excluded by the same reasoning.

Choose two later members. Their total fields interpolate $u_i$ by a complex linear combination outside the three obstacles. This combination solves Helmholtz throughout $W_i^a$ and vanishes on its boundary by exterior equality. It is nonzero there by continuation to infinity in the common exterior of the two later members. Thus $W_i^a$ supports a Dirichlet eigenfunction at $k^2$.

We use throughout the following volume bound. A nonzero $H^1$ function on $\mathbb R^n$ supported on a set of volume $V$ and satisfying $\int|\nabla v|^2\le k^2\int|v|^2$ requires

$$
                 V\ge v_0=\frac{(2\pi)^n}{2|B_{\sqrt2 k}|}.
\tag{2}
$$

Indeed normalize its $L^2$ norm to one. By Plancherel at least half the Fourier mass is in $B_{\sqrt2 k}$ and Cauchy–Schwarz bounds the squared unitary transform by $V/(2\pi)^n$. This applies to the zero-extended eigenfunctions above. Infinitely many disjoint components of this volume cannot fit in $B_R$. Hence every label is constant or decreasing. The competitors form a chain, contradicting Section 1. This proves result 2.

## 4. Local comparison at four weights

For result 3, suppose the exceptional weights cannot be covered by finitely many circles and lines. Successively choose a new weight outside every circle or line through any three earlier ones, avoiding repetitions. Three collinear points specify their line. This gives infinitely many competitors at distinct weights, **no four on a circle or line**. All subsequent selections are from this sequence.

Let $W$ be one material component of one of four such competitors. Suppose none of the four has a component strictly containing $W$. Each obstacle inside $W$ gives a local solid $K_i=H_i\cap W$, which may be empty or all of $W$. The four have a common fluid collar just outside $\partial W$, accessible from infinity. Their total fields on the collar are $f+z_i g$ for one pair $f,g$, obtained by solving for them with any two of the four fields.

Let $U$ be $W$ enlarged by a small outer collar, with boundary in this common fluid. For complex functions put

$$
  q_U(v,w)=\int_U(\nabla v\cdot\nabla\bar w-k^2 v\bar w),\qquad
  a_U(v,w)=\int_{\partial U}\partial_\nu v\,\bar w ,
$$

with the outer normal of $U$. For the four fields $a_U(u_i,u_i)=q_U(u_i,u_i)$ is real, since each has zero Dirichlet values on its own material. The imaginary part of $a_U(f+zg,f+zg)$ is a real polynomial

$$
             A+B\Re z+C\Im z+E|z|^2.
$$

A nonzero polynomial of this type cannot vanish at the four chosen points. Consequently $a_U$ is Hermitian on the two-dimensional space of outer data by polarization. This step is needed because the original obstacle $D$ need not have its entire boundary inside $U$.

**Local test.** Suppose three of the four local solids can be ordered as

$$
                     K_a\subseteq K_b\subseteq K_c=W,\qquad K_a\ne W .
$$

Then $|W\setminus K_a|\ge v_0$.

To prove this, choose a linear relation among $(1,z_a),(1,z_b),(1,z_c)$. All its coefficients are nonzero. Apply it to $u_a,u_b,u_c$ to obtain $w$. This function vanishes on the collar. By the local inclusions and Green's formula, $q_U=a_U$ for pairs taken in increasing order, and hence in both orders by the Hermitian property. Thus $q_U(w,w)=0$. The zero extension outside $U$ is supported in $\overline W\setminus K_a$.

This function is nonzero. If $K_a\ne K_b$, in an open part of $K_b$ outside $\overline{K_a}$ only the nonzero coefficient of $u_a$ contributes, and $u_a$ cannot vanish on an open fluid set. If $K_a=K_b\ne W$, near the inside of $\partial W$ the combination of $u_a,u_b$ cannot vanish identically. These fields are analytic through the wall, and on the outside their combination is a nonzero multiple of $u_c$. This proves the test by (2).

## 5. Allowing arbitrarily many components

Here is the consequence of the local test that deals with an unbounded number of material components.

**Claim.** Take an infinite subfamily in which a component $W$ of one member is strictly contained in no other component. Suppose all the local solids $K_i=H_i\cap W$ contain a common measurable subset $L\subset W$ with $|W\setminus L|<v_0$. Then every member contains $W$.

Suppose there is a proper local solid. There is exactly one owner of the full $W$, since two owners and a proper member, with any fourth member, contradict the local test. All remaining local solids are pairwise incomparable under inclusion. Indeed two comparable ones together with the full owner and any fourth member would give the same contradiction. In particular none is empty.

Fix one proper member $H_*$ and count its components in $W$. Discard the full owner. Among the components of all remaining members in $W$, take those maximal under inclusion. Every component lies in a maximal one since there is no infinite strict increase by Section 2. Distinct maximal components have disjoint closures.

For each maximal component $V$ we can apply the same local test in the remaining family with $V$ in place of $W$ and $L\cap V$ as common subset. Indeed no component strictly contains $V$ there, and $|V\setminus L|<v_0$. In particular every remaining member meets $V$. Otherwise an empty local solid, an owner of $V$ and any third local solid are comparable, and there is a fourth member. Thus there are only finitely many maximal components, since each contains at least one of the finitely many components of $H_*$.

There must be at least two maximal components. If there were just one, its owner would contain all other local solids in $W$, contradicting incomparability. Also $H_*$ cannot own all of them for the same reason. Choose one, $V$, in which $H_*$ is proper. We have recovered the original situation in $V$, with an infinite family, a full owner and the **same** proper member $H_*$, now with strictly fewer components in $V$ than it had in $W$. Indeed it also met each of the other maximal components. Repetition is impossible. This proves the claim.

There can be no infinite strictly decreasing chain $W_1\supsetneq W_2\supsetneq\cdots$ of components, where the inclusions mean that each later closure is inside the preceding component. Use just their respective owners $H_1,H_2,\ldots$ and put $L=\bigcap_j W_j$. For $i$ large enough $|W_i\setminus L|<v_0$. In the tail $j\ge i$ no member has a component strictly containing $W_i$, because it already has $W_j$ there. All contain $L$, but $H_{i+1}$ is proper in $W_i$. This contradicts the claim.

Finally the collection of **distinct** components in the original sequence must be finite. To see this, first take the maximal components of the entire collection. There are finitely many of volume at least $v_0$ by disjointness and the common ball. Any smaller maximal component belongs to every member by the claim with $L=\varnothing$, so there are finitely many of these too.

For each component $W$, consider all components strictly inside it and maximal among those strictly inside. If only finitely many competitors are proper inside $W$ and have no component containing $W$, they supply only finitely many such components. Otherwise use that infinite subfamily. Each maximal proper component $V$ is supplied by a member of it, and no member of it has a component strictly containing $V$. Again there are finitely many large ones by volume, and every small one belongs to every member of that subfamily. Thus at every stage there are finitely many immediate descendants. Every strict subcomponent is contained in some maximal proper one by the absence of infinite increase. If there were infinitely many components, one could start at a maximal component containing infinitely many, then repeatedly choose an immediate descendant containing infinitely many. This would give an infinite strict decrease. The collection is finite as asserted.

Only finitely many distinct obstacles can be formed from it. This contradicts our selection at distinct exceptional weights, proving result 3. $\square$

The [finite checks](check_mixture_components.py) illustrate the four-point determinant and the strict decrease in component counts in a finite model of the subdivision step.

**What worked.** The outer energy identity controls a whole inclusion chain. A path through the first two exteriors excludes endless growth of even a single component. The local identity at four weights then controls endless subdivision, without any minimum gap, curvature bound or uniform bound on the number of components.

**What remains.** The component condition excludes crossings and unequal components that touch. For a family with unbounded numbers of components, four points on one circle or line do not determine the polynomial in Section 4. For example $|z|^2-1$ vanishes at every equal-strength weight. The outer energy identity alone does not imply the local identity around a single component. Even if the list for mixtures is finite, an obstacle matching both prescribed directions remains in the list for every weight.
