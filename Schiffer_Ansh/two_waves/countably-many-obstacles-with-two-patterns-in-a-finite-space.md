# How many obstacles can have their two patterns in a given finite-dimensional space?

Fix $k>0$ and distinct directions $d_1,d_2\in S^{n-1}$, $n\ge2$. They may be opposite. For a bounded sound-soft obstacle $D$ with $C^2$ boundary and connected exterior $E_D=\mathbb R^n\setminus\overline D$, write
$$
 P(D)=\big(u_D^\infty(\cdot,d_1),u_D^\infty(\cdot,d_2)\big)
                      \in L^2(S^{n-1})^2 .
$$
Use full complex data. The scattered fields are outgoing and the total fields $u_D(\cdot,d_j)$ have zero trace on $\partial D$.

**Theorem 1.** If $L$ is a finite-dimensional complex affine space of pattern pairs, there are at most countably many distinct $D$ with $P(D)\in L$. This remains true for a countable union of such spaces, in particular a translate of a space with a countable algebraic basis.

There is no common size bound, component bound, or bound on the coefficients in $L$. For exact data the [one-pattern finite list](../scratchpad/finitely-many.md) gives finiteness. Here even both patterns can be uncertain. For example, in each pattern one may lose an arbitrary finite set of spherical harmonic coefficients, with no bound on the number or orders lost. Indeed the differences from a fixed reported pair are then finite sums from a countable basis. The theorem does not apply to an arbitrary small error in norm.

## 1. Proof of Theorem 1

We use the [common-wall theorem](common-walls-in-a-finite-space-of-outgoing-fields.md). On a connected open set $E$ containing the exterior of a ball, fix a finite-dimensional space of outgoing solutions. Every open $C^1$ hypersurface on which the two prescribed incident waves plus two corrections from this space vanish lies in the zero set of a **single** nonzero real analytic function on $E$. The function works simultaneously for all choices of the corrections.

Suppose an uncountable collection of distinct obstacles gives pairs in one finite-dimensional affine space.

**A common system of coordinates.** We can restrict to an uncountable subcollection in the following situation. There is a reference boundary $\Gamma=\partial D_0$ with exterior normal $\nu$ and a tubular coordinate system
$$
       X(p,s)=p+s\nu(p),\quad p\in\Gamma,\quad -\delta<s<\delta .
$$
The volume factor relative to $dS(p)\,ds$ lies between $1/2$ and $2$, and $16k^2\delta^2<1$. The obstacles agree with $D_0$ off the collar. In the collar they are given by $s<f_D(p)$ for $C^1$ functions $|f_D|<\delta/4$.

Here are details of the selection. First restrict to uncountably many solids inside one ball with a margin. Represent each by its signed distance (positive outside), smoothly clipped to constants of opposite sign away from its own tubular neighborhood, with no extra zeros. These are distinct points of the separable space $C^1$ on the closed ball. Separability follows by embedding via values and first derivatives into a finite product of spaces of continuous functions. In a second countable space, only countably many members of a set have some neighborhood meeting that set at most countably, by taking a countable base. Choose a remaining member for $D_0$. Take $\delta$ so small that its defining function equals $s$ on the collar and the stated bounds hold. Sufficiently close defining functions have positive $s$-derivative there and unchanged signs away from $|s|<\delta/4$, by compactness. The implicit function theorem gives the graphs.

In this chart the common exterior of **any finite number** of the solids is connected. In the collar its lower boundary is the maximum of the corresponding heights. The increasing piecewise linear homeomorphism of $[-\delta,\delta]$ fixing the endpoints and sending zero to this maximum, applied on every normal, carries $E_{D_0}$ onto that common exterior and extends by the identity elsewhere.

**A basis below a patch.** Among uncountable subcollections in this chart choose one, $\mathcal F$, for which the dimension of the complex affine hull of the pairs is minimal. Replace $L$ by that hull. Then
$$
       \text{every uncountable subcollection of }\mathcal F
                           \text{ affinely spans }L.                 \tag{1}
$$
Take a countable base of open sets $O$ on $\Gamma$ with arbitrarily small closures around each point, and rational $b\in(-\delta/2,\delta/2)$. Set
$$
       \mathcal F_{O,b}=\{D\in\mathcal F:\max_{\bar O} f_D<b\}.
$$
If this is countable, mark all its members for removal. Otherwise fix an affine basis of pattern pairs from it, given by solids $D_0^*,\ldots,D_r^*$ where $r=\dim L$. Let $E$ be their common exterior. In particular $E$ contains all $X(p,s)$ with $p\in O$, $b<s<\delta$.

For $P\in L$ write $P=\sum_i c_i P(D_i^*)$, $\sum_i c_i=1$, in unique affine coordinates. Define on $E$
$$
             U_j(P,x)=\sum_i c_i u_{D_i^*}(x,d_j),\qquad j=1,2 .
$$
The incident terms have coefficient one. For every $D\in\mathcal F$, Rellich's lemma and connectedness of $E\cap E_D$ give
$$
             U_j(P(D),x)=u_D(x,d_j),\qquad x\in E\cap E_D .         \tag{2}
$$
Thus both $U_j(P(D),\cdot)$ vanish on the part of the graph over $O$ with $f_D>b$, by continuity from the exterior. Their scattered parts belong to the finite-dimensional space generated on $E$ by the $2(r+1)$ scattered fields of the basis obstacles. The common-wall theorem provides a nonzero real analytic function $H$ on $E$ vanishing on **all** these graph patches.

**Counting heights.** Choose a countable dense set $T_{O,b}\subset O$ of points $p$ for which
$$
                  s\longmapsto H(X(p,s)),\qquad b<s<\delta ,
$$
is not identically zero. Such points are dense since otherwise $H$ vanishes in an open subset of $E$. Each normal is a straight line, so only countably many zeros occur on it. For each $p\in T_{O,b}$ and each such zero $s$, mark the members of
$$
                  \{D\in\mathcal F:f_D(p)=s\}
$$
if this set is countable. If it is uncountable, (1) and the affine dependence on $P$ give
$$
                   U_j(P,X(p,s))=0\quad\text{for every }P\in L,
                          \qquad j=1,2 .                            \tag{3}
$$
Indeed at this point the two evaluations vanish for the entire uncountable subcollection.

Carry out these choices in the original $\mathcal F$ for every $O,b$, then remove all marked members at once. Only countably many have been removed. Take two distinct survivors $A,B$, interchanging them if necessary so that $f_A<f_B$ somewhere. At each point of this strict inequality take $O,b$ around it with
$$
                  \max_{\bar O}f_A<b<\min_{\bar O}f_B .
$$
Since $A$ survived, a basis was chosen for this $O,b$. At every $p\in T_{O,b}$ the height $s=f_B(p)$ is a zero of the restriction of $H$. Since $B$ survived, (3) holds there. Evaluate (3) at $P(A)$ and apply (2). By continuity on this patch,
$$
     u_A(X(p,f_B(p)),d_j)=0\qquad\text{wherever } f_A(p)<f_B(p).    \tag{4}
$$
The patch and the basis can depend on the point. No single patch has to move for every pair.

**The thin region.** Let $G$ consist of all $X(p,s)$ with $f_A(p)<s<f_B(p)$. On this nonempty open set $u=u_A(\cdot,d_1)$ solves Helmholtz, has finite energy and vanishes continuously on the entire boundary by (4) and its own boundary condition. At points where the graphs meet the latter condition suffices. Hence $u\in H^1_0(G)$, even for irregular $G$. For each real component $v$, the functions $(v-t)_+-(-v-t)_+$ have compact support in $G$ and converge in $H^1$ as $t\downarrow0$ by the Sobolev chain rule and vanishing of the gradient almost everywhere on the zero set.

Testing the equation and using the one-dimensional inequality along each normal gives
$$
 \int_G |u|^2\le 4(2\delta)^2\int_G|\nabla u|^2
                 =16\delta^2 k^2\int_G|u|^2 .
$$
Indeed on each interval the squared length bounds the Poincaré constant by integration from one endpoint and Cauchy–Schwarz. The factor four bounds the ratio of volume factors. One can first apply this estimate to compactly supported smooth functions and pass to the limit. Thus $u=0$ in $G$, impossible by continuation in $E_A$ and the nondecaying incident wave. This proves the theorem for one affine space, and a countable union follows immediately. $\square$

## 2. Measurements and families of shapes

**One further scalar measurement.** In the setting of Theorem 1 choose an additional incident direction from any prescribed uncountable subset of $S^{n-1}$ after the affine uncertainty set is given. One can choose it so that the full patterns of all candidates at this direction are pairwise distinct. Then at a single suitably chosen observation direction in any desired open patch the complex values are already pairwise distinct.

For clarity, for each fixed distinct pair $A,B$ only finitely many incident directions give identical full patterns. To see this, let $G_\infty$ be the unbounded component of $E_A\cap E_B$. After interchanging the two obstacles if necessary, $E_A\setminus\overline{G_\infty}$ contains a nonempty bounded open component $C$ (one exterior meets the interior of the other solid). For every matching direction, the field for $A$ has zero trace on $\partial C$. On $\partial A$ this is its own condition. Elsewhere the points are on $\partial G_\infty\cap E_A\subset\partial B$, where agreement from $G_\infty$ gives the zero. Thus the restrictions lie in the Dirichlet eigenspace at $k^2$, using the truncation argument above. It has finite dimension by compactness of $H^1_0(C)\hookrightarrow L^2(C)$, by zero extension to a ball. Any finite list for distinct directions is independent, since a relation continues through $E_A$ to infinity. A finite sum of distinct incident plane waves cannot decay there unless all coefficients vanish, by taking a ray with distinct projected frequencies and averaging against each frequency.

There are only countably many pairs to separate. Avoid all their finite exceptional sets, and also the two original directions. For this new incidence the nonzero analytic differences of patterns have nowhere dense zero sets on the sphere. Baire's theorem gives the observation direction. The choices depend on the candidate set. This is an existence assertion and gives no lower bound on the separation between measured values.

**Continuous and analytic families.** A connected family of closed solids in the Hausdorff metric whose data lie in the union of Theorem 1 consists of a single shape. Indeed the distance to any fixed member has connected countable image. Consequently the affine span of the two patterns along any nonconstant continuous path of shapes has uncountable algebraic dimension.

Suppose moreover that an injective family $t\mapsto D_t$ is parametrized on an open subset of a finite-dimensional Euclidean space and $P(D_t)$ is real analytic as an $L^2$-valued map. For one finite-dimensional affine space $P_*+V$ the parameters with $P(D_t)\in P_*+V$ form a locally finite set, hence are finite in each compact subset of the parameter domain. The scalar function
$$
                   \big\|(I-\Pi_V)(P(D_t)-P_*)\big\|^2
$$
is real analytic, where $\Pi_V$ is the orthogonal projection. Its zero set is countable by Theorem 1 and injectivity. Its connected components are singletons and locally finite by [Bierstone and Milman, *Semianalytic and subanalytic sets*, Corollary 2.7(2)](https://www.numdam.org/item/PMIHES_1988__67__5_0.pdf#page=10). The local finiteness conclusion uses a single affine space.

## 3. A fixed region and arbitrary surrounding obstacles

**Theorem 2.** Fix any nonempty bounded connected open set $C$. Consider all choices of $D$ and distinct directions $d_1,d_2$ such that
$$
        C\subset E_D,\qquad u_D(\cdot,d_1)=u_D(\cdot,d_2)=0
                                      \quad\text{on }\partial C ,
$$
using continuous exterior values. There are at most countably many triples $(D,d_1,d_2)$. One can include in the count a different obstacle $D'$ giving the same full patterns at the two directions.

In particular take fixed $K\Subset W$ with $C=W\setminus\overline K$ connected. Allow an arbitrary common auxiliary obstacle $A$ separated from $\overline W$, with both $D=K\cup A$ and $D'=W\cup A$ admissible. Equality of the two patterns gives the boundary condition on $\partial W$ by Rellich's lemma and connectedness of $E_{D'}$. Thus at most countably many choices of the **whole** array $A$ and both directions can give a match. This extends the countability part of the [multiplicity-four result](fixed-region-varying-arrays.md) to every multiplicity. The earlier finiteness results there use additional assumptions.

**Proof.** Write $h$ for the complex dimension of the Dirichlet eigenspace on $C$ at $k^2$. As above it is finite, and the restricted total fields belong to it. Fix a rational point in $C$. Group the choices by a positive integer $R$ with $C,\overline D\subset B_R$ and a polygonal path with rational vertices from the fixed point to outside $\overline{B_R}$ in $E_D$. Such a path exists by openness and connectedness and approximation of a compact path. These countably many groups cover all choices.

In one group every finite collection has a common open region connecting $C$ to infinity, by taking the component of the common exterior containing the shared path. Select a basis of at most $h$ restricted physical total fields for the span on $C$ of all the fields in the group. Express any other field as a linear combination on $C$ and continue this finite relation to infinity. The plane terms must agree by the ray argument above. Hence all incident directions in this group occur among the at most $h$ basis directions, and all scattered far fields lie in the span of their basis patterns. For each possible pair of directions apply Theorem 1 to the product of two copies of this span. Finally for each such triple there are only finitely many $D'$ by the [one-pattern finite list](../scratchpad/finitely-many.md). $\square$

The conclusion also holds modulo simultaneous rigid motion if $C$ is specified only up to similarity. Indeed if $C$ is replaced by a rotated and translated copy of $rC$, then $r^2 k^2$ must belong to the discrete Dirichlet spectrum of $C$. For each of the countably many possible positive scales choose coordinates fixing the region as $rC$ and rotate the directions accordingly. Translating an obstacle and region together only introduces constant incident phase factors in the transformed total fields, preserving the zeros and pattern equalities.

**What worked.** A countable collection of local comparisons suffices even when the moving parts of the boundaries shrink. Minimal affine dimension forces vanishing for every affine combination at a height attained uncountably often. Having two distinct directions enters through the common-wall theorem.

**What remains.** Countability permits isolated pairs of shapes with the same two prescribed patterns. It also permits sequences accumulating at the edge of a common exterior, where the analytic function controlling the walls need not extend. The [checks](check_countable_two_patterns.py) illustrate the affine spanning step, the collar estimate and the distinction between countability and finiteness. They are independent of the proofs.
