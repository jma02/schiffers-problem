# Countability from the dimension of the changes in the measured patterns

Let $n\ge2$ and $k>0$. All obstacles below are bounded nonempty sound-soft solids with $C^2$ walls and connected exteriors. They can have several components. Fix $m\ge1$ distinct incident directions $d_1,\ldots,d_m$ in advance. For any family $\mathcal D$ of obstacles put
$$
 r=\dim_{\mathbb C}\operatorname{span}
 \{u_D^\infty(\cdot,d_j)-u_{D'}^\infty(\cdot,d_j):
              D,D'\in\mathcal D,\quad 1\le j\le m\}.
 \tag{1}
$$
Use a **single space of functions of the observation direction** for all changes of all columns.

**Theorem 1.** If $r\le m$, the family $\mathcal D$ is at most countable. There is no uniform bound on the diameters or the numbers of components in the hypotheses.

For one direction this covers all patterns on a fixed complex affine line. For two directions it covers any family in which the changes of both columns belong to the same complex plane. For instance, any continuous nonconstant path of obstacles in the Hausdorff metric must have at least three linearly independent changes among the two measured columns. Continuity of the forward map is not required for that inference. A connected countable metric space is a point, by taking distances from one point.

The proof uses conservation of energy to find a **single scalar real analytic function** that must vanish on exposed candidate walls. A countable family of local continuations and a finite-dimensional argument then allow for the obstructions to continuation caused by the different solids.

**Theorem 2.** Fix a nonempty bounded connected open set $C$ in $\mathbb R^n$. Suppose
$$
 h=\dim_{\mathbb R}\{f\in H^1_0(C;\mathbb R):(\Delta+k^2)f=0\}\le9 .
 \tag{2}
$$
Consider all triples $(D,\{d_1,d_2\},D')$ where $D'\ne D$, the two directions are distinct, and the following hold.

* The two complete complex patterns of $D$ agree with those of $D'$ at their respective directions.
* $C$ is contained in the exterior of $D$, and both total fields of $D$ vanish on $\partial C$, using their continuous exterior traces.

There are at most countably many such triples, even varying both directions and allowing opposite directions. The conclusion about $D$ and the two directions holds without requiring $D'$ to exist. In particular, for a fixed pair $K\Subset W$ with connected $C=W\setminus\overline K$ satisfying (2), there are only countably many common auxiliary obstacles $A$ and pairs of directions that work for $A\cup K,A\cup W$, with $\overline A$ disjoint from $\overline W$ and the stated admissibility conditions.

The [earlier fixed-region theorem](fixed-region-varying-arrays.md) gives finiteness at $h=4$ under either of two additional bounds, and countability of the directions alone at arbitrary $h$. The new conclusion concerns the actual obstacles as well, for $5\le h\le9$. It implies that the entire geometry is fixed by every connected group of rotations preserving $C$ whenever the triple exists. Indeed rotate the triple and use connectedness as above.

## 1. Energy conservation gives a scalar equation for all the walls

Assume toward a contradiction that $\mathcal D$ is uncountable. By restricting to an uncountable subfamily take a common integer ball $B_R$ containing the closures strictly. Treat each measured tuple as one vector in the product of $m$ copies of $L^2(S^{n-1};\mathbb C)$. Its complex affine hull has dimension at most $mr$. Restrict again to an uncountable family of **minimal complex affine dimension** of the tuples among all uncountable subfamilies. Denote its affine hull by $\mathcal H$. Every uncountable subfamily now has affine hull $\mathcal H$. Recompute $r$ for this family, so still $r\le m$.

Use row vectors of total fields $U_D$ in the exterior $E_D=\mathbb R^n\setminus\overline D$. Fix $D_0$ in the family. Choose outgoing fields $V_1,\ldots,V_r$ outside $B_R$ whose far fields are an orthonormal basis of (1). They can be obtained as linear combinations of differences of total fields for the **same** direction. Write $V=(V_1,\ldots,V_r)$. Rellich uniqueness gives matrices $C_D$ of size $r\times m$ with
$$
               U_D=U_{D_0}+V C_D\quad\text{outside }B_R .
 \tag{3}
$$
The affine coordinates $C_D$ of the tuples are unique. In particular, any affine combination of tuples gives the same affine combination of total fields there, because the plane waves have been fixed.

For rows of solutions define a matrix using any sphere of radius $s>R$,
$$
 [P,Q]=\frac{1}{2ik}\int_{\partial B_s}
        (P^*\partial_\nu Q-(\partial_\nu P)^* Q)\,dS .
$$
Green's formula makes it independent of $s$, with $[P,Q]^*=[Q,P]$. For each obstacle $[U_D,U_D]=0$ by the zero boundary values. For outgoing waves it gives the Gram matrix of their far fields by taking $s\to\infty$, using $w(s\theta)=s^{-(n-1)/2} e^{iks}(w^\infty(\theta)+O(s^{-1}))$ and the differentiated expansion. Thus $[V,V]=I_r$. Put $A=[V,U_{D_0}]$. Expanding (3) and completing the square gives
$$
                 (C_D+A)^*(C_D+A)=A^*A.                            \tag{4}
$$

If $A$ has a nonzero kernel, choose $0\ne c\in\ker A$. Then $U_Dc=U_{D_0}c$ by (4). This includes $r=0$. Use
$$
                         G=|U_{D_0}c|^2 .
$$
It is not identically zero. A nonzero linear combination of distinct incident plane waves cannot decay at infinity, by averaging its squared modulus on a ray with distinct projected frequencies.

Otherwise $r=m$ and $A$ is invertible since $r\le m$. The matrix $O_D=(C_D+A)A^{-1}$ is square and unitary. Now
$$
            U_D A^{-1}=U_{D_0} A^{-1}-V+V O_D .
$$
Use the scalar
$$
      G=\|U_{D_0} A^{-1}-V\|^2-\|V\|^2 .
 \tag{5}
$$
It is strictly positive sufficiently far away. Indeed the incident row has constant Euclidean norm $\sqrt m$, multiplication by $A^{-1}$ is bounded below, and the outgoing fields decay.

Both choices give a real analytic $G$ that is nonzero somewhere outside $B_R$. On any common continuation of the fields in (3) from infinity, **vanishing of the continued row $U_D$ at a point implies $G=0$ there**. For (5) this uses $\|V O_D\|=\|V\|$.

## 2. Moving the equation to an exposed wall

Consider the countable collection of open sets $P$ each made of the exterior of $\overline B_R$ and a finite chain of open balls with rational centers and radii, the first meeting that exterior and successive balls overlapping. Let $\mathcal D(P)$ consist of the obstacles for which $P\subset E_D$.

If $\mathcal D(P)$ is countable, mark its members as exceptions. Otherwise a finite selection of members has tuples affinely spanning $\mathcal H$. By affine combinations of the corresponding physical fields on $P$, we have a continuation $\widetilde U_D$ of **every** tuple's row to $P$. It depends affinely on the tuple. Relations among choices of coefficients hold first outside $B_R$ by (3), then throughout $P$ by unique continuation. In particular these fields are the physical fields on the component of $P\cap E_D$ connected to infinity in $P\cap E_D$. The row $V$ also continues to $P$ by column differences. The resulting function $G_P$ is real analytic on the connected $P$, is not identically zero there, and has the vanishing property just proved. Different passages are treated separately. We need no single-valued continuation around the obstacles.

For this $P$ choose a countable set $Z_P$ of points of $G_P=0$ dense along every relatively open smooth hypersurface patch on which $G_P$ vanishes. Here is a direct construction. For each coordinate direction take all lines parallel to it with rational transverse coordinates. Include the isolated zeros on each such line in $P$. There are countably many. In any open part of a smooth patch, take a smaller graph over a coordinate hyperplane in an open cylinder compactly contained in $P$. Some point of the cylinder has $G_P\ne0$ by real analyticity. Hence there is a rational transverse coordinate for which the line meets the graph and the function is nonzero somewhere on the same vertical interval. Analyticity on that interval makes the zero on the graph isolated. This proves the density assertion, including when all first derivatives vanish on the patch.

For each $z\in Z_P$, consider the equation
$$
                         \widetilde U_D(z)=0 .                       \tag{6}
$$
It is affine linear in the tuple on $\mathcal H$. If it does not hold on the entire affine hull, at most countably many members of our family can satisfy it, by minimality of the affine dimension. Mark those members too. Taking all $P$ and all $z$ removes at most countably many obstacles.

Choose any two remaining obstacles $D_i,D_j$. Let $H$ be the unbounded component of $E_{D_i}\cap E_{D_j}$. We claim that both physical rows vanish on $\partial H$. At a point on both walls this follows from the boundary conditions. Otherwise, say $x\in\partial D_i\cap E_{D_j}$ with $x\in\partial H$. In a small chart contained in $E_{D_j}$ the connected fluid side of the first wall belongs to $H$. Take a path in $H$ from outside $B_R$ to that side, and then cross a small patch about $x$ inside $E_{D_j}$. We may cover the path and the patch by a passage $P$ as above contained in $E_{D_j}$, keeping the path through $H$ to the fluid side. Indeed the part up to the chart can be covered by a finite chain in $H$ and the final ball can contain $x$ in the chart. Shrink the patch so its fluid side connects to that path in $P$.

Since $D_j$ was not removed, $\mathcal D(P)$ is uncountable. The continuation $\widetilde U_{D_i}$ is the physical row on the fluid side of the patch and hence vanishes on the patch by continuity. Thus $G_P$ vanishes there. At every point of $Z_P$ on that patch, (6) must hold for the entire affine hull, since $D_i$ was not removed. In particular $\widetilde U_{D_j}$ vanishes there and, by density, on the patch. Since $P\subset E_{D_j}$, this is exactly the physical row of $D_j$. This proves the claim.

The difference of the two rows is outgoing and vanishes on $\partial H$. Exterior uniqueness applies also when the walls of the union are irregular. Indeed a compactly cut off real or imaginary part $f$ of the difference belongs to $H^1_0(H)$ by approximation with $(f-t)_+-(-f-t)_+$ as $t\downarrow0$, since it is continuous, vanishes on the boundary and has finite local energy up to it. Green's formula with a cutoff at a large sphere therefore gives zero imaginary flux there, and the radiation condition and Rellich uniqueness give equality throughout $H$. Consequently the uncountably many remaining obstacles all have the same tuple. The [finite-list theorem for one column](../scratchpad/finitely-many.md) contradicts this. This proves Theorem 1.

## 3. Applying the bound to a fixed region of disagreement

Group choices of $D$ and directions by integer enclosing balls and by rational passages from infinity to a fixed point of $C$ in the exterior of $D$. These countably many groups cover all choices. Within each group all fields are defined on the same connected union of the passage and $C$. Each total field on $C$ belongs to the complexified eigenspace in (2) by the truncation argument above, since its boundary trace vanishes. At most $h$ distinct directions occur in the group. In fact, select one field per direction. A complex linear relation on $C$ extends to infinity through the passage, where averaging the distinct incident waves forces every coefficient to be zero.

Fix one ordered pair of directions in that group. With notation (1), we claim
$$
                              4+2r\le h .                           \tag{7}
$$
To see this, take any finite independent list of far-field differences from (1), and let $V_\ell$ be the corresponding total-field differences on the union of the passage and $C$. They are outgoing at infinity. Use the two total fields $U_1,U_2$ of one fixed representative in the group. All real and imaginary parts of these fields and of the $V_\ell$ are in the eigenspace on $C$. Suppose a real relation is written as
$$
             \Re\left(c_1U_1+c_2U_2+\sum_\ell b_\ell V_\ell\right)=0 .
$$
Continue this relation to infinity. With $P=c_1 e^{ikd_1\cdot x}+c_2 e^{ikd_2\cdot x}$, we have $\Re P\to0$, so $\Re P=0$ identically by averaging after grouping equal frequencies. The outgoing part of the expression in parentheses is then purely imaginary, hence also incoming, and therefore zero outside the ball. Continuing the **complex** equality back to $C$ shows that $P$ itself belongs to $H^1_0(C)$.

If the directions are not opposite, $\Re P=0$ already forces $c_1=c_2=0$ by distinctness of all four signed frequencies. If they are opposite, $P$ has zero derivative in any direction perpendicular to $d_1$. Its zero extension from $C$ has the same zero weak derivative by the $H^1_0$ property. Being compactly supported, it is zero. Thus again both coefficients vanish by independence of the two exponentials on $C$. The remaining complex relation among the outgoing fields forces every $b_\ell=0$ by the choice of far-field differences. This proves (7), including the finiteness of $r$.

For $h\le9$ equation (7) gives $r\le2$. Theorem 1 gives countably many choices of $D$ in the group for the pair of directions. Taking the countable union and then applying the finite-list theorem to each first measurement for $D'$ proves Theorem 2.

**What worked.** The flux identity applies simultaneously to all the incident waves. At $r=m$ its square matrix is unitary after normalization, giving a scalar equation independent of which candidate wall is being tested. The proof can use that equation on different passages without assuming that all the obstacles leave one common path. The second use of the complex relation in (7) keeps the same dimension bound for opposite directions.

**Where this stops.** For $r>m$ a full column rank matrix in (4) yields a rectangular isometry. Multiplying a row by it need not preserve the norm, so (5) no longer has to vanish on the wall. Countability allows isolated coincidences even at $r=0$. The fixed-region conclusion does not compare different choices of $C$.
