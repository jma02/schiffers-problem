# Isolating two candidates whose components all radiate

Fix one incident plane wave, its frequency and its full far-field pattern. Use the admissible class of the finite-list theorem, or restrict throughout to its $C^2$ subclass. The individual far field of a material component is the far field of its boundary source in the **complete configuration**. Write $D_*$ for the obstacle obtained by deleting every component of $D$ with zero individual far field. It still gives the measured pattern, and every component left in it radiates. Call it the reduction of $D$. Write $A\vee B$ for the union with every bounded hole filled.

**Theorem.** Suppose two candidates have different reductions. Inside their filled union, choose an inclusion-minimal filled join $W$ of two distinct reduced candidates. Exactly two reduced candidates $A,B$ lie in $W$. Exactly one material component $P$ of $W$ has different fillings in $A,B$. Both fillings have the same **nonzero** partial far field. All other components of $W$ are present whole in both. Every proper reduced candidate in $W$ is inclusion-minimal among all candidates for the original measurement.

For $R=A,B$, let $G_R$ have as vertices the connected admissible solids $Q$ compactly contained in $P^\circ\setminus R$ for which $U_R=0$ on $\partial Q$. Join two vertices when their closed solids intersect. The full list inside $W$ is the disjoint union of the two families obtained by adjoining an independent set of $G_R$ to $R$. In particular every candidate in $W$ other than $A,B$ is disconnected. For any two candidates inside $W$,

$$
                 D\vee K=W \quad\Longleftrightarrow\quad
                 D_*\ne K_* \qquad (D\ne K).
$$

Thus every ambiguity inside a proper filled subenclosure comes solely from silent additions. The original measurement may have further candidates outside $W$.

**Proof.** Finiteness gives the minimal join. Any two distinct reduced candidates inside it generate it. A proper reduced submatch $R\subsetneq W$ with a strictly smaller physical match $H$ would contain the two distinct reduced candidates $R,H_*$, contradicting minimality.

Apply the manuscript's local scattering product to the separated components $P_j$ of $W$, whose joint exterior has Lipschitz boundary. A local filling $A_j$ fixes the total field $I_j+v_{A_j}$ near its material, independently of the choices on other carriers. In particular it fixes each constituent's conormal and individual far field. The product therefore restricts to a product of choices for which every constituent radiates. A zero partial far field on $P_j$ allows only the empty reduced choice. Indeed $v_{A_j}$ then vanishes off $A_j$ by exterior uniqueness, and $I_j$ extends through each constituent, vanishing on its wall. Green's identity against plane waves gives zero individual far field. A carrier empty in both generating candidates cannot belong to their filled join, since the other separated carriers have connected joint exterior and leave its frontier accessible. Consequently every $P_j$ has nonzero partial far field.

Every proper filling misses a frontier point of its carrier, as one sees by following a path through its connected exterior starting at a missing interior point. If two carriers each had several reduced choices, fix a proper choice on the first and vary the second. Two distinct resulting reduced candidates miss a common frontier point of $W$, which can be approached from $E_W$. Their join cannot be $W$. Likewise a unique choice on a fixed carrier must fill it completely. This proves the one-component assertion.

If $W$ is admissible, each of its components radiates, so $W$ is itself a reduced candidate. By nested contact a proper candidate meets no point of $\partial P$. Two proper reduced candidates would then have a join missing that frontier, so there is exactly one. Its filling on $P$ is nonempty because the partial pattern there is nonzero. If $W$ is not admissible, the pair-join theorem gives an exposed transverse switch. Any third reduced candidate would have to generate $W$ with each of the two owners, and hence contain both exposed faces at the switch. Their distinct limiting tangent planes exclude this for an admissible wall. This proves the exact count of reductions.

The component-deletion theorem now describes every full candidate with reduction $R$ by independent insertions detached from $R$. Inside $W$ they are confined to $P$, as the other carriers are already occupied whole. An insertion $Q$ cannot meet $\partial P$. At a putative contact the other reduced candidate supplies a smooth exposed face, since $Q$ is separated from $R$. Local nested contact and propagation of the shared patch identify $Q$ with that owner's entire material component. The two configurations containing this component have an outside collar of its whole connected wall free of their other, separated components. The collar meets $E_W$ at the exposed patch, so their fields, conormals and individual patterns there agree. One assigns zero radiation to the component and the other assigns nonzero radiation, a contradiction. Conversely any allowed independent selection restricts the field of $R$ to the new exterior and preserves its reduction. The vertex sets are finite because each single insertion gives a distinct member of the finite list.

Finally, candidates reducing to different members generate $W$ by monotonicity of the filled join. For two distinct candidates with the same reduction $R$, that reduction is proper, since $W$ itself admits no insertion inside $W$. Choose a frontier point of $P$ missed by $R$. Both candidates miss it because all insertions are compactly inside $P^\circ$, and it remains accessible from outside $W$. Their join misses it as well. This proves the equivalence.

The unrestricted minimal join can isolate a silent insertion. Minimizing over pairs with different reductions retains a difference in the emitting material and accounts for every full candidate in the enclosure. [Local scattering product](../finite-list/finite_list.tex#L5182) · [Component deletion](../finite-list/finite_list.tex#L5281) · [Minimal pair enclosure](../finite-list/finite_list.tex#L9385)

## Counting how many reductions a collection of components can support

Let $\mathcal R$ be the different reductions for the full datum, with $|\mathcal R|\ge2$. For each pair $R,S$, select a component of $R$ and a **different** component of $S$ whose interiors overlap. Such a pair exists by the disjoint-interior component corollary in the manuscript. Keep the distinct selected solids as vertices and the selected pairs as edges. Write $m$ for the number of vertices and $s_R$ for the number of these solids owned by $R$. Each $s_R$ is positive. A reduction can contain one endpoint of an edge or neither. Its own components are mutually disjoint.

For $1\le s\le m$, put $q=\lfloor m/s\rfloor$, $r=m-qs$, and $p(m,s)=q^{s-r}(q+1)^r$. Then

$$
     \sum_{R\in\mathcal R}\frac{1}{p(m,s_R)}\le1.
$$

For example, when every reduction owns two of the selected solids, there are at most $\lfloor m^2/4\rfloor$ distinct reductions. With varying $s_R$, let $a_R$ count the independent selections of detached silent solids for $R$ in the **whole** fiber, including the empty selection. Then the full list length obeys

$$
            L=\sum_R a_R\le\max_R a_R\,p(m,s_R).
$$

This bound takes a component collection as input. The chamber-volume bound in the main theorem can be applied directly to the datum.

**Proof.** Assign integer weight $x_Q=1$ to each vertex. Consider the polynomial

$$
   f(x)=\sum_{R\in\mathcal R}\frac{\prod_{Q\text{ owned by }R}x_Q}{p(m,s_R)},
$$

where the products use only selected vertices. If both ends of an edge have positive weight, no monomial uses both. Holding their sum fixed makes the polynomial affine in either weight. Move their combined weight to an endpoint where the polynomial is largest. Each step eliminates a positive vertex, preserves total weight $m$, and does not decrease $f$. The final positive support is independent. It can contain the full selected support of at most one reduction, because each pair of reductions supplied an edge between their supports. If one monomial survives, its $s_R$ positive integer factors have sum at most $m$. Their product is at most $p(m,s_R)$, by moving a unit from a larger factor to a smaller one whenever they differ by at least two. Hence $f(1,\ldots,1)\le1$. The bound on $L$ follows by multiplying each reciprocal weight by $a_Rp(m,s_R)$ and using the component-deletion partition. [Overlap of different emitting components](../finite-list/finite_list.tex#L5303)
