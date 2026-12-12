# Counting radiating enclosures from the nonzero chambers of one field

Fix the incident plane, frequency and full far-field pattern. Let $K$ be a verified admissible sound-soft candidate with connected exterior, in the class of the finite-list theorem. First delete its individually silent components so every remaining material component $K_i$ emits. Write $U$ for the resulting native total field. We count the matching obstacles that contain $K$. An obstacle is *reduced* if every component contributes a nonzero individual far field in that configuration.

## Which components must stay together?

Start with the finite graph of chambers, the connected components of $\{U\ne0\}$ in the exterior of $K$. Put an edge between chambers sharing a regular open patch of joint zeros where $\nabla\Re U\ne0$, and fix one crossing mark on that patch. The graph is connected. A generic path joining chamber points can avoid the analytic strata of codimension at least two and cross the regular separating sheets transversely. The chamber tree in the manuscript also gives connectedness directly. [Chamber tree and regular marks](../finite-list/finite_list.tex#L7943)

Adjoin a vertex for each $K_i$ and identify it with every chamber whose closure meets $K_i$. Perform all these identifications, discard loops, and keep the remaining chamber edges as an undirected graph $G$. A material component enters at least one identification, since nonzero fluid points approach it and there are only finitely many chambers. Take as root $0$ the vertex containing the unbounded chamber. Mark as terminals $1,\dots,g$ the remaining vertices containing original material.

**Terminal grouping.** Every original component in the root vertex remains whole in every upper candidate. The original components in any one other terminal group either all remain whole or all lie strictly inside the same new material component. In particular, if $g=0$, the only reduced upper candidate is $K$, however many bounded chambers $U$ has.

Indeed every new component $P$ of an upper candidate that absorbs an original component has its whole wall in $E_K$, at positive distance from $K$, and $U=0$ on that wall. This follows from nested contact and equality of the fields in the upper exterior. Each native chamber has a constant membership bit for the interior of $P$. The same holds for each connected $K_i$. When a chamber closure meets $K_i$, their bits agree by continuity away from $\partial P$. Thus the bits descend to $G$. The root bit is zero. If a group has bit one, all its material lies strictly inside $P$. Other distinct components of the same candidate are disjoint from $P$. [Upper candidates and their native walls](../finite-list/finite_list.tex#L8109)

## Counting all possible absorbing walls

For each distinct new enclosing solid $P$ that absorbs original material, take the cut of $G$ consisting of edges across which its bit changes. This cut separates the root from at least one terminal. **Cuts of distinct enclosing solids are edge-disjoint**, even when those solids occur in different candidates and cross in physical space. At any edge where the bits differ the entire fixed regular patch lies on $\partial P$. A second wall using that edge agrees on the same patch. Coincidence propagates around the connected walls in the zero set of the same ambient analytic Helmholtz phase, identifying the two filled solids. [Ambient patch propagation](../finite-list/finite_list.tex#L10215)

Write $N_B$ for the number of distinct such solids swallowing precisely the group set $\varnothing\ne B\subseteq\{1,\dots,g\}$. Set $\mathbf1_B(0)=0$. For any two root or terminal vertices,
$$
 \sum_{B:\,\mathbf1_B(i)\ne\mathbf1_B(j)} N_B
       \ \le\ \operatorname{dist}_G(i,j).
$$
Every separating solid uses an edge of any path from $i$ to $j$, and no edge can pay for two solids. If $q=\sum_B N_B$, every subtree joining the root and all terminals has at least $q$ edges. Every closed walk through the root and all terminals has length at least $2q$, since each selected cut must be crossed going in and coming out. Distances and walk lengths use only the graph of the verified field. In particular $q\le b(K)$, the number of bounded native chambers, since contraction cannot increase the size of a spanning tree. The volume bound from the original datum gives $b(K)\le m_F$. [Spectral and volume bounds](../finite-list/finite_list.tex#L95)

The number of reduced upper candidates satisfies
$$
 R_K\le
 \sum_{\substack{\mathcal B\ \text{a collection of pairwise disjoint}\\
                  \text{nonempty terminal sets}}}\ \prod_{B\in\mathcal B}N_B .
$$
The empty collection contributes one. For a bound without recovering any new wall, maximize the right-hand side over nonnegative integer $N_B$ satisfying the graph inequalities above. One can strengthen this by requiring a packing of actual edge-disjoint cuts of $G$ with the prescribed terminal sets. These are finite problems. The bound allows geometries that the measured field might exclude.

To prove the count, let $F_i$ be the individual far field of $K_i$. The $F_i$ are complex-linearly independent. In a vanishing combination of patterns, the corresponding sum of outgoing layers vanishes on the connected common exterior by Rellich's lemma. The negative sum of the other layers then extends each weighted layer through its own solid as an entire outgoing solution. Hence its pattern is zero and its coefficient is zero. An upper component $P$ has individual far field $\sum_{K_i\subseteq P}F_i$. Indeed the difference of the two zero-extended total fields is supported in the upper material. Cut it off near $P$, away from all other upper components, and apply the Helmholtz operator. The resulting source difference has zero far field. Thus $P$ emits exactly when it contains original material. [Localization of component sources](../finite-list/finite_list.tex#L5182)

In fact reduced upper candidates correspond exactly to disjoint selections of the possible absorbing solids. Retain the selected solids and the uncovered $K_i$. Their connected exterior follows by collar detours around the separated solids, and restricting $U$ verifies the new candidate. The source sum shows that every component emits. Conversely, the new whole components of any reduced upper recover its selection. Two selected solids cannot swallow the same terminal, proving the count. Every other upper component is a detached silent solid for $K$. Multiplying any reduced-upper bound by the number of pairwise disjoint selections of such silent solids (including the empty choice) therefore bounds all upper candidates. [Component deletion](../finite-list/finite_list.tex#L5281)

A simpler bound uses only $g$ and an integer upper bound $q_0$ on $q$. For $g>0$ write $q_0=ag+r$, $0\le r<g$. Then
$$
                      R_K\le (1+a)^{g-r}(2+a)^r .
$$
Assign each potential enclosing solid to one group it swallows. If $n_i$ solids are assigned to group $i$, at most one can be selected from that group. The product $\prod_i(1+n_i)$ is maximized by balancing the counts with total $q_0$. For fixed $g$ this gives a polynomial bound of degree $g$ in the spectral or volume budget. If $g=1$ the distance from the root to that terminal gives $R_K\le1+\operatorname{dist}_G(0,1)$. If there are two terminals and all three root/terminal distances are one, the length-three closed walk allows at most one new enclosing solid in total. There are then at most two reduced upper candidates, even if other parts of the graph have many chambers.

Every candidate contains a global inclusion minimum, and each minimum is reduced. Summing upper-set bounds over these minima bounds the full list; a unique minimum requires only one application. If all the minima have $g=0$, the reduced candidates are exactly the minima. Any pair of distinct minima then has an exposed transverse switch on its filled join. A strictly nested pair of connected radiating candidates remains possible when the inner wall is separated from the root. [Join of two global minima](../finite-list/finite_list.tex#L15366)

## A bound that includes the silent additions

Keep all vertices of $G$, including those with no original material. The same bit construction applies to a detached admissible solid with native zero wall. Its positive shore (the vertices inside) is nonempty since its open interior contains nonzero fluid, even though it contains no material terminal. For *every* compact native wall, both shores induce connected subgraphs. Indeed the open inside of its filled solid stays path connected after the enclosed, mutually separated $K_i$ are removed. A path can detour along their exterior collars, which lie strictly inside the filled solid. The same argument works outside it for the other $K_i$. On either side generic paths realize chamber adjacencies without crossing the wall. Contracting chamber-material incidences preserves connectivity since all identifications respect the two shores. Such a cut with both shores connected is called a bond.

Let $\mathcal C$ range over families of pairwise edge-disjoint bonds of $G$, each oriented by taking the shore away from the root. Then the **entire number of upper candidates**, with silent or emitting components allowed, is at most
$$
 \max_{\mathcal C}\
 \#\{\mathcal S\subseteq\mathcal C:\,
        \text{the positive shores in }\mathcal S\text{ are pairwise disjoint}\}.
$$
Indeed all the actual walls give one such packing, and disjoint selected solids have disjoint positive shores. For the actual packing the count is exact. If two distinct filled solids have intersecting interiors, the overlap contains an exterior chamber point or meets an original $K_i$ that both strictly enclose. In the latter case a common collar also supplies a chamber point. Contact without interior overlap is impossible: tangency of two distinct native walls in the same analytic zero set forces coincidence, and transverse contact gives interior overlap. Thus disjoint positive shores characterize the disjoint selections of actual walls. [Tangent contact for compact native walls](../finite-list/finite_list.tex#L20324)

In particular, if $G$ is complete, there are at most **two upper candidates in total**. Two nonempty root-free shores with a common vertex have the edge from that vertex to the root in both cuts. For disjoint shores, an edge joining the shores lies in both cuts. Hence a packing has at most one bond, regardless of the number of vertices. If $G$ consists of the root alone, the upper list is a singleton. With a unique global minimum $K$ these conclusions apply to the full original list.

## Counting with a path through the known exterior

A direct alternative bound on $q$ uses a single path without resolving all chamber adjacencies. Choose a regular conormal point of each $K_i$ and a short outward segment of nonzero $U$ ending in a small nonzero open ball. Every absorbing solid containing that $K_i$ contains this ball. Choose a real polynomial path $\gamma$ from the far exterior visiting every such ball in $E_K$. Approximation of paths and a small generic translation preserve all open visits and avoid the singular zeros of $\Re U$. The restriction $U\circ\gamma$ is real analytic past $[0,1]$ and is nonzero at its start. Each absorbing wall is first reached at a different regular joint zero on this same path, by the patch argument above. Its finite number of real zeros therefore bounds $q$.

For a trial $V$ with the same incident plane and outgoing correction, use a bounded simply connected complex neighborhood $\Omega$ of $[0,1]$ on which both restrictions extend holomorphically and $m=\inf_\Omega|V\circ\gamma|>0$. The incident plane itself is always an available trial. Let $\phi:\Omega\to\mathbb D$ send $0$ to $0$, $\rho=\max_{[0,1]}|\phi|<1$, and $E\ge\sup_\Omega|(U-V)\circ\gamma|$. Jensen's formula for $(U/V)\circ\gamma$ gives
$$
 q\le \left\lfloor\frac{\log\!\left[(1+E/m)
            |V(\gamma(0))|/|U(\gamma(0))|\right]}{\log(1/\rho)}\right\rfloor .
$$
A real error on the tour smaller than $\min|V\circ\gamma|$ already certifies $q=0$. When $V$ solves Helmholtz throughout $E_K$, its boundary residual $-V|_{\partial K}$ drives $U-V$ in the outgoing exterior Dirichlet problem. A certified solution-operator bound controls its supremum on a compact real tube around the path. Interior analytic estimates for the harmonic lift control $E$ from that supremum on a sufficiently thin complex neighborhood. No additional illumination is used. Approximation convergence alone gives no lower bound for the trial's margin on a path.
