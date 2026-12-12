# Crossing rivals and cycles of the native chamber graph

Fix one traveling plane wave at positive frequency and its full complex far field. Let $K$ be a verified sound-soft obstacle in the finite-list theorem's one-sided $C^1$-Dini class in dimension $n\ge2$. Its material may be disconnected. Compactify its exterior to $X=S^n\setminus K$. Let $G$ be the finite simple graph of native nonzero chambers of $U_K$, rooted at the chamber reaching infinity. In topological statements add the point at infinity to the root chamber. Join two distinct vertices when their chambers meet across an open regular joint-zero interface. Pick one mark on each edge at which a nontrivial real quadrature has nonzero gradient. Realize the abstract graph by a continuous map $f:G\to X$ whose half-edges run inside their chambers and whose edges cross their chosen marks transversely. Such a map exists by path connectivity of the chambers. [Native chamber graph and regular marks](../finite-list/finite_list.tex#L7341) · [Regular interface construction](../finite-list/finite_list.tex#L7943)

For a physical rival $H$, let $J_H=K\vee H$ be the filled union. Each chamber $A$ has a bit $v_H(A)$, equal to one in the interior of $J_H$ and zero in its unbounded exterior. The root bit is zero. The positive chambers determine the join by

$$
 J_H=K\cup\bigcup_{v_H(A)=1}\overline A .
$$

The subgraph induced by the zero chambers is connected. A path in the open connected exterior of $J_H$ can be perturbed to cross regular native interfaces transversely and avoid their lower-dimensional strata. It then gives a chamber walk with all bits zero. [Matching-join lemma](../finite-list/finite_list.tex#L2640) · [Transverse chamber walks](one-chamber-nested-reduction.md)

## Opposite changes on an interface

Work over $\mathbb F_2$. Let $W\subset H_1(X)$ be the span of the images of $H_1(A)$ from all native chambers. Define

$$
 T:H_1(G)\xrightarrow{f_*}H_1(X)\longrightarrow H_1(X)/W,
 \qquad \rho=\operatorname{rank}T .
$$

For fixed marks the map $T$ is independent of the connecting paths chosen within the chambers. Changing the paths adds chamber cycles. In particular $\rho\le b_1(X)$, where Alexander duality gives $b_1(X)=\dim\widetilde{\check H}^{n-2}(K;\mathbb F_2)$.

**Theorem.** For any two rivals $H_i,H_j$, let $s_{ij}(e)=1$ precisely when their bits change in opposite directions on edge $e$, and zero otherwise. The cohomology classes of all these cochains belong to the same subspace $\operatorname{im}T^*\subset H^1(G)$. Each cochain with a nonempty support has nonzero class. These assertions allow the rivals to share whole material components.

**Proof.** At an edge where the bit of $H_i$ changes, the marked interface is a patch of its physical wall. Its zero-bit side is in the unbounded joint exterior, where its native field equals $U_K$. At a change in the opposite direction the wall of $H_j$ contains the same patch with opposite material side.

Take the connected component $\Sigma$ of $\partial H_i\cap X$ through this mark. It is a relatively closed properly embedded hypersurface in $X$, bounded away from infinity. Along each compact path in $\Sigma$, a local exterior collar of $H_i$ avoids $K$ and the other components of $H_i$. The collar stays in the unbounded joint exterior by connection to the initial patch. Thus $U_K$ vanishes along all of $\Sigma$. The corresponding sheet for $H_j$ is identical throughout $X$. To see this, propagate the initial patch on the two sheets. At a limit of coincidence their tangent graphs have the same ambient analytic scalar vanishing on both, so the moving-contact argument gives coincidence on a neighborhood. The closedness of both sheets and connectedness now give equality, with the opposite orientations maintained throughout. The exterior collars on the two sides are consequently exposed to their respective joint exteriors along the whole sheet. [Ambient sheet propagation](../finite-list/finite_list.tex#L22557) · [Moving-contact proof](../finite-list/finite_list.tex#L374)

For this pair take the union of the distinct sheets so obtained from its swap marks. It is a finite disjoint union of properly embedded hypersurfaces, all lying in the native joint zero set. An edge path meets this union exactly when its chosen mark is a swap for this pair, and then it crosses once. Indeed its two half-edges are nonzero, and at any marked point on one of the sheets the two fluid collars have opposite sides. Intersection parity with the union is a class in $H^1(X;\mathbb F_2)$. Indeed a compact mod-two two-chain with transverse boundary can be put in general position, and its intersection with a properly embedded hypersurface has an even number of boundary points. This parity thus pulls back to $[s_{ij}]$. It vanishes on every chamber cycle, proving the assertion about $T^*$.

For any swap edge, go from the root to its endpoint with $v_i=0$ along the connected $i$-zero subgraph. Cross the edge and return to the root along the $j$-zero subgraph. Neither connecting path has an $(i,j)$-swap. The resulting cycle evaluates to one. In particular $\rho=0$ forbids opposite changes anywhere. ∎

## Counting connected protruding rivals

Suppose a family of rivals has pairwise disjoint lists of whole material components. Distinct connected rivals always satisfy this hypothesis. On any directed edge at most one member has a change from zero to one. Two such members would own the same marked patch with identical orientation and identical exterior germs there. Propagating this patch gives the same whole material component. The propagation starts in the component of their common fluid containing that patch, since the two fields there already agree with $U_K$. Thus an unoriented edge has capacity two. Its capacity drops to one whenever the swap theorem forbids an opposite change. This holds in particular on every graph bridge, and on every edge when $\rho=0$. [Oriented ownership and the first-mark bound](../finite-list/finite_list.tex#L8040) · [Propagation from a component with local agreement](../finite-list/finite_list.tex#L22584)

Call a chamber incident to a material component of $K$ if its closure meets that component. Every connected protruding rival $H\not\subset K$ has a positive incident chamber. Indeed $H$ must meet $K$. Otherwise the complement of their separated full material components is connected by collar detours. Their exterior fields then glue through the disjoint obstacles to an entire incident-plus-outgoing solution. Its outgoing part vanishes, which contradicts the soft wall for the traveling plane. If every incident chamber had bit zero, the finitely many positive chamber closures would be separated from $K$. The join formula would then place the connected $H$, which meets $K$, wholly in $K$.

Consequently any rooted tree in $G$ reaching all the incident chambers bounds the number of connected protruding rivals by its edge count. For each rival take the first positive change along a tree path to one positive incident chamber. The change is directed away from the root and identifies that rival. A closed walk visiting the root and all the incident chambers instead gives the bound

$$
 2N_{\rm protruding}\ \le\ \sum_{\text{edge traversals of the walk}}
                                 \operatorname{capacity}(e).
$$

For the count restricted to nonsmooth joins one may use a separate closed walk through the incident chambers of each material component, with no visit to the root required. At a transverse switch some original wall component has both an exposed and a buried open piece. Each contains a point with nonzero native conormal, giving incident chambers of opposite bits. The walk for that component changes bits at least twice. Summing the traversal capacities proves the same inequality for this collection of walks. [Pair colours](../finite-list/finite_list.tex#L9678) · [Regular wall collars at a switch](../finite-list/finite_list.tex#L15609)

A finite optimization gives a count on any raw graph. Start with the nonzero binary vectors in the sheet-rank space at $K$ whose zero shore is connected and which are positive at some incident chamber. Give each such vector $v$ a selection variable $x_v\in\{0,1\}$. For each directed edge $a\to b$ impose

$$
                 \sum_{v:\,v(a)=0,\,v(b)=1}x_v\le1 .
$$

For two vectors whose opposite changes give a nonempty cochain with class zero or outside $\operatorname{im}T^*$, also impose $x_v+x_w\le1$. Maximizing $\sum_v x_v$ bounds the number of connected protruding rivals. Distinct such rivals cannot use the same nonzero vector, since it changes across some directed edge and the oriented owner there is unique. Each actual vector satisfies all the imposed tests. The separate sheet-rank count $r_K$ also applies, so the smaller upper bound may be used. [Sheet-rank theorem](../finite-list/finite_list.tex#L8004)

## Complete raw chamber graph

Suppose $G$ is complete and has $b$ nonroot vertices. For any $m$ protruding rivals with pairwise disjoint component lists,

$$
                        \binom m2\le\rho .
$$

In fact each nonroot vertex is adjacent to the empty-labelled root and can carry at most one positive member of this family by directed ownership. Every protruder has a positive chamber by the join formula. Choose one for each member. On the triangle from the root through the chosen vertices for $i,j$, only the pair cochain $s_{ij}$ evaluates to one among the chosen pairs. The $\binom m2$ classes are therefore linearly independent. The same argument works on any clique containing the root for the labels witnessed there.

For **all** realized joins, including those of rivals sharing components, each fixed join has at most $2^\rho-1$ incomparable joins. Consequently their total number is at most

$$
         \sum_{j=0}^b\min\!\left\{\binom bj,\,2^\rho\right\}.
$$

To prove this, identify joins with their positive subsets of the nonroot vertices. For incomparable subsets $P,Q$ the cochain on the edges away from the root records the nonempty complete bipartite graph between $P\setminus Q$ and $Q\setminus P$. Its two nonempty shores are uniquely determined up to exchange, and $P$ specifies which is which. Thus with $P$ fixed this cochain recovers $Q$. All root-spoke values vanish, so different cochains give different cohomology classes by testing root triangles. There are at most $2^\rho-1$ nonzero classes in the allowed subspace. Each cardinality level is an antichain, giving the sum. When $\rho=0$ all realized joins form a single inclusion chain of length at most $b+1$.

These last bounds count distinct filled joins. Several disconnected physical fillings can give identical chamber bits at every interface. Their multiplicities are the local weights in the manuscript's formula for the full list. [Physical fillings with the same join](../finite-list/finite_list.tex#L17613)

## A bound on an arbitrary graph, including hidden fillings

When $\rho=0$, the swap theorem has a consequence on every chamber graph. Write $\mathcal H_a$ for the set of matching candidates with bit one at chamber $a$. At the endpoints of each edge the two sets are comparable by inclusion. Otherwise a member of each set difference gives a swap on that edge. Orient all edges by increasing inclusion and break equal-set ties by one fixed ordering of the vertices. This gives an acyclic orientation in which each candidate's positive set is upward closed. The empty ownership set at the root permits choosing it first among ties. In particular this argument applies to **any connected planar reference** by Alexander duality, regardless of how many components its rivals have.

Let $I$ be any set of coordinates on which projection distinguishes the join vectors, for instance a coordinate basis for the sheet-rank space. The minimal elements of a projected positive set in the induced partial order on $I$ determine that projected set. They form an independent set in the induced undirected graph $G[I]$, since endpoints of any edge are comparable. Thus the number of realized joins is at most the number of independent sets of $G[I]$, including the empty set. A single adjacency between two basis coordinates already makes this strictly smaller than the unrestricted binary count on that basis. The inequality is valid without knowing the orientation.

To count physical shapes, including several shapes with the same join, the following finite upper bound works for any $\rho$. Enumerate the binary vectors $v$ in the sheet-rank space with root zero and connected zero shore. Form $J_v=K\cup\bigcup_{v(a)=1}\overline{A_a}$ and retain the vectors for which this is a variational match with the prescribed data. All realized vectors pass this test by the matching-join lemma. For a retained $w$ define
$$
 p_w=\min\!\left\{
    \left\lceil |J_w^\circ|/(2v_k)\right\rceil-1,\
    \left\lfloor N^{\le}_{J_w^\circ}(k^2)/3\right\rfloor
 \right\},
$$
where $v_k$ is the volume of the ball with first Dirichlet eigenvalue $k^2$, and $N^{\le}$ is the Dirichlet counting function with multiplicities. The confined comparison tree in the manuscript proves that at most $2^{p_w}$ physical matches lie inside $J_w$. Its volume proof already works with the elementary lower bound $2v_k$ on each chamber volume. [Confined comparison tree](../finite-list/finite_list.tex#L2757) · [Chamber volume and spectral cost](../finite-list/finite_list.tex#L243)

Maximize $\sum_v a_v$ over nonnegative integers satisfying the following constraints.

- $a_0\ge1$ and $\sum_{v\le w}a_v\le 2^{p_w}$ for every retained $w$, using coordinatewise order.
- For any positive-weight pair $v,u$, its swap cochain must represent a class in $\operatorname{im}T^*$. If the cochain has nonempty support, this class must be nonzero.

The maximum bounds the **entire physical list** for the fixed datum. Indeed use its actual multiplicities as the $a_v$. A candidate with $v\le w$ is contained in $J_v\subseteq J_w$, so the first constraint charges all such candidates to the same confined comparison tree. The swap theorem supplies the second constraint. The procedure only uses a verified reference, its native field, and tests on its finitely many trial joins. It describes an upper bound from exact fields and does not provide a stable numerical reconstruction from noisy data.

In particular if the raw graph is complete and $\rho=0$, the greatest realized join is a single pair join $K\vee H_*$ containing the whole physical list. If $K$ is a connected candidate minimal under inclusion among the connected candidates, the binomial bound above also gives at most two connected candidates in this case. Neither conclusion establishes an unconditional two-obstacle bound.
