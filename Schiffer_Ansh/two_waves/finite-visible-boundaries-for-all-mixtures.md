# Finitely many visible boundaries over all mixtures of two prescribed waves

Fix $k>0$, an obstacle $D$ in $\mathbb R^n$, $n\ge2$, and two distinct unit directions $d_1,d_2$, possibly opposite. All obstacles are nonempty bounded open sound-soft solids with $C^2$ boundaries and connected exteriors. Allow any number of components. Write $E_D=\mathbb R^n\setminus\overline D$, $e_j(x)=\exp(ikd_j\cdot x)$, and $U_j$ for the corresponding total fields of $D$.

Consider every competitor $K$ matching the full complex far field of $D$ at **some** illumination
$$
                         a e_1+b e_2,\qquad (a,b)\ne(0,0).           \tag{1}
$$
The complex coefficients may vary with $K$. Let $G_K$ be the unbounded component of $E_D\cap E_K$. It is the part of the fluid accessible from infinity when the two solids are superimposed. The complement includes any enclosed fluid pockets.

**Theorem.** The set of open regions $G_K$ is finite. Equivalently there are only finitely many filled unions $\mathbb R^n\setminus G_K$. The sets are counted in their actual positions. No compactness, component bound or joint connectivity assumption on the competitors is needed.

There is a finite set of ratios $[a:b]\in\mathbb{CP}^1$ such that, outside it, **every** competitor matching (1) satisfies
$$
                           U_1=U_2=0\quad\text{on }\partial G_K .      \tag{2}
$$
Consequently every nonempty component of $E_D\setminus\overline{G_K}$ has real Dirichlet multiplicity at least four at $k^2$. This includes opposite incidence.

For comparison, [the finite list at one fixed mixture](one-equal-amplitude-measurement.md) gives finiteness of $K$ for each fixed ratio and countability of their union over the ratios. Here the conclusion uniform over all ratios is about the **visible boundary of the superposition**. Different obstacles may still be hidden behind the same boundary.

## 1. Proof of finiteness

By [the common enclosure for mixtures, Section 3](one-equal-amplitude-measurement.md) there is a ball $B_R$ containing all the filled unions in its interior. To recall why, normalize $|a|^2+|b|^2=1$ and take a supporting plane of $K$ with normal $\nu$ beyond a ball containing $D$. At a contact point, $aU_1+bU_2$ and its first tangential derivatives vanish since the exterior patch meets $G_K$. Choose a unit tangent $v$ with $v\cdot(d_1-d_2)\ne0$. The incident value and derivative are an invertible two-by-two matrix applied to $(ae_1,be_2)$, whereas the scattered value and gradient tend uniformly to zero there as the distance grows. This bounds the support in every fixed direction except possibly the two parallel to $d_1-d_2$. Use both signs of a basis avoiding these two directions.

Write $G=G_K$. The matching condition and Rellich's lemma give
$$
                     a U_1+b U_2=0\quad\text{on }\partial G.          \tag{3}
$$
Indeed on the native wall this is the boundary condition. Any point of $\partial G$ in $E_D$ has a small ball inside $E_D$ where the boundary is a smooth patch of $\partial K$ and the exterior side lies in $G$. Use equality of the totals there. All these patches lie in the zero set of one nontrivial real analytic function $P$ on $E_D$, **independent of $K,a,b$**. This follows from [the common zero patch theorem](common-zero-patches-of-four-real-fields.md) and its [opposite-direction extension](six-solutions-including-opposite-waves.md), since real and imaginary parts of (3) impose independent real rows on the four-vector of the two totals. One can also use the simpler squared Jacobian of the complex quotient from [Section 1 of the mixture proof](one-equal-amplitude-measurement.md). Each $G$ is regular open, since finite intersections of smooth exteriors are regular open and a ball in the closure of a component must belong to the intersection and meet that component.

Suppose there are infinitely many distinct such open sets $G_j$. Choose one realizing ratio for each. By the fixed-mixture finite list, we may pass to a sequence with pairwise distinct ratios. In $E_D$ put
$$
                            Z=\{U_1=U_2=0\}.
$$
Each point of $E_D\setminus Z$ lies on **at most one** of the boundaries $\partial G_j$ by (3). This observation alone does not give finiteness. We use it along paths.

In each connected component of $E_D\setminus Z$ choose one point with $P\ne0$. There are at most countably many components. Pass to a diagonal subsequence on which membership of each chosen point in $G_j$ stabilizes. In a given component any other point with $P\ne0$ eventually has the same membership as its chosen point. Join them by a polygonal path within that component and perturb the intermediate vertices so $P\ne0$ there. The restriction of $P$ to each closed segment has only finitely many zeros by analyticity. Every meeting with a boundary must be at one of those points, and each such point is available to only one index because the path avoids $Z$. Eventually the path meets no boundary.

Let $G_*$ be the union of components selected by the limiting membership. It contains the exterior of the enclosing ball, taking the ball large enough for $|U_1|>0$ there. Its boundary lies in $\partial D\cup Z$. Thus both $U_1$ and $U_2$ vanish on $\partial G_*$. The sets $\partial D$, $Z$ and the zero set of $P$ in $E_D$ have zero volume by smoothness or analyticity. Therefore
$$
                             |G_j\triangle G_*|\longrightarrow0     \tag{4}
$$
by dominated convergence in the fixed ball.

If the volume in (4) is positive, there is a nonempty open difference $G_j\setminus\overline{G_*}$ or $G_*\setminus\overline{G_j}$, since both boundaries have measure zero. On this bounded difference the **actual** combination from (3) for index $j$ vanishes on the whole boundary. It is nontrivial there by continuation through $E_D$ and independence of the incident exponentials modulo outgoing decay. The restriction belongs to $H^1_0$ by truncation, using bounded gradients on compact parts up to the true wall. Hence this difference has a Dirichlet eigenfunction of eigenvalue $k^2$. Its volume must be greater than $1/(2k^n)$. For example tile space by cubes of side $1/k$ and apply the [half-cube estimate](finite-realizations-in-five-dimensions.md) to its zero extension. The first positive Neumann eigenvalue on a cube is $\pi^2 k^2$, so a set occupying at most half of every cube cannot support the eigenfunction.

This contradicts (4) unless $G_j$ agrees with $G_*$ up to a null set for every sufficiently large $j$. The regular open sets $G_j$ must then be identical to one another, a contradiction. This proves finiteness.

For each of the finitely many regions $G$, either (2) holds or (3) permits at most one ratio. This proves the assertion about the finite exceptional set. Under (2) all four real fields restrict to independent eigenfunctions on each indicated nonempty bounded component by [the independence argument](two-prescribed-eigenspaces.md). Notice that this conclusion only uses the original fields on side $D$.

## 2. When the obstacles themselves form a finite list

**Corollary.** Restrict to competitors with real analytic connected boundary which protrude beyond $\overline D$. Then the union of **all** competitor lists over the ratios in (1) is finite. In particular the conclusion holds for real analytic connected-boundary competitors of volume at least $|D|$, including the possible choice $D$ itself. No convexity, diameter or curvature bound is needed. The reference $D$ need not be analytic.

More generally allow several analytic boundary components per competitor, provided each has an open patch on $\partial G_K$ inside $E_D$. The entire competitor list is again finite. If all components are analytic but only some have such a patch, the list of those visible components is still finite.

**Proof.** Fix one of the finitely many regions $G$ and one realizing competitor $K_0$ in the analytic class under consideration. On any exposed patch of another such competitor lying in $E_D$, the same $\partial G$ is an open patch of $\partial K_0$. The connected analytic boundary components must therefore coincide globally by the identity theorem in local graph charts and closedness. Thus every visible analytic component is selected from a fixed finite list. With all components visible, the possible collections are finite and determine the solid by connectedness of its exterior.

For a protruding competitor there must be at least one exposed patch in $E_D$. Otherwise the nonempty unbounded $G$ would be both open and closed in $E_D$, impossible since the competitor has interior there. A connected boundary therefore suffices. Finally a distinct smooth open solid of volume at least $|D|$ cannot be contained in $\overline D$. Containment and equality of volumes would imply equality by regular openness. This proves the corollary.

In either finite-list class, outside finitely many ratios $[a:b]$ the competitors for the single mixed measurement are exactly those matching **both** prescribed measurements. Indeed a competitor failing one of the two separate equalities can match at just one ratio by linearity. In particular every open arc of equal-amplitude relative phases contains a phase giving the same list as the two separate waves. The finite exceptional set can depend on $D,k,d_1,d_2$.

**What worked.** Different ratios can touch one another's visible boundary inside the true fluid only at joint zeros. On the complement of these zeros, a single analytic equation makes membership stabilize along polygonal paths. A Dirichlet eigenvalue on the difference prevents convergence in volume through distinct sets.

**Where this stops.** An entirely contained competitor always gives $G_K=E_D$. Even for protruding competitors, material behind fixed visible patches can change. The first theorem controls the filled union, and the corollary uses visibility and analytic continuation to recover whole components. A competitor matching both separate waves remains possible in these tests.

[Checks](check_visible_boundaries.py) illustrate the disjoint ratio constraints, the volume step and the loss of hidden information when taking a filled union.
