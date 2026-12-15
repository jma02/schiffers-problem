# Six local solutions and two nonparallel directions

Fix $k>0$. Obstacles are bounded nonempty sound-soft $C^2$ solids with connected exteriors in $\mathbb R^n$, $n\ge2$. In each experiment we consider the total fields for **two distinct nonopposite incident directions** and their full complex patterns. The directions and the obstacle may vary from one experiment to another.

**Theorem 1.** Let $C$ be a fixed nonempty bounded connected open set. Suppose the real Dirichlet eigenspace on $C$ at $k^2$ has dimension at most **six**. Consider every choice of $D,\{d_1,d_2\}$ for which $C$ is contained in the exterior of $D$ and both total fields vanish on $\partial C$. Only finitely many such choices are possible under either one of the following bounds.

* The obstacles $D$ are contained in a fixed ball.
* The number of connected components of $\partial D$ is bounded, without a size or location bound.

For each choice one may include **all** admissible competitors $D'$ with the same two measurements. The list of triples is still finite with no bound imposed on $D'$. In particular this holds with fixed nested walls $K\Subset W$, connected gap $C=W\setminus\overline K$ and arbitrary common auxiliary material outside $\overline W$, subject to either bound on the smaller configuration.

**Theorem 2.** In the plane one may instead fix just two transverse analytic wall germs at an exposed crossing with a chosen common exterior sector. Assume the space of real Helmholtz germs vanishing on both arcs has dimension at most six. The same conclusion on triples holds for all matching obstacle pairs with that crossing, under either bound on the first obstacle alone.

**Theorem 3.** In either version, if for every pair of experiments the two individual exteriors have a common unbounded component containing the starting region or local sector, then one can allow dimension **seven**, include opposite directions, and drop both bounds.

For a finite list of the fixed geometries, allowing rigid motions and a uniform component bound, Theorems 1 and 2 leave only finitely many possible exceptional angles in $(0,\pi)$. Any other angle can be chosen before either measurement to exclude the whole class, since rigid motions preserve the angle. For a finite list of regions one can also allow rescaling by positive factors $s$ with $ks$ bounded, provided all eligible eigenspaces on the unscaled regions have dimension at most six. Only finitely many eigenvalues lie in that range.

The [earlier argument with five solutions](finite-realizations-in-five-dimensions.md) used a field shared by **three** experiments. Three four-dimensional spaces in dimension six may have no common vector. We use instead a [differential identity for pairs of real equations](common-zero-patches-of-four-real-fields.md) and the finite list for a fixed mixture of two waves.

## 1. Common fields and passages to infinity

Let $E_i$ denote the exterior of experiment $i$. Write $V_i$ for the span of its four real fields, restricted to $C$ or taken as germs in Theorem 2. Take $V$ to be the span of all these $V_i$ inside the stated fixed space. For the open-set version this follows by approximating each field $v$ by $(v-t)_+-(-v-t)_+$ in $H^1$ as $t\downarrow0$. For the crossing use [continuation through transverse crossings](../scratchpad2/transverse-crossing-descent.md). The chosen sector is used only near the point. For either version,
$$
              \dim V_i=4,\qquad \dim(V_i\cap V_j)\ge8-\dim V.         \tag{1}
$$
Indeed the two scattered fields in a single experiment are complex linearly independent. Otherwise a nonzero two-plane sum would vanish on the whole obstacle boundary. Division by one exponential and following lines perpendicular to the difference direction into the solid exclude this. Any real relation among the four total-field parts continues to infinity. The real part of its incident sum decays and is thus zero by averaging its square. A purely imaginary outgoing combination is also incoming, hence zero. This proves independence, also for opposite directions.

Let $H_{ij}$ be the component of $E_i\cap E_j$ containing the starting region or local sector. A field in $V_i\cap V_j$ has unique real representations on the two sides. They agree throughout $H_{ij}$ by continuation and both vanish on its entire boundary by continuity from there. In particular if $H_{ij}$ is bounded, $k^2$ is a Dirichlet eigenvalue on $H_{ij}$ by the same truncation argument. Each $H_{ij}$ is regular open, meaning it equals the interior of its closure. The two smooth exteriors have this property, it passes to finite intersections, and a ball in the closure of a component must then lie in the intersection and meet the component.

We first prove Theorem 3. When $H_{ij}$ is unbounded and $\dim V\le7$, the four scattered fields together have complex rank at most three. Otherwise their total fields would have real rank eight by the same argument at infinity. A nontrivial relation among the scattered fields therefore leaves a combination of at most four incident plane waves in the complexification of $V$, since the outgoing combination vanishes first outside a ball and then throughout $H_{ij}$.

Only finitely many frequencies can occur in nonzero plane sums belonging to this fixed finite-dimensional space. Choose a basis of its subspace of such sums and take the union of their finite supports. Distinct plane waves are independent even locally by continuation. Also no nonzero combination of at most three distinct plane waves belongs to $V_{\mathbb C}$. At a crossing, the value and gradient vanish, and the vectors $(1,d)$ are independent for up to three distinct unit vectors. In a region, $V$ is spanned by the experiments, so the sum vanishes on $\partial C$. Division by one term leaves two numbers of fixed modulus adding up to a fixed nonzero complex number on the boundary. By intersection of circles there are at most two choices. A nonconstant exponential in a difference direction cannot take finitely many values on this boundary, by following perpendicular lines from an interior ball. The same argument covers two terms.

Fix one experiment $i$ and compare it with every other $j$. If the direction sets differ and the incident sum just found is nonzero, there must be four distinct terms, so both directions of $j$ are in the fixed finite support. If the incident sum vanishes, each direction not shared has coefficient zero. In this zero-sum case, for different direction sets the two experiments must agree at a shared direction with its sign. There are only finitely many possible obstacles of this kind by the [one-wave finite list](../scratchpad/finitely-many.md) for the two measurements of $i$. Each such obstacle can use only finitely many directions in these experiments at the fixed region or crossing, since its distinct total fields are complex independent there by continuation to infinity. This leaves only finitely many direction pairs to consider, including the original pair.

For a fixed direction pair put its two scattered patterns in the columns of a map $A_i:\mathbb C^2\to L^2(S^{n-1})$. The incident sum in each comparison must now vanish. The coefficients of the two scattered fields on one side are therefore the negatives of those on the other, and the resulting nontrivial column relation gives
$$
                         \operatorname{rank}(A_i-A_j)\le1.           \tag{2}
$$
All nonzero differences from a fixed member have a common kernel line or a common range line. Indeed any two rank-one maps with different kernel and range lines have difference of rank two. If two of the differences have distinct kernels, both have the same range, and any third must share the range of at least one of those two. In the common-kernel case all members have the same pattern for a fixed nonzero mixture of the two waves. The common-range case gives the same conclusion by conservation of flux, as shown in the [common-line argument at the end of the mixture proof](one-equal-amplitude-measurement.md). In detail the changes of the two columns are multiples of one unit vector with row of coefficients $c_i$. The flux identity gives $(c_i+a)^*(c_i+a)=a^*a$ for a fixed row $a$, so every $c_i$ vanishes on $\ker a$. If all differences vanish one may just use either wave. In all cases the [finite list for every fixed nonzero mixture](one-equal-amplitude-measurement.md) gives finiteness. This proves Theorem 3.

## 2. For one fixed experiment the bounded components stay in a ball

From now on $\dim V\le6$ and the incident directions in each experiment are nonparallel. Fix $i$ and write $F:E_i\to\mathbb R^4$ for its four real fields. By (1), for every other experiment $j$ there is a real two-dimensional linear subspace $L_j\subset\mathbb R^4$ such that
$$
                          F(\partial H_{ij})\subset L_j.             \tag{3}
$$
Take the orthogonal complement of two independent coefficient rows in the representation on side $i$. In particular the two rows give functions vanishing on the whole boundary. We claim that all bounded $H_{ij}$ lie in a ball depending only on $i$.

Use the coordinates $X,Y$ of the [differential identity](common-zero-patches-of-four-real-fields.md). The incident four-vector identified with two complex entries is
$$
              F^0(X,Y)=(e^{i(X+Y)},e^{i(X-Y)}).
$$
It approximates $F$ with its first derivatives uniformly outside large balls. We check the following statement for each fixed two-plane $L$. One can choose a coordinate $Z=X$ or $Y$ such that
$$
  F^0(X,Y)\in L\quad\Longrightarrow\quad
    Z\bmod 2\pi\text{ belongs to a finite set},\qquad
                         \partial_Z F^0(X,Y)\notin L .              \tag{4}
$$

Indeed the image of $F^0$ is the product of two unit circles. Its intersection with $L$ is finite unless the quadratic form $|z_1|^2-|z_2|^2$ vanishes identically on $L$. In the finite case both coordinates modulo $2\pi$ have only finitely many choices. If a partial derivative belonged to $L$ at such a point, its span with $F^0$ would give the entire circle obtained by varying just that coordinate, a contradiction. In the other case projection onto $z_1$ is injective on $L$ and $L$ is the graph of a real orthogonal map, either $z_2=e^{i\gamma}z_1$ or $z_2=e^{i\gamma}\bar z_1$. In the first case take $Z=Y$, and in the second take $Z=X$. The corresponding phase is fixed modulo $\pi$ and differentiation transverse to that circle proves the second assertion.

By compactness of the parameter torus, for planes close to $L$ and points sufficiently far out at which $F(x)$ belongs to such a plane, the coordinate $Z$ modulo $2\pi$ avoids a fixed nonempty open interval and the derivative $\partial_Z F(x)$ does not belong to the plane. Otherwise a sequence converging in the torus and in the space of planes would contradict (4). This includes the case of empty intersection. Compactness of the real Grassmannian, or of the corresponding orthogonal projection matrices, gives finitely many such neighborhoods covering all $L_j$. Take a common radius $R$ beyond $D_i$ and large enough to meet the starting region or contain the crossing.

For a bounded $H_{ij}$ choose the coordinate $Z$ supplied by that cover. At every point of $\partial H_{ij}$ outside $\overline B_R$, this boundary is a smooth piece of $\partial D_j$ since the point is in $E_i$. The direction $b_Z$ of differentiation in $Z$ cannot be tangent by (3) and the derivative exclusion. Hence for every unit vector $v\perp b_Z$ the maximum of $v\cdot x$ on $\overline H_{ij}$ is at most $R$. A farther maximizing point would have $b_Z$ tangent. This bounds the transverse projection.

The $Z$ projection of $H_{ij}$ is an interval meeting $Z(B_R)$. For every projected value outside $\overline{Z(B_R)}$ the corresponding hyperplane meets the boundary, since the open slice is bounded and nonempty and $n\ge2$. By the omitted interval modulo $2\pi$, the projection can extend less than $2\pi$ beyond either end of $Z(B_R)$. This bounds the remaining coordinate. Only two choices of coordinates are used, proving the claim.

## 3. Only finitely many bounded $H_{ij}$ for fixed $i$

Keep $i$ fixed and suppose there are infinitely many distinct bounded $H_{ij}$. Tile the ball of Section 2 using the cubes of a fixed grid of side $1/k$ that meet it. Pass to an infinite sequence $H_j=H_{ij}$ with the same list of cubes occupied by more than half their volume.

For different members of this sequence
$$
                            L_j\cap L_l=\{0\}.                        \tag{5}
$$
Otherwise a nonzero row annihilates both planes. The corresponding real field on $E_i$ vanishes on both boundaries. By regular openness some open difference $H_j\setminus\overline H_l$ or $H_l\setminus\overline H_j$ is nonempty. The field there is a nonzero Dirichlet eigenfunction by continuation and truncation. Such a difference occupies more than half of some cube, contradicting the equality of the lists. For clarity, normalize its zero extension $u$ to norm one and apply the cube Poincaré inequality to obtain
$$
        \sum_Q\int_Q |u-u_Q|^2\le
            (\pi k)^{-2}\int |\nabla u|^2=1/\pi^2 ,
$$
where $u_Q$ denotes the average. Occupying at most half of every cube would give a left side at least $1/2$ by Cauchy–Schwarz. This is the [small-cube test](finite-realizations-in-five-dimensions.md).

Let $P$ be the nontrivial real analytic scalar function from the [common zero patch theorem](common-zero-patches-of-four-real-fields.md) for $F$. Every point of $\partial H_j$ in $E_i$ lies on a smooth boundary patch satisfying (3), and therefore
$$
              \partial H_j\cap E_i\subset\{P=0\}.
$$
By (5), at any point of $E_i$ with $F\ne0$ at most **one** of the boundaries can occur.

These facts give a limit whose boundary is a zero set of **all four** fields. In each connected component $U$ of $\{x\in E_i:F(x)\ne0\}$ take one point with $P\ne0$. There are at most countably many such components. Pass to a diagonal subsequence so membership of each chosen point in $H_j$ eventually stabilizes. Every other point of $U$ with $P\ne0$ has the same eventual membership. Indeed join it to the chosen point by a polygonal path in $U$, perturbing intermediate vertices within $U$ to have $P\ne0$. On each closed segment $P$ has finitely many zeros by one-variable analyticity. Each zero on the path can lie on at most one boundary $\partial H_j$. Thus all but finitely many of the sets have the same membership at both endpoints.

Let $H$ be the union of the components selected in the limit. It lies in the fixed ball by density, and $\partial H$ is contained in $\partial E_i$ and the interior common zero set of $F$ taken together. Both sets have zero volume. Also $|H_j\mathbin{\triangle} H|\to0$ by dominated convergence, since the exceptional sets of the nontrivial analytic function $P$ and the vector $F$ have zero volume in $E_i$.

For each $j$ a nonzero row killing $L_j$ now gives a field zero on $\partial H_j$ **and** on $\partial H$, even though no row need work for the whole sequence. If the symmetric difference has positive volume, one of the open differences after removing the other closure is nonempty since both boundaries have zero volume. The cube argument applied to this difference forces volume greater than $1/(2k^n)$. Hence for all large $j$, $H_j$ agrees with $H$ up to a null set. Regular open sets agreeing with each other up to a null set coincide, contradicting distinctness. This proves the finiteness assertion. No analytic extension of $P$ through $\partial D_i$ was used.

## 4. Finishing the two finiteness proofs

Take infinitely many distinct choices of obstacle and direction pair, if possible. Color each pair of choices by whether $H_{ij}$ is bounded. There is an infinite subfamily with a single color. To see this, keep one vertex at a time and retain infinitely many of its remaining neighbors of a single color. Then take infinitely many retained vertices with the same forward color. The unbounded color is impossible by Theorem 3.

We recall two points of the [bounded-component argument for five solutions](finite-realizations-in-five-dimensions.md). First, if two of the obstacles share an open wall patch with common exterior side in $H_{ij}$, the two entire connected boundary components agree. This follows from the [common-patch lemma](../scratchpad/finitely-many.md) using any nonzero member of $V_i\cap V_j$ from (1). The real fields on the two sides agree on $H_{ij}$ and vanish on their own walls. The proof of the lemma is local and needs no path to infinity. Second,
$$
                      H_{ij}=H_{il}=H_{jl}=H
$$
is impossible for bounded $H$. Indeed cover $\partial H$ by a minimal selection of connected boundary components of the first two obstacles. Each selected component has an exposed open patch missed by the other selected components, by looking at the connected exterior side in a graph chart. The other pair comparisons imply that one other obstacle shares an open subpatch, hence that component. Thus each selected surface belongs to at least two of three obstacles, so any two selected surfaces are disjoint since they occur together in at least one obstacle. By the same graph charts $\partial H$ must consist of the entire selected surfaces. The connected exterior of each owning obstacle is on the unbounded side of its surface. Hence $H$ lies in the common outside of all selected surfaces. This common outside is connected and unbounded by detouring around the outermost surfaces in disjoint thin collars. The set $H$ would be both open and relatively closed in it, a contradiction.

Fix an index $i$. By Section 3, we can keep infinitely many remaining indices with the same $H_{ij}=H$. For any two of them $H_{jl}$ contains $H$ since $H$ is connected and contains the starting region or local sector. The inclusion is strict by the preceding paragraph.

* With a common radius bound, repetition gives a strictly increasing chain of bounded connected regular open sets in a fixed ball, all with $k^2$ as a Dirichlet eigenvalue. This is impossible. At each strict inclusion all ordered eigenvalues decrease strictly, by extending trial functions by zero and using unique continuation in the larger set. In detail, for the $j$th eigenvalue take a combination of the first $j$ extended eigenfunctions orthogonal to the first $j-1$ of the larger set. Equality would make it an eigenfunction there, zero on an open set by strict inclusion and regular openness. Thus the number of eigenvalues strictly below $k^2$ increases at every step, bounded by the count in the ball.
* With a common component bound, some point of $\partial H$ lies in $E_i$ since otherwise $H$ would be open and closed in $E_i$. Near that point the wall of every remaining member contains the same patch, with the same exterior side in $H$. The common-patch lemma applied to the remaining pairs gives one whole connected boundary component shared by all those members. It is new since its patch in $E_i$ prevents it from belonging to $D_i$, whereas components fixed at earlier steps belonged to $D_i$. Repetition contradicts the component bound.

This proves finiteness of the choices in both theorems. Each gives only finitely many competitors by the one-wave finite-list theorem for either measurement.

**What worked.** The two real equations left by pairwise intersections constrain every moving patch to one analytic set. If the small-cube test fails to separate infinitely many bounded components, no two of their boundaries can meet where the four-vector is nonzero. Paths then give a limit on which the cube test works again.

**Where this stops.** At dimension seven only one real equation may remain on a bounded component. Opposite incidence makes the analytic test used in Section 3 singular. The two bounds in Theorems 1 and 2 are alternative hypotheses, and the conclusions concern fixed regions or crossing germs. The proofs do not exclude an isolated two-wave match.

[Checks](check_six_solutions.py) test the differential calculation, the plane alternatives and the rank-one family argument.
