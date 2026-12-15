# Two prescribed waves in a space of at most five real solutions

Fix $k>0$ in $\mathbb R^n$, $n\ge2$. Obstacles are nonempty bounded sound-soft $C^2$ solids with connected exteriors. We consider different experiments, allowing both directions and both obstacles to vary between experiments. A measurement is the full complex far-field pattern including the sign of the incident direction. The two unit directions in an experiment are distinct and may be opposite.

## Main results

**Theorem 1 (a fixed region).** Let $C$ be a fixed nonempty bounded connected open set. Suppose the real Dirichlet eigenspace on $C$ at $k^2$ has dimension at most **five**. Consider every choice of an obstacle $D$ and unordered pair $\{d_1,d_2\}$ for which $C$ lies in the exterior of $D$ and both total fields vanish on $\partial C$. Then there are only finitely many choices under **either** of the following hypotheses.

* All the obstacles $D$ lie in a fixed ball.
* The number of connected components of $\partial D$ is bounded. There is no size or location bound.

Without either bound the list is at most countable. For each choice there are only finitely many competitors $D'$ matching the two measurements, with no bound on $D'$.

Thus this applies to a fixed region of disagreement, for example $C=W\setminus\overline K$ in the comparison $D=A\cup K$, $D'=A\cup W$ with $K\Subset W$, connected gap and common material $A$ separated from $\overline W$. The auxiliary material can change with the experiment. Equality of the two patterns for each direction gives the required traces by Rellich's lemma and continuity.

**Theorem 2 (just a crossing).** In the plane fix the germs of two transverse analytic arcs at a point and choose an exterior sector between them. Suppose the real analytic Helmholtz solutions near that point vanishing on the two arcs form a space of dimension at most five. Consider all pairs of obstacles with those boundary germs at a crossing exposed to the unbounded common exterior, with the chosen exterior sector, for which **both** measurements agree. Under either bound of Theorem 1 on just the first obstacle, only finitely many triples
$$
                          (D,\{d_1,d_2\},D')
$$
are possible. The rest of the two walls can vary. No fixed region of disagreement, convexity, global analyticity or symmetry is required. Without either bound there are at most countably many triples.

The [polynomial test](polynomial-test-at-any-crossing.md) can certify the dimension condition from finitely many Taylor coefficients. The finiteness theorem requires fixing the actual arcs near the point. The [prescribed-order construction](prescribing-the-local-orders-at-both-crossings.md) realizes the local dimension five at both crossings for every reduced denominator $q\ge13$.

**Choosing an angle before either measurement.** For a finite list of regions as in Theorem 1, allowing arbitrary translations and orthogonal transformations, and a uniform component bound, there are only finitely many exceptional angles between the directions. The same holds for a finite list of crossings as in Theorem 2. Indeed normalize each configuration by the corresponding rigid motion. It preserves the relative angle and equality of the measurements. The result for regions also allows scales $s>0$ if $ks$ is bounded and all eligible eigenspaces on the unscaled regions have dimension at most five. Only the finitely many eigenvalues $(ks)^2$ in the allowed range can occur. In all these cases sufficiently small positive angles work uniformly within the stated class. The proof does not compute the smallest exceptional angle.

The earlier [four-dimensional argument](fixed-region-varying-arrays.md) used equality of the spans of two experiments. With five solutions the two spans can be different. The main changes here are that a common passage to infinity still determines **both** signed measurements, three experiments share at least two real solutions, and the possible blocked passages can be counted using small cubes.

## 1. Local spaces and a common passage to infinity

Write $E_i$ for the exterior in experiment $i$ and
$$
 U_{i,s}(x)=e^{ikd_{i,s}\cdot x}+w_{i,s}(x),\qquad s=1,2 ,
$$
where $w_{i,s}$ is outgoing. Denote by $V_i$ the real span of the real and imaginary parts on $C$ in Theorem 1, or as germs at the crossing in Theorem 2. They belong to a common real space $V$ of dimension at most five.

For Theorem 1, vanishing on $\partial C$ implies membership in $H^1_0(C)$ even for irregular $C$. The fields have finite energy on bounded parts of their exteriors. For a real part $v$ approximate by $(v-t)_+-(-v-t)_+$, compactly supported in $C$, and let $t\downarrow0$. For Theorem 2 the common field near the crossing extends analytically across the analytic Dirichlet arcs. One can use [continuation at a transverse crossing](../scratchpad2/transverse-crossing-descent.md). The common field on the chosen sector has the same analytic germ from either side.

Two elementary facts will be used.

1. The two scattered fields in any one experiment are complex linearly independent outside a large ball. Otherwise a nonzero combination of the incident waves would vanish on the obstacle boundary, by continuation of the scattered relation. After division by one plane wave, an exponential in the difference direction would be constant on that boundary. Following lines perpendicular to the difference direction out of the bounded obstacle gives the same constant throughout its interior, impossible.
2. Taking $V$ to be the span of all $V_i$, its complexification contains no nonzero sum of at most **three** distinct incident plane waves. At a crossing, the value and gradient must vanish at the point. The lifted vectors $(1,d)$ for up to three distinct directions are independent because a line meets the unit sphere in at most two points. For a region the sum vanishes on $\partial C$ by continuity of the physical fields spanning this space. For three nonzero coefficients divide by one wave. The other two terms have fixed lengths and sum to a fixed nonzero complex number on the boundary. There are at most two possible ordered pairs of such terms, by intersection of circles. Thus a nonconstant exponential in a difference direction takes only finitely many values on $\partial C$, impossible by the perpendicular-line argument and continuity on an open ball inside $C$. The one- and two-term cases are immediate by the same reasoning.

In particular $\dim V_i=4$. More generally, if $r$ chosen scattered fields are complex linearly independent outside a large ball and their total fields share a connected passage from the specified region or sector to infinity, the real and imaginary parts of those totals have real rank $2r$ there and locally. A real relation would have the form
$$
                       \Re(P+w)=0
$$
with $P$ the corresponding complex incident sum and $w$ the outgoing combination. Continue the relation to the exterior of a large ball. Then $\Re P=o(1)$ and hence $\Re P=0$ by averaging its squared modulus on expanding balls. A purely imaginary outgoing field is also incoming and is zero by Rellich's lemma. Independence gives the result even for opposite directions.

Let $H_{ij}$ be the component of $E_i\cap E_j$ containing $C$, or in Theorem 2 the component containing the common sector sufficiently near the point. Only the germ of the sector is used. If $H_{ij}$ is unbounded, the four scattered fields together have complex rank at most two since $2r\le5$. Each scattered field of $j$ is therefore a complex combination of the two of $i$. Subtract that combination from the corresponding **total** field on $H_{ij}$. What remains is a sum of at most three plane waves, belonging locally to the complexification of $V$. By fact 2 this sum is zero. Independence of distinct exponentials identifies the incident direction with its sign and gives coefficient one for its scattered field and zero for the other. Consequently
$$
 H_{ij}\text{ unbounded}\quad\Longrightarrow\quad
 \{(d_{i,s},w^\infty_{i,s}):s=1,2\}
       =\{(d_{j,s},w^\infty_{j,s}):s=1,2\}.                    \tag{1}
$$
Take one representative per distinct unordered data pair. From now on all $H_{ij}$ with different indices are bounded.

## 2. Counting the bounded common components

Every $H_{ij}$ is regular open, meaning $H_{ij}=\operatorname{int}\overline{H_{ij}}$. The smooth exterior charts give this for $E_i,E_j$, finite intersections preserve it, and a ball inside the closure of a component lies in the intersection and meets the component. Every boundary point of $H_{ij}$ belongs to at least one of the two obstacle boundaries.

We have
$$
       \dim(V_i\cap V_j)\ge3,\qquad
       \dim(V_i\cap V_j\cap V_\ell)\ge2.                            \tag{2}
$$
Indeed each $V_i$ has codimension at most one in $V$. A member of $V_i\cap V_j$ has a unique representation in the four real fields of $i$ and of $j$. These two extensions agree on $H_{ij}$ by continuation, so **both vanish on its whole boundary** by the boundary conditions and continuity. In particular a nonzero member of the triple intersection extends in $E_i$ to a single real function vanishing on the boundaries of both $H_{ij}$ and $H_{i\ell}$.

**Separation by small cubes.** Fix $i$. If $H_{ij}$ and $H_{i\ell}$ differ, one of their open differences after removing the closure of the other is nonempty by regular openness. Write $B$ for such a difference. The preceding function restricts to a nonzero Dirichlet eigenfunction on $B$ at $k^2$. It is nonzero by continuation in $E_i$, and its zero trace follows by the same truncation argument as in Section 1 since $\partial B$ is contained in the two boundaries. Extend it by zero and normalize it to get
$$
         f\in H^1(\mathbb R^n),\qquad
         \int |f|^2=1,\qquad \int |\nabla f|^2=k^2 .
$$
Tile space by cubes $Q$ of side $a=1/k$ and let $f_Q$ denote the average on $Q$. The cube Poincaré inequality gives
$$
                \sum_Q\int_Q |f-f_Q|^2\le a^2 k^2/\pi^2<1/2 .
$$
The constant follows by expanding in cosine series on the cube, whose first positive Neumann eigenvalue is $\pi^2/a^2$. If $B$ occupied at most half of every cube, Cauchy–Schwarz would give $|Q||f_Q|^2\le \frac12\int_Q |f|^2$ on each cube, contradicting this inequality.

Therefore, writing
$$
                   L(H)=\{Q: |Q\cap H|>|Q|/2\},
$$
we obtain distinct lists for distinct $H_{ij}$ with $i$ fixed. For a strict inclusion the list strictly increases. In a box meeting $N$ cubes there are at most $2^N$ such lists for sets contained in the box. This argument does not require a common basis of all the $V_i$.

**Three comparisons cannot have the same bounded component.** Suppose
$$
                       H_{ij}=H_{i\ell}=H_{j\ell}=H .               \tag{3}
$$
We give the geometric argument since it explains why the cube count can be iterated. Use the [common-patch lemma, Section 2](../scratchpad/finitely-many.md) on any two boundary components sharing an open patch with common exterior side in $H$. The lemma identifies the entire two connected boundary components. Its proof is local and works here because by (2) there is a nonzero real field on each exterior, zero on its own boundary, with the two fields agreeing in $H$. In the rescaling proof one uses the harmonic lift of this real solution on its own exterior. No incident term is used in the local doubling estimate. Propagation of the patch uses the tangent graph argument on that component, without requiring a path to infinity.

Cover $\partial H$ by a minimal subcollection of the finitely many connected boundary components of $D_i,D_j$. Each selected component has an open patch in $\partial H$ missed by all the other selected components. Indeed take a point missed by the others and a small graph chart. The connected fluid side meets $H$ and has no boundary of $H$ in it, so belongs to $H$. By (3), the patch is covered by the boundaries of the other two obstacles besides its owner. One contains a relatively open subpatch since the cover is finite and closed. Thus every selected component belongs to at least two of the three obstacles by the common-patch lemma.

Any two selected components occur together in some obstacle. Distinct selected components are therefore disjoint. The same chart argument now shows that $\partial H$ is relatively open as well as closed on each, so it consists of the whole selected surfaces. The connected exterior of each owning obstacle is on the unbounded side of each of its surfaces. Thus $H$ lies outside all selected surfaces. Their common outside is connected and unbounded. To see this, discard nested insides and detour around each remaining bounded inside in its thin connected outer collar. The nonempty $H$ is relatively open and closed there, contradicting boundedness. This rules out (3).

If every $D_i$ lies in a fixed ball, all the bounded $H_{ij}$ lie there as well. Suppose infinitely many representatives remain. Fix $i$ and pass to an infinite subfamily of the other indices with the same $H_{ij}=H$, possible by the cube count. For two indices $j,\ell$ in that subfamily, $H_{j\ell}$ contains $H$ by connectedness and the common starting region or sector. The inclusion is strict by the exclusion of (3). Its cube list strictly increases since these two sets can be compared using the common index $j$. Repeat inside the subfamily. Infinitely many strict increases are impossible in a fixed ball. This proves finiteness with the radius bound.

## 3. A bound depending only on one member of the comparison

Fix $i$. There is a ball depending only on this experiment containing **every** bounded $H_{ij}$, with no bound on the other obstacles. To prove this put $d=d_{i,1}$ and $U=U_{i,1}$. For each $j$, the subspace $V_i\cap V_j$ has dimension at least three inside the four real fields of $i$. It meets the plane spanned by $\Re U,\Im U$ in at least one real dimension. Thus for some phase $\beta_j$,
$$
              \Re(e^{-i\beta_j}U)=0\qquad\text{on }\partial H_{ij}.   \tag{4}
$$
The phase may depend on $j$. Outside a fixed large ball $B_R$ enclosing $D_i$, write
$$
       U(x)=|U(x)|e^{i\phi(x)},\qquad
       \phi(x)=kd\cdot x+\psi(x),\qquad
       |\psi(x)|<\pi/8,\quad \partial_d\phi(x)>k/2 .
$$
Indeed $Ue^{-ikd\cdot x}$ tends to one with first derivatives tending to zero, by outgoing decay and the interior gradient estimate applied to the scattered field. Take the branch of its argument near zero.

First, for any unit vector $v\perp d$ the maximum of $x\cdot v$ on $\overline{H_{ij}}$ is at most $R$. Otherwise a maximizing point is in $E_i$ outside $B_R$. There the boundary of $H_{ij}$ is a smooth piece of $\partial D_j$ since the connected fluid half of a small chart meets $H_{ij}$. The vector $d$ is tangent there. By (4), $\phi$ is constant modulo $\pi$ along that patch and hence locally constant there, contradicting $\partial_d\phi>k/2$. Applying this to all $v$ bounds the entire projection perpendicular to $d$.

Second, enlarge $R$ to contain a point of $C$, or the crossing and a neighborhood of it. Each $H_{ij}$ meets this ball. Its projection onto the $d$ axis is an interval. For every $s$ in that interval with $|s|>R$, the slice $d\cdot x=s$ meets $\partial H_{ij}$ since the slice of $H_{ij}$ is nonempty, open in the hyperplane and bounded, with $n\ge2$. Thus
$$
      \operatorname{dist}(ks-\beta_j-\pi/2,\pi\mathbb Z)<\pi/8 .
$$
Each allowed interval has length $\pi/(4k)$ in $s$. Since the whole projection is an interval meeting $[-R,R]$, it is contained in $[-R-\pi/(4k),R+\pi/(4k)]$. Together these bounds prove the assertion.

We can now use the cube count for fixed $i$ even with no common radius. From infinitely many distinct representatives we would obtain an infinite subfamily with $H_{ij}=H$ as in Section 2. There is a point of $\partial H$ in $E_i$, since otherwise the bounded $H$ would be open and closed in the connected unbounded $E_i$. Near this point the boundary is a smooth patch of $\partial D_j$ for **every** remaining $j$, with the same exterior side in $H$. For any two remaining indices the common component contains $H$, so (2) and the common-patch lemma give one whole connected boundary component shared by the entire subfamily.

This component is new since its patch in $E_i$ prevents it from belonging to $D_i$. All components fixed in earlier iterations belonged to $D_i$. Iteration therefore forces arbitrarily many distinct boundary components in the remaining obstacles, contradicting a uniform bound.

This proves finiteness of the data pairs under either bound. The [one-wave finite-list theorem](../scratchpad/finitely-many.md) for either measurement then gives only finitely many choices of both $D$ and $D'$. Finally take the union over integer enclosing radii to obtain countability. This proves both theorems.

**What worked.** The incident and outgoing parts separate at infinity even with a fifth real solution. On a bounded common component one shared field gives a phase condition at large distances. A field shared by three experiments gives an eigenfunction on the difference of two such components. These are separate uses of (2).

**Where this stops.** When the real solution space has dimension six, three independent outgoing patterns are no longer excluded by dimension. Three four-dimensional subspaces can have zero common intersection, and an intersection of two can miss the plane of either individual wave. The proof does not rule out isolated matches in dimension four or five. It does not supply a uniform angle for an unrestricted family of changing regions or wall germs.

[Checks](check_five_dimensions.py) test the dimension thresholds, the three-term plane-wave condition, the half-cube criterion on a finite model and the loss of the intersection properties at dimension six.
