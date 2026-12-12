# Recovering the outer disks from a fixed region of disagreement

Fix $k>0$ in the plane. Let $K\Subset W$ be nonempty bounded
sound-soft solids with $C^2$ boundaries and connected exteriors. Fix
the connected region $C=W\setminus\overline K$ and set

$$
 h=\dim_{\mathbb R}\{u\in H_0^1(C;\mathbb R):(\Delta+k^2)u=0\}.
$$

Choose the origin and $r$ with $\overline K\subset B_r$. Allow
$A$ to vary through finite arrays of disks with disjoint closures,
disjoint also from $\overline W$. The empty array is allowed.
Consider the two obstacles

$$
                         K\cup A,\qquad W\cup A .
$$

Call an array and an unordered pair of distinct incident directions
a match if the two full complex patterns coincide for each direction.
Neither the directions nor the data need be fixed across matches.

**Theorem.** Suppose $h=4$ and require the closed auxiliary disks to
lie outside $\overline B_{7r}$. Then there are only **finitely many
matches**. There is no upper bound assumed on the locations, sizes
or number of auxiliary disks. More precisely, if any match exists,
the following objects are the same for every match.

* The unordered set of unoriented incident axes.
* The convex hull of $\overline B_r$ and the auxiliary disk centers.
* The actual disks at the vertices of that hull outside $\overline B_r$,
  including their radii.

Thus there are at most two possible angles between the two directions,
supplementary in the nonparallel case. If a match uses opposite waves,
the pair of signed directions is unique. The theorem does not assert
uniqueness of its array.

In particular a single match bounds the entire extent of every
other one. If the largest distance to the origin in its hull is $L$,
every array lies in $B_{2L}$. An empty array can only be compared
with another empty array under these hypotheses.

**At arbitrary multiplicity** $h\ge1$, require the closed auxiliary
disks to lie outside $\overline B_{(2^{h+2}-1)r}$. Even for a
**single** matching direction per array, all possible arrays lie in
one bounded set depending on $K,W,k,r$. At most $h$ distinct signed
directions can occur. All the hulls are contained in the convex
hull of $\overline B_r$ and the centers of at most $h$ representative
arrays.
It does not count the disks inside those hulls at higher multiplicity.

The earlier [fixed-region theorem](fixed-region-varying-arrays.md)
needed a common enclosure or a bound on the number of boundary
components for finiteness at $h=4$. The [disjoint-array argument](disjoint-auxiliary-arrays.md)
only forced some material to stay in a bounded set. Here disks in
different arrays may intersect, and the region $C$ may have **no
physical path to infinity avoiding both arrays at once**.

## 1. Continuing a field in the presence of an arbitrary central solid

Write $z=x_1+ix_2$, $\zeta=x_1-ix_2$ and allow these to vary
independently. We need one fact from the [disk continuation
proof](../scratchpad/disk-array-schottky.md), with a change to keep
track of the central material. We detail that change, including the
effect of loops on the exponential growth.

For one array, denote the disks by $B(c_i,a_i)$ and write

$$
 I_i(q)=c_i+\frac{a_i^2}{\bar q-\bar c_i}.
$$

Let $g$ range over finite words in these inversions with distinct
successive letters, including the identity. The root region on the
sphere is the exterior of all disks with the edges included. Its
images under the words are called tiles. Their interiors are disjoint.
Indeed an inversion exchanges the inside and outside of its disk
and maps the other disks strictly inside it. Repeating gives a tree
of tiles. In each fixed array every inversion contracts distances
on each of the other disks by a common factor less than one, since

$$
 \frac{|I_i(q)-I_i(q')|}{|q-q'|}
       =\frac{a_i^2}{|q-c_i|\,|q'-c_i|}.
$$

The remaining points $\Lambda$ lie in infinite nested disks of
diameters tending uniformly to zero with depth. At each finite depth
the cylinders, meaning the images of the last disk by the preceding
inversions, are pairwise disjoint. Hence $\Lambda$ is compact and
totally disconnected. Write $P=\{g(\infty)\}$ for the marked points.
Each belongs to its own tile interior and is isolated in
$P\cup\Lambda$. The only possible accumulations of distinct tiles
are in $\Lambda$.

Remove from the sphere the closed set

$$
                 P\cup\Lambda\cup\bigcup_g g(\overline B_r).
 \tag{1}
$$

The last union removes an entire disk from the interior of each
tile. Those disks replace any need to continue through $K$. The
remaining open set $X$ is invariant under the inversions. Tile edges
are untouched. The root with its disk and mark deleted is connected,
as are all its copies. The empty array simply has the root.

Fix a physical base point $q_0$ in the root outside $\overline B_r$.
Let $U$ be a physical total field for $K\cup A$ with incident direction
$d$, identified with the unit complex number $d_1+id_2$ in this section.
Consider its trace with $\zeta=\bar q_0$ fixed, as a function of $z$,
and the other trace with $z=q_0$ fixed, as a function of $\zeta$.
Use $q=z$ or $q=\bar\zeta$ as the geometric position on the two copies
of the sphere.

**Continuation fact.** The traces continue along every path in $X$.
On every branch reached near infinity the first trace has the form

$$
 U(z,\bar q_0)=
 e^{ik(\bar d z+d\bar q_0)/2}+E(z),\qquad
 |E(z)|\le C_\epsilon e^{\epsilon |z|}\quad(\epsilon>0).
 \tag{2}
$$

This estimate holds on any one fixed turn after any fixed initial
path. At an original disk center $c_i$, on every branch, the first
trace has growth rate

$$
 \limsup_{\rho\downarrow0}\rho\log^+
       \max_{0\le\theta\le2\pi}|U(c_i+\rho e^{i\theta},\bar q_0)|
                          = k a_i^2/2 .
 \tag{3}
$$

The angle runs along one continued turn. There are the corresponding
statements for the other trace, and for the physical conjugate field
with incident direction $-d$ and incoming correction.

Here are details of the proof. Work first with the scattered field
$w$ and set $p=k^2/4$. The two traces in a root tile have a Green
representation with sources in $\overline B_r$ and in the auxiliary
disks. For the circular walls the integration contours can be placed
slightly inside by analytic continuation across a smooth analytic
Dirichlet circle. In the root the factors of the squared distance
are $(z-y)(\zeta-\bar y)$, so the characteristic traces continue
along arbitrary root paths. With one coordinate fixed, the Hankel
argument at infinity is $O(\sqrt{|z|})$. On each continued turn
the scattered trace is $O(\exp(C\sqrt{|z|}))$, including any fixed
windings around the source contours.

For clarity the continuation steps used in
[the path induction](../scratchpad/all-soft-disk-arrays-path-induction.md)
are as follows. Write $F(z)=w(z,\zeta_0)$, $G(\zeta)=w(z_0,\zeta)$,
$w_0=w(z_0,\zeta_0)$ and
$R(u,v)=\sum_{l\ge0}(-puv)^l/(l!)^2$. Integration of
$w_{z\zeta}=-pw$ gives

$$
 \begin{aligned}
 w(z,\zeta)={}&F(z)+G(\zeta)-w_0 R(z-z_0,\zeta-\zeta_0)\\
 &+\int_{z_0}^{z}R_u(z-s,\zeta-\zeta_0)F(s)\,ds\\
 &+\int_{\zeta_0}^{\zeta}R_v(z-z_0,\zeta-t)G(t)\,dt .
 \end{aligned}
 \tag{4}
$$

The formula follows also by differentiating and checking both traces.
On a circular edge set $\zeta=J_i(z)=\overline{I_i(z)}$.
The left side is minus the incident wave there. Knowing the other
trace along the inverted path gives an integral equation for the
first trace with integration only along the path already traversed.
It is locally solvable by iteration, with the factorial bound from
ordered integration on compact path segments. At a first edge crossing
the initial path and its conjugate give the true physical germ on
the edge, so the identity applies. Inverting the remaining path gives
one fewer edge crossing, including backtracking in the count. It
avoids (1) by invariance. This proves continuation by induction.
Changing an anchor along a fixed finite path and reversing the change
are both allowed by (4). Compact paths off (1) meet only finitely
many tile charts, so subdivision and transverse perturbation suffice.

It is essential that crossing disks and returning to the root does
not add a second growing plane exponential. We give the loop argument
to make precise why the extra deleted disks cause no change. Say a
loop difference of scattered traces has zero exponential rate if,
after any further continuation to any mark, it obeys
$C_\epsilon e^{\epsilon/\rho}$ at distance $\rho$ from a finite mark,
or $C_\epsilon e^{\epsilon |z|}$ at infinity, on each continued
turn, for every $\epsilon>0$. Loops with this property form a subgroup
by continuing the differences and adding. Every loop in the root has
the property. Its Green kernels change by integer multiples of the
entire Bessel kernel of order zero, with the analogous source
derivatives. The difference is entire in the varying coordinate and
has at most square-root exponential growth at infinity. This applies
also to a loop around the deleted central disk.

As in [the disk loop proof, Experiment 2](../scratchpad/disk-array-schottky.md),
the property transfers to the reflected loop at a disk edge. In (4)
subtract the two continued circular identities with and without the
loop. The incident terms cancel. On a common tail the other trace
difference is known along the inverted tail. Extra integrals over
fixed initial histories cost at most a polynomial times
$e^{C/\sqrt{\rho}}$ or $e^{C\sqrt{|z|}}$ by
$|R_u(u,v)|\le p|v|e^{2\sqrt{p|uv|}}$ and its counterpart for $R_v$.
For two finite paired ends the remaining kernels are bounded.
At $c_i$, on the inward radial segment with source radius $s\ge\rho$,
the unknown kernel is bounded by

$$
                 C\rho^{-1}\exp(C\sqrt{(s-\rho)/\rho}).
$$

With the weight $e^{\epsilon/s-\epsilon/\rho}$ its integral tends
to zero. On $[\rho,2\rho]$ use
$1/s-1/\rho\le-(s-\rho)/(2\rho^2)$ and on the rest use
$1/s-1/\rho\le-1/(2\rho)$. At the paired end at infinity, first
change the opposite anchor to a fixed regular point arbitrarily close
to the center on the reflected path. For large radii the distance
between that anchor and the opposite argument is at most any chosen
$\eta>0$. The weighted unknown integral is bounded in supremum norm
by the factor

$$
        p\eta\int_0^\infty e^{2\sqrt{p\eta u}-\epsilon u}\,du<1/2
$$

for small enough $\eta$. These inequalities absorb the unknown on
the terminal segment. The known terms have the desired bounds by
using arbitrarily small positive exponents on the inverted path.
Returning to the old anchor costs at most a polynomial times a
square-root exponential in (4). This proves the loop transfer in
both directions.

Every loop is a product of transports of loops in the individual
tiles. Indeed a finite connected subtree of tiles is built by gluing
along connected edge collars. The fundamental group is generated by
those of the pieces transported through these collars. The transport
paths can be chosen by joining the root base to the edge and then
following the reverse reflected path to the next base. Thus each
generator is obtained from a root loop by the preceding transfers.
The deleted disks just add a root loop and its copies. This proves
(2) on all branches.

Finally approach $c_i$ from its own reflected root with the paired
path going to infinity in the root. In the circular identity the
incident exponential has maximum logarithmic rate $ka_i^2/2$ in
$1/\rho$, while the opposite scattered trace has zero rate. The same
weighted integral estimate at the finite center gives the upper
bound with every exponent above $ka_i^2/2$. A strictly smaller rate
would leave the incident term uncanceled on its maximizing ray, since
the unknown integral would also have strictly smaller rate. This
proves (3) on that branch, and the loop difference estimate transfers
it to every branch. Adding the entire incident wave does not change a
positive rate at a finite point. The argument for the physical
conjugate uses the incoming Green kernel with the same bounds.

## 2. A path common to several arrays

Consider $p$ arrays. In the rest of the proof $p$ counts arrays.
Assume $\overline B_R$ is disjoint from all their closed disks and

$$
                           R>(2^{p+1}-1)r .
 \tag{5}
$$

The complement of all $p$ exceptional sets (1) contains a path
from any point with $r<|q|<R$ to arbitrarily large radius, and then
to any desired ray at infinity. We only need to avoid the central
disk, the nonempty word images of that disk, and the finite marks and
limit points of the $p$ arrays.

First consider one array. For each nonempty word $g$ the pole
$z_*=g^{-1}(\infty)$ is in an auxiliary disk, so $|z_*|>R$.
For a positive constant $c_g$,

$$
              |g(z)-g(0)|=c_g |z|/|z-z_*|.
$$

This follows from the fractional linear formula, also for an
orientation-reversing word. With $s_g=c_g r/(|z_*|-r)$,
$g(\overline B_r)$ lies in the closed disk $D_g$ of center $g(0)$
and radius $s_g$. The distance from this center to $g(\partial B_R)$
divided by $s_g$ is at least

$$
      \frac{R(|z_*|-r)}{r(|z_*|+R)}
          >\frac{R/r-1}{2}>2^p-1 .
 \tag{6}
$$

Thus even the disks $D_g$ enlarged by the factor $2^p-1$ lie
strictly inside their own $g(B_R)$. These open images lie in
different tile interiors. They avoid $\overline B_R$, all marks and
all limit points. We use the enlarged disks only for separation.

For one array let $F_i$ be the union of the **unenlarged** $D_g$
and its finite marks and limit set. This is compact. Disks deeper
in the tree have diameters tending uniformly to zero and can only
accumulate at the limit set. Each $D_g$ is separated from the rest
of $F_i$, even after enlarging it as above. Components of $F_i$
other than these disks are singletons, by the nested cylinder
description of the limit set and isolation of the marks.

Here is the geometric point needed for their union. For any $m\le p$
of these compact sets, each component of the union either is a
singleton or lies within distance $(2^m-1)s$ of the center of a disk
of largest radius $s$ in that component. For $m=1$ this was just
proved. A component meeting no disks is a singleton, since a finite
union of compact totally disconnected sets is totally disconnected.
For this last elementary fact, a nontrivial compact connected subset
covered by finitely many closed pieces has a relatively open portion
in one piece. In a compact totally disconnected space a relative
neighborhood contains an open-and-closed neighborhood of each of
its points. Shrinking inside that portion and missing a second point
would disconnect the connected subset.

Otherwise let $Z$ be the component and take a largest disk $D$ of
center $c$ and radius $s$ in it, possible by the diameter decay.
Say $D$ belongs to $F_1$. In the compact set
$Y=Z\cap(F_2\cup\cdots\cup F_m)$, each component is a component of
$F_2\cup\cdots\cup F_m$ since any connected set meeting $Z$ in the
union is contained in $Z$. By induction its diameter is at most
$2(2^{m-1}-1)s$. Every such component meeting $D$ therefore lies
in the closed disk of radius $(2^m-1)s$ about $c$, which misses
$F_1\setminus D$ by (6).

No component of $Y$ can join $D$ to $Z\cap(F_1\setminus D)$.
Consequently the latter set must be empty. Indeed in a compact metric
space two disjoint closed sets met by no common component can be
separated by an open-and-closed partition. Apply this on $Y$ to the
intersections with the two sets and add $D$ and the rest of $Z\cap F_1$
to their respective sides. A nonempty second side would disconnect
$Z$. With only $D$ left, the same partition argument shows every
component of $Y$ must meet $D$ (separate any missed component from
$D\cap Y$). This proves the bound. The compact-space separation fact
used here follows by grouping points connected by chains of steps
less than $1/j$. Each partition is finite and open-and-closed. The
nested classes of a point intersect in its component, since a
disconnection of their intersection with positive separation
contradicts the chain condition for large $j$. Compactness then gives
the asserted separation of closed sets.

In particular each component of $\bigcup_i F_i$ lies in an open
disk whose closure misses $\overline B_R$, by the strict margin in
(6). These components cannot collectively separate a point of
$B_R$ from infinity. For detail, use the chain partitions just
described to partition the compact union into finitely many disjoint
compact pieces, each in one such disk. This is possible by first
taking an open-and-closed neighborhood of each component inside
its disk, then a finite subcover and a disjoint refinement. Cover
each piece by a finite union of small closed grid squares inside
its disk, keeping different pieces at positive distance. If the
covered squares separated the point from infinity, the outer boundary
of the bounded complementary polygonal region containing the point
would give a connected chain of touching squares surrounding it.
Equivalently, trace the outside boundary of the finite cluster of
edge-adjacent free grid squares containing the point, choosing the
grid off the point. The occupied squares along that boundary meet
successively at least at vertices. They must belong to one piece,
which is impossible inside a disk missing $\overline B_R$. Thus there
is a path avoiding the compact union. Any excursion into $\overline B_r$
can be replaced inside the free annulus $r<|q|<R$. This proves (5)'s
path assertion. It concerns the variable of a holomorphic trace, not
a path required to stay in the physical fluid.

## 3. Reading directions and centers from linear relations

Suppose several physical fields for these arrays, allowing physical
conjugates, satisfy a complex linear relation on $C$. The same
relation holds near a common base point $r<|q_0|<R$. Indeed the
exterior of $K$ is connected and the ball containing $K$ can be left
through its free outer collar, before reaching any disk. More
explicitly, start in $C$ near a point of $\partial K$, follow a
path in the exterior of $K$ toward infinity until reaching the
annulus, and then move inside that annulus. The fields are all
physical on this path. Their analytic relation gives a relation of
the first characteristic traces at $q_0$.

Under (5) continue the relation by Section 2 to infinity. Formula
(2) forces the sum of the coefficients belonging to each **signed**
incident direction to be zero. In fact for a given unit complex $d$
take $z=-iTd$, $T\to+\infty$. Its exponential grows as $e^{kT/2}$
times a nonzero constant independent of the array. All other
directions have strictly smaller growth exponent. Conjugation counts
as replacing $d$ by $-d$.

For the centers use a point $c$ which is a disk center strictly
maximizing a real linear functional $q\mapsto u\cdot q$ among
$\overline B_r$ and all the distinct disk centers in the comparison.
Take $|u|=1$. For each array the set (1), apart from infinity, lies
in the convex hull of $\overline B_r$ and that array's centers.
Indeed on the exterior of a disk $I_i(q)$ lies on the segment from
$c_i$ to $q$. Apply this starting with $\overline B_r$ or the
last-letter center, then pass to limits. Thus the ray $c+su$,
$s>0$, misses all the actual exceptional sets. Reach the ray from
the common continuation at large distance and follow it back to $c$.
In this step use (1) itself, no longer the round enlargements from
Section 2.

If an array lacks $c$, its trace continues regularly through $c$ by
the strict support inequality. If it has $c$, then $c$ is isolated
in (1) for that array and the rate (3) applies. Consequently a field
in the span of other fields cannot have a center strictly beyond
the convex hull of $\overline B_r$ and their centers. If two lists
of fields span the same space of germs and each list comes from
one array, the convex hulls coincide. At any exposed vertex outside
$\overline B_r$ the radii also coincide. A linear combination cannot
have larger upper rate in (3) than the largest of its summands,
and the comparison applies both ways. All disk-center vertices
outside the round disk can be strictly exposed since there are
only finitely many centers.

## 4. Applying the comparisons

When $h=4$ the four real and imaginary parts of each two-wave match
are a real basis on $C$ by [independence at opposite and nonopposite
directions](two-prescribed-eigenspaces.md). Thus the two physical
fields and their conjugates are a complex basis of the same space
for any match. Compare two at a time. Since the closed disks in
these two finite arrays miss $\overline B_{7r}$, take $R>7r$ just
below their minimum distance, as required by (5) for $p=2$.
The comparison of signed directions in the complexified basis
identifies the set $\{\pm d_1,\pm d_2\}$, giving the assertion about
axes. The center comparison gives the common hull and the claimed
radii. Each auxiliary radius is less than its center's distance
from the origin, proving the bound $2L$. The [fixed-region finiteness
theorem](fixed-region-varying-arrays.md) now gives finiteness of all
matches since $W$ is fixed.

For general $h$, consider **all** individual matching total fields
on $C$ and select a complex basis of their span from among them.
The basis has at most $h$ members. Every further matching field is
a linear combination of those fields on $C$. There are at most
$h+1$ arrays in this comparison, so (5) applies under the indicated
distance assumption. The signed direction must occur among the basis
directions. If any new center were outside the convex hull of the
basis centers and $\overline B_r$, strict separation followed by a
small change of the supporting direction would expose a unique new
center beyond that hull. This contradicts Section 3. All arrays are
therefore enclosed by twice the largest radius of that one compact
hull. No choice of basis is necessary when there are no matches.

**What worked and what remains.** Removing the reflected copies of
the central material permits analytic comparisons even when disks
from different arrays jointly surround the center. This yields an
upper bound on the farthest component, despite the lack of an a priori
bound on any disk size. The separation factor in (5) comes from the
component estimate, with no optimality claim. The argument does not
exclude a single matching pair, and does not give a uniform enclosure
as the two central walls themselves change.
