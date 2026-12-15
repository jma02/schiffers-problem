# One real part inside the fluid and uniqueness of the auxiliary disk array

Work in the plane at fixed $k>0$ with sound-soft solids, using closed obstacles when taking complements. All individual obstacles have $C^2$ walls and connected exteriors. Let $K$ be a fixed nonempty bounded obstacle. Let $A,B$ be finite arrays of closed disks disjoint within each list, outside and separated from $K$. There is no separation condition between lists, no size bound and no bound on their counts.

Write $U_A(p)$ for the total field of $K\cup A$ with incident field $p$, and similarly for $B$. Each of $p,q$ below is a nonzero complex combination of at most two plane waves at the measured frequency.

**Theorem 1.** Suppose on any nonempty open part of the common fluid
$$
                           \Re U_A(p)=\Re U_B(q).                            \tag{1}
$$
If $\Re p$ or $\Re q$ is not identically zero, then
$$
                             p=q,\qquad A=B.                                \tag{2}
$$
The starting open set does not need an assumed path to infinity outside the superposition. For two distinct nonopposite incident directions, every nonzero complex combination satisfies the condition on the real part.

**Theorem 2.** Fix $K\Subset W$ with connected open gap $C=\operatorname{int} W\setminus K$. Write $h$ for the real Dirichlet multiplicity of $k^2$ on $C$. Allow the auxiliary array $A$ to vary outside $W$. Call $(A,P)$ a match if $P$ is an unordered pair of distinct signed unit directions and
$$
         u^\infty_{K\cup A}(\,\cdot\,,d)=u^\infty_{W\cup A}(\,\cdot\,,d)
                              \qquad(d\in P).                               \tag{3}
$$

* If $h\le5$ there is at most one choice of the entire array and the pair together, including opposite directions.
* If $h\le7$ and there is a match using nonopposite directions, **every** match uses the same array. Across all matches there are at most three distinct signed directions.
* For $h=6,7$, different matching arrays would require exclusively opposite pairs. Any two different such arrays, superimposed, must enclose $W$ in a bounded fluid component of their complement. The boundary of this component must have crossings with at least two nonparallel lines of centers. At $h=6$ both disk radii at every such crossing, multiplied by $k$, must be algebraic.

In particular, for $h\le7$ and a proposed **nonopposite** match, every common symmetry of $K,W$ preserves the actual array $A$. A common half-turn therefore rules out the match. A common rotation of order at least four also rules it out, and one of order three requires $h\ge6$ and mutual angle $120^\circ$. At $h\le5$ even for opposite waves the common symmetries must preserve the array and the signed pair. These tests concern individual comparisons at the exact prescribed angles.

The earlier [continuation through a ring](continuation-through-a-ring-of-balls.md) allowed opposite waves through $h=7$ but needed a passage after shrinking the disks and additional conditions to identify the array. Here the key is a restriction on the directions at a crossing of two circles where only **one real field** agrees.

## 1. The lines of centers must be parallel

Let $H$ be the component of $\mathbb R^2\setminus(A\cup B)$ containing a small ball from (1). Any component of $K$ lying in $H$ can be bypassed in an exterior collar within $H$, so $H\setminus K$ is connected and (1) holds throughout it. At any meeting of two distinct disk circles on $\partial H$, the common real field extends analytically from either side. The two analytic germs coincide since they agree on open fluid points arbitrarily near the meeting. The field is nonzero by the nondecay of a nonzero real incident sum and continuation in its own physical exterior. If both real incident sums are zero, nontriviality also follows from the independence argument in Section 4 below.

Tangency is impossible. A nonzero leading harmonic polynomial has simple angular zeros, giving at most one zero arc in each tangent ray direction by the implicit function theorem in polar coordinates. At a transverse crossing the same leading polynomial requires the angle to be a rational multiple of $\pi$.

Suppose $\Re p\ne0$, exchanging the two arrays if necessary. Choose any direction $d$ with nonzero coefficient in the real exponential sum $\Re p$ after grouping identical terms. Write directions and centers as complex numbers. At any transverse crossing of circles of centers $c_1,c_2$ on $\partial H$, we claim
$$
                               d\,\overline{(c_1-c_2)}\in\mathbb R.         \tag{4}
$$
The characteristic trace of the real field on the $A$ side has a nonzero dominant term on the maximizing complex ray for $d$. Its coefficient includes a nonzero normalization phase from moving the crossing to zero. Every other distinct signed direction has strictly smaller real exponent there. The scattered contribution is a sum of outgoing and incoming Green layers with growth $O(\exp(C\sqrt s))$ on this ray in one coordinate, since conjugating the physical field preserves the Green series bound. The access to infinity uses the exterior of $K\cup A$ alone. The fact that the original common chamber might be bounded makes no change.

Now apply [Sections 1–4 of the trace cycle calculation](one-wave-at-every-circular-crossing.md) through the phase identity (11), omitting the arithmetic step. Only a single nonzero real solution is needed for the cycle itself. The values $b_0,b_1$ there are the limits of the two complexified circle graphs at infinity. For the circle of center $c$ and radius $a$ its graph is $w=\bar c+a^2/(z-c)$, so their difference in the chosen coordinates is the conjugate difference of centers up to sign. The identity says
$$
                 \exp\left(\frac{ikd}{2}\,\ell\,\overline{(c_1-c_2)}\right)=1,
                          \qquad \ell\in\{1,2\}.                            \tag{5}
$$
This calculation includes the orthogonal angle for two genuine circles. In that case $q=2$ in the cycle notation, the two bounded neighbors are distinct and there is no additional unbounded coordinate. No second real solution was used. Taking the modulus gives (4), which is invariant under the rotation of coordinates. In fact (5) requires $k|c_1-c_2|$ to be a positive integer multiple of $2\pi$.

Thus every switch between circles along the boundary must have its line of centers parallel to the very same $d$.

## 2. A bounded chamber is impossible under (4)

The boundary of $H$ is a finite union of circular arcs, whole circles and their endpoints. To see this, remove all intersection points on each circle. On every remaining open arc the adjacent fluid side either belongs throughout to $H$ or misses it. Identical copies of a circle can be counted just once. At an exposed transverse meeting the exterior sector belongs to $H$ if it approaches the point, so the adjacent arcs on its two sides occur as well.

In each connected boundary component all supporting disk centers are on a single line parallel to $d$. Indeed the incident arcs join through switches satisfying (4). A component on just one circle is included. No such component can separate a point $x$ of $H$ from infinity. Move from $x$ perpendicularly away from the line of centers, choosing either side when $x$ is on the line. The distance to each of the supporting centers increases and $x$ starts outside all their disks.

The finitely many disjoint compact boundary components cannot jointly separate $x$ from infinity either. For two disjoint compact sets use Mayer–Vietoris for their open complements on the sphere. The difference of the classes of $x$ and infinity in zeroth homology of the joint complement injects into the direct sum for the individual complements since $H_1(\mathbb S^2)=0$. Iterate for finitely many components, as in [Section 5 of the bounded chamber proof](seven-solutions-with-blocked-exteriors.md). Thus $H$ is unbounded.

The argument also shows that if any component of the disk complement is bounded, its boundary must switch between centers in at least two nonparallel directions, provided external tangencies there are excluded. We will use this observation even when $\Re p=\Re q=0$.

## 3. Recovering a complex input from a real equality

On the unbounded component (1) gives $\Re(p-q)=0$ by decay of scattered waves and averaging squares of finite exponential sums. The difference of the scattered waves is outgoing and purely imaginary, hence zero by Rellich's lemma. Thus the complex totals differ by $p-q$ on $H\setminus K$.

We need a whole smooth zero wall for $p-q$. If any component of $K$ lies in $H$, take its boundary. Otherwise $K$ lies in bounded components of the disk complement. This latter situation cannot occur under (4) on $\partial H$: the boundary of the unbounded component separates a point of any bounded component from infinity, and that point too is outside every disk. The same perpendicular ray and finite partition argument of Section 2 exclude this. When applying the argument to a known gap inside $H$, one can simply use the outer wall of the gap.

Now $-i(p-q)$ is real with at most four directions, and vanishes on the whole smooth wall. It vanishes identically by [the closed wall lemma, Section 3](simultaneous-frequency-and-wave-changes.md). Consequently $p=q$ and the complex far fields for this nonzero input agree. The [disk-array theorem with common material](a-round-gap-with-any-number-of-holes.md) gives $A=B$. This proves Theorem 1. The same conclusion holds when both real incident sums are zero if $H$ is already unbounded and contains a component of $K$.

## 4. The gap and its symmetries

For a match (3), both smaller-obstacle fields vanish on both walls of $C$ by Rellich uniqueness for the common exterior of the comparison and continuity. Their four real and imaginary parts are independent by [the real independence lemma](two-prescribed-eigenspaces.md). Indeed if a nonzero mixture had zero real part, the incident real part would vanish by comparison at infinity, and the scattered part would be outgoing and purely imaginary, hence zero. A nonzero mixture of at most two waves cannot vanish on $\partial K$. Divide by the first plane wave and follow lines perpendicular to the difference of the two directions. Thus $h\ge4$ and the mixture-to-real-field map on $C$ is injective over the reals.

For two matches $(A,P),(B,Q)$ the two real spaces on $C$ therefore intersect in dimension at least $8-h$. A nonzero intersection element gives (1) there. If $A\ne B$, Theorem 1 forces both incident real parts to vanish for **every** such element. For two distinct signed directions this is possible only for an opposite pair. Indeed the Fourier coefficients of a purely imaginary sum obey $a_{-d}=-\bar a_d$. Such sums form just a two-dimensional real space, so $8-h\le2$. Also $W$ must lie in a bounded component of the disk complement by the last sentence of Section 3. Here $W$ is connected by the connected gap and strict containment.

At $h=6$ the two independent common real fields give two independent real analytic germs at every boundary crossing by continuation. Therefore the [arithmetic restriction](arithmetic-of-two-circular-arcs.md) applies. Its local proof uses just those two germs, with no growth hypothesis. This gives the stated algebraicity.

When $A=B$, four distinct matching directions would give eight independent real solutions on $C$. In fact any real relation among their parts would give a purely imaginary incident sum with zero scattered field as before, and the four-direction closed wall lemma excludes this sum on $\partial K$. Thus for $h\le7$ there are at most $\lfloor h/2\rfloor$ matching directions on the one array. If $h\le5$ this identifies the pair itself.

Finally a symmetry of $K,W$ sends a match to another one by applying that symmetry to the disk array and its orthogonal part to the signed directions. Translations introduce only constant phases. In the uniqueness cases for the array it must be preserved, and the orbit of the directions has size at most $\lfloor h/2\rfloor$. Counting the rotation orbit on the unit circle gives the angle assertions. As in [the symmetry argument, Section 3](one-possible-small-auxiliary-set.md) the real eigenspace must contain two copies of the induced permutations on those directions.

**What worked.** The phase equation for a single real part gives a common direction for all the switches on an enclosing boundary. Such an enclosure is geometrically impossible. This recovers a passage to infinity without shrinking the disks, even when the two arrays have arbitrary sizes and relative positions.

**Where this stops.** Two opposite pairs in multiplicities six and seven can leave only real fields with no incident part in the intersection. The exponential comparison used in (5) then has no growing plane wave. Also, uniqueness of the array for fixed central walls does not exclude the existence of a single matching array.

[Checks](check_real_field_barrier.py) verify the directional rank, the geometric ray test and the dimension thresholds.
