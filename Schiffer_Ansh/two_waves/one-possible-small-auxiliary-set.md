# At most one small auxiliary set for a fixed gap, and a symmetry test for one pair

Let $K\Subset W$ be bounded nonempty sound-soft solids in $\mathbb R^n$, $n\ge2$, with $C^2$ boundaries, connected exteriors and connected gap $C=W\setminus\overline K$. Use closed solids for unions and the open gap for the Dirichlet problem. Write $h$ for the real multiplicity of $k^2$ in $H^1_0(C)$, $k>0$. Let $A$ denote any bounded sound-soft solid disjoint from $\overline W$ and outside it, with $C^2$ boundary and connected exterior. It can have arbitrarily many components or be empty. Denote its total boundary area by $S(A)$, using length in the plane. Call $(A,P)$ a match if $P$ is a set of two distinct prescribed unit directions and
$$
               F_{K\cup A}(d)=F_{W\cup A}(d)\qquad (d\in P),                  \tag{1}
$$
where $F$ denotes the full complex far field at $k$. Opposite directions are allowed.

Let $\omega_n$ be the volume of the unit $n$-ball and write
$$
             v_k=\omega_n (j_{n/2-1,1}/k)^n,\qquad
             S_* = n\omega_n^{1/n}(2v_k)^{(n-1)/n} ,
$$
with $j_{\nu,1}$ the first positive zero of $J_\nu$. Thus $v_k$ is the volume of the ball with first Dirichlet eigenvalue $k^2$ and $S_*$ is the boundary area of a ball of volume $2v_k$.

**Theorem 1.** Suppose $h\le7$. If $(A,P)$ and $(B,Q)$ are matches and
$$
                           S(A)+S(B)\le S_*,                                   \tag{2}
$$
then $A=B$ and $P\cap Q\ne\varnothing$. In particular there is **at most one auxiliary set** with $S(A)\le S_*/2$ that works for any pair of directions. This also applies if the two pairs of directions are chosen differently. If $h\le5$ then $P=Q$ as well.

More generally replace (2) by the condition that every connected component of the filled union of $A$ and $B$ has volume at most $2v_k$. The filled union is the complement of the unbounded component of $\mathbb R^n\setminus(A\cup B)$. In particular there is no bound on the overall diameter of the arrangement.

**Theorem 2.** Suppose $h\le7$ and consider a *single* proposed match $(A,P)$ with $S(A)\le S_*/2$. Every Euclidean symmetry preserving $K$ and $W$ separately must preserve $A$. Center the coordinates at a common fixed point of the symmetries, for instance the centroid of $W$. If $\mathcal G$ is this group of orthogonal actions, put $T=\bigcup_{g\in\mathcal G}gP$. Then
$$
                |T|\le \lfloor h/2\rfloor,\qquad
                P\cap gP\ne\varnothing\quad(g\in\mathcal G).                  \tag{3}
$$
The eigenspace on $C$ must contain **two copies** of the real permutation representation on $T$. In concrete terms it contains $2|T|$ independent real functions indexed by two copies of $T$, and each symmetry permutes each copy exactly as it acts on the directions. The same test works under the component volume condition of Theorem 1 for $A,gA$ for each symmetry tested.

Here are some consequences giving uniqueness for the indicated comparisons at any frequency for which $h\le7$.

* If the two central solids are centrally symmetric about the same point, **every nonopposite pair distinguishes the obstacles**. This includes $h=6,7$ and does not require a symmetry assumption on $A$.
* In the plane a common rotation of order at least four rules out every pair. A common rotation of order three permits only $h=6,7$ and mutual angle $120^\circ$. A common half-turn permits only opposite waves.
* If a reflection fixes one direction and moves the other to a third direction, there must be at least four even and two odd real eigenfunctions on the gap under the reflection. If it exchanges the two directions, at least two even and two odd functions are needed.

For example in the plane the bound for a single auxiliary set is $k S(A)\le\sqrt{2}\,\pi j_{0,1}$. The auxiliary components can be placed anywhere outside the central solids. No analyticity of the walls or assumption that any superposed exterior is connected is needed. This complements the [symmetry test near a particular circular crossing](moving-wall-symmetries.md).

## 1. Obtaining a common complex measurement from a real intersection

We use three facts about total fields. First, equality (1) implies that the fields of $K\cup A$ at the two directions vanish on both walls of $C$, by continuation from infinity and the boundary conditions. The exterior of $W\cup A$ is connected, since one can detour around separated components in their disjoint exterior collars. Second, these fields have four independent real and imaginary parts on $C$ by [real independence](two-prescribed-eigenspaces.md), so $h\ge4$. Third, the real and imaginary parts for **any nonzero mixture of the two waves** are independent on every open part of the connected exterior, by the same argument. All the statements hold for $B,Q$ too.

In particular $|C|>2v_k$. In fact on any bounded connected open region having two independent real Dirichlet eigenfunctions at $k^2$, the eigenvalue is above the simple first eigenvalue. A nonzero real eigenfunction orthogonal to the positive first one changes sign. Its two sign sets each cost at least $v_k$ by testing with the positive and negative parts and applying Faber–Krahn. Equality of the total volume would force both open sign sets to agree with balls up to null sets. The region would lie in the union of their closures since it is open. With disjoint interiors these two closed balls have disconnected union of interiors and their union has no additional interior when $n\ge2$. This contradicts connectedness.

Write $G$ for the unbounded exterior of $A\cup B$. Under the component volume bound the connected $C$ is in $G$, since it misses both solids and cannot fit in a bounded complementary component. The same holds for the interior of $W$. Its closure is in $G$ by separation from $A,B$. Removing $K$ from $G$ leaves a connected set by the collar detours. The area bound (2) implies the component volume bound by the Euclidean isoperimetric inequality on the filled union, whose boundary is contained in $\partial A\cup\partial B$. One can apply the finite-perimeter inequality since this boundary has finite $(n-1)$-dimensional measure, with perimeter at most that measure.

On $C$ the two real spaces of dimension four intersect nontrivially since $h\le7$. Thus there are two nonzero incident sums $p,q$ supported respectively on $P,Q$ such that the real parts of their total fields for $K\cup A,K\cup B$ agree on $C$. This identity continues throughout $G\setminus K$. At infinity $\Re(p-q)$ decays and therefore vanishes identically by averaging the squared modulus of the finite exponential sum on expanding balls. The difference of the scattered fields is outgoing and purely imaginary, hence also incoming and zero by Rellich's lemma. Consequently the difference of the two complex totals is $p-q$ on $G\setminus K$. Both totals vanish on $\partial W$.

Now $-i(p-q)$ is real, is a sum of at most four plane waves, and vanishes on the entire smooth wall $\partial W$. Thus $p=q$ by [the closed zero wall lemma, Section 3](simultaneous-frequency-and-wave-changes.md). For clarity, the frequencies of such a real sum come in opposite pairs. A single pair cannot enclose a bounded region. Two independent pairs depend on just two coordinates, so in dimension greater than two follow lines of constancy to the wall. In the plane after an invertible affine coordinate change the sum is $a\cos x+b\cos y$ with positive amplitudes. For unequal amplitudes each sign set has paths to infinity from all its points by first moving each coordinate to its extremum of that sign and then varying the coordinate with smaller amplitude. For equal amplitudes the zero lines cannot contain a closed smooth curve.

This gives a common nonzero complex input supported on $P\cap Q$ and equality of its two complex total fields in $G\setminus K$.

## 2. Excluding a change of the auxiliary material

Suppose $A\ne B$. Up to exchange, there is an open part of $B$ in the exterior of $A$ by regularity. Take the component $H$ containing such a point in
$$
                  \big(\mathbb R^n\setminus(K\cup A)\big)\setminus\overline G .
$$
It is bounded and belongs to one connected component of the filled union. The complex total of $K\cup A$ for $p$ vanishes on $\partial H$. On the native wall this is the Dirichlet condition. Every other boundary point lies on $\partial G$ in the fluid of $K\cup A$, hence on $\partial B$, and one takes limits of the common total from $G\setminus K$. Continuity and truncation away from zero give membership in $H^1_0(H)$ even when $H$ has a rough boundary.

The real and imaginary parts on $H$ are independent, so $|H|>2v_k$ by Section 1. This contradicts the component bound. Hence $A=B$.

For this same configuration all directions of $P\cup Q$ now match. Any number $l\le4$ of distinct matching directions gives $2l$ independent real functions on $C$. Indeed a real dependence gives $\Re U(p)=0$ for a nonzero sum of these waves in the smaller exterior. As before its real incident part vanishes and the outgoing correction is zero. The pure imaginary incident sum would vanish on $\partial W$, impossible by the same closed zero wall lemma. This proves $P=Q$ for $h\le5$ and bounds the entire list of matching directions by three for $h\le7$.

## 3. Applying the comparison to a single experiment

For a common symmetry $g$ of $K,W$, rigid invariance transforms (1) into a match $(gA,gP)$. An origin shift multiplies each incident term by a nonzero constant phase and preserves equality. Theorem 1 gives $gA=A$ and $P\cap gP\ne\varnothing$. In particular all directions in $T$ now match for the same pair. The independence just proved excludes any four distinct ones and gives $2|T|\le h$. In centered coordinates the total at $gd$ equals the total at $d$ composed with $g^{-1}$. The real and imaginary parts give exactly the indicated permutations. For the reflection with three directions, on each copy one direction is fixed and the other two are exchanged. There are two even combinations and one odd one per copy. The other assertions follow directly by counting orbits.

**A version without a size bound.** For disjoint signed direction sets $P$ and $gP$, the argument in Section 1 alone excludes the match whenever $C$ has a path to infinity avoiding $K,A,gA$. For instance it suffices that there be an unobstructed ray starting in $C$. Neither the size nor the number of auxiliary pieces is then restricted. Even for a large array the two real spaces would have to intersect, and the incident sums would have to agree.

**What worked.** In dimensions six and seven of the gap eigenspace the intersection argument can initially give just one common real field. The entire incident difference would have to vanish on a closed wall. Removing that difference supplies two real eigenfunctions on any changed auxiliary region and gives a direct test for one proposed pair.

**Where this stops.** The gap and the central solids are fixed. The bound on the filled components is needed for the general conclusion $A=B$, and the symmetry test leaves pairs with compatible directions and enough eigenfunctions. No inference of uniqueness for arbitrary nonsymmetric competitors is made.

[Checks](check_small_auxiliary.py) verify the planar orbits, parity counts and area constants.
