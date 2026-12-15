# Infinite families of distant disk arrays must contain a nested sequence

Use the planar sound-soft geometry of [the finite disk count theorem](finite-remote-arrays-at-any-multiplicity.md). Fix $k>0$ and two bounded $C^2$ solids $K\Subset W$ with connected exteriors and connected gap $C=W\setminus\overline K$. Take $\overline K\subset B_r(0)$. Let $h$ be the real Dirichlet multiplicity of $k^2$ on $C$. A match consists of a finite array $A$ of closed disks and two distinct signed incident directions such that
$$
       F_{K\cup A}(d_j)=F_{W\cup A}(d_j)\quad(j=1,2),\qquad
                    A\cap\overline B_{(2^{h-1}-1)r}(0)=\varnothing .           \tag{1}
$$
Here $F$ is the full complex far field. The disks are pairwise disjoint, of positive radius, outside and disjoint from $\overline W$. Directions can vary between matches, including opposite directions. We identify an array with its union.

**Theorem.** If there are infinitely many matches, necessarily $h\ge4$. There is a sequence with the same two signed directions, distinct arrays $A_i$, and a nonempty compact totally disconnected set $X$, with the following properties.

1. $A_{i+1}\subsetneq A_i$. Each disk of $A_i$ is either present unchanged at every later step, or is replaced at the next step by disks strictly inside it.
2. A disk being replaced contains points of $X$ in its interior. Its replacements include both a disk present unchanged at every later step and a disk which will itself be replaced. The largest radius of the disks being replaced tends to zero.
3. The disks that stay form an infinite family of pairwise disjoint closed disks, each disjoint from $X$. Their centers have precisely $X$ as their set of accumulation points. The intersection of the arrays equals the union of these disks and $X$.

In particular there are **only finitely many matches** in any class in which any two distinct arrays have at most $N$ identical disks in common. There is no bound on the number of disks in an individual array. Finiteness also follows if the available disks have no infinite strictly descending chain under containment. These conclusions hold at arbitrary multiplicity. The same proof works for one direction with the separation factor $2^{h+1}-1$ in (1) and minimum multiplicity two.

## 1. Finite comparisons and a disk common to the spanning arrays

Let $b=4$ for two directions, $b=2$ for one, and set
$$
                         m=h-b+1,\qquad p=m+1.
$$
For each match take the complex span $V_i$ on $C$ of the physical total fields of $K\cup A_i$ for the indicated directions and their conjugates. These vanish on both walls. By [real independence](two-prescribed-annulus.md), $\dim V_i=b$, and the spaces lie in a common complex eigenspace of dimension $h$.

By [Section 1 of the finite disk count theorem](finite-remote-arrays-at-any-multiplicity.md), all disks lie in one fixed large $B_L$ and there are only finitely many directions. Take distinct arrays with the same incident directions. We may require that any $m$ of the $V_i$ span the sum of the whole sequence. Indeed first minimize the dimension of that sum over infinite subsequences. Each proper subspace of the sum then contains only finitely many of the $V_i$. At each selection avoid containment in any proper span of a subset of earlier selections. This ensures the claim since the first dimension is $b$ and it increases at every step until the full sum is reached.

We recall the exact continuation information for comparisons of at most $p$ arrays. The separation factor is $2^{p+1}-1$ in both versions. In each finite comparison choose $R>(2^{p+1}-1)r$ just below the nearest disk distance, with $R<L$. Start at a physical base $q_0$ with $r<|q_0|<R$. A relation on $C$ gives a relation of the first characteristic traces in $z=x_1+ix_2$ with the second coordinate fixed at $\bar q_0$, by continuation through the free region around $K$.

For each array let $T_i$ be the compact set of its finite marks, its limit set and **all the enlarged closed disks $D_g^+$** for nonempty words of circle inversions, as defined in [Section 2 of the finite disk count theorem](finite-remote-arrays-at-any-multiplicity.md). Two facts about these sets matter here.

* $T_i$ is compact and lies strictly in the interior of the disks of $A_i$. It is independent of the particular $R$ in the finite comparison. Indeed the enlargements depend on $r,p$ and the word. Each lies inside the image of $B_R$ in its tile. The disks at increasing word length shrink uniformly for this fixed array and can accumulate only on the compact limit set strictly inside the first-letter disks. The marks are images of infinity. At a disk center $c$ of radius $a$,
$$
                      T_i\cap B_{a^2/(3L)}(c)=\{c\}.                          \tag{2}
$$
* If near $c$ outside $\overline B_R$ all these sets are absent except possibly for isolated marks at $c$ itself, the traces reach a common punctured disk and can make a turn around $c$. They can also be compared at infinity. These are the path statements of [the outer disk proof, Sections 2–3](outer-disks-from-the-fixed-region.md). The exceptional sets in the finite plane used for the paths are contained in the enlarged sets above, apart from the central disk and infinity.

At infinity the coefficients in a linear relation sum to zero separately for each signed incident direction. The conjugate of a physical field counts with the negative direction. For a trace $f$ at a center $c$ use the rate
$$
            \limsup_{\rho\downarrow0}\rho\log^+
                    \max_\theta|f(c+\rho e^{i\theta})|                         \tag{3}
$$
on a continued turn. This rate is zero at an ordinary point and $ka^2/2$ at the center of the field's own disk of radius $a$, on every branch.

We need the following consequence about cancellation. If all members used in a linear combination have the **same disk** at $c$ of radius $a$, and their incident sum is a single plane wave with coefficient one, the combination still has rate $ka^2/2$ at $c$.

Here are the details using [equation (4) and the center estimate in Section 1 of the outer disk proof](outer-disks-from-the-fixed-region.md). The upper bound follows by addition. For the lower bound take for each term a branch approaching the center from the reflected original exterior, so the opposite characteristic goes to infinity through the original exterior. We may make this choice separately, since on changing branches the loop differences have rate zero by that proof. In the continued circular identity for the scattered part the right side is minus the incident plane at
$$
                            (z,\bar c+a^2/(z-c)).
$$
Sum these identities. At a common signed direction the incident functions are identical, whether from an original or conjugate field. Thus the right side is one exponential of maximal rate $ka^2/2$. All opposite scattered traces at infinity have rate zero, also for incoming conjugates. Their integrals and the contributions of fixed initial paths have rate zero by the square-root exponential kernel bounds in that proof. On a common final radial segment the first-trace integrals have exactly the same kernel because the disk and base coincide. If the summed first trace had rate strictly less than $ka^2/2$, bound it with any intermediate positive exponent $\lambda$. The kernel there is bounded by $C\rho^{-1}\exp(C\sqrt{(s-\rho)/\rho})$ for source radius $s\ge\rho$. Even bounding the exponential by $\exp(C'/\sqrt\rho)$, its integral against $\exp(\lambda/s)$ has rate at most $\lambda$. This contradicts the right side on its maximizing ray. The calculation uses only one turn, taking its starting angle off the ray. Thus cancellation cannot remove the center.

Consequently if a disk $P$ occurs in every sufficiently late array then
$$
                   \operatorname{center}(P)\in T_i\qquad\text{for every }i.     \tag{4}
$$
Indeed express a particular physical field of $i$ by fields and conjugates from $m$ late arrays having $P$. The signed incidence comparison gives exactly its incident plane in that expression. If the center were outside $T_i$, (2) gives the common approach there. The left side is regular and the right side has strictly positive rate, impossible.

## 2. Which centers can move?

For every $\delta>0$ only finitely many different disks of radius at least $\delta$ occur in the sequence. Otherwise choose such disks in distinct arrays with converging centers and radii. A fixed neighborhood of the limiting center lies eventually in all the balls in (2). If there are infinitely many center values, take $p$ late arrays with distinct centers there. At the first center the field from that array has positive rate, while the fields from the other $m$ arrays spanning it have rate zero. If infinitely many radii occur at the same center, take $p$ distinct radii. The largest gives a rate strictly greater than any of the other $m$ can supply. Both alternatives are impossible. The same comparison shows that **at a fixed center only finitely many radii occur**, even with no lower bound on them, since one can use the minimum of the $p$ positive radii for (2).

There are only countably many disks in our sequence. Pass to a diagonal subsequence so membership of each disk is eventually constant. Call the disks present on a whole tail persistent, and write $P_*$ for the closure of their union. They are pairwise disjoint since each pair eventually occurs together. By the preceding paragraph, the maximum radius among disks which are not persistent tends to zero. Each center of a persistent disk belongs to every $T_i$ by (4).

**Claim.** Every center of every array lies in $P_*$.

Suppose $c$ is a center outside $P_*$. Except for at most $m-1$ other indices, $c\in T_j$. Otherwise compare the field having center $c$ with $m$ arrays whose compact sets $T_j$ all miss $c$, contradicting the positive rate there. Thus almost all other arrays have a disk covering $c$ in its interior. These disks have radii tending to zero since none can be persistent. Their centers tend to $c$, and eventually differ from $c$ since only finitely many radii are possible at that center and none of those disks is persistent. In particular a new center $c'$ can be chosen outside $P_*$ in the punctured ball (2), hence outside the first $T_i$.

Iterate. If the current center avoids all earlier selected $T_i$, choose a neighborhood missing those compact sets and $P_*$. Pick the next center there in the punctured ball for the current disk. At the $(m+1)$st choice its center misses all of the first $m$ sets, contradicting the same comparison. This proves the claim.

There must be infinitely many persistent disks. If there were only finitely many, they would all appear on a tail, and no additional disk could have its center in $P_*$. This contradicts distinctness.

Let $X$ be the set of accumulation points of their centers. It is compact and nonempty. By compactness of $T_i$ and (4),
$$
                       X\subset T_i\subset\operatorname{int}A_i
                                          \qquad\text{for every }i.            \tag{5}
$$
Each persistent disk is disjoint from $X$. Indeed the other persistent centers are outside this closed disk. At a boundary point use (5) for an array containing the disk, whose other components are separated from it. Thus $X$ is covered in each $A_i$ by disks which are not persistent. Those disks have diameters tending uniformly to zero, so $X$ is totally disconnected. A connected subset would have to fit into a single such disk at every step.

Pass to a further subsequence so each persistent disk once present stays forever. This is possible because each array is finite. Every cluster point of centers of nonpersistent disks along indices tending to infinity belongs to $X$. Indeed by the claim the centers lie in $P_*$. The only points of $P_*$ outside the individual persistent disks lie in $X$, since disjointness and boundedness force the radii of distinct persistent disks to tend to zero. A point of one persistent disk outside $X$ has a neighborhood meeting no other persistent disks. In that neighborhood the claim would force late centers onto the disk already present in their own array, which is impossible for another disk. This proves the cluster assertion.

## 3. Nesting and replacement

Fix an index $i$. All sufficiently late nonpersistent disks are compactly contained in $\operatorname{int}A_i$ by (5), the cluster assertion and the uniform decay of their radii. They are disjoint from the persistent disks of $A_i$, which remain present. All but finitely many of the persistent disks themselves lie strictly inside the nonpersistent disks of $A_i$, since their centers accumulate only in $X$ and their radii tend to zero.

There is one issue with this last finite exception. A persistent disk absent at stage $i$ may have its center in a disk of $A_i$ but still protrude beyond it. We address this before extracting the nested sequence.

Choose one sufficiently late reference index $j_0$ so its nonpersistent disks are all small enough that each has first Dirichlet eigenvalue greater than $k^2$. They cover $X$ in their interiors. By the cluster assertion, for all sufficiently late $i$ all nonpersistent disks of $A_i$ lie strictly inside this fixed collection of small disks. The same is true for every persistent disk absent from $A_i$, since only finitely many persistent disks fail to lie strictly inside the collection and all those exceptions are present by then.

Fix such an $i$. For a sufficiently late tail of arrays, all later nonpersistent disks are strictly inside $A_i$, and all persistent disks outside $A_i$ or protruding from it belong to a fixed finite list and are present. Let $B_i$ be the union of $A_i$ with this finite list. Let $G$ be the unbounded exterior of $K\cup B_i$, meaning the unbounded component of its complement. It contains an open part of $C$ near $K$.

To see the last fact and control any bounded pockets, first ignore $K$ and the persistent disks already in $A_i$. All the remaining material of $B_i$ is inside the fixed small disks of $j_0$. Points outside those closed disks can be joined to infinity avoiding them. Restoring $K$ and the ignored persistent disks does not cut off any such point of their exterior. These restored solids have connected exteriors and are disjoint from one another and from the remaining material of $B_i$. Detour paths meeting them in thin exterior collars of their individual components, avoiding the remaining material. The detours may enter a small disk of $j_0$, which is harmless. This proves that any part of the exterior of $K\cup A_i$ left out of $\overline G$ is contained in the fixed small disks. A collar near $K$ misses the small disks by separation.

Express the physical field $u_i$ for the first direction by a linear combination of fields and conjugates from $m$ members of the indicated late tail. The relation extends from $C$ throughout $G$. On $\partial G$ the field $u_i$ vanishes. Indeed it vanishes on its native walls, and every remaining part of $\partial G$ is on a disk in **all** the chosen late arrays. The limits of the other fields there are all zero. Consequently each nonempty component of
$$
                     (\mathbb R^2\setminus(K\cup A_i))\setminus\overline G
$$
supports a nontrivial Dirichlet eigenfunction at $k^2$ by restriction of $u_i$. The zero trace follows by truncation and nontriviality by continuation in the connected native exterior. But any such component lies in a single fixed small disk, impossible by the choice of $j_0$ and domain monotonicity. Hence no persistent disk protrudes beyond $A_i$. A protrusion would have an open material difference.

It follows that $A_l\subset A_i$ for all sufficiently late $l$, and every persistent disk is in $A_i$. A persistent disk properly inside a component of $A_i$ cannot touch its circle. Indeed choose $m$ late arrays contained in $A_i$ all having the persistent disk. The same relation gives $u_i$ on the exterior of $K\cup A_i$, and its right hand side extends analytically across the persistent circle near the alleged tangency, by the analytic Dirichlet condition on that circle. This analytic solution vanishes on both tangent circles there. A nonzero real component has a leading homogeneous harmonic polynomial. Its zero directions in the plane are simple on the unit circle, so on each ray direction of the leading zero set there is only one local half-branch with that tangent, by the implicit function theorem in polar coordinates after division by the leading power. Two distinct tangent circles are impossible.

Finally every nonpersistent disk $D$ of $A_i$ must meet $X$. Otherwise it contains only finitely many persistent disks, all strictly inside it. On a late tail those and only those disks remain inside $D$, by the cluster assertion and positive distance from $X$. Using $m$ members of that tail again, their linear combination continues $u_i$ inside $D$ up to the persistent circles. It is zero on the old outer circle and all the inner circles. It is nontrivial there by continuation through the old circle. This is another Dirichlet eigenfunction in a fixed small disk, impossible even if the list inside $D$ is empty. By (5) the points of $X$ in $D$ lie in its interior.

Thus each nonpersistent disk contains infinitely many persistent centers and has to contain a nonpersistent disk at each sufficiently late step to cover its points of $X$. At each selection choose the next index sufficiently late for containment, for strict containment of new nonpersistent disks, and for at least one persistent disk to be present in each of the finitely many disks being replaced. There is always a disk being replaced since $X$ is nonempty and disjoint from the persistent disks. This gives items 1 and 2. Item 3 follows because every point of the intersection outside the persistent disks must be in shrinking nonpersistent disks whose centers cluster only at $X$. Each step adds a disk shared by the entire remaining sequence. Following one replaced disk at each step also produces an infinite strictly descending chain. This proves the finiteness consequences.

**What worked.** The rate at the center of a disk shared by all later arrays survives the linear combination because its signed incident sum is known. The punctured neighborhoods then force recurrence, and small Dirichlet regions turn center information into actual nesting.

**Where this stops.** The result allows a sequence with infinitely many permanent disks accumulating on $X$. The sequence is obtained under the hypothesis of infinitely many arrays for a fixed central pair. It does not rule out an isolated array matching both waves, or show that any sequence satisfying the geometry can match them.

[Checks](check_nested_arrays.py) illustrate the growth cancellation issue, the finite selection of centers and a purely geometric nested sequence. They do not simulate the full scattering equation.
