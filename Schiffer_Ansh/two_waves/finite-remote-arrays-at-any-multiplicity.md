# Finitely many distant disk arrays at arbitrary multiplicity

Fix $k>0$ in the plane. Let $K\Subset W$ be nonempty bounded sound-soft solids with $C^2$ boundaries and connected exteriors, and let $C=W\setminus\overline K$ be connected. Write
$$
 h=\dim_{\mathbb R}\{u\in H^1_0(C;\mathbb R):(\Delta+k^2)u=0\},
                     \qquad \overline K\subset B_r(0).
$$
The auxiliary array $A$ is a finite collection of open disks with pairwise disjoint closures outside $\overline W$. We allow the empty array. All closures must be disjoint from $\overline W$. Call $(A,\{d_1,d_2\})$ a match if $d_1,d_2\in S^1$ are distinct and
$$
         u^\infty_{K\cup A}(\cdot,d_j)=u^\infty_{W\cup A}(\cdot,d_j),
                        \qquad j=1,2 .                              \tag{1}
$$
The directions can be opposite, and can vary between matches.

**Theorem.** If $h<4$ there are no matches. For $h\ge4$, assume all closed disks of each array miss
$$
                           \overline B_{(2^{h-1}-1)r}(0).            \tag{2}
$$
Then the following hold.

* Even with no bound on the number of disks, all matches lie in one bounded region and use only finitely many incident directions.
* For every integer $N$, only finitely many matches use at most $N$ disks. No lower bounds on their radii or pairwise gaps are needed.

For $h=4$ the [outer disk theorem](outer-disks-from-the-fixed-region.md) already proves finiteness without $N$. The result here gives finiteness also for $h>4$ with $N$ and reduces the separation factor for enclosure from $2^{h+2}-1$ to $2^{h-1}-1$ for two waves. In particular any infinite sequence of distinct matches under (2) must have disk counts tending to infinity.

**One-wave version.** For a single incident direction replace $4$ by $2$ in the minimum multiplicity, and replace the factor in (2) by $2^{h+1}-1$. Both conclusions hold in that version as well.

## 1. How many arrays need to be compared?

For a match let $E_A$ denote the complex span on $C$ of the indicated total fields of $K\cup A$ and their physical conjugates. In this notation the directions are understood to be part of the match. By Rellich's lemma the fields vanish on both walls of $C$. Thus these spaces lie in a fixed complex eigenspace of dimension $h$. Each has dimension $b=4$ for two waves and $b=2$ for one, by the [independence argument](two-prescribed-annulus.md), Section 1. In the single-wave case any real dependence would already contradict the plane wave at infinity.

Suppose $h\ge b$ and set
$$
                     m=h-b+1,\qquad p=m+1 .
$$
One can span the sum of all the spaces using at most $m$ matches. The first supplies $b$ dimensions and each subsequent choice is needed only if it increases the sum. To compare any given total field with that spanning collection thus takes at most $p$ arrays. Both distance assumptions above are exactly the condition that the closed disks miss the ball of radius $(2^{p+1}-1)r$.

We use the continuation results of [Sections 1–3 of the outer disk proof](outer-disks-from-the-fixed-region.md). For each such finite comparison one can take
$$
              R>(2^{p+1}-1)r
$$
so that every disk in the comparison still misses $\overline B_R$. In a linear relation on $C$ we may continue to a common physical base with $r<|z_0|<R$ and then continue the first characteristic traces in $z=x_1+i x_2$ with the other coordinate fixed at $\bar z_0$. The excluded sets are the central closed disk, the images of that disk under the nonempty reduced words in the circle inversions of each array, and the marks and limit sets of those words. A mark is the image of infinity. Each disk center is a mark. The continuation reaches infinity, and comparison at infinity detects the signed direction, with conjugation reversing the sign. Comparison at strictly exposed centers detects those centers by their positive exponential rates.

Consequently all directions belong to the directions of the spanning collection and their negatives, and all centers lie in the convex hull of $\overline B_r$ and the centers of that collection. Indeed, a center outside the hull would after a small change of the separating direction give a strictly exposed center absent from every spanning array. Its positive rate cannot arise from a linear combination of their regular traces. This proves the first conclusion since the radius of a disk is less than the distance of its center from zero. Fix $L$ so large that the central material, all disks and all finite excluded points for every array lie in $B_L$. The last assertion follows since all nonempty word images and finite marks are inside the disks.

## 2. Access to a center that need not be exposed

We record precisely how the component bound in Section 2 of the cited proof will be used. For a nonempty word $g$ of one array let $z_*=g^{-1}(\infty)$, and take $c_g>0$ with
$$
     |g(z)-g(0)|=c_g |z|/|z-z_*|,\qquad
     s_g=\frac{c_g r}{|z_*|-r}.
$$
Put $D_g=\overline B(g(0),s_g)$ and $D_g^+=\overline B(g(0),(2^p-1)s_g)$. The cited bound gives
$$
      g(\overline B_r)\subset D_g\subset D_g^+
                   \subset g(B_R).                                 \tag{3}
$$
The last open disk is inside the first-letter auxiliary disk, contains no mark, and lies in a single tile. For the union over the at most $p$ arrays of all $D_g$, finite marks and limit sets, every connected component is either a point or contained in some $D_g^+$.

For a point $c$ outside $\overline B_R$ the following condition suffices to approach it on a common path and take a turn around it.
$$
 \text{a neighborhood of }c\text{ misses every }D_g^+
 \text{ and contains no marks or limit points except possibly }c.     \tag{4}
$$
To see this, take a point $x$ in a sufficiently small punctured disk there. The compact union used in the component bound cannot separate $x$ from infinity. In fact each component is contained in an open disk whose closure misses $x$ and the central disk, by (3) and (4), enlarging its enclosing disk slightly. The compact partition and grid argument in Section 2 of the cited proof applies verbatim with $x$ as the point to be reached. One can include $\overline B_r$ itself as one separate component with a neighborhood missing $x$. Thus one reaches $x$ from infinity and can follow the punctured disk. The same proof gave the path from the physical base to infinity. A separate neighborhood and path may be used for each finite comparison.

Here are two ways to check (4).

* For an array with a disk of center $c_i$ and radius $a_i$, the punctured ball
$$
                    0<|z-c_i|<a_i^2/(3L)                            \tag{5}
$$
contains no marks, limit points or $D_g^+$ of this array. Indeed it lies in the disk and its inversion has modulus greater than $2L$. Under this inversion the marks and limit set are invariant on the sphere. A set $g(B_R)$ in the disk maps into $B_R$ or another auxiliary disk, choosing $R<L$ as we may. Neither reaches beyond $L$. Moreover the center itself belongs to no $D_g^+$.
* For an array whose closed disks all miss a neighborhood of $c$, that neighborhood has no finite marks, limit points or $D_g^+$ from the array.

On such a common turn, a physical total field from a disk of center $c$ and radius $a_0$ has rate
$$
          \limsup_{t\downarrow0}t\log^+\max_\theta
                    |U(c+t e^{i\theta},\bar z_0)|=k a_0^2/2 .        \tag{6}
$$
This is (3) of Section 1 of the outer disk proof, including independence of the reached branch. Its physical conjugate has the same rate. A regular trace has rate zero. A linear combination cannot have strictly greater rate than all of its summands.

## 3. A sequence with bounded disk counts

Suppose there are infinitely many distinct matches with at most $N$ disks. By Section 1 we may fix the directions and take a sequence of distinct arrays with exactly $q\ge1$ disks. Label the $q$ disks of each array arbitrarily and pass to a subsequence on which every center and radius converges. This uses the enclosure, and allows zero limiting radii and touching limiting disks.

We may arrange that **any $m$ members of the sequence span the same sum of spaces**. To verify this, first restrict to an infinite subsequence on which the dimension of the sum is as small as possible. Call the sum $E$. Only finitely many members have $E_A$ contained in any given proper subspace of $E$, by minimality. Build a subsequence one member at a time. At each step avoid containment in the span of each subset of the already selected spaces whose sum is proper in $E$. This excludes finitely many members at each step. A selection of $m$ members then spans $E$, since starting with $b$ dimensions each new space raises the dimension until the sum is $E$.

**Positive limiting radii.** Fix a label with limiting radius $a_*>0$ and limiting center $c_*$. In a sufficiently late tail, a fixed ball about $c_*$ lies in the balls (5) with the centers restored, for this label in every array. Thus in this ball each array has just its own center as a possible obstruction, and no $D_g^+$. If infinitely many distinct centers occur, choose $p=m+1$ late arrays with pairwise different centers at this label. At the center of the first one, (4) holds for this comparison. Its field lies in the span of the other $m$ spaces, but has positive rate by (6) whereas the others are regular there. This is impossible.

Hence only finitely many centers occur and, by convergence, the center is eventually constant. If infinitely many radii occur, choose $p$ late arrays with pairwise different radii there. At their common center (4) holds again. The largest radius gives a strictly larger rate than the other $m$ spaces can supply. This too is impossible. Thus every label of positive limiting radius becomes a fixed disk. Discard a finite prefix so this holds simultaneously for all such labels.

**Vanishing radii.** Let $Z$ be the finite set of limiting centers of the remaining labels. Suppose some array in the tail has a disk of one such label centered at $c\notin Z$. The point $c$ is a positive distance from all fixed disks by disjointness within that array. Since the remaining radii tend to zero and their centers tend to $Z$, every sufficiently late array misses a fixed neighborhood of $c$. Compare the chosen array with $m$ of those late arrays. For the chosen one use (5), and for the rest use absence of disks near $c$. This verifies (4). Again the strictly positive rate at $c$ cannot come from the other $m$ spaces.

Thus all remaining centers belong to $Z$. By convergence each is eventually its fixed limiting center. For a label with radius tending to zero we can now choose $p$ arrays with distinct positive radii at that same center. Each has a punctured neighborhood (5) there. Taking the minimum of these finitely many radii in (5) gives (4), and the largest disk radius again contradicts (6). There can be no such label. All disks are fixed on a tail, contrary to distinctness. $\square$

**What worked.** The span comparison controls a disk center even inside the convex hull once the other arrays either have a nearby center with a radius bounded below or leave the point clear. An individual positive radius suffices when finitely many centers coincide. No uniform continuation estimate near a shrinking disk is needed.

**What remains.** With unbounded disk counts there need not be a finite set $Z$ of limiting centers of small disks, and those disks can obstruct the last comparison. Finiteness for bounded counts permits isolated arrays satisfying (1). In particular it does not exclude an individual two-wave counterexample.
