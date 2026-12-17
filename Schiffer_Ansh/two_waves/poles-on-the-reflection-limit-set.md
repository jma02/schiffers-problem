# Poles on the reflection limit set

Let $G$ be the exterior of $m\ge3$ disjoint closed disks in the plane with infinity included. Let $\Lambda$ be the set of points given by infinite nested sequences of circle inversions as in [the reflection construction for curved walls](two-waves-for-noncircular-images-of-disk-arrays.md). Suppose $f$ is rational, one-to-one and regular on the closed exterior and $f(z)=az+O(1)$ with $a\ne0$ at infinity. Let $D$ have exterior $f(G)$, omitting infinity.

**Theorem.** If all finite poles of $f$ belong to $\Lambda$, then **at every $k>0$ and for any two nonparallel incident directions chosen in advance**, the full complex sound-soft far-field patterns determine $D$ against every bounded $C^2$ competitor with connected exterior. There is no restriction on the number or orders of these poles.

For example take any finitely many distinct points $t_j\in\Lambda$, positive integers $b_j$ and
$$
                f(z)=z+\sum_j\frac{a_j}{(z-t_j)^{b_j}} .
$$
Put $\delta_j=\operatorname{dist}(t_j,\overline G)>0$ in the plane. It suffices that $\sum_j b_j|a_j|/\delta_j^{b_j+1}<1$ by factoring the difference of two powers. Values on the successive tiles approaching a pole can grow exponentially with their depth. This is outside the uniform growth bound of [the earlier estimate](a-larger-growth-class-on-the-reflected-tiles.md).

Here is a more general statement proved below. Require $f$ single valued and holomorphic off $\Lambda$ in the finite plane, keeping the exterior assumptions. Take a compact set $E\subset\Lambda$ that meets $\exp(o(n))$ nested disks at depth $n$ (at most this many, allowing $E$ empty). On every closed tile of depth $l\ge1$ require
$$
           \log^+|f(z)|\le A(l)+C_\epsilon\operatorname{dist}(z,E)^{-\epsilon}
             \quad\text{for all }\epsilon>0,\qquad A(l)=o(l).              \tag{1}
$$
Omit the distance term for empty $E$. Finite poles on $\Lambda$ satisfy this with $E$ their set, since the log of an inverse power is bounded by every positive inverse power times a constant on bounded sets. The conclusion holds under (1). In addition one can allow finitely many finite poles **off** $\Lambda$, requiring (1) outside fixed small neighborhoods of those poles and imposing precisely the geometric hypotheses and at-most-two passing projections of [the one finite pole result](one-finite-pole-at-all-frequencies.md) on those extra poles. In particular one additional simple pole with separated projection is always allowed.

## 1. A bound for pieces of geodesics

Use the double $Z$ of $G$ with its two ordinary punctures and any auxiliary punctures from poles off $\Lambda$. The universal covering disk of this punctured surface projects to the reflected tiling, whose tiles form a tree. A path gives a walk by its seam crossings, with edges labeled by the original disk indices. Cutting away immediate backtracking gives the word between its two endpoint tiles. Measure hyperbolic distance in the disk with density $2/(1-|z|^2)$, centered at a fixed base lift. Assign a point on a seam either incident tile in distance estimates.

We need the following estimate. Given a reduced string $w$ of length $n$ and a disk point $y$, consider the geodesic from the base to $y$. Say the string occurs if **two tiles visited in order** on this path have $w$ as the reduced word between them. For $R\ge2$ there is a nonnegative harmonic function on the disk, at least one at every $y$ of distance at most $R$ where $w$ occurs, with value at the base bounded by
$$
                             C(1+R)^2 q^n,\qquad 0<q<1 .                  \tag{2}
$$
The constants are independent of the string, radius and endpoints. An occurrence of a contiguous block in the reduction of any part of the walk is covered by this statement. Indeed the walk in a tree visits the successive vertices of the reduced path in order.

First, for **any** target tile in the reflected tree, a point $b$ in a tile at distance $d\ge1$ has Dirichlet mass at most $q^{d-1}$ for reaching that target before any further cuts. Here the precise application is harmonic measure at $b$ in a relatively compact disk domain for the portion of its boundary projecting into the target. This is the return estimate of [the branching proof, Section 2](one-wave-three-or-more-disks.md), with the root moved to the target. Each edge separates a normalized round disk behind the seam, obtained by undoing reflections from that side. There are at least two successor disks. The positive bounded Green potential of a mass on the limiting set behind the seam, zero on the seam and positive uniformly on the successor rims, gives a barrier at most $q<1$ on those rims and equal to one on the seam after subtracting a small multiple from one. The same construction works for either orientation of every edge, since re-rooting uses circle reflections and possibly conjugation. Pull back to the covering disk. The maximum principle from one separating seam to the next gives the bound. Extra deleted points only remove parts of the region where the barriers are used.

The number of tile steps between any two points of bounded hyperbolic distance is bounded, with a bound depending only on that distance. Indeed the finitely many seams downstairs have disjoint embedded collars of positive width, and one must pass between distinct ones for each consecutive pair of steps on a reduced path. This remains valid near punctures, which are off the seams.

Write $r_t=\tanh(t/2)$. We first bound angular length of directions $\theta$ such that $r_a e^{i\theta},r_b e^{i\theta}$ project within a fixed tree distance $J$ of a pair of tiles linked by $w$ in the specified order, for integers $0\le a<b\le R$ with $b\ge a+1$. Partition the circle into $O(e^a)$ intervals of length at most $C e^{-a}$. On one interval use $x=r_a e^{i\theta_0}$ at its center. All first points lie within bounded hyperbolic distance of $x$ by circular length. Thus the possible first tiles for the word lie in a tree ball of fixed radius, and so the possible last tiles, including the allowance $J$, are bounded in number. Each of these targets has distance at least $n-O_J(1)$ from the tile of $x$. Harmonic measure in $|z|<r_b$ at $x$ of these targets is at most $C_J q^n$ by the return bound. On that interval its Poisson density relative to angle is at least $c e^a$. This follows from
$$
          \frac{r_b^2-r_a^2}{|r_b e^{i\theta}-r_a e^{i\theta_0}|^2}
                 \ge c e^a
$$
using $1-r_a\asymp e^{-a}$ and $b\ge a+1$. Thus the angular length in the interval is at most $C_J e^{-a}q^n$. Summing over intervals gives $C_J q^n$.

For any occurrence on the geodesic to $y=r_t e^{i\theta}$ take the integer parts $a,b$ of its two times. For $n$ larger than a fixed constant these are distinct by the collar bound. For **all** directions within $c e^{-t}$ of $\theta$ the two integer-time positions are at bounded hyperbolic distance from the respective occurrence points. This follows by moving at most one along the ray and then using the circular lengths at $a,b\le t$. Thus the union of the angular sets just estimated, over the integer pairs and a fixed sufficiently large $J$, contains this interval. Its Poisson integral at $y$ is bounded below by a positive constant independent of $t$. The integral at the base is at most $C(1+R)^2 q^n$. Rescaling proves (2), with small $n$ handled by a constant function. This elementary estimate concerns Dirichlet means, with no restriction to typical directions of illumination.

## 2. Which physical coordinates must be controlled

Suppose a real off-wall common zero arc has been reached as in [the proof without a derivative test](two-nonparallel-waves-without-a-derivative-test.md). Use the disk of the normalized analytic curve and the two projections with specified lifts to disk covers. Continuation to the product of the disk covers uses only finite paths, hence finitely many tiles on each compact path. It is valid here by [the characteristic construction, Section 1](every-finite-disk-array.md), deleting the auxiliary projections if present. Take the single Dirichlet means at log height $H$ of Section 3 of the proof without a derivative test. All the geometric estimates on those means are independent of $f$ off the fixed charts, including the short-list bound and the positive lower bound $c_0H$ for the sum of the two ordinary height means.

Use the hyperbolic geodesic accesses of [the earlier growth estimate, Section 1](a-larger-growth-class-on-the-reflected-tiles.md), with base lifts chosen at the characteristic anchors. Fixed base changes cost bounded additive distances. Outside a set of mass $o(1)$ both hyperbolic distances are at most $R=H B(H)$ and both cylindrical distances are at most $H^5$, with $B(H)\to\infty$ arbitrarily slowly, by the distance means. We take $B(H)\le H$ so slowly that
$$
                     \max_{1\le l\le C R+C} A(l)=o(H) .                    \tag{3}
$$
Here $C$ is a fixed sufficiently large collar constant. Such a choice follows by using fixed integral values of $B$ on successively long intervals since $A(l)=o(l)$. Geodesic excursions into cusp neighborhoods may be replaced by turns on cutoff circles followed, if required, by a final radial segment. These changes introduce no seam crossings. The cited estimate (3) bounds compact lengths by $O(RH^5)$ and seam counts by $O(R)$, including the finitely many additional cusps.

For each depth $n$ use as forbidden words the prefixes of length $n$ of the points of $E$, and their reverses. Conjugating the surface uses the same labels. Choose $n=\lceil K\log H\rceil$ with fixed $K$ large. Apply (2) to each word, pulling the harmonic functions back by either disk projection. Their values at the parameter origin are bounded by a fixed multiple of the values at the disk bases by Harnack's inequality. Thus the mass affected is at most
$$
                    C(1+R)^2\exp(o(n))q^n=o(1).                           \tag{4}
$$
If the indicated set of words is empty there is no loss.

We check why this controls the **intermediate** coordinates. For a path with successive seam labels $i_1,\ldots,i_N$, the recursive characteristic argument at its first crossing uses the conjugate initial path up to that crossing followed by the remaining path in the opposite plane. This erases the first crossing. Repeating, at a point after the $j$th crossing the tile of any argument so obtained is specified by a reduction of
$$
                            i_{a+1},\ldots,i_j,\qquad 0\le a\le j .
$$
Indeed at the next recursion the preceding conjugate part lies in the original closed exterior, and the remaining crossings keep their labels. Paths touching a seam without crossing can be treated in the closed charts. The order in which the maps act on the unfolded point is the reverse of the nesting order. Prefixes in either convention, and intermediate vertices of a terminal walk, are covered by (4), including reductions of walks with immediate reversals. Using a slightly larger chart at a seam adds at most one last tile step in nesting order.

A closed tile whose word has no forbidden prefix of length $n$ stays at distance at least $c\eta^{n+2}$ from $E$ for fixed $0<\eta<1$. In fact, at a first differing letter the two distinct closed disks have positive separation before applying the common initial inversions. Inversions on other disks have a uniform positive lower Lipschitz constant by their distance formula. If the tile ends earlier, a limit point continuing that word lies inside a child disk and in one of its strictly interior successors. Before applying the preceding inversions this gives positive separation from the tile exterior, by the finite list of possibilities. For the unbounded original tile use its separation directly. More explicitly for a common prefix of length $l\ge1$ ending with $i$, inside disk $i$ the next nested disks are compactly inside it and the next generation compactly inside those. The tile is the complement in disk $i$ of the interiors of the next disks, with all preceding inversions then applied. The same bound with a fixed change of constants covers an adjacent tile added to a short word.

Consequently in all relevant compact charts and at finite vertices in fixed reciprocal end disks the physical values and first derivatives in the unfolded charts are bounded by
$$
                             U_H=\exp(o(H)).                              \tag{5}
$$
For the values, (3) controls the first term of (1), and for sufficiently small fixed $\epsilon$ the second term is $O(H^{\epsilon K|\log\eta|})=o(H)$. For derivatives use Cauchy's estimate on slightly larger unfolded charts. Any fixed neighborhoods of additional poles off $\Lambda$ meet only finitely many tiles if taken sufficiently small. There use the fixed compact bounds away from their projections and the individual puncture charts. At a large vertex the physical variable is itself the defining end variable. In particular at an ordinary end the first targets still range over a fixed finite set. The bounds in (5) can absorb fixed powers of $H$ and their own fixed powers.

## 3. Large ordinary coordinates

We detail the necessary changes to Sections 1–4 of the proof without a derivative test and to [the mixed-pair count](one-finite-pole-at-all-frequencies.md). Use $\exp(o(H))$ for bounds uniform on the retained points, allowing different such bounds. Their logarithms can all be dominated by a single nonnegative $e(H)=o(H)$ after increasing constants.

* On compact accesses the path lengths, crossing counts and physical bounds are at most $U_H$ after enlargement. Ordered integration on compact paths gives log costs polynomial in $U_H$ as in Section 3 of the earlier growth estimate. On ordinary terminal rays the same proof, with fixed angular margin, gives the growing leading term $(-1)^l e^{AT+B u_1}$ with relative error at most $\exp(o(H))/|T|$ when $|T|$ exceeds a sufficiently large polynomial in $U_H$. For the crude estimate one may use an arbitrarily small fixed positive rate with a polynomial log cost. The actual opposite argument, when finite, may have modulus $U_H$ since the differentiated reflected integral costs at most a polynomial in $U_H$ divided by the large size. Allowing a large opposite argument of size $|X|$ in the comparison (4) there gives
$$
                         \log|T|\le j+o(H),\qquad j=\log|X|
$$
with $j=0$ on the compact remainder. Indeed for $|T|$ larger than a sufficiently large polynomial in $U_H$ times $1+|X|$, the last half-ray integral has relative bound $C U_H^b(1+|X|)|T|^{-2}\exp(C U_H^b(1+|X|)|T|^{-2})$ with fixed $b$, and the earlier terms satisfy the same strict rate gap. This estimate is used only on a reflected ordinary end.
* In the auxiliary radial estimate in Section 1 of the mixed-pair proof, increase the cutoff and the initial weight $K_0$ polynomially in $U_H$. Indeed the two bounds for the reduced kernels there are now at most $U_H^b r s^{-2}\exp(U_H^b\sqrt{(r-s)/s})$ and $U_H^b/r$ after increasing the fixed $b$. In the second bound the other coordinate is a neighbor of the unique large vertex, hence from a fixed finite set. The constant convolutions also only involve those neighbors. The extra compact lengths and the final weight are polynomial in $U_H$. Thus for a finite final vertex
$$
                     \log|T|\le \tfrac12\log |X|+o(H).                     \tag{6}
$$
* If a given auxiliary projection fails the tests, the stronger $\log|T|\le o(H)$ on these retained mixed pairs still holds. Indeed for each **fixed** pair of lifts all the arguments in Section 2 of the proof without a derivative test concern fixed finite histories with additional cutoff turns, so the exclusion of common singular mass applies verbatim. To use Section 1 there at a retained point $x$, keep the accesses chosen at $x$ and extend them **inside the same two lifts** by cutoff turns and rays. No additional tile words occur. At a point $y$ of the simultaneous deep component the quantity replacing the compact bound can therefore be taken polynomial in
$$
                    U_H+|z(y)-z(x)|+|v(y)-v(x)| ,
$$
where $z,v$ are the physical logarithms of $T,X$. Their real parts at $x$ are at most $H$. The harmonic majorant argument for the log of this expression has central cost $O(\log(2+U_H+H))=o(H)$. In the absence of common singular measure it gives the claimed estimate, without any uniform bound on nearby paths that cross **other** seams.

Choose a height threshold $a_H=o(H)$ dominating all these logarithmic errors by a factor tending to infinity and at least $H^{3/4}$. Discard the short lists at height at least $a_H$ with mass $o(1)$ as before. Wherever an ordinary height is at least $2a_H$ on the retained part, the other projection has height at least $a_H$, with finite final argument. If it is auxiliary, it passes the tests and satisfies (6). If ordinary, the two ends are at the same puncture and obey the finite-shift comparison (3) of the mixed-pair proof with $\mathcal P(H)$ replaced by $\exp(o(H))$. In fact on the growing cone used there no additional seams occur, and the initial size dominates the polynomial costs. The two real equations determining the shifts use only the fixed first targets.

The count in Section 3 of the mixed-pair proof now applies with $o(H)$ in place of $O_N(\log H)$ for fixed $N$. The exceptional sets of mass $o(1)$ and the ordinary heights below $2a_H$ contribute at most $o(H)$ to the upper log mean. The strict negative term of order $H$ gives the compact curve. Section 2 of that proof excludes it, since each path change uses a fixed finite word before any terminal comparison. The final physical argument is in the original and first reflected tiles, where the additional singularities on $\Lambda$ do not occur. Critical points in these closed tiles are isolated and finite by compactness and local meromorphy. Thus $D'=D$.

**What worked.** An endpoint bound on the tile alone misses possible large intermediate arguments. The two-time angular estimate (2) controls any part of the walk, so a long prescribed block can be discarded at negligible cost even after all the characteristic transfers. The [checks](check_sparse_paths.py) test the word reductions, the angular scaling and a rational example.

**Limits.** Three disks are needed for the strict barrier used here. Two directions are needed in this proof and must be nonparallel. A bound exponential in depth at **every** point of the limit set is not covered by (1).
