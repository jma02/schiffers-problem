# Two supporting circles and infinitely many reflected points in the fluid

Use the planar sound-soft problem with bounded $C^2$ solids and connected exterior. Suppose the only analytic pieces of $\partial D$ are finitely many disjoint closed arcs or full circles supported on two circles whose closed disks are disjoint. Assume both circles occur. Write $I_1,I_2$ for their inversions and $p_1,p_2$ for the two fixed points of $I_1 I_2$.

**Theorem.** Suppose neither $p_1$ nor $p_2$ lies on $\partial D$. For any $k>0$ and any two nonparallel incident directions fixed in advance, equality of the two complex far fields in every observation direction implies $D'=D$ against every admissible competitor. Either or both fixed points may be in the fluid. If **both** lie in the interior of $D$, [the finite case](partial-arcs-of-several-disjoint-circles.md) also gives opposite directions.

For instance, for the unit circles about $-3,3$ the points to check are $\pm\sqrt8$. Small rounded caps near the two facing points $-2,2$ can leave both fixed points and every finite image of infinity in the fluid. Off the chosen arcs one can use the perturbation in the finite case to remove all analytic intervals.

The problem with applying the proof for finitely many punctures is that the sum of their Green functions can be infinite at every regular point. We will bound the number of reflections needed for the actual lift, at a cost with integrable boundary values. The two directions then force the second variable to stay near one *fixed* reflected point along a whole radial tail.

## 1. Geometry and the surface

Use the notation of [the finite case](partial-arcs-of-several-disjoint-circles.md), especially its Sections 1 and 3. We may assume that the unjoined remainder is nonempty. The only reduced words are alternating. Their values at infinity have just the two indicated limit points. Indeed each two-step composition contracts on the closed disk of its last applied letter. Its inverse has the other attracting point in the other disk. Both points are strictly interior and they are the two fixed points of the nonidentity fractional linear composition. A point obtained by a word of length $j$ will be said to have depth $j$. Up to depth $n$ there are at most $2n$ points, and their pairwise distances are at least
$$
                            c e^{-C n}.                            \tag{1}
$$
To see this, remove common last letters. Distinct last letters give separated disks. If one remaining word is empty, one further common step compares a center with the image of a bounded point in the other disk, a distance bounded below. Each later common inversion decreases distance by at most a fixed factor in the sense $|I_i(z)-I_i(w)|\ge c_0|z-w|$ for the bounded points in question, directly by its formula. The same lower estimate holds from every word of depth at most $n$ to the two limit points by using their infinite alternating lists. In particular each orbit point is isolated.

Take the compact filled bordered surface $Y$ from Section 1 of the finite case, doubled across the specified joins only, with reflection $\tau$. Delete the ordinary infinities $P,Q$ and both copies of the free orbit points and free limit points, and leave out the unjoined edges. Call the open surface $Y_\infty$ and its universal covering disk $M$. All the deleted interior points are in a fixed compact subset of the interior of $Y$, since the limit points stay off the wall. There are at most finitely many orbit points on the wall. Deep points in the solid have a uniform positive distance from the fluid. Near all unjoined edges except those finitely many points the reflection maps are uniformly bounded on smaller finite patches. As before this follows from their bounded values at infinity, bounded numerators and the separation of their poles. Every fixed finite path uses finitely many joins up to homotopy.

Continue the fields on $M\times M$ as in Section 2 of the finite case. The path calculations involve only finite lists. Assume for contradiction that a real analytic arc of simultaneous zeros is reached on conjugate lifts in opposite open halves, away from the deletions. Use the universal parameter disk of the normalization of the irreducible joint zero curve with projections $t,u$. These are nonconstant maps to $M$ and we also write $t,u$ for their values downstairs.

We record two facts about limits in this disk. Almost everywhere radially both projections have ordinary unjoined limits. To see this, first forget all deletions except the ordinary ends. The distance lemma of [the partial boundary proof](a-meromorphic-reflection-on-only-part-of-the-wall.md), Section 2, gives radial limits in the enlarged covering disk almost everywhere. No deleted interior point can be such a limit on a set of positive arclength. Its Green function on $Y$ pulls back to a finite positive harmonic function and would tend to infinity there. The list including limit points is countable and closed in the interior. Away from it a final small disk or edge chart is evenly covered, so each tail actually stays on a fixed lift there. The ordinary unjoined edge argument of the finite case now applies on fixed accesses, discarding the finitely many exceptional edge points. Two free limits are impossible by properness of normalization locally and a covering chart.

For each **isolated** puncture, individual lift heights are available just as in (4) of the partial boundary proof. An isolated punctured disk lifts to horoballs, with the usual normalized half-plane coordinate. For clarity, the corresponding deck element is parabolic because a hyperbolic cylinder of finite conformal modulus cannot contain essential annuli of arbitrarily large modulus. The peripheral loop is nontrivial, already on the bordered surface with just that puncture. In the parabolic cyclic cover, a puncture neighborhood maps one-to-one into the punctured unit disk by exponentiation of the half-plane coordinate, with winding one. Its map extends across the puncture with a simple zero. This proves the local height formula and disjointness of sufficiently deep lifts for this puncture. As in (4) the height $H$ on each such lift is bounded above by the pullback of the Green function on $Y$, using harmonic replacement of $(H-C)_+$ on $M$. Thus on the parameter disk its measure is nonzero and singular. We need no summation over different punctures.

## 2. Counting crossings and controlling the path to finite depth

The estimates in this section apply to either lifted projection $v:\mathbb D\to M$. We use two separate bounds. The first counts crossings with the actual homotopy information. The second estimates lengths after forgetting punctures too deep to occur.

**Crossings.** The joins have disjoint thin strips free of all deletions. At endpoints use rectangles in the square root charts, and at full circles use annular collars. In $M$ the lifted joins are disjoint separating curves. One way to see this is that the reflection in a lift is an antiholomorphic disk isometry with that lift as fixed geodesic. Locally the fixed set projects exactly to the join, and a lift is a complete line. Local finiteness follows from covering charts. A path from the base to a given point can be taken to cross only the separating lines, each once, by using a geodesic in $M$ and a small adjustment at an endpoint.

On $M$ form a smooth function $K$ counting these separations. For each lifted strip count zero on the base side and one beyond it, with a smooth monotone transition across the strip constant near its two sides. Take the base outside the strips. Sum over the lifts. At each point the count is locally finite, the smoothed count differs from the actual one by at most one, and the gradient and Laplacian in the pullback of a fixed smooth conformal metric on $Y$ are uniformly bounded. Indeed only one strip can contribute derivatives, and the finitely many downstairs strip charts have bounded derivatives up to the compact boundary.

There is $\eta>0$ such that the circle means of $\exp(\eta K(v))$ are bounded. Let $\psi\ge1$ be smooth with $-\Delta\psi=1$ on the filled bordered surface, obtained by the Dirichlet problem and addition of a constant. The function $e^{\eta K}\psi$ is positive superharmonic on $M$ for small $\eta$ by the derivative bounds. Its composition proves the mean estimate. To obtain a harmonic majorant, note also that $K-C\psi$ is subharmonic for fixed large $C$. Taking harmonic extensions from expanding circles, adding back a constant and using weak compactness gives a positive harmonic $L$ with boundary density in $L^q$ for every fixed finite $q$ needed below, such that the number of crossings required is at most $L$. It suffices to choose one sufficiently large $q$ after the polynomial exponents below are fixed.

**Finite depth.** For $n\ge1$ retain just $P,Q$ and the free orbit points in both halves of depth at most $n$. Enlarge the unjoined edges by a fixed small collar symmetric under $\tau$, keeping this finite puncture list. Denote the enlargement by $Y'_n$, with universal disk $M_n$. Such collars are obtained by continuation across the straight edges of conformal boundary charts, extending the involution by reflection in those charts. All punctures are away from the collars. The two projections to $M_n$ lift uniquely after a choice of base paths. Write $d_n$ for the hyperbolic distance from the base in $M_n$ evaluated on our parameter disk. There are constants $C,b$ independent of $n$ such that
$$
             \sup_{0<r<1}\left\langle d_n^2\right\rangle_r
                         \le C(1+n)^b .                            \tag{2}
$$
Here the brackets denote normalized angular means. We prove this estimate, as the punctures need not have uniform separation.

Use a smooth background metric on the fixed filled enlargement. Take the sum
$$
             \phi_n=\psi+\sum_a\sqrt{1+g_a}
$$
over the retained points, now using Dirichlet Green functions and a smooth positive $\psi\ge1$ with $-\Delta\psi=1$ on the filled enlargement. On the original surface without these points, with $\lambda_n$ the hyperbolic density of $Y'_n$ relative to the background metric, we have
$$
 \lambda_n^2\phi_n\le C(1+n)^{b_0}(-\Delta\phi_n),\qquad
          |\nabla\phi_n|^2\le C\phi_n(-\Delta\phi_n).              \tag{3}
$$
The second follows by weighted Cauchy–Schwarz and $-\Delta\sqrt{1+g}=|\nabla g|^2/(4(1+g)^{3/2})$. For the first let $r$ be distance to a nearest retained point, truncated above by a small fixed constant. The regular parts of the Green functions and their gradients in fixed local coordinates at the poles are uniformly bounded there, since all poles lie in a compact interior set. This follows also by cutting off the logarithms in finitely many fixed charts and solving the smooth Dirichlet problems with uniformly bounded right sides and derivatives. Write $s=1+\log(1/r)$. Then $\phi_n\le C(1+n)\sqrt s$ and, for small $r$,
$$
                  -\Delta\phi_n\ge c r^{-2}s^{-3/2}.
$$
An interior disk gives $\lambda_n\le C/r$ by Schwarz–Pick. This suffices for $s\le C_1(1+n)$. For larger $s$, (1) supplies a punctured disk about the nearest point of radius at least $c e^{-Cn}$. Choosing $C_1$ sufficiently large, its metric gives $\lambda_n\le C/(r s)$. Away from the points use the constant term in $-\Delta\phi_n$. This proves (3).

In the centered covering disk let $D_n=-\log(1-|w|^2)$. Its hyperbolic gradient has norm at most one and its hyperbolic Laplacian is one. By (3) and the product rule $e^{\eta_n D_n}\phi_n$ is positive superharmonic for $\eta_n=c(1+n)^{-b_0}$ with $c$ sufficiently small. Indeed absorb the mixed term by half of $-\Delta\phi_n$ and $C\eta_n^2\lambda_n^2\phi_n$. At the initial parameter point the value of $\phi_n$ grows at most linearly. The value of $D_n$ there is uniformly bounded since a fixed compact access avoids the entire closed deletion set and the original hyperbolic distance bounds that in every enlargement. The supermean inequality proves (2) since $d_n=D_n+O(1)$.

By subharmonicity of $D_n$ there is a harmonic majorant of $1+d_n$ with $L^2$ density of polynomial norm in $n$. Sum these positive majorants with weights $(1+n)^{-b_2}$ for fixed $b_2>b/2+2$. This gives one harmonic function $B$ with square integrable density such that
$$
                    1+d_n\le (1+n)^{b_2} B\qquad(n\ge1).          \tag{4}
$$
This estimate is simultaneous. We will use it at a depth which depends on the point.

## 3. Why only those punctures are needed

At a point of the parameter disk use the second lift $u$. Let $N$ be its actual separating-line count, taking the larger adjacent count on a join, and set $n=N+6$. A path to that lift can be taken with at most $N$ crossings. In computing the continued trace on this path we may replace it by the hyperbolic geodesic to its projected lift in $M_n$, adjusted at the collars and punctures as detailed below. In particular we do **not** claim that the two paths must agree as lifts in $M$.

To justify this, the lifted extended joins in $M_n$ are still disjoint complete geodesics, by the symmetric choice of enlargement. A geodesic between two points crosses no more joins than any path between them. Straighten the original path in $M_n$ by keeping an initial portion and replacing the remaining portion by the geodesic from its current starting point to the endpoint. This gives a homotopy with at most $N$ crossings apart from harmless endpoint conventions. Move the added collars back into the original surface throughout. One may use a symmetric smooth collar with the extensions of the joins given by normal fibers at their endpoints. For example take normal coordinates for an invariant smooth metric, since the fixed curves of the reflection are orthogonal to the edge. Push the collar coordinate into the open side, fixing the base and core. Correct the final endpoint by a normal segment if necessary. This preserves the side and crossing bound, and the first pushed path is homotopic to the original by the same collar change. The collars miss the retained interior punctures.

All reduced coordinate lists in the trace calculation along any of these paths have length at most the crossing count. This follows by induction in the crossing construction. To continue across a first join the conjugate path follows the physical prefix and thereafter needs one fewer crossing. Hence every coordinate used at a point of the path is either native or the image of its native coordinate under at most that many inversions. A pole along these paths would therefore be an omitted point at depth at most $n$. This statement also applies to the reflected paths because both copies were punctured. Consequently analytic continuation exists along the **entire homotopy** on the finite surface, by the same local equations as in the finite case. At an intermediate endpoint on a join use the local chart crossing that join. A segment in a join or a tangency at the moving junction can be evaluated by a nearby path on either side in the same chart, allowing two extra crossings. The original path can be chosen transverse apart from its endpoint. The geodesic tail is transverse unless it lies on a single lifted join. The fixed margin in $n$ covers these conventions. Local uniqueness of analytic continuation under a homotopy now gives equality of the terminal germs. This argument permits passage through an unretained point because none of the finitely many plane functions in that continuation has a pole there.

We give the size estimate for this representative. The geodesic has length $d_n$ in the enlarged hyperbolic metric. The density is bounded below by a fixed positive multiple of the background density on the original core by comparison with the filled enlargement. Near each puncture at background distance $r$ it is bounded below by
$$
                          c/(r\log(C/r)).
$$
Indeed it dominates the metric with just that puncture. The lower bound in [the bordered distance lemma](disk-arrays-with-nowhere-analytic-components.md), Section 1, is uniform for this family. In its construction the cusp metric is inserted on a fixed small disk in one of finitely many charts and the correcting smooth function with positive Laplacian can be chosen on the fixed filled enlargement. All transition bounds are uniform by compactness of the pole set. Thus $\log(C/r)$ along the geodesic is at most $\exp(C(1+d_n))$ for every pole, using the distance of the base from the entire set.

Cut the end excursions off on disjoint circles of radius $r_n=c e^{-C n}$, using (1) and taking $c$ small enough that none meets a join or a collar of the unjoined wall. Radial projection to the circles has background length cost at most $C\exp(C(1+d_n))$ per unit hyperbolic length by the preceding bound, including all winding. Retain a final radial approach if the endpoint is in one of those disks. These deformations preserve all joins and the finite homotopy. The collar adjustment above can likewise use fixed bounded derivatives, retaining only a final normal approach near the finitely many wall poles.

Define $J_n$ on this second projection to be zero outside the terminal disks and $\log(r_n/r)$ inside the disk of a retained puncture at distance $r$, using the same local chart for distance and disk. The choice of finitely many charts allows uniformly comparable background distances. The coordinates used by the shortened calculation, their absolute values and their total variations are bounded by
$$
             \exp\big(C(1+n+d_n+L_{\rm edge}+J_n)\big).            \tag{5}
$$
Here $L_{\rm edge}$ is a harmonic function with absolutely continuous measure controlling the finitely many wall logarithms, as in Section 2 of the finite case. Indeed on the compact part the reciprocal pole distances cost at most $C e^{C n}$ for all possible words of length at most $n$, apart from the wall poles treated by that logarithm. Values and derivatives then obey (5) by the fractional linear formulas with bounded numerators. The restored radial segment has the same bounds with the cost $C J_n$ included in the exponent. The native coordinate at ordinary infinity is bounded in the same way with an inverse local chart. This proves (5), including on all shorter paths of the trace calculation.

There is a positive harmonic function $B_1$ on the parameter disk with absolutely continuous measure majorizing $1+n+d_n+L_{\rm edge}$ pointwise for this varying $n$. In fact $n\le L+6$ by the crossing estimate. Use (4) and
$$
      (1+n)^{b_2}B\le \tfrac12(1+n)^{2b_2}+\tfrac12 B^2 .
$$
Choose $q>2b_2+2$ for $L$. The indicated powers of harmonic functions have absolutely continuous harmonic majorants by Jensen applied to their Poisson integrals. Take $B_1$ large enough also to cover $1+d_1$ for the first projection, using (2). All estimates are independent of which $n$ is used at a given point.

## 4. A single partner along a radial tail

Take a fixed first lift at ordinary front infinity $P$ accessible without crossings. Its height $H$ has positive singular measure $\mu$. Deep in the lift the first variable $T$ satisfies $\log|T|=H+O(1)$. Its direct access followed by turns at a fixed cutoff and a final ray has compact length at most $\exp(C B_1)$. Indeed the access lies in a specified lift even after projection to $M_1$, where $d_1$ controls the turns by the ordinary cusp estimate. In a half-plane lift the modulus of the imaginary coordinate is at most an exponential in hyperbolic distance from a fixed point. The two choices of local log coordinate differ by a bounded amount on this lifted end.

The finite case used one signed field to confine the angle when the first coordinate dominated. Here use the two directions **at once**. For $\alpha_j=ik\bar d_j/2$ there is a constant $c_d>0$ such that
$$
                     \max_j|\Re(\alpha_j T)|\ge c_d |T| .
$$
This is the minimum on the unit circle of the maximum of two independent real linear forms. Consequently on the whole parameter disk
$$
                              H\le C(B_1+J_n).                     \tag{6}
$$
In fact if the inequality fails for a large constant then the first lift is deep. The transfer estimate of Section 2 of the finite case applies with the bound (5) for all coordinates, lengths and crossing counts, now at most $M_0=\exp(C(B_1+J_n))$. The log cost of the remainder after subtracting a complete incident plane is at most $C M_0^C+C\sqrt{(1+|T|)M_0}$. This includes the native first trace with its turns. For a sufficiently large constant in (6), this cannot cancel the sign with real incident exponent at least $c_d|T|-C M_0$. This gives (6) without a missing angular sector.

For $\mu$-almost every radial endpoint,
$$
                   H\longrightarrow\infty,\qquad B_1/H\to0 .
$$
These are the differentiation properties of positive Poisson integrals, since $\mu$ is singular and the measure of $B_1$ is absolutely continuous. For example, at a point of infinite symmetric density of $\mu$ and zero relative density of the latter measure, use the decreasing radial Poisson kernel in angular distance. Integrate the centered interval bounds against its negative derivative on a fixed small interval. The outer tail is bounded by a constant times $1-r$ and the $\mu$ integral diverges. This gives the claimed ratio.

Along any such radial tail (6) implies $n=o(H)$ and $J_n\ge cH$. Hence the second point lies within $C\exp(-c H)$ of a puncture of depth at most $n$, including possibly one of the two ordinary points. We can choose **disjoint fixed disks** around all these isolated punctures simultaneously. At depth $j$ use radius $c_1e^{-C_1 j}$ and for the ordinary points a small fixed radius. To check disjointness with arbitrarily deeper points, remove the suffix shared with the shallower word. At most $j$ steps are removed and the final center versus bounded image estimate in (1) gives separation at least $c e^{-C j}$, irrespective of the larger depth. The same holds for the limit points. Shrink the constants to keep disks interior. Since $n=o(H)$, the entire tail is in the union of these disks. Continuity of the projection along the radius forces it to stay in just one. It also stays on a single lift of that punctured disk. Its lift height $V_*$ then satisfies $V_*\ge cH-O(1)$ along the tail, since the puncture is now fixed.

There are only countably many choices of puncture and lift. At least one such $V_*$ therefore has a measure sharing positive mass with $\mu$, by the same Poisson ratio argument. This is precisely the fixed partner excluded by Section 3 of the finite case. For each isolated puncture the local tree has at most one infinite vertex, with two distinct neighbor limits. Both end neighborhoods are free of other deletions, all fixed access paths use only finitely many crossings, and the two physical directions are nonparallel. Thus each of its four local tests applies without any change from a finite to an infinite deleted set.

We have excluded the proposed arc. The last-exit and missing-join arguments in Section 4 of the finite case apply as well. The two additional limit points and their sequences do not prevent access to a collar of either ordinary infinity. On each open half a path avoiding the countable closed interior deletion set exists between any two regular points. For example cover a connecting compact path by finitely many coordinate disks and perturb polygonal segments via intermediate points outside the countably many forbidden lines. This proves the theorem.

**What worked.** The number of joins used in evaluating the trace bounds the depth of punctures which have to be retained. After truncation the hyperbolic distance costs polynomial moments in the depth. Under (6) the radius cannot switch indefinitely between deeper punctures, even if there are infinitely many free images.

**Limitations.** When the directions are opposite, the two real forms in Section 4 are dependent. Angular confinement alone does not give (6). For more than two circles the number of words can grow exponentially, and the polynomial estimate (2) has not been justified in that situation. The [checks](check_two_circle_levels.py) test separation down to deep levels, the exponents in (3), the count of possible poles in unreduced paths and the need for the angle assumption.
