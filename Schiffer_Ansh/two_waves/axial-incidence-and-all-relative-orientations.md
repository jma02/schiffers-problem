# One direction near an axis and a bound on all relative orientations

Use the [axis comparison setting](two-waves-and-one-axis-of-the-harmonic-function.md) in $n=p+1\ge3$, with distances scaled by the wavenumber. The bounded closed sound-soft solids have $C^2$ boundary and connected exterior. Fix an origin, a unit axis vector $e_0$ and $0<R_0<R$, $0<c\le1$. Use $x=(y,r\omega)$ with $y=x\cdot e_0$, $r=|x-ye_0|$, $\omega\in S^{p-1}$. For $D\subset B_{R_0}$ let $h_D$ be zero on $D$, one on $\partial B_R$ and harmonic in between. Suppose
$$
        \|h_D-H(y,r)\|_{L^2(B_R)}<\varepsilon
                        \quad\text{for some } c\le H\le1.           \tag{1}
$$
A pair of different directions fails if there is a single admissible $E\ne D$ giving both full complex far fields of $D$. No condition in (1) or on size is imposed on $E$.

**Theorem 1.** Given $\sigma>0$, there are $\varepsilon,\delta>0$ depending only on $n,R_0,R,c,\sigma$ such that under (1) every pair with
$$
       |d_1-(d_1\cdot e_0)e_0|<\delta,\qquad
       |d_2-(d_2\cdot e_0)e_0|\ge\sigma                            \tag{2}
$$
identifies $D$. In particular for any fixed nonparallel pair one can take the first direction as the axis in (1). The result permits an arbitrarily large fixed outer radius.

For the next assertion fix a transverse unit vector $e$. For each first direction $d_1$ take any orthogonal map $P$ fixing $e_0$ with
$$
                   Pd_1= a e_0+\sqrt{1-a^2}\,e,\quad a=d_1\cdot e_0.
$$
Include every such choice in forming the set below. Use ordinary Euclidean distance on the unit sphere.

**Theorem 2.** There is an integer $M$ depending only on $n,R_0,R,c$ with this property. For every $\rho>0$ there are $\varepsilon,\delta>0$ such that for every fixed $H$ as in (1) and every $a_*\in[-1,1]$ the set
$$
   \big\{ Pd_2:\ D\text{ satisfies (1)},\ (d_1,d_2)\text{ fails for }D,\quad
                  |d_1\cdot e_0-a_*|<\delta\big\}                 \tag{3}
$$
is contained in at most $M$ caps of radius $\rho$. Both directions, the obstacle and the competitor can all vary, keeping only the approximating function $H$ fixed. The same $M$ works as $\rho\downarrow0$, although the tolerance and band width may shrink.

The point in (3) is the union over all azimuths of the first wave. A finite list for **one fixed first pattern** does not give such a bound on its own. In $n\ge4$ the allowed maps can sweep a full transverse sphere even after $d_1$ is fixed. In $n=3$ the assertion includes every azimuth of the first wave and both signs of the relative azimuth.

## 1. A bound in the limiting equation

We prove a stronger form that also gives Theorem 1. Fix any direction $d_*$ and let the first direction run over $|d_1-d_*|<\delta$. For one fixed $H$ the union of **unrotated** failing second directions over this neighborhood and all $D$ satisfying (1) can be covered by at most $M$ caps of radius $\rho$.

We recall the compactness facts from [Sections 1 and 2 of the axis proof](two-waves-and-one-axis-of-the-harmonic-function.md#1-limits-with-two-independent-spatial-variables). For a sequence satisfying (1) with $\varepsilon\to0$, the auxiliary functions have a subsequential limit $h=h(y,r)\ge c$, weakly in $H^1$ and strongly in $L^2$. If finitely many such sequences use the same $H_j$ at each step, all their auxiliary functions converge to the **same** $h$ along this subsequence by the triangle inequality. The total fields extended by zero for incident directions tending to $d$ have the same limit $U(d)$ for all the sequences. Indeed the limiting equation (4) of that proof has a unique solution with incident part $e^{ix\cdot d}$ and outgoing remainder. For later use, every finite complex linear combination $T$ of these solutions satisfies
$$
   \int_{\mathbb R^n}(\nabla T\cdot\nabla f-Tf)
                     -\int_{B_R}\nabla h\cdot\nabla(\eta Tf/h)=0  \tag{4}
$$
for bounded compactly supported $H^1$ tests $f$, where $\eta$ is a nonnegative smooth cutoff in $B_R$ equal to one near $\overline B_{R_0}$ and $\Delta h\ge0$. The solutions are locally bounded and locally $H^1$.

**Nonvanishing on sets of positive volume.** A nontrivial linear combination $T$ for distinct directions cannot be zero on a set of positive volume. Otherwise slicing in $Y=(y,r)$ gives a positive-area set of $Y$ where the field vanishes on a positive-measure set of angles. The angular functions are real analytic by (6) in the axis proof, also for axial incidence where they are constant. Thus at almost every such $Y$ they vanish on the whole sphere. Each spherical coefficient of $T/h$ solves (3) of that proof on $r>0$ in the ball, and each coefficient of $T$ solves the free version on the outer chart. The positive-area unique continuation there and the overlap force every coefficient to be zero everywhere on both charts. This is impossible because a finite sum of distinct plane waves cannot be outgoing unless all its coefficients vanish. For example average the squared modulus along a ray with distinct projected frequencies.

**A common enclosing ball.** There is an $L$ depending only on $n,R_0,R,c$ such that for all sufficiently small tolerances every matching pair of obstacles with the first satisfying (1) lies strictly in $B_L$, even for just one matched plane wave. Otherwise take tolerances tending to zero, with the farthest radius of the other solid tending to infinity. Extract a limit $h$ and convergent directions. Estimate (5) of the axis proof and exterior representation give a uniform scattered bound $C|x|^{-(n-1)/2}$ at large distances on this subsequence. The farthest point of the competitor is exposed along the outward ray and must be a zero of the first solid's total field, contradicting that bound. Increase $L$ to exceed $R$.

**Indicators in the limiting equation.** For any failing sequence with limiting directions $d_*,d'$ there is an indicator $Q$ of positive integral supported in $\overline B_L$ with
$$
                 Q U(d_*),\ Q U(d')\ \in H^1(\mathbb R^n).         \tag{5}
$$
This is exactly the extraction through (11) in [Section 4 of the axis proof](two-waves-and-one-axis-of-the-harmonic-function.md#4-a-rotationally-invariant-region-is-impossible), before any angular connectedness argument. Indeed the true solid volumes tend to zero since $h\ge c$. A component of the disagreement in the true fluid carries both fields with zero trace and has volume bounded below by Faber–Krahn. Its two zero extensions have uniformly bounded $H^1$ norms. Almost everywhere convergence and nonvanishing almost everywhere of the limiting first field imply almost everywhere convergence of the indicators. This argument allows the two limiting directions to coincide.

For any indicator supported in $\overline B_L$ and any such $T$ with $Z=QT\in H^1$, we have
$$
             \int|\nabla Z|^2\le\int|Z|^2 .                       \tag{6}
$$
Indeed use $f=\bar Z$ in (4). Sobolev locality gives $\nabla Z=Q\nabla T$ almost everywhere and $T\bar Z=|Z|^2$, so the last term with its minus sign is nonnegative. All such $Z$ lie in $H^1_0(B_L)$ by the zero extension characterization for balls.

Let $N$ count Dirichlet eigenvalues on $B_L$ at most one, with multiplicity. For fixed $h,d_*$ there are at most $2^N-1$ nonzero indicators $Q$ up to null sets satisfying just the first condition of (5). To see closure under Boolean operations, take two such indicators $Q_1,Q_2$, allowing the zero indicator. Put $u=U(d_*)$. The Lipschitz map
$$
         (z,w)\longmapsto
           z\min(1,|w|/|z|),\qquad \text{value zero at }z=0,
$$
takes $(Q_1u,Q_2u)$ to $Q_1 Q_2u$. It is projection of $z$ onto the disk of radius $|w|$, nonexpansive in $z$ and Lipschitz with constant one in $w$. Thus the product indicator is admissible for the first condition. Differences of nested indicators and unions follow by linear combinations. Every finite family now partitions its union into disjoint positive-volume pieces satisfying that same condition after omitting null sets. On the span of their products with $u$, (6) holds by disjointness and locality of gradients. Since $u\ne0$ almost everywhere, the dimension is the number of pieces and cannot exceed $N$ by the min–max principle. Hence the family has at most $2^N-1$ nonzero distinct members. This holds for every finite family.

For each nonzero $Q$ there are at most $N$ distinct directions $d'$ satisfying the second condition of (5). Indeed the products $QU(d')$ are linearly independent by positive-volume nonvanishing for combinations. Every combination satisfies (6) by applying it to the corresponding $T$. The same min–max bound applies. Consequently there are at most
$$
                          M=N(2^N-1)                               \tag{7}
$$
possible directions $d'$ in the limit, with the first direction and $h$ fixed. This bound is only for counting. We have no numerical value for the uniform $L$ above.

## 2. Return to the prescribed directions

If the stronger cap statement failed for a fixed $\rho>0$, take $\varepsilon,\delta\to0$ and choose $M+1$ failing second directions at pairwise distances at least $\rho$ at each step. These exist by successively taking a new point outside the caps centered at the points already chosen. The first directions are within $\delta$ of a common $d_{*,j}$, and the solids satisfy (1) for a common $H_j$. Pass to simultaneous subsequential limits. The first directions all have the same limit and the second directions have $M+1$ distinct limits. The auxiliary functions have a common limit. Extract (5) for the finitely many sequences. This contradicts (7).

For Theorem 2, rotate the solids, waves and competitors by $P$. This preserves (1) with **the same** $H$. The first directions $Pd_1$ are uniformly close to $a_*e_0+\sqrt{1-a_*^2}\,e$ when $|a-a_*|$ is small, by uniform continuity on $[-1,1]$. Apply the stronger statement with that central direction and shrink the band width. This proves (3).

For Theorem 1, take $d_*=\pm e_0$. If a pair fails with $d_1$ sufficiently near $d_*$, rotate **both** obstacles and both directions by every rotation fixing $e_0$. All first directions stay equally close to $d_*$. With $0<\sigma\le1$, the second directions include a circle of radius at least $\sigma$ when (2) holds. If $M\ge1$, choose $0<\rho<\sigma\sin(\pi/(M+1))$. The circle has $M+1$ equally spaced points with all pairwise distances greater than $2\rho$. They cannot lie in $M$ caps. If $M=0$ the claim is immediate. Finally the smaller distance of $d_1$ to the two poles is at most $\sqrt2$ times its transverse length. This proves (2) after shrinking $\delta$.

**What worked.** Different solids can collapse to one limiting equation. A single finite-dimensional count for that equation controls all limiting second directions simultaneously, even across different first patterns. Rotations turn any exception near an axis into too many separated second directions.

**What remains.** The centers of the caps in Theorem 2 can depend on the profile and the central first direction. The theorem cannot exclude a particular isolated pair away from the poles. It also requires the positive lower bound in (1). The [checks](check_relative_orientations.py) test the projection rule for intersections and the separation and latitude estimates.
