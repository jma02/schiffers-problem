# Opposite waves for two supporting circles with infinitely many free reflected points

**Theorem.** Let $D$ be a bounded planar sound-soft solid with $C^2$ boundary and connected exterior. Its only analytic pieces are finitely many disjoint closed arcs or whole circles on two circles bounding disjoint closed disks. Assume both circles occur and neither fixed point of the composition of their inversions lies on $\partial D$. Then for every $k>0$ and **every two distinct incident directions prescribed in advance**, equality of both complex far fields in all observation directions implies $D'=D$ for every admissible competitor. In particular opposite waves are sufficient even if both fixed points are in the fluid.

We use Sections 1–3 of [the nonparallel proof](two-supporting-circles-and-infinite-reflection-orbits.md). The argument below replaces Section 4. It needs only one direction and its physical conjugate to force a fixed pair of lifts. It uses both directions in the local exclusion of such a pair.

## 1. The angular estimate and the crossing count

The fully circular case is covered by the disk array theorem. Otherwise assume there is a continued common zero arc on conjugate lifts in opposite open halves. Use the bordered surface $Y$, the universal cover $M$ of its open interior with the closed set of deletions removed, and the parameter disk $\mathbb D$ of the normalized curve as in Section 1 of the nonparallel proof. Write $t,u$ for the two projections with their lifts. We recall the precise estimates.

* Fix a direct first lift at front infinity. Its height $H$ on the parameter disk is a positive harmonic function with nonzero singular measure. Write $Z$ for its holomorphic half-plane coordinate, $\Re Z=H$. Deep in this lift the native coordinate $T$ satisfies $T=a e^Z(1+O(e^{-H}))$ with fixed $a\ne0$.
* Let $K$ be the smoothed separation count on $M$ for the **second** projection. It has uniformly bounded first derivatives and Laplacian in the background metric. They vanish outside the lifted strips around the joins. On $K(u)<n$ the number of crossings in a representative access is at most $n+2$. Use the harmonic function $B_1\ge1$ with absolutely continuous measure in Section 3 of the nonparallel proof, covering both the finite depth distance costs at the varying depth and the wall logarithms. We enlarge the constant in it if needed.
* The isolated interior punctures, together with the two limit points when free, form a compact countable set $\mathcal A$ away from the strips. Let $g_p$ denote the Dirichlet Green function of the filled bordered surface at $p$. For a positive integer $n$ let $V_n$ be the sum of $g_p(u)$ over the two ordinary infinities and the free orbit points on both copies through depth $n+10$. The measures of the summands are sums of their individual lift measures by (4) of [the partial boundary proof](a-meromorphic-reflection-on-only-part-of-the-wall.md). Indeed for each fixed isolated puncture the lifted horoballs are disjoint, the difference after summing is bounded on the cover, and both projections have ordinary edge limits almost everywhere. The other deletions do not affect this argument.

Take a single signed incident pair, with first exponent $\pm\alpha T$, $\alpha=ik\bar d/2$. We have the following two implications, in which $J$ is any given compact portion of the filled surface disjoint from $\mathcal A$. The portion may include the unjoined edges.
$$
 \begin{array}{ll}
  H>C_J B_1,\quad u\in J
      &\Longrightarrow\quad |\Re(\alpha T)|<|\alpha T|/2,\\
  H>C_n(B_1+V_n),\quad K(u)<n
      &\Longrightarrow\quad |\Re(\alpha T)|<|\alpha T|/2.
 \end{array}                                                       \tag{1}
$$
Indeed in (5) of the nonparallel proof the final puncture depth cost $J_{\rm last}$, denoted there by $J_n$ at its varying cutoff, is bounded on $J$ independently of that cutoff. If $K(u)<n$, only punctures through depth $n+10$ can be used and $J_{\rm last}\le V_n+O_n(1)$. The log remainder estimate before (6) there then applies to this one field. If the angular bound fails, a choice of sign grows at a linear rate in $|T|$ and cannot be canceled. This proves (1). The constants $C_n$ need not be uniform.

In particular for $H$ large enough in either implication, the unique representative of
$$
                   \theta=\Im Z+\arg(\alpha a)-\pi/2\bmod\pi
$$
in $(-\pi/2,\pi/2)$ satisfies $|\theta|<\pi/3$. Locally there $\theta$ is harmonic with $|\nabla\theta|=|\nabla H|$. This identity will control the derivative of $H$ on the strips.

## 2. A superharmonic function on the large-height region

We construct positive constants $A,\eta$ and a positive superharmonic function $F$ on
$$
              \Omega=\{H>A B_1\},\qquad
                         F\ge H e^{\eta K(u)}.                     \tag{2}
$$
The constants are independent of the number of crossings. A product of $H$ with a smooth function of the second projection alone introduces a mixed gradient term of uncontrolled sign. We use the angle from (1) to absorb it.

First choose a smooth function $s\ge1$ on $Y$ off $\mathcal A$ with $-\Delta s\ge1$ there, tending uniformly to infinity on approaching $\mathcal A$. Start with a positive solution of $-\Delta s_0=1$ with constant positive boundary data. Add the Green functions at the ordinary and free limit points with coefficient one and those at the remaining isolated points with strictly positive summable coefficients. The series converges smoothly on compact sets away from $\mathcal A$, also up to the boundary, by the separation from the poles. Each isolated point has a logarithmic singularity and the limit points have their own Green functions. Thus $s$ tends to infinity as asserted, by compactness. On the closed strips it is bounded.

Fix $r$ above the supremum of $s$ on the strips. Take a nonnegative nonincreasing $C^2$ function $m$ equal to one through $r$, zero from $r+1$ onwards, with bounded second derivative. On the intervening interval with $x=s-r$ use $m=1-10x^3+15x^4-6x^5$. Put
$$
 f=2+\int_1^s m(v)\,dv,\quad \chi=m(s)^{4/3},\qquad
 W=e^{\eta K}f,\quad D=e^{\eta K}\chi,\qquad
 J_0=m+(-m')|\nabla s|^2
$$
on $M$, pulling back the functions of $s$. All computations here are in the fixed smooth metric. We have $-\Delta f\ge J_0$. For sufficiently small fixed $\eta>0$,
$$
 \begin{aligned}
 -\Delta W&\ge c e^{\eta K}J_0,\qquad
 |\Delta D|\le C e^{\eta K}J_0,\\
 |\nabla W|^2+|\nabla D|^2&\le C D e^{\eta K}J_0 .                \tag{3}
 \end{aligned}
$$
Indeed all terms from differentiating $K$ occur where $m=1$, and those in the Laplacian of $W$ have coefficients $O(\eta+\eta^2)$. The first two derivatives of $s$ are bounded on $s\le r+1$. Away from the cutoff end and where $m$ stays positive the derivative bounds follow immediately. At the end put $h=r+1-s\downarrow0$. Then $m\asymp h^3$, $-m'\asymp h^2$, $\chi\asymp h^4$, $|\chi'|\le C h^3$ and $|\chi''|\le C h^2$. In particular both $(f')^2/\chi$ and $(\chi')^2/\chi$ are $O(h^2)$ as functions of $s$. The $(-m')|\nabla s|^2$ term in $J_0$ controls these quotients multiplied by $|\nabla s|^2$ and the second derivative term in $\Delta\chi$. The first derivative term is $O(m)$, as required. On the flat portion $m=0$ all derivatives in (3) vanish.

Use the first implication of (1) on $s\le r+2$, taking $A$ sufficiently large. On $\Omega$ set
$$
                   F=H W(u)-D(u)\theta^2.                         \tag{4}
$$
Take the second term zero on $s>r+1$. This is a $C^2$ prescription since the angle is only used in the region of strict confinement and $\chi$ is flat through order two at $r+1$. The lower bound in (2) holds for $H$ large by $f\ge2$, $\chi\le1$ and the angle bound.

Let $b$ be the length dilation of the holomorphic map $u$ from the Euclidean parameter disk to the background metric. Gradients of the pullbacks have a factor $b$, Laplacians a factor $b^2$. Write $E_1=e^{\eta K(u)}$ and evaluate $J_0,D$ on this projection. In the region $m>0$,
$$
 \begin{aligned}
 \Delta F
 &\le -c H E_1 J_0 b^2
       +2|\nabla H|\,|\nabla(W\circ u)|
       +C E_1 J_0 b^2
       +4|\theta|\,|\nabla(D\circ u)|\,|\nabla H|
       -2D|\nabla H|^2\\
 &\le -c H E_1 J_0 b^2
       +C E_1 J_0 b^2+C\sqrt{D E_1 J_0}\, b|\nabla H|
       -2D|\nabla H|^2 .
 \end{aligned}                                                     \tag{5}
$$
Completing the square bounds the last two terms by $C' E_1 J_0 b^2$. Increasing $A$ now gives $\Delta F\le0$. Outside this region $F$ is locally a constant times $H$, with the interface covered by continuity. This proves (2).

## 3. Eliminating the infinite list

Suppose no fixed lift of a second isolated puncture shares positive measure with $H$. Put $h=H-A B_1$. For each integer $n>0$ set
$$
             v_n=(h-e^{-\eta n}F)_+
       \quad\text{on }\Omega\cap\{K(u)<n\},
$$
and extend by zero elsewhere. This is nonnegative subharmonic throughout $\mathbb D$. At the inner boundary of $\Omega$ it is bounded by $h_+$, and at $K(u)=n$ the penalty is at least $H$ by (2). Also $v_n\le H$.

We claim $v_n\le C_n(B_1+V_n)$, with $C_n$ enlarged as needed for (1). On any component where this fails, $K(u)<n$ and the second angle bound in (1) holds. A single constant $\theta_*$ can thus be chosen with $|\Im Z-\theta_*|<\pi/3$ on that component. For $\delta>0$ take the positive part of
$$
 v_n-C_n(B_1+V_n)
       -\delta\left(\Re((Z-i\theta_*)^2)+\pi^2\right)
$$
there and extend it by zero. It is subharmonic by pasting, bounded above by $(H-\delta H^2)_+$ and has zero radial limits almost everywhere. The submean inequality gives zero. Let $\delta\downarrow0$ to prove the claim.

The least harmonic majorant of $v_n$ is therefore bounded by **both** $H$ and $C_n(B_1+V_n)$. This follows by harmonic replacement on concentric disks. Their representing measures are mutually singular under our supposition, since $B_1$ has absolutely continuous measure and $V_n$ is a finite sum of Green functions decomposed into countably many lift heights. Hence $v_n=0$ for each $n$.

At any given point of $\Omega$, $K(u)$ and $F$ are finite. Letting $n\to\infty$ gives $h\le0$ there, a contradiction. Thus $H\le A B_1$ everywhere, also impossible since $H$ has positive singular measure. This proves that a fixed pair shares mass. Section 3 of [the fixed-pair exclusion](partial-arcs-of-several-disjoint-circles.md) treats precisely such lifts, including opposite waves. All its comparisons use only the two isolated puncture charts and fixed accesses, as in the end of the nonparallel proof. This excludes the proposed arc, and the same last-exit and missing-join arguments there give the theorem.

**What worked.** The factor in (4) charges many crossings only where both projections are controlled. A cutoff constant near all deleted points allows those points to accumulate in the interior. The power $4/3$ for the angle correction is important. Squaring a cubically vanishing cutoff would leave the mixed gradient term uncontrolled. Each finite sum $V_n$ can be discarded before passing to the next depth, with no uniform bound on its mass.

**Scope.** The polynomial distance estimates used to construct $B_1$ still use two supporting circles and the assumption on their two limit points. The [checks](check_crossing_barrier.py) verify the cutoff orders, gradient bounds, square completion and the angular penalty.
