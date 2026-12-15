# Uniqueness from the distribution of nonanalytic points

Consider the planar sound-soft problem with bounded nonempty $C^2$ obstacles and connected exteriors. Fix $0<k_-\le k_+<\infty$ and a compact family $\mathcal K$ of true obstacles, with compactness in $C^2$ parametrizations as in the [short boundary proof](two-prescribed-waves-and-short-analytic-boundary.md). Write $A$ for the relatively open part of $\partial D$ where the boundary is real analytic, $\Sigma=\partial D\setminus A$, and $S'$ for the set of accumulation points of any wall set $S$. Interiors and closures are relative to the wall.

**Theorem.** There is a length $l>0$ depending only on $\mathcal K,k_-,k_+$ with the following property. Let $D\in\mathcal K$, $k\in[k_-,k_+]$ and let $D'$ be any distinct admissible obstacle. Suppose
$$
     u_D^\infty(\hat x,d_j,k)=u_{D'}^\infty(\hat x,d_j,k)
                   \qquad (\hat x\in S^1,\ 1\le j\le m) .          \tag{1}
$$
Then some open arc $I\subset\partial D$ of length at least $l$ satisfies the corresponding conclusion below.

* For one prescribed direction and a $C^2$ wall, $I\subset\overline A$.
* For one prescribed direction and a $C^\infty$ wall, $I\cap\Sigma'''=\varnothing$.
* For two distinct prescribed directions and a $C^\infty$ wall, $I\cap\Sigma'=\varnothing$.

The two directions may be opposite or arbitrarily close. The competitor need not belong to the family. The two smooth cases imply respectively that $I$ has at most countably many nonanalytic points, or that each compact subarc of $I$ has only finitely many. One can choose $l$ smaller than the minimum length of any component of any wall in the family. The result also holds on some $C^2$ neighborhood of any fixed admissible obstacle, by applying the compact-family assertion to a putative violating sequence and its limit.

**Consequence.** Suppose the wall is smooth and its nonanalytic set has no isolated points. If every connected analytic arc has length less than $l$, one prescribed direction determines the obstacle. Indeed $\Sigma=\Sigma'=\Sigma'''$. There is **no restriction on the sum of the lengths** of the analytic arcs. More generally, for two waves it suffices that every length-$l$ arc contains an accumulation point of nonanalytic points. The distinction matters if the nonanalytic points are isolated on long stretches of the wall.

## 1. Projection over a fixed interval

Suppose a conclusion fails. Pass to a sequence of matches (1) with $D_n\to D_0$ in $C^2$, $k_n\to k_0>0$ and first direction $d_{1,n}\to d_0$. For each $n$ every arc satisfying the indicated conclusion has length less than $1/n$. Write $E_n$ for the true exterior and $E_n^*=\{\bar z:z\in E_n\}$.

Consider an analytic arc in $E_n$ where all measured total fields vanish, with marked point in a fixed compact subset of $E_0$. Continue it as a common zero curve of all real and imaginary parts in the independent variables $z=x_1+i x_2$, $w=x_1-i x_2$. On the universal covering disk of its normalization, centered at the marked point, use the positive harmonic function
$$
 P=\sum_j\left(\log|1+\log((z-a_j)/r_j)|
              +\log|1+\log((w-\bar a_j)/r_j)|\right).              \tag{2}
$$
Here the disks of radius $2r_j$ about $a_j$ stay inside the corresponding material components and the inner logarithms start with bounded conjugate arguments. Use [Sections 1 and 2 of the proof for arbitrary directions](arbitrary-directions-and-short-analytic-boundary.md) for these disks and continuations. In particular $P(0)$ is uniformly bounded. There is a fixed $B$ such that for each fixed $T>3\sup P(0)+1$ and all sufficiently large $n$, the component $\Omega$ of $\{P<T\}$ containing zero satisfies $\max(|z|,|w|)<B$ on it. This uses only the first wave.

**Claim.** Fix $T$ as above and $\delta>0$. For all sufficiently large $n$ there can be no sequence on any such disk inside $\Omega$ tending in its two coordinates to a wall point and a free point of clearance at least $\delta$ from its wall, in either order.

Otherwise, along a subsequence in $n$, choose points of $\Omega$ with
$$
   \operatorname{dist}(z_n,\partial E_n)<1/n,\qquad
   \operatorname{dist}(w_n,\partial E_n^*)>\delta/2 .
$$
We may interchange and conjugate coordinates. Take $z_n\to a\in\partial E_0$ and $w_n\to b\in E_0^*$. These are points carrying **joint curve germs**. The fixed $T$ bounds the continued logarithms in (2). By the product chart argument in Section 1 of the cited proof, the first total field on the arriving determinations has a subsequence converging to an actual determination of the limiting field, including up to the moving first wall. In detail, the periods of the sums of the layer logarithms are integers times $2\pi i$ on each component and are bounded for this $T$. Pass to fixed integers. Uniform convergence up to the first wall follows by cutting out a source arc of radius $r$ at a cost $O(r(1+|\log r|))$ and using convergence of the conormals elsewhere.

At $z=a$ the limiting first total field as a function of $w$ is not identically zero. Along an incident growth ray its incident exponential dominates the continued layer, as in the same product chart argument. Choose a closed disk $Q$ about $b$ strictly inside $E_0^*$ with no zero on its circle at $z=a$. Shrink a fixed first-coordinate wall chart around $a$ so that the first total field has no zeros on $\partial Q$ over the entire corresponding fluid patch $U_n$ for all large $n$. The patches can be taken to be strips of fixed positive width above the converging graphs, with a common fixed base interval, containing $z_n$. Their bases give wall arcs $I_n$ of length bounded below. Also $w_n\in\operatorname{int}Q$ and $Q\subset E_n^*$ for large $n$.

Over $U_n$ the first scalar zero set inside $Q$ projects properly with finite fibers, since it misses the circle. An irreducible component carrying the selected germ projects onto $U_n$ by properness and openness on the normalization. All other measured rows vanish on it by the identity theorem. They are single valued on this product chart once their arriving determinations are chosen. We do not need uniform estimates on the second incident field. Nor do we need the extended component to stay below the cutoff $T$.

**Every point of $I_n$ is therefore reached with the other coordinate free.** Indeed, approach the point from $U_n$ and use compactness of $Q$. One can also take a path of joint zeros converging to such a pair. Lift an inward normal segment towards the wall, starting at an interior regular value and avoiding the discrete critical values by small detours tending to zero. The finite proper map on the normalization is a covering away from those values. The cluster set of the lifted second coordinate is connected and lies among the finitely many zeros at the limiting first coordinate, by continuity and the nonvanishing on the circle. It is thus a singleton.

For the first case apply the [finite wall theorem](../scratchpad2/finite-wall-free-characteristic.md) at every such point. For the second use [Theorem 2 for one wave](one-wave-with-short-dense-analytic-arcs.md), and for the third use [isolation for two waves](isolated-contacts-and-analytic-continuation.md). They give precisely the asserted property of $I_n$. Its uniformly positive length contradicts the choice of the sequence. This proves the claim.

## 2. From pairs of endpoints to uniqueness

On the covering disk let $H=g_n(z)$, $J=g_n(\bar w)$, where $g_n$ is the exterior Green function with pole at infinity. Both are harmonic. Uniform comparison with interior disks gives $|H-J|\le C_B$ on $\Omega$, and $g_n(x)\le C\operatorname{dist}(x,\partial E_n)$ near the wall. On $\Omega$ put
$$
             V=(|H-J|-C_B P/T)_+
$$
and set $V=0$ elsewhere. This is bounded subharmonic by pasting at $P=T$. Almost every radius has finite coordinate limits with at least one on a wall, by the covering argument of Section 2 of the [arbitrary-directions proof](arbitrary-directions-and-short-analytic-boundary.md). In particular two free limits would give a limit inside a product chart, then in the normalization, then in the open covering disk, which is impossible along such a radius.

If a radius visits $\Omega$ arbitrarily near its endpoint, the claim implies that at the endpoint the other coordinate is within $\delta$ of its wall, for all large $n$ depending only on $T,\delta$ and the chosen sequence and center set. The radial upper limit of $V$ is therefore at most $C\delta$ almost everywhere. The subharmonic Poisson inequality and boundedness give $V\le C\delta$ on the disk. Harnack's inequality puts $|\tau|\le1/2$ inside $\Omega$ and gives
$$
         \sup_{|\tau|\le1/2}|H-J|
                     \le C\delta +3C_B P(0)/T .                    \tag{3}
$$
First take the upper limit in $n$, then let $\delta\downarrow0$, then $T\to\infty$. The constant $B$ is fixed before these limits. The gradient of $H-J$ at the center tends to zero.

We indicate the remaining compactness step to specify the use of (3). A zero arc with complex parametrization $z(t),w(t)=\overline{z(\bar t)}$ on a common disk about the center and $|z'(0)|$ bounded below has $\partial_\nu g_n\to0$ at the center. Indeed the lift has bounded derivative by Schwarz's lemma, and the derivative of $H-J$ in the imaginary parameter direction is $2\nabla g_n\cdot i z'(0)$ in plane notation.

Let $G_n$ be the unbounded common exterior and $O_n=E_n\setminus\overline{G_n}$. If $O_n$ is empty, the [same-side contact argument](../scratchpad/contact-audit.md) and strict inequality of the obstacles give an entire analytic component of the true wall, as in [Section 3 of the short boundary proof](two-prescribed-waves-and-short-analytic-boundary.md). This too gives a prohibited arc of length bounded below. Thus eventually $O_n$ is nonempty. The rest of that section now applies directly. Uniform decay bounds $O_n$ in a common disk. The first real quadrature is a Dirichlet eigenfunction on every component, so the areas are bounded below. The indicators have a subsequential limit off the zero set of the limiting first real quadrature in $E_0$, with a bounded positive-area one set $O$. Each regular arc separating the two values is a limit of common physical zero graphs by Rellich uniqueness and the implicit function theorem. Their common complex radius follows from interior convergence with nonzero transverse derivative. Thus $\partial_\nu g_0=0$ on the separating arcs.

Integration by parts off the isolated singular zeros, with an error tending to zero on small circles about these points, gives $\int_O\nabla g_0\cdot\nabla\varphi=0$ for compactly supported tests in $E_0$. Taking $(g_0-\eta)_+$ times a cutoff equal to one around $O$ and then $\eta\downarrow0$ makes $g_0$ constant on an open set. This contradicts its logarithmic pole. The theorem follows.

## 3. A wall analytic almost everywhere

Divide the angle circle into $n$ equal closed intervals and in each put the affinely scaled middle-thirds Cantor set, including both endpoints. Their union $F_n$ is perfect, nowhere dense and has length zero. On each complementary interval $(a,b)$ in angle coordinates set
$$
           f_n(t)=\exp\!\left(-\frac1{t-a}-\frac1{b-t}\right),
               \qquad f_n=0\ \text{on } F_n .
$$
Take the polar radius $1+f_n(t)$. Every fixed derivative in a gap is bounded by $C_{j,N}\operatorname{dist}(t,F_n)^N$ for every integer $N\ge1$, uniformly in $n$, by absorbing the powers of the reciprocal endpoint distances into the exponential. Extending by zero therefore gives smooth functions flat on $F_n$, tending to zero in $C^2$ as the longest gap tends to zero. The curves are regular simple closed curves, even strictly convex for large $n$.

The wall is analytic in each gap and nonanalytic at every point of $F_n$. Indeed angle is a regular analytic coordinate on any hypothetical analytic subarc, and the Taylor series of the radius at such a point is constant although the radius varies arbitrarily nearby. The speed is uniformly bounded, so the longest analytic arc has length $O(1/n)$ and the nonanalytic set has arclength zero. Apply the theorem to this sequence together with the unit disk. For all sufficiently large $n$ one wave works in every direction throughout the fixed frequency interval, against arbitrary admissible competitors. The limiting circle itself does not satisfy the short-arc hypothesis.

**What worked and what remains.** Projecting the whole component in a fixed product chart replaces the earlier estimate by total analytic length. A single endpoint of positive clearance would already yield an interval of uniform length. The example has full analytic arclength, so the change is substantive. The proof gives no numerical value of $l$ and allows long arcs with only isolated nonanalytic points. In particular it does not decide the two-wave problem for unrestricted analytic obstacles.
