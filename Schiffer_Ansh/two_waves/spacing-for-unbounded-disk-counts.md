# Finitely many distant arrays under a spacing bound, with no disk count bound

Fix the central planar walls $K\Subset W$, their connected gap of Dirichlet multiplicity $h$ at $k^2$, and $\overline K\subset B_r(0)$ as in [the nesting theorem](nested-arrays-at-arbitrary-multiplicity.md). In each comparison $K\cup A$ versus $W\cup A$ the same finite array $A$ of mutually disjoint closed disks lies outside $\overline W$ and misses $\overline B_{(2^{h-1}-1)r}$. Require equality of the full complex sound-soft far fields at two distinct prescribed directions. They can be opposite. We also allow the directions to vary between comparisons.

**Theorem.** Suppose some $c_0>0$ and some
$$
                       0\le\alpha<3-\sqrt5=0.763932\ldots
$$
work for every two distinct disks $D,D'$ in the **same** array, in the sense that
$$
          \operatorname{dist}(D,D')\ \ge\
                    c_0\max\{\operatorname{rad}D,\operatorname{rad}D'\}^\alpha .
                                                                            \tag{1}
$$
Then only finitely many matches are possible. There is no bound on the number of disks, no lower radius bound, no prescribed enclosing ball, and no restriction on overlap between different arrays. The theorem holds for every $h$. The result also holds for one incident direction using the separation factor $2^{h+1}-1$ from the nesting theorem.

At the endpoint $\alpha_*=3-\sqrt5$ it suffices that the ratio of the left side to $\max\{\operatorname{rad}D,\operatorname{rad}D'\}^{\alpha_*}$ tend uniformly to infinity as the **larger** radius decreases to zero. In this version assume also a positive lower bound on the gaps when the larger radius is bounded below, for each such lower threshold. Center distances can replace the gaps in the strict power version for small radii, since the sum of the radii is at most twice the larger one.

For example a bound by a fixed positive constant times the **square root** of the larger radius suffices. In a bounded area this still permits arbitrarily many sufficiently small disks. The constants concern the geometry within each candidate array. The conclusion concerns the number of different candidates, not a bound on the size of an individual disk list given in advance.

## 1. Which disk covers an old center?

Assume there are infinitely many matches. Use the sequence of [the nesting theorem](nested-arrays-at-arbitrary-multiplicity.md), including the spanning property of Section 1 of that proof. Its arrays $A_i$ decrease strictly, and their intersection consists of pairwise disjoint persistent disks and a disjoint nonempty compact set $X$ of accumulation points of their centers. Each disk that is replaced contains points of $X$, and the maximum radius of those disks tends to zero.

We use the compact sets $T_i$ of that proof. Choose $R$ just above the required separation threshold, below the distance of the first array from zero. There is now a uniform margin $\delta>0$ between $\overline B_R$ and every array, by nesting. Take $L$ containing the central ball and all arrays with room to spare. For a disk $D$ of center $z$ and radius $a$ in $A_i$ write
$$
        s_i(D)=\min\big\{\delta,\ \operatorname{dist}(D,D'):
                          D'\ne D\text{ in }A_i\big\},
$$
where the minimum is $\delta$ if there is no other disk. The following two bounds hold:
$$
   y\in T_i\cap D,\quad y\ne z\quad\Longrightarrow\quad
              \frac{a^2}{3L}\le |y-z|\le\frac{a^2}{s_i(D)} .                  \tag{2}
$$
The first is the punctured neighborhood from [the center comparison](finite-remote-arrays-at-any-multiplicity.md). For the second, the inversion with first letter $D$ takes every such $y$ back into $\overline B_R$ or another disk of the array. Indeed a word with first letter $D$ loses that letter. For a mark other than $z$ or an infinite word at least one letter remains. For an enlarged disk use its inclusion in the word image of $B_R$, as in equation (3) of the center comparison. Apply $|I_D(y)-z|=a^2/|y-z|$.

Fix a disk $D$ being replaced. Its center $z$ belongs to $T_j$ for all but finitely many later indices. Otherwise take $m$ arrays missing it with their compact sets, where $m=h-3$ for two waves and $m=h-1$ for one. Their fields span the old field, which has positive rate at $z$ whereas theirs are regular there, by the comparison used in [Section 2 of the nesting proof](nested-arrays-at-arbitrary-multiplicity.md). Thus $z$ belongs to the limiting intersection. But $z\notin X$, since all persistent centers lie in $T_i$ and the first inequality of (2) prevents their accumulation at $z$.

It follows that a persistent disk $P$ covers $z$, necessarily in its interior since the late $T_j$ avoid their disk boundaries. Write $b$ for its radius and $w$ for its center. We have $P\subset\operatorname{int} D$ and $b<a$. Also $w\ne z$. Otherwise the old rate $ka^2/2$ could not be supplied by an expression in fields from $m$ late arrays, each of rate $kb^2/2$ at the common center.

## 2. The two inequalities on the new radius

The point $w$ is in $T_i$ by persistence, and $z$ belongs to $T_j\cap P$ for all sufficiently late $j$. Thus (2) in the two arrays gives
$$
                      \frac{a^2}{3L}\le |z-w|\le\frac{b^2}{s_j(P)}.           \tag{3}
$$
Take $x\in X\cap D$. Both $x$ and $w$ are in $T_i\cap D$. But in the late array $x$ is in a disk different from $P$, so
$$
                      s_j(P)\le |x-w|\le\frac{2a^2}{s_i(D)}.                  \tag{4}
$$
Equations (3) and (4) require no spacing assumption. In particular every replacement hides the old center inside a smaller persistent disk whose own position cannot be arbitrarily close to that center.

For $a$ small, (1) gives $s_i(D)\ge c a^\alpha$ and $s_j(P)\ge c b^\alpha$ with a uniform $c>0$ after decreasing the constant if necessary. Consequently
$$
                    b^{2-\alpha}\ge \frac{c}{3L}a^2,\qquad
                    c^2 b^\alpha\le 2a^{2-\alpha}.                            \tag{5}
$$
This would imply
$$
                      a^{2\alpha/(2-\alpha)}\le C a^{2-\alpha}
$$
along a sequence $a\downarrow0$. For $\alpha<3-\sqrt5$ the left exponent is strictly smaller, a contradiction.

At the endpoint one can take $c$ in (5) arbitrarily large by restricting to sufficiently small $a$. Indeed for any target $c$, pairs whose larger radius is small satisfy the desired inequality by the uniform limit. The other pairs have a fixed positive gap, and $c a^{\alpha_*}$ tends to zero. The same argument applies to $b<a$ and to $\delta$. At equal exponents (5) would give $c^2(c/(3L))^{\alpha_*/(2-\alpha_*)}\le2$ for arbitrarily large $c$, also impossible.

**What worked.** Looking at the same two centers in opposite orders supplies both a lower bound for the covering radius and a conflicting upper bound on its separation from the next disk.

**Where this stops.** The inequalities alone are compatible at some fixed constants at the endpoint and for larger exponents. This gives no construction of matching arrays. It also allows a single array in the stated class giving equality for both prescribed waves.

[Checks](check_array_spacing.py) test the exponents, the endpoint and the distinction between spacing and a count bound.
