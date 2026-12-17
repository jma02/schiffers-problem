# Reflected lists at an ordinary infinity

Let $G$ be the exterior of $m\ge3$ disjoint closed disks, $Z$ its compact double and $\Lambda$ the limit set of their reflections. Suppose $f$ is rational, regular and injective on the closed exterior, $f(z)=az+O(1)$ at infinity, $a\ne0$, with **all finite poles on $\Lambda$**. Let $D$ have exterior $f(G)$ with infinity omitted.

**Theorem.** If $f'(c_i)\ne0$ at **at least one** disk center, then any two prescribed distinct directions determine $D$ at every $k>0$ against all bounded sound-soft $C^2$ competitors with connected exterior.

By [the limit set proof](poles-on-the-reflection-limit-set.md) it suffices to treat opposites. Use the measures $\mu_H$ of [the positive fraction argument](a-positive-fraction-of-bounded-shifts.md) for any common off-wall arc reached in the exterior or a first reflected tile. We use the part of mass tending to one on which (1) there holds. Read an ordinary reduced list from its large coordinate toward the field anchor. In the tree of tiles this is the reverse of the path from the original tile to the terminal tile, after cancellation. We give two facts about the distribution of these lists. Both facts work with just the first wave and its conjugate.

## 1. Every fixed beginning has positive weight

Fix one projection $P$. On passing to a subsequence the masses at each of the two ordinary punctures, with each prescribed finite reduced beginning, have limits. These limits are the cylinder masses of finite measures on infinite reduced lists, one measure for each starting half. Indeed the short-list estimate makes every bounded length negligible. The following properties hold for **every** such subsequential limit.

* Both measures are nonzero and every cylinder of the corresponding list space has positive measure.
* Null sets of tails are preserved on adding or removing a fixed reduced prefix, with the starting half changed by its parity and with immediate cancellation excluded in this assertion.

Here are details, including why the measures on different halves are related. Let $\mathcal G_H$ be the Green function of the averaging domain, with pole at the parameter origin, normalized for $-\Delta$. In a coordinate $x$ on the target, locally push forward
$$
          H^{-1}\mathcal G_H\, |(x\circ P)'|^2\,d\text{area}
$$
by $P$. The resulting measures are locally bounded by the hyperbolic distance mean of order $H$ before division, as in Section 2 of [the equal primitive argument](a-single-wave-with-polynomial-growth-on-reflected-tiles.md). If one takes only the sheets in a chosen collection above a simply connected chart, the same bound holds. For a smooth test function $\psi$ compactly supported in the chart, the integral of $\Delta_x\psi$ against such a measure is $O(\|\psi\|_\infty/H)$ by Green's formula. Indeed the corresponding function on the reflected covering surface is $\psi$ in the chosen copies and zero elsewhere. We use sheets of the **reflected** covering, so the labels are constant throughout a half. Thus after extraction on countably many charts and cylinder sets all limiting measures have harmonic densities by the distributional Laplace equation. The densities are scalars under coordinate changes, by the squared derivative in the definition. In particular when following a collection through a seam the two densities are continuations of one another.

For the untagged measures the limiting density on $Z^o$ is a positive constant. To see this, test with any smooth bump of area integral one in a local coordinate, solving on the compact surface for a potential with that Laplacian on $Z^o$ and one logarithm of coefficient $1/(2\pi)$ at an ordinary puncture. This is the compact Poisson equation after removing the cutoff logarithm. The same logarithm can be used for every bump. The two height means differ by $O(1)$, and their sum is $H+o(H)$ by (1) of the positive fraction argument. Thus the density is $1/(4\pi)$. In particular all the tagged densities are bounded and extend harmonically over the filled punctures in their respective halves. At any one puncture the cylinder mass equals $2\pi$ times the value of its tagged density there. Indeed take the cutoff log height on just these tiles. Its Laplacian has compact annular support, and integration against a harmonic density gives $2\pi$ times the value at the puncture by Green's formula. The boundary mean divided by $H$ tends to the stated mass, since the heights are $H+O(1)$ on their charts on the part of mass tending to one. The same proof shows that any fixed finite collection of tiles has zero density, by the short-list bound and positivity.

Across seam $i$ the initial string changes by prepending $i$ and canceling an immediate repetition. This is because the new endpoint tile is adjacent to the old one. A cylinder with specified first letter distinct from $i$ is carried to that cylinder with $i$ prefixed. The identity for the actual finite labels also holds here, with any finite-length exceptions negligible. A fixed Harnack chain from one filled puncture through the seam to the other therefore bounds the two cylinder masses by fixed multiples of each other, independent of the rest of the string. The chains use the extended densities at the ends. Uniform comparison on cylinders gives the same bounds on Borel subsets by finite unions and measure approximation. This proves the second assertion.

For the first assertion choose a first letter of positive mass in one half. Any desired string in either half can be prepended with a connecting string of appropriate parity between it and that first letter. With at least three labels one can avoid immediate repetitions, by taking a connection of two or three letters and choosing the last one different from both its neighbors. Apply the comparisons just proved. This gives positive mass to every fixed beginning.

## 2. Blocks at later positions

For either projection, each fixed $K>1$ and any prescribed string $w$ of length $b\ge1$, we claim the bound
$$
 \mu_H\{\text{on the main part, distance at most }KH,\quad
                 \text{letters }j+1,\ldots,j+b\text{ equal }w\}
                    \le C(K+1)q^b,\qquad 0<q<1 .                          \tag{2}
$$
Here distance is hyperbolic distance in the disk cover from the field anchor. The estimate is uniform in $j\ge0$, $b,w$ and large $H$. Constants may depend on the fixed arc and maps. The total mass with distance greater than $KH$ is at most $C/K+o(1)$, used **once** even when testing many positions.

We prove the needed improvement of [the estimate from a puncture, Section 1](deep-poles-at-many-projected-points.md). In the reflected tree rooted at the model starting cusp, let $u$ run over all tiles of depth $j$. Consider the tiles obtained by following $w$ outward from each $u$, ignoring incompatible words. We show that the Dirichlet mass from a point of the root for reaching this union is $O(q^b)$, even allowing a fixed number of tile steps around the targets. We use this statement on relatively compact regions in the universal cover cut at the targets, with the same estimate on pullback. For $j=0$ it is the return barrier of the limit set proof, re-rooted at the target.

For $j\ge1$ there exist nonnegative superharmonic functions $V_u$ on the reflected surface with
$$
               V_u\ge1\text{ on tile }u,\qquad
                         \sum_{|u|=j}V_u\le C                             \tag{3}
$$
uniformly in $j$. To verify this fill the lifted punctures temporarily. On tile $u$ take a fixed nonzero smooth positive bump of compact interior support in normalized coordinates, with its measure transported conformally. Use its least positive Green potential on the reflected surface, for instance by increasing Dirichlet exhaustions. For all tiles at the same depth these potentials have bounded sum. Indeed the bounded superharmonic function $U_j$ of [the potential estimate, Section 2](a-larger-growth-class-on-the-reflected-tiles.md), with a constant added to make it nonnegative, dominates the sum of the potentials by the maximum principle. That construction applies to any such fixed bumps. In each parent disk subtract a large multiple of the positive bounded potential of mass on the limit set from the Green potential of the bump, obtaining a nonpositive function vanishing at the rim. Its zero extension is superharmonic off the limit set by the sign of the normal derivative. The disks used for the tiles at that depth have disjoint interiors. The lower bound for an individual potential on its closed filled tile follows by comparison with the Dirichlet potential in a slightly enlarged tile, whose closure avoids $\Lambda$. In normalized coordinates only finitely many configurations occur and the potential is strictly positive on the compact tile. A fixed rescaling gives (3).

Any path to the target beyond $u$ passes through $u$. From any point of $u$ the return barrier to that particular target is at most $C q^b$, uniformly also for its fixed-radius tree neighborhood. If $b$ is no larger than this radius just increase the constant in (2). Otherwise compare the reaching function on the part before $u$ with $C q^b V_u$. The maximum principle and summation using (3) give the union bound. The argument applies to finite sets of cut disks contained in the indicated tile neighborhoods, by assigning each to a target and using the same comparison.

In the proof of (1) of the estimate from a puncture, use this union instead of a single vertex. In detail, normalize each lift of the starting cusp to the model at infinity, with the transported field anchor $x+iy$ in $0\le x<1$. The geodesic from infinity follows a walk whose reduction is the specified ordinary list. Hence it visits the tile with the prescribed prefix of length $j+b$, at some $x+ih$ with $y\le h$ below a fixed cusp cutoff. Each hyperbolic disk of small fixed radius at such a point projects into a fixed tree neighborhood of the corresponding target. The Green kernel comparison for disjoint intervals $[x-h,x+h]$ there, now with the union bound just proved, gives total interval length $O(q^b)$ after taking the union. On each dyadic band of $y$ the smaller intervals $[x-y,x+y]$ have bounded overlap by separation of the orbit of the field anchor. Therefore the sum of $y$ for the indicated lifts at distance at most $KH$ is at most $C(1+KH)q^b$. Here the lower cutoff for $y$ is a constant times $e^{-KH}$ up to a fixed factor, since the endpoint is in the cusp horoball. A fixed choice of initial anchor away from the cutoffs is understood.

Each $y$ is the value of the corresponding positive harmonic lift height at the anchor. Harnack comparison transports the sum to the initial projection of the parameter origin at a fixed cost. Pull it back to the parameter disk and take the Dirichlet mean. The physical log height on each indicated lift is at least $H-O(1)$ on the main part, and equals $2\pi$ times the lift height up to a bounded error. This proves (2).

## 3. Bounded coefficients on a large part of the means

Write $l$ for the length of a list and
$$
             X_j(T)=u_j+v_j/T+w_j/T^2+\cdots,\qquad 1\le j\le l ,
$$
for the successive physical coordinates, with the corresponding notation on the other list. Here subscripts record positions along the list. We prove a bound also useful when a center is critical. Given any $\delta>0$, outside mass less than $\delta$ for all sufficiently large $H$, on both lists
$$
          |u_j|\le C_\delta e^{\epsilon j},\qquad
          |v_j|+|w_j|\le C_\delta e^{-\kappa j},\qquad
          |u_l|\le C_\delta ,                                             \tag{4}
$$
where $\kappa>0$ is fixed and $\epsilon$ can be chosen sufficiently small compared with $\kappa$. The derivative bounds hold for any fixed number of further Taylor coefficients with changed constants.

Indeed let $\rho<1$ bound the contraction factor between distinct disks. A step-$j$ tile has diameter at most $C\rho^j$. Its nesting labels in the actual plane are the first $j$ applied letters in **reverse** order. If its first $\lfloor\gamma j\rfloor$ nesting labels fail to match any of the finitely many pole addresses in that plane, its distance from those poles is at least $c\eta^{\gamma j+2}$ with $\eta>0$, by the lower Lipschitz bound of the limit set proof. The failure of this separation test requires a prescribed block ending at position $j$. Choose $K$ large first and then omit these matches at all $j\ge j_0$ at total cost at most
$$
                  C/K+o(1)+C(K+1)\sum_{j\ge j_0} q^{\lfloor\gamma j\rfloor}
$$
by (2). This is arbitrarily small for any fixed $\gamma>0$. For smaller $j$ there are only finitely many possible germs. By rationality, values are bounded by $C e^{C'\gamma j}$ and differences by $C\rho^j e^{C'\gamma j}$ on the tile. For the latter use subtraction of the principal parts, which only involves the distances of the two evaluated points to the poles. Apply Cauchy's estimate to differences on a fixed disk in $1/T$. Taking $\gamma$ sufficiently small gives the first two bounds of (4).

The last bound of (4) needs a separate observation since $l$ varies. In the actual plane of the field anchor, a terminal tile nesting prefix of length $b$ lies beyond a **fixed** sequence of $b$ seams from the original tile. Hence its mass is at most $C q^b$ by the return estimate re-rooted at the prefix tile, allowing a fixed initial change of depth at the parameter origin. Apply this to the finitely many pole prefixes, with $b$ large. All remaining terminal tiles are separated from the poles uniformly, including the finitely many shorter words. This proves (4).

In particular products of first derivatives with neighboring values are summably bounded on this part of the means. At the last operation the opposite endpoint may come from a list of very different length. The last bound in (4) controls it without comparing lengths.

## 4. Opposite directions

Choose a disk center with $f'(c_i)\ne0$. On a subsequence the first projection has positive limiting mass on ordinary lists beginning with $i$, by Section 1. On that part the first coefficient $v$ in [the reflected-end comparison, Section 1](opposite-waves-at-two-reflected-ends.md) is a fixed nonzero number after specifying the half. By (1) of the positive fraction argument there is a sector graph. The comparison of the two signs gives $v'=v$ for its partner. Apply (4) with loss smaller than half that positive mass. The coefficients $B_1,B_2$ in (3) of the reflected-end comparison are then bounded independently of $H$. Indeed after the fixed first germs every bounded transfer contributes at order two only a first derivative $v_j$ times a difference of opposite limiting values, as in (12) of [the segment calculation](one-direct-and-one-reflected-end-for-opposite-waves.md). Their absolute sum is bounded by (4), also after translating $T,S$ by the fixed constants of that comparison.

Thus (3) there bounds $C_*$ on a fixed positive mass. The positive fraction argument gives compactness for the projected germ. As this applies to all the required arcs, the physical conclusion follows. No comparison of the coefficients on the two different halves was assumed.

**What worked.** The positive harmonic densities record the first letters actually seen by the means. A separate sum of Green potentials at fixed depth removes the dependence of (2) on the position of a tested block. The [checks](check_reflected_lists.py) test cylinder transport, nesting order, geometric tail summation and the endpoint distinction.

**Limits.** This proof needs at least one nonzero first coefficient for the last translation comparison. The assertion about list weights is independent of that condition. Rationality is used to control differences by distances from finitely many poles.
