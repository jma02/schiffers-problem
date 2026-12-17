# No early contact on any ray

Use the [annulus of angular orders 1 and 20](two-prescribed-annulus.md) in the plane. Scale coordinates by the wavenumber so $k=1$, write $a<b$ for the two radii, and set
$$
                       p=b^2/a=34.47097\ldots .
$$
Compare the closed sound-soft solids $K_n\cup C_n,W_n\cup C_n$ with $C^2$ boundaries and connected exteriors. The central radial graphs tend in $C^2$ to the circles of radii $a,b$. The common material lies in $b+\delta\le |x|\le R$ with fixed $\delta>0$ and finite $R$. Suppose the full complex far fields agree between the configurations at two distinct prescribed directions for every $n$. The directions may vary, coalesce in the limit or be exactly opposite. No size, count or spacing bound is assumed for the components of $C_n$.

**Theorem.** The common material is eventually nonempty and
$$
                         \liminf_n\min_{x\in C_n}|x|\ge p .         \tag{1}
$$
If the limiting directions exist and are nonopposite, or if one pattern is bounded away from zero in supremum norm when the limits are opposite, then **every ray first meets every Hausdorff limit of $C_n$ at radius $p$**. In this case $S_p$ is contained in that limit and the open disk $B_p$ contains none of it.

The [early contact lemma](high-angular-orders-and-arbitrary-surrounding-material.md), Lemma 2, left open countably many exceptional rays in (1). A countable set of rays could include whole radial slits. We first turn the direction of approach to exclude uncountably many radii on those rays. Then one circle in the clear region gives a bound across the nearest remaining point.

## 1. Local data before the critical circle

Pass to a Hausdorff limit $C$ of the common material. The early contact lemma excludes empty arrays on a subsequence, proves that every ray meets $C$, and places
$$
                            C\cap B_p
$$
on at most countably many rays. We recall exactly what we use about the fields. Take a real basis $U_n$ of the two total fields' real and imaginary parts, orthonormalized on $\operatorname{int} W_n\setminus K_n$, starting with the first wave's two quadratures $G_n$. The fields are for the smaller obstacle. Gap compactness gives, along a subsequence, a limiting basis $U^*$ that is an invertible real recombination of
$$
       \big(Z_j(s)\cos(j\theta), Z_j(s)\sin(j\theta)\big)_{j=1,20}.
$$
Here $(s,\theta)$ are polar coordinates, and $Z_j$ is a nontrivial real radial Bessel combination zero at $a,b$. Its continuation is defined at all $s>0$. The full vector is nonzero for $b<s\le p$ by the [radial check](weak-obstacles-at-every-exterior-radius.md), Section 2. Denote its first two rows by $G^*$, a rank-two projection in the sense of two independent rows. For every fixed nonzero real row $\ell$ on $G_n$, the numbers of components of $\{\pm\ell G_n>2h\}$ reaching $\pm\ell G_n>10h$ in a fixed ball are bounded independently of $n$ and $h>0$. Also $G_n\to G^*$ smoothly on compact clear paths accessible from the gap. These are the two conclusions used in the proof of the early contact lemma, obtained by [doubling in fluid disks](planar-doubling-along-fluid-paths.md). They require no lower bound for a scattered field.

Write $M_j$ for the two columns of the map to $G^*$ belonging to angular order $j$. Put
$$
 \begin{aligned}
  A_j&=M_j(\cos(j\theta),\sin(j\theta))^t,&
  D_j&=M_j(-\sin(j\theta),\cos(j\theta))^t,\\
  d_j&=Z'_j(b),& x&=\log(s/b),\\
  V_T&=\sum_{j=1,20} Z_j(s)A_j,&
  B_T&=\sum_{j=1,20}d_j(\cosh(jx)A_j-i\sinh(jx)D_j).
 \end{aligned}                                                     \tag{2}
$$
Thus $V_T=G^*(s,\theta)$ and $B_T$ is the projected derivative column of the continued outer zero up to a nonzero scalar. In the physical complex coordinate $z=se^{i\theta}$, $B_T$ is a vector of Laurent polynomials in $z/b$, not identically zero. Its simultaneous zeros form a finite set $E$ in $b\le |z|\le p$.

**Clear accesses.** All four rows converge, together with the characteristic integrals of [Section 2 of the forced circle proof](a-forced-circle-at-the-crossing.md), along any fixed compact access from a regular outer patch into $b<|z|<p$ avoiding $C\cup E$. We may take the access to begin radially and then bend. For clarity, start at an outer angle where $B_T\ne0$. The implicit zero for a simple entry of the first two rows gives the common analytic reflection on a smaller patch. The gap data of the other rows continue through this patch by the linear equation in [Section 2 of the two-row proof](two-bounded-rows-near-the-crossing.md). Thereafter the reference vertical arguments $v=b^2/z$ lie strictly on the conjugate gap side. At each subsequent point use an entry with nonzero projected derivative. The implicit equation for the first two rows continues the same zero near $b^2/z$ with convergence on a small neighborhood. The horizontal histories of the other two rows satisfy the linear equation (5) of that proof with these zero coordinates and known vertical data. Finite subdivision of the compact path gives convergence by continuous dependence. Each step is on a path with its own access, so agreement after winding is unnecessary. The reference formulas can also be followed directly with $zv=b^2$ at the zero. On arcs lying in a fixed narrow sector the anchor can always be taken on the radial access in that sector.

**Local use of the sign paths.** We give the precise implication of the earlier proof that we will need. Suppose a limiting point $P$ with $b<|P|<p$ satisfies, for a fixed real unit row $\ell$,
$$
                           \ell V_T(P)=0,\qquad \ell B_T(P)\ne0 .     \tag{3}
$$
Consider hits of $C$ close to $P$, accessed by disjoint short terminal tracks in the clear region as above. On each track take a seed tending sufficiently slowly to its hit. In any fixed small disk about the hit, for all sufficiently large $n$ one of a fixed finite set of levels $h>0$ admits **both signs** of paths from the seed with
$$
                    \pm\ell G_n>-h\text{ along the path},
            \qquad \pm\ell G_n>10h\text{ at its end}.               \tag{4}
$$
The list of levels works for any finite choice of sufficiently close hits. We specify why turning the tracks does not alter this implication.

Use equations (6), (8)–(10) of the forced circle proof. On a small chart the full column satisfies $\partial_z U_n=A+Bv'$ with $A$ bounded, $B$ close to the reference outer column and the derivatives of the auxiliary state bounded by $C_0(1+|\nabla U_n|)$. The vertical data are uniformly controlled on a fixed gap patch since $b<|P|<p$. The full outer column has independent real and imaginary parts since $x>0$ in (2) before projection. Condition (3) is exactly the one-row hypothesis used under “Using just this row in the contact proof” in [Section 1 of the early contact lemma](high-angular-orders-and-arbitrary-surrounding-material.md). In particular, extending $\ell$ by zero on the other two rows, the form
$$
                  (1+\kappa)|\ell Y|^2-\kappa |Y|^2
$$
is strictly positive on the complex line of the derivative column for small fixed $\kappa>0$. Here the displacement is from the **full nonzero** $U^*(P)$. Even $V_T(P)=0$ is allowed. The starting values and the chart at each fixed preterminal mark converge by the clear-access argument above. The short terminal tracks and their reference states are as close to the data at $P$ as required by taking the hits close and the terminal pieces short. Use a common anchor for these tracks, with a common angular approach up to variation of the terminal radius. This can be arranged by first reaching a nearby clear radial line, as in Section 2 below.

Sections 3–4 of the forced circle proof with this one-row form give (4). More explicitly, failure at all the fixed geometric levels would give the positive barrier (14) of that proof, with one averaged sign function. The logarithmic cutoff from the seed to a nearest material point makes the gradient energy in (17) tend to zero. The area bound (18) gives the contradictory positive energy requirement. From the seed onward these arguments use a shortest segment to the actual material and paths in a disk, independently of the path that reached the seed. The nearest distance tends to zero by Hausdorff convergence. A sequence of fixed marks advancing sufficiently slowly ensures the stated chart closeness and smallness on each preceding compact terminal track. Thus the input (3) and the use of (4) do not require a radial parameter.

## 2. Holding the angle fixed

Fix **any** angle $\theta$. For all but isolated radii in $(b,p)$ there exists a row $\ell$ as in (3). To see this, first suppose $A_1,A_{20}$ are independent at this angle. Then $V_T$ and $\Re B_T$ are independent except at zeros of the difference
$$
              \frac{Z_1(s)}{d_1\cosh x}
                  -\frac{Z_{20}(s)}{d_{20}\cosh(20x)} .
$$
This analytic function is nontrivial. The cubic Taylor coefficient about $b$ for the quotient with index $j$ is $((2-2j^2)/b^2-1)/6$ by the radial equation. If instead the two $A_j$ span one line, take a nonzero $\ell$ killing that line. Then $\ell V_T=0$, and $\ell\Im B_T$ is a combination of $\sinh x,\sinh(20x)$ with at least one nonzero coefficient by rank two. If both $A_j$ vanish, any fixed nonzero $\ell$ works in the same argument since the $D_j$ span the plane. This proves the assertion even at angles exceptional in the radial argument.

Suppose now that $C\cap B_p$ is uncountable. Its projection to the radii must be uncountable since the angle set is countable. Restrict to a compact subinterval of $(b,p)$ with uncountably many occupied radii. Choose a starting ray outside the countable set of early angles and avoiding $E$. At each occupied radius, travel counterclockwise along the circle from that ray to the first point of $C$. These terminal angles belong to a countable set. Hence uncountably many of the circular tracks end on one and the same ray $\theta_*$.

Discard the finitely many radii meeting $E$ and the countably many exceptions just found for $\theta_*$. Take a nonisolated member of the remaining set of radii, possible since isolated members of a subset of the real line are countable. Denote the corresponding endpoint by $P$. Choose $\ell$ at $P$ satisfying (3). We can start the circular parts at a fixed new angle arbitrarily close to $\theta_*$ on the approach side, still avoiding all early angles and all angles of $E$. Indeed the old tracks are clear all the way from their starting ray to $\theta_*$. The new angle gives the common clear radial access from the gap for the family, followed by the short circular parts. On every compact subarc before its endpoint the clear-access argument applies.

Here are the details of the planar count. Use the levels of (4) at $P$ and write $h_0$ for the least of them. Take a small closed disk centered on the new radial access at radius $|P|$, missing $C\cup E$. Its center is so close to $P$ that $|\ell G^*|<h_0/4$ on the disk and the remaining short circular parts for radii close to $|P|$. The disk can be taken to have radius less than a quarter of its distance to $P$. Choose arbitrarily many distinct radii sufficiently close to $|P|$ that their circular tracks start inside the disk and end outside it. Use disjoint small endpoint disks missing the starting disk and all other tracks. On the starting disk and the tracks to the slowly advancing seeds, $|\ell G_n|<h_0/2$ for all large $n$ by convergence on the indicated compact sets and the choice of seeds.

Apply (4) simultaneously to this finite list. At some one level $h$ there are arbitrarily many tracks if the initial list was sufficiently large. Order their last exits around the starting disk, keep an even number and append alternating signs of the terminal paths. The positive tips belong to boundedly many components of $\{\ell G_n>2h\}$, and likewise for the negative tips with opposite sign. Hence among successive positive-negative pairs two have the same ordered component labels. Join the two positive tips in their component and the two negative tips in theirs. The joining paths miss the starting disk and cannot touch the tracks of the other sign by (4) and the initial bounds. The resulting two connections between alternating points of the boundary of a disk, on its exterior side, contradict planar separation. This is the argument of Section 1 of the forced circle proof, now with tracks of distinct radii. We conclude that $C\cap B_p$ is countable.

## 3. From countability to an empty disk

Suppose $C$ still has a nearest point $P_0$ at radius $r_0<p$. Pass to a subsequence of actual nearest points converging to such a $P_0$. Take a small circle about $P_0$ in $b<|z|<p$ of radius less than $1/2$ whose circumference misses $C\cup E$. Such a radius exists by countability. The **full four rows** are uniformly bounded on the circumference. In fact every compact subset of the open annulus with $C\cup E$ removed has clear access from a regular outer patch. An open connected planar region stays path connected after deletion of a relatively closed countable set: in each ball of a finite overlapping chain use two segments through an intermediate point avoiding the countably many forbidden lines. Apply this in the annulus, starting just beyond a regular outer arc in the clear collar. Along the chosen compact paths the conjugate zero coordinates stay in the open gap. Section 1 gives neighborhood bounds and a finite cover of the circumference suffices.

Inside the circle use the Dirichlet data on all material and the maximum principle, comparing both signs of each row to a multiple of $\cos(x_1-(P_0)_1)$. This gives a uniform bound on the entire disk. All compact parts of the radial segment from the middle of the gap to $P_0$ strictly before $P_0$ also have neighborhood bounds. In $b<|z|<r_0$ this follows by the same argument, using small surrounding circles at any exceptional points of $E$. For the short collar including the outer wall, access through a regular outer arc suffices away from $E$. More explicitly, the first two rows converge across the whole collar by fluid doubling, since $C_n$ has fixed clearance. Start a simple reflected zero on a regular arc as above. To cover a point of $|z|=b$ where the projected derivative vanishes, use a small circle about it in the clear collar. The circle meets $|z|=b$ only at regular angles, its inside part is in the gap, and its outside part has clear access. Use compactness and the maximum principle again. In the open gap the bounds follow directly from gap normalization.

A finite cover now gives a uniform bound on a fixed open neighborhood of the whole segment. Since the four rows are gap-orthonormal, the same holds for every unit real combination in the gap norm. This contradicts the first assertion of the [local field growth theorem](local-field-growth-at-the-nearest-component.md), which applies also at exact opposition. Thus $C\cap B_p$ is empty. This proves (1) by subsequences.

Under the additional far-exterior hypothesis, the [three-field theorem](three-real-fields-near-the-crossing.md) places the whole circle $S_p$ in $C$. Together with (1) this gives the last assertion. $\square$

**What worked.** The radial test selects angles for individual radii. Reversing the selection order gives enough contacts on a single ray for the planar sign argument. Once only countably many points remain, a clear circumference recovers bounds even across regions where the auxiliary derivative vanishes.

**Limit.** The argument before $p$ needs $b^2/z$ strictly on the gap side of the inner edge. It does not remove material on or beyond the circle $S_p$. The [checks](check_transverse_contacts.py) verify the fixed-angle algebra and the Taylor coefficient, including degenerate projections.
