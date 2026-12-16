# A closed space of perturbations and independence across obstacles

Use the [boundary graph chart](linear-families-through-arbitrary-obstacles.md) over a compact **real analytic** reference boundary $\Gamma$ in $\mathbb R^n$, $n\ge2$. It represents the boundary at height $f$ by $x+f(x)\nu_\Gamma(x)$. Use an open $C^1$ neighborhood $\mathcal U_1$ of zero small enough for these graphs and their collars, and take heights in $X=C^2(\Gamma;\mathbb R)$. Write $D_f$ for the bounded sound-soft obstacle. The reference can be chosen for an arbitrary admissible $C^2$ starting obstacle. In the smoothing construction in the linked proof use a Gaussian convolution of a cutoff defining function, taking the analytic regular level in the collar only. The defining functions converge there in $C^2$. Normal graph charts with a fixed small $C^1$ size suffice for the starting boundary by the uniform tubular neighborhood and transverse intersection in this approximation.

Choose any nonempty open patch on each component of $\Gamma$ and let $P$ be their union. Let $\mathcal A\subset X$ be a countable union of Lipschitz images of compact subsets of finite-dimensional Euclidean spaces. A single prescribed height or a countable set of starting heights will do.

**Theorem 1.** There exists a closed, complemented infinite-dimensional real linear subspace $L\subset X$ supported in $P$ such that for every
$$
               f\in\mathcal A,\qquad 0\ne h\in L,\qquad
                         f+h\in\mathcal U_1                         \tag{1}
$$
the obstacle $D_{f+h}$ is identified among **all** admissible sound-soft obstacles by any one nonzero finite sum of incident plane waves at any common wavenumber $k>0$. In particular either of two prescribed directions suffices for (1). There is no condition on the competing obstacle's inclusion, number of components or size.

Here complemented means the range of a continuous linear projection on $X$. The subspace is isomorphic to the space $c_0$ of real sequences tending to zero with the supremum norm. It has a basis of smooth functions with norm-convergent expansions in $C^2$. In particular $L\cap C^\infty(\Gamma)$ is also infinite dimensional and closed in the smooth topology. A smooth starting obstacle can remain smooth.

**Theorem 2.** The same $L$ can be chosen with an additional property. Fix $f\in\mathcal A\cap\mathcal U_1$, $k>0$ and **any finite list** of distinct nonzero $h_i\in L$ satisfying (1). For each $i$ choose a finite list of distinct incident directions $d_{ij}$. Suppose
$$
                 \sum_{i,j} b_{ij} u^\infty_{D_{f+h_i}}(\cdot,d_{ij})
                                =F .                               \tag{2}
$$
If $F$ is the far field of any outgoing Helmholtz solution in the exterior of $D_f$ at the same frequency, every $b_{ij}$ is zero. In particular the far fields on the left are jointly linearly independent, even modulo the span of **all** patterns of any obstacles contained in $D_f$. The same directions may appear at several different obstacles.

The proof of Theorem 2 works directly with the unperturbed exterior. It gives a restriction on possible **competitors of $D_f$ itself**, including when $f$ is exceptional. It does not identify $D_f$ against arbitrary competitors.

## 1. Tests with room for an infinite tail

Use smaller coordinate balls $P_i$ with closure in the prescribed patches, one on each component. Let $P_*$ denote their union. We use smooth generators supported in $\overline{P_*}$. Include $0$ in $\mathcal A$. The following are countably many tests on a starting height $f=a(z)$ in one compact piece of the catalogue and on an added height $h$. They are taken on the **whole compact range** of $z$ in each test.

1. Use the exterior segment tests from [Sections 1–2 of the linear families proof](linear-families-through-arbitrary-obstacles.md). Keep the positive margins for distance to the complement of the chart, exterior access to every segment, minimum direction separation, and nonzero far-field norm. Now take the chart distance in $C^1$. Use compact wave ranges and rational segments as there. For a fixed number of waves we choose the number $J$ of disjoint segments large enough at the stage of each test, as specified below.
2. Require $f+h$ to have no analytic patch anywhere in $P_*$. Use closed coordinate balls $B$ from a countable analytic coordinate base with closure in $P_*$. Exclude the compact sets of restrictions to $B$ with
   $$
              \|\partial^\alpha(f+h)\|_\infty
                    \le M^{|\alpha|+1}|\alpha|!\qquad(\text{all }\alpha)
                                                                      \tag{3}
   $$
   for each integer $M\ge1$. These sets of smooth functions are compact even in $C^\infty(B)$ by the higher derivative bounds and diagonal selection. Any analytic patch contains such a smaller ball. The analytic reference makes a smooth hypersurface patch real analytic if and only if the graph height is real analytic there, using the analytic collar projection and its local inverse on the graph. Taking $f=0$ also excludes the vanishing of any nonzero $h$ on any open subset of $P_*$.

At a fixed stage take $h=\sum_{i=1}^m t_i u_i$ with $|t_i|\le l$ and $|t_j|\ge 1/l$ for one specified $j\le m$. Each test to be imposed will be open dense as a condition on the $m$ smooth generators with support in $\overline{P_*}$, in their smooth topology, and open with respect to small $C^1$ changes in the **resulting heights**, uniformly over the indicated compact ranges. In the latter statement one can even add a different error of sufficiently small $C^1$ norm at every parameter value. Indeed otherwise take parameter limits as the errors tend to zero. All failure conditions are closed under these limits. For exterior values and far fields use continuity in $C^1$ by the same fixed-domain pullback of the direct problem. This needs only the first derivatives of a collar change and compact free neighborhoods for the probes.

For test 1 choose $J>p+m+Q_0(n+1)$ for starting parameter dimension $p$ and $Q_0$ incident terms. Density follows from the linked proof. Its derivative calculation works with arbitrarily small smooth bumps on any one open patch of the reference. In particular an increment in the graph height gives an actual normal speed by multiplying by a continuous strictly positive factor. All the witnesses for the open dense construction can be smooth heights in these patches. One varies $u_j$ using the existing coefficient $t_j\ne0$, not by enlarging the dimension of the tested sum.

For test 2, the catalogue need only be Lipschitz in $C^2$, even when the generators are smooth. We give the details since compactness in $C^2$ alone does not give empty interior in the smooth topology. Fix the other generators. If an open set of $u_j$ is forbidden, choose a center $u_j^0$ in that set. All sufficiently small smooth bumps $v$ supported inside $B$ with $\|v\|_{C^b}<\eta$ are then forbidden, for some fixed integer $b\ge2$ and $\eta>0$. For each such bump, solving the forbidden condition for $u_j=u_j^0+v$ gives on $B$
$$
     v= A(z,t)+g,\qquad
     A(z,t)=-u_j^0-\frac{a(z)+\sum_{i\ne j}t_i u_i}{t_j},
                 \qquad \|g\|_{C^{b+1}}\le C(b,l,M).               \tag{4}
$$
The family $A$ is Lipschitz into $C^0(B)$ on the compact parameter set of dimension at most $s=p+m$.

Choose an integer $d>(b+1)s$ and $d$ distinct interior centers in $B$. At each take the forward difference of order $b+1$ with step $\delta$ in the first coordinate. Use disjoint small neighborhoods and sufficiently small $\delta$. The resulting map to $\mathbb R^d$ has bounded operator norm on $C^0$ independent of $\delta$ and maps $g$ to a vector of size $O(\delta^{b+1})$ by iterated integration. Its image of the bumps $v$ contains a cube of side $c\delta^b$. Indeed place a scaled bump of radius $\delta/3$ and arbitrary central height in $[-c\delta^b,c\delta^b]$ at each center. Only the initial point of each difference sees its bump and the $C^b$ bound holds for small fixed $c$. Cover the parameters of $A$ by $O(\delta^{-(b+1)s})$ boxes of side $\delta^{b+1}$. By (4) their images enlarged by $O(\delta^{b+1})$ would cover this cube. The total volume is $O(\delta^{(b+1)(d-s)})=o(\delta^{bd})$, a contradiction. This deterministic covering argument proves the density for test 2.

To allocate the segment counts, enumerate compact catalogue pieces, bands, number of incident terms, separation and far-field margins, chart and segment clearance margins, coefficient bounds and distinguished index $j$, and the segment locations. One must allow the necessary number of segments to grow with the stage. Use the following version of test 1 in that enumeration. Prescribe **one** closed rational box in physical space, a rational direction and a smaller open box of base points of parallel segments of a common rational displacement in it. Require that the entire closed physical box lie in the exterior with the stated positive clearance. At the assigned stage choose as many pairwise disjoint rational segments from this prescription as needed, once only. A genuine transverse zero patch supplies such a prescription on which **all** these segments meet the patch. To see this take a short transverse segment with endpoints strictly on opposite sides of the local wall graph and vary its initial point a little. Both initial point and displacement can first be taken rational. A rational closed box containing all these short segments can be taken inside the free chart. Arbitrarily many distinct parallel lines with rational initial points exist since $n\ge2$. Thus the chosen countable tests suffice for arbitrary $m$ at the stage of the choice. Enumerate test 2 in the same way with its ball and bound in place of the segment data.

## 2. A closed subspace

Order the tasks just described as a sequence, assigning at most finitely many to each stage $m$ and each task to some stage $m\ge j$. At stage $m$ test the entire coefficient box in the first $m$ coordinates, regardless of when the task was listed. This covers an arbitrary bounded sequence of coefficients with some nonzero entry, by choosing $j$ to be such an entry and $l$ large enough.

In one fixed coordinate ball inside $P_*$ choose distinct centers $x_i$ tending to a point $x_*$ and disjoint small closed balls about them missing $x_*$. At stage $i$ take a smooth bump $b_i$ in its ball with $\partial_{11}b_i(x_i)=1$, uniformly bounded $C^2$ norm and arbitrarily small $C^1$ norm. Use $r^2$ times a fixed bump at scale $r$. The operator
$$
         T:X\to c_0,\qquad
               (Tu)_i=\partial_{11}u(x_i)-\partial_{11}u(x_*)
$$
is bounded. The disjoint supports give a bounded operator $B_0:c_0\to X$ with $B_0 e_i=b_i$ and $T B_0=I$, using the standard unit vectors $e_i$. In fact for each tail the $C^2$ norm of the sum is at most a fixed constant times the supremum of the tail coefficients, by disjointness and convergence of the finite sums.

Here is the inductive choice of the actual generators. Start a new generator $u_m$ at $b_m$. Slightly adjust the first $m$ generators by smooth functions supported in $\overline{P_*}$ so that the finite new tests hold. This is possible by Section 1 with arbitrarily small changes in every specified finite set of smooth norms. Make the sum of the $C^2$ norms of the adjustments at stage $m$ less than $2^{-m-2}/(1+\|T\|)$ and the sum of their $C^{m+2}$ norms less than $2^{-m}$. For every new test record a tolerance $\epsilon>0$ in the resulting $C^1$ height from Section 1. For a test with coefficient bound $l$ recorded at stage $a$, impose at every later stage $m>a$
$$
        l\left(\|b_m\|_{C^1}+\sum_{i=1}^m\|\text{adjustment of }u_i
               \text{ at stage }m\|_{C^1}\right)
                     < 2^{-(m-a+1)}\epsilon .                     \tag{5}
$$
Only finitely many restrictions apply at that stage. First choose the radius for $b_m$, then the sizes of adjustments. This proves feasibility without any lower bound on how much a test can tolerate.

Each $u_i$ converges in all smooth norms as the later stages proceed. Denote its limit by $u_i$ again. Then $B e_i=u_i$ defines a bounded operator $B:c_0\to X$, since $\sum_i\|u_i-b_i\|_{C^2}<1/(2(1+\|T\|))$. Consequently $\|T B-I\|<1/2$. The inverse Neumann series shows that $B$ has a bounded left inverse $(TB)^{-1}T$. Its range $L_0$ is closed and complemented with projection $B(TB)^{-1}T$. For every nonzero $h=B t$ with $t\in c_0$, all required tests hold. In fact (5) bounds the difference between the full height and the partial height at the stage of a relevant test by at most $\epsilon/2$ in $C^1$.

Finally take
$$
                       L=\{h\in L_0:\int_\Gamma h\,dS=0\}.         \tag{6}
$$
If the integral already vanishes identically on $L_0$, no change is made. Otherwise choose a generator $u_r$ with nonzero integral. Subtracting the appropriate multiple of $u_r$ gives a projection from $L_0$ onto $L$. The generators $u_i$ for $i\ne r$ so corrected give a smooth basis isomorphic to the unit vector basis of $c_0$, by deletion of the $r$th coefficient and the bounded correction. The role of (6) is that every nonzero $h$ has a strictly positive value somewhere in $P_*$. No volume constraint on the obstacles is asserted.

## 3. Proof of the two conclusions

Fix (1). The true field cannot have zero scattering for a nonzero incident sum. Otherwise this entire analytic sum vanishes on the true boundary. A nonzero real component has a point of nonzero normal derivative in any open boundary patch, by Cauchy uniqueness, and hence there would be an analytic subpatch in $P_*$. Thus the positive scattering margin of test 1 is available. If a competitor gives the same pattern, test 1 and the argument of [Section 1 of the linear families proof](linear-families-through-arbitrary-obstacles.md) place it inside the closed true solid.

Each true boundary component has a patch above $P_*$. If any point of this patch is free for the competitor, its analytic total field vanishes on a smaller true patch and gives the same forbidden analyticity. Otherwise the whole patch lies on the competitor boundary, with the same exterior side. The [common patch lemma, Section 2](../scratchpad/finitely-many.md) gives coincidence of that whole connected boundary component. It applies also to the finite incident sum. Its proof needs a nontrivial real projection of the common total field on the common exterior for the local boundary doubling argument. Such a projection exists since a nonzero incident sum cannot decay uniformly at infinity. Thus all true components coincide with competitor components, forcing equality since the competitor exterior is connected and the competitor is contained in the true solid. This proves Theorem 1.

For Theorem 2 discard all groups of indices $i$ with every $b_{ij}=0$. If any remain, (6) gives a nonempty open subset of $P_*$ where the maximum of the remaining heights $h_i$ is positive. No difference $h_i-h_l$ vanishes on any open subset of $P_*$ by test 2 at starting height zero applied to this nonzero member of $L$. Avoiding finitely many closed equality sets leaves a smaller open patch on which one index $i$ is strictly highest and positive.

On that patch the wall of $D_{f+h_i}$ is free for $D_f$ and every other remaining obstacle. The outer side belongs to the unbounded common exterior. Indeed on the collar take the maximum graph of the finitely many heights including the starting one. From just above it follow the outward transverse line to the outer edge of the collar, beyond which the reference exterior with a thin collar removed is connected to infinity. Rellich's lemma and (2) therefore express the scattered field of $D_{f+h_i}$ for the sum $\sum_j b_{ij}e^{ik d_{ij}\cdot x}$ as a difference of fields analytic through this patch. Adding its incident sum, the total field extends analytically and has zero trace on the patch. It is nontrivial by the nondecay of that incident sum. A regular point of a real projection gives an analytic subpatch, again impossible by test 2 at starting height $f$. This proves Theorem 2.

**What worked.** A new generator can have a second derivative of size one and arbitrarily small first derivatives. The second derivatives keep the space closed and the first derivatives preserve each completed exterior test. The covering argument also allows smooth generators even for starting families with only $C^2$ bounds. The mean condition forces one strictly exposed patch in any proposed relation with the original exterior.

**What remains.** The proof constructs the subspace. An arbitrary prescribed deformation need not belong to it. In particular the conclusion for the original obstacle does not compare it to a second arbitrary shape. The positive exterior margins come from tests one at a time and do not imply a uniform stability estimate.

[Checks](check_closed_perturbations.py) verify the counting inequalities, summed error budgets, and the projection and mean correction on finite truncations.
