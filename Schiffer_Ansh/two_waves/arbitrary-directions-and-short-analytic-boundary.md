# Short analytic boundary for arbitrary prescribed directions

Let $\mathcal K$ be a compact family of bounded nonempty planar sound-soft obstacles with $C^2$ boundaries and connected exteriors. As in the [nonparallel proof](two-prescribed-waves-and-short-analytic-boundary.md), compactness means convergence along subsequences in $C^2$ parametrizations of the finitely many disjoint boundary curves, with admissible limits. Let $A(D)$ be the relatively open set of points where $\partial D$ is real analytic, and use arclength on the wall. Fix $0<k_-\le k_+<\infty$.

**Theorem.** There is an $\epsilon>0$ depending only on $\mathcal K$ and the frequency interval such that each of the following assertions holds for every $D\in\mathcal K$, every $k\in[k_-,k_+]$ and **every admissible competitor** $D'$, with no compactness assumption on the competitors.

1. If $|\overline{A(D)}|<\epsilon$, then one prescribed direction $d\in S^1$ gives
$$
    u_D^\infty(\hat x,d,k)=u_{D'}^\infty(\hat x,d,k)
                           \quad(\hat x\in S^1)
                \quad\Longrightarrow\quad D=D'.
$$
2. If $\partial D$ is smooth and $|A(D)|<\epsilon$, then **any two distinct directions** $d_1,d_2\in S^1$ fixed in advance give
$$
   u_D^\infty(\hat x,d_j,k)=u_{D'}^\infty(\hat x,d_j,k)
                  \quad(\hat x\in S^1,\ j=1,2)
                \quad\Longrightarrow\quad D=D'.
$$
   This includes opposite directions. There is no lower bound on the separation of the two directions. In particular the threshold is uniform even along sequences of distinct pairs converging to a repeated direction.

The closure in the first assertion is relative to the wall. The second assertion permits analytic arcs dense along the entire wall, as in the example of [Section 4 of the nonparallel proof](two-prescribed-waves-and-short-analytic-boundary.md). In both assertions one can instead take a sufficiently small $C^2$ neighborhood of any fixed admissible obstacle, with a threshold depending on the neighborhood. If this local version failed, a counterexample sequence converging to that obstacle with the corresponding lengths tending to zero, together with its limit, would contradict the compact-family statement.

The proof uses just one wave to keep the continued zeros in a bounded region until a harmonic function tracking the logarithms becomes large. The second wave is used in part 2 to restrict the set of possible endpoints on the wall. All estimates on the varying fields involve only the first direction, so there is no loss of a constant when the directions approach each other.

## 1. A bounded region for each fixed bound on the logarithms

Suppose either assertion fails. Write $D_n,D_n',k_n$ for a sequence of distinct matches with the corresponding lengths $l_n$ tending to zero. Pass to a subsequence with $D_n\to D_0$ in the indicated topology, $k_n\to k_0>0$ and the first direction $d_n\to d_0$. Use $E_n,E_0$ for the true exteriors and $E_n^*=\{\bar z:z\in E_n\}$. We use the uniform direct estimates of Section 1 of the nonparallel proof. The first fields and their derivatives converge locally in the fluid, including on small complex neighborhoods. The conormals are uniformly bounded and converge in continuous boundary charts. For the last statement use the uniform local $W^{2,q}$ estimates with $q>2$ there, compactness of the pulled back gradients in the uniform norm and identification by interior convergence. This works in the $C^2$ graph coordinates of the convergent parametrizations.

Consider an analytic physical arc of common zeros of the prescribed fields in $E_n$. On the universal covering disk of its continued complex curve, as in Section 2 of the nonparallel proof, write $z,w$ for the projections into $E_n,E_n^*$. The two variables represent the independent continuations of $x_1+i x_2,x_1-i x_2$. The real and imaginary parts of each field are complexified separately. Take the center at a real point of the arc in a fixed compact fluid set of $E_0$. Choose common interior disks of radius $2r_j$ about $a_j$ in the material components as in that proof. Define
$$
 \begin{aligned}
 u_j&=\log((z-a_j)/r_j),\qquad v_j=\log((w-\bar a_j)/r_j),\\
 P&=\sum_j\big(\log|1+u_j|+\log|1+v_j|\big).
 \end{aligned}                                                     \tag{1}
$$
Choose conjugate initial logarithms with bounded imaginary parts. Then $P$ is positive harmonic, with $P(0)$ bounded uniformly since the centers stay in the compact set. For every fixed $T$, $P\le T$ bounds the logarithms themselves by $1+e^T$, because all summands are nonnegative.

**Claim.** There is a finite $B$ independent of $T$ such that for every fixed $T$ and all sufficiently large $n$ (depending on $T$), no point of any such disk has both
$$
              \max(|z|,|w|)=B,\qquad P\le T .                    \tag{2}
$$

Choose $B$ larger than the radii of the true obstacles and center set, with positive margin, and so large that every joint zero curve of the **limiting first wave** on every determination is in $\max(|z|,|w|)<B-2$. This is possible by the [one-wave bound for a fixed obstacle](one-wave-up-to-rough-walls.md). No uniformity in the obstacles in that bound is being assumed.

If (2) occurs along a subsequence, interchange coordinates and conjugate if necessary. Take $z_n\to z_*$, $|z_*|=B$, and $w_n\to b\in\overline{E_0^*}$. The first coordinate lies uniformly in the fluid. The second can reach the wall. Choose a small fixed disk around $z_*$ entirely in $|z|>B-1$ and a second-coordinate chart about $b$. For a wall point use small connected one-sided patches in $E_n^*$ described by the convergent boundary graphs. They can be chosen to contain $w_n$ and a common interior disk. We will shrink the patches as needed.

On these product charts the determinations of the first field and its physical conjugate at the selected germs have a subsequence converging to an **actual** determination for the limit obstacle. We justify this carefully. The single layer kernel is an entire function of $(z-y)(w-\bar y)$ plus another entire function times the sum of the logarithms of the two factors. Here $y$ runs over the true wall. On each component choose reference logarithms in the product chart by a fixed physical access to an interior sample, then continue inside the chart. Paths to the sample can be chosen in the limiting product on compact subsets of the fluid, and work for the approximating obstacles as well. The initial physical centers can be joined to the base of these paths along physical paths, which leave the sum of the logarithms on its physical determination. The reference arguments stay bounded on the small patches. This follows also by comparison to $a_j$ along the uniformly bounded core paths and final straight segments of Section 1 of the nonparallel proof.

Relative to these references the changes of the sums of logarithms are $2\pi i$ times integers, constant on each wall component. Their absolute values are uniformly bounded for fixed $T$ by (1) and the same core-path comparison. Indeed the comparison of continued arguments can be made along each core path at the endpoint coordinates, since the two characteristic factors do not vanish for source points in the solid. At the physical start the sum agrees, so no untracked period is introduced. Pass to a fixed integer vector. That vector is realized on the limit product by paths winding around the respective components. This step does not divide by the size of any component's far field, even if its individual contribution vanishes at the limit.

Convergence of the layer integrals holds locally uniformly, also at second-coordinate sequences approaching the wall from the fluid. Away from a small source subarc around $\bar b$ the kernels with the chosen arguments converge on the charts by continuation from the common sample and convergence of the wall parametrizations. At the subarc the logarithmic singularity is uniformly integrable since the arclength in a disk of small radius $r$ is at most $C r$, the arguments are bounded on the selected charts, and the densities are uniformly bounded. Splitting into dyadic annuli bounds the contribution from distances below $r$ by $C r(1+|\log r|)$. This also proves the needed continuity with respect to moving chart points. If $b$ is free no edge estimate is needed.

At $w=b$ the limit first total field is not identically zero as a function of $z$. As in [Section 1 of the fixed-wall proof](../scratchpad2/finite-wall-free-characteristic.md), continue in $z$ to an incident growth ray. The field contains an incident exponential growing like $\exp(c|z|)$ while the layer is bounded by $\exp(C\sqrt{|z|})$, also for the integrable fixed wall logarithm. Choose an isolating circle about $z_*$ in the first disk with no zero of that row on the circle. For small enough second patches and all large $n$ the same is true on the entire circle over each patch by the convergence just proved.

Inside this circle the first scalar zero family projects properly with finite fibers over the connected second patch. Take the normalized component carrying the selected joint germ. It projects onto the whole patch, since its projection is nonconstant by finite fibers and is both open and proper. The conjugate row vanishes on that component by continuation. Thus above **every** point of the common interior disk there is a joint zero inside the circle. The same holds for the limiting two rows by compactness, separately at each point of the disk. These limiting zeros cannot all be isolated: isolated points of an analytic set in a second countable domain are countable, whereas the projected disk is uncountable. Hence there is a limiting joint curve in $|z|>B-1$. This contradicts the choice of $B$ and proves the claim.

## 2. An estimate up to the first large logarithm

Let $g_n$ be the exterior Green function with pole at infinity and put $H=g_n(z)$, $J=g_n(\bar w)$ on the covering disk. Both are positive harmonic. By the uniform disk comparisons of the nonparallel proof we have $|H-J|\le C_B$ whenever $\max(|z|,|w|)\le B$. Let $T>3\sup P(0)+1$, with the supremum taken over the chosen compact center set and sequence. On the component $\Omega$ of $\{P<T\}$ containing zero, the claim and continuity ensure $\max(|z|,|w|)<B$ for all sufficiently large $n$. Harnack's inequality puts the closed disk of radius $1/2$ in $\Omega$.

On the whole unit disk use
$$
       V(\tau)=
        \begin{cases}
           \big(|H-J|-C_B P/T\big)_+,&\tau\in\Omega,\\
           0,&\tau\notin\Omega .
        \end{cases}                                               \tag{3}
$$
This function is nonnegative, bounded by $C_B$ and subharmonic. Indeed on the relative frontier of $\Omega$ one has $P=T$ and the interior upper limit of the positive part is zero, so subharmonic pasting applies. No regularity of the level set is required.

Almost every radius has finite coordinate limits. This follows by applying the bounded holomorphic radial limit theorem and boundary uniqueness to the nonvanishing reciprocals $1/(z-a_1)$ and $1/(w-\bar a_1)$. Both limits cannot be free, since the tail would lie on one ordinary lift in a product chart, with a limit there, then converge in the normalization by local properness and finite fibers, and finally converge in the interior of its covering disk. The last step uses an evenly covered neighborhood of the limit. If both coordinates end on walls, the radial limit of (3) vanishes. These are the same endpoint arguments as in Section 2 of the nonparallel proof.

If one limit is on a wall and the other is free, the first assertion of our theorem uses the [finite wall theorem](../scratchpad2/finite-wall-free-characteristic.md) to put that endpoint in the closure of the analytic part. For the second assertion, the [isolation and counting result](isolated-contacts-and-analytic-continuation.md) puts it in the analytic part apart from countably many wall points, by taking all positive integer reciprocal clearances. Only this last step needs two waves. It is applied separately to each $n$, with no uniformity of the number of exceptional points required.

The normalized circle measure of radii ending on these sets in either coordinate is at most $C l_n$. In fact the measure of wall endpoints is dominated by exterior harmonic measure at the physical center. To see this, compose the bounded harmonic extension of any nonnegative continuous boundary function with the corresponding projection, and use the circle mean property followed by Fatou's lemma. The bound for Borel sets follows by regularity. The density of exterior harmonic measure is uniformly bounded for these centers by the tangent disk comparison in Section 1 of the nonparallel proof, so countable exceptional sets have measure zero.

The radial upper limits of $V$ are therefore zero outside a set of normalized circle measure at most $C l_n$. Apply the subharmonic Poisson bound on circles of radius increasing to one. Boundedness permits the upper Fatou inequality and the Poisson kernels are uniformly bounded on the disk of radius $1/2$ for outer radii above $3/4$. It follows from (3) and Harnack's inequality that
$$
         \sup_{|\tau|\le1/2}|H-J|
                       \le C_B\big(C l_n+3 P(0)/T\big).           \tag{4}
$$
First take $n\to\infty$ with $T$ fixed, then $T\to\infty$. The important point is that $B$ was fixed before $T$. The gradients of $H-J$ at the centers tend to zero by the interior harmonic estimate.

## 3. Consequence for the obstacles

Whenever the common physical zero arc is parametrized at the center by $z(t)$ with $w(t)=\overline{z(\bar t)}$ on a fixed complex parameter disk of radius $r>0$, its lift to the covering disk has derivative at most $1/r$ by Schwarz's lemma. The derivative of $H-J$ pulled back along the imaginary parameter direction equals $2\nabla g_n(x)\cdot i z'(0)$ in real plane notation. Consequently, for arcs on a common complex radius with $|z'(0)|$ bounded below, we have
$$
                              \partial_\nu g_n(x)\to0.            \tag{5}
$$
This is exactly the consequence of estimate (4) used in Section 3 of the [nonparallel proof](two-prescribed-waves-and-short-analytic-boundary.md). We recall why it suffices for both assertions, even with just one measured wave.

Let $G_n$ be the unbounded common exterior and $O_n=E_n\setminus\overline G_n$. The uniform decay of the first scattered field bounds $O_n$ in a common disk by considering any outermost competitor point. If $O_n$ is empty, containment of the competitor in the true obstacle and [same-sided contact](../scratchpad/contact-audit.md) give a whole unshared true wall component analytic in the competitor fluid, unless the obstacles agree. Such a component has length bounded below, impossible for $l_n\to0$. Thus for all large $n$ there is a nonempty component with a real Dirichlet eigenfunction given by restriction of the first total field's real part. Truncation at levels away from zero justifies the zero trace in $H^1_0$, so Faber–Krahn gives a fixed positive area bound.

On compact fluid subsets the real parts of the first waves converge to a nontrivial real analytic function $u$. As detailed in Section 3 of that proof, the indicators of $O_n$ have a subsequential limit off $\{u=0\}$, locally constant there, with positive-area one set $O$. At any regular arc separating different limiting values, the implicit zero graphs of the first real parts in a sufficiently small rectangle are frontier arcs of $O_n$. Both sides are connected there, with the two different indicators, and any boundary in $E_n$ is on the competitor wall facing $G_n$. Thus **all prescribed fields** vanish on these graphs. The local complex parametrizations have a common positive radius by interior analytic convergence and the nonzero transverse derivative of $u$. This verifies the hypotheses of (5) and supplies zero normal derivative for the limiting Green function $g_0$ along each such interface, even if the incident directions in part 2 have merged in the limit.

Integration by parts away from the isolated singular zeros of $u$, then removal of small disks about those points, yields $\int_O\nabla g_0\cdot\nabla\varphi=0$ for compactly supported tests in $E_0$. The cutoff error on each disk of radius $r$ is $O(r)$ by bounded gradients there. Testing with $(g_0-\eta)_+$ times a cutoff equal to one around the bounded set $O$ and sending $\eta\downarrow0$ forces $g_0$ constant on an open set. This contradicts its logarithmic pole at infinity. The theorem follows.

**What worked and what remains.** The passage to a limiting zero curve at a fixed large radius is justified even if one coordinate approaches a moving wall. The positive harmonic penalty in (3) makes uncontrolled logarithms harmless for the limiting argument. The proof gives a qualitative smallness threshold, with no explicit value. It still uses small arclength, and for a single wave it uses the closure of the analytic part. It does not settle the case of unrestricted analytic walls.
