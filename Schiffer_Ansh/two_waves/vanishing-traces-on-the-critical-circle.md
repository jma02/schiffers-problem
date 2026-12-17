# Every bounded-energy test must vanish on the critical circle

Scale coordinates by the wavenumber, so $k=1$. Let $a<b$ be the [planar annular crossing of orders 1 and 20](two-prescribed-annulus.md). Set $p=b^2/a=34.47097\ldots$ and $S_p=\{|x|=p\}$. Compare the sound-soft configurations
$$
                       K_n\cup C_n,\qquad W_n\cup C_n .
$$
Use closed solids with $C^2$ boundaries and connected exteriors. The central radial graphs converge in $C^2$ to radii $a,b$, respectively. The common material is arbitrary in $b+\delta\le |x|\le R$ with fixed $\delta>0$ and $R>p$. There is no count, shape or spacing hypothesis. Take $L>R$. Suppose the full complex far fields agree between the configurations at two distinct prescribed directions $d_{1,n},d_{2,n}$ for every $n$.

**Theorem 1.** Suppose the directions have limits. If the limits are opposite, assume that at least one of the two measured far fields has supremum norm bounded below by a positive constant. Then
$$
 \sup\{\|f\|_{L^2(S_p)}:\ f\in H^1(B_L),\ f=0\ {\rm a.e.\ on}\ C_n,
                              \ \|f\|_{H^1(B_L)}\le1\}\ \longrightarrow0 .   \tag{1}
$$
The functions in (1) need not solve an equation. No boundary condition is imposed on the central obstacles or on the enclosing circle. In particular **every open disk meeting the critical circle** must fail the bounded cutoff energy condition of the [one-passage theorem](one-passage-through-the-surrounding-material.md), even on subsequences. This local obstruction has no upper bound on $R$ other than being fixed. It is enough to take a disk on one short arc, with no passage to infinity.

Let $h_n$ equal one on $\partial B_L$, zero on $C_n$ and be harmonic in between. It is computed using only the common material. Under the hypotheses of Theorem 1,
$$
                      \sup_{\overline B_p}h_n\longrightarrow0 .     \tag{2}
$$

**Theorem 2.** If $R\le p+\pi$, then (2) holds for **all** sequences of distinct prescribed directions, including exactly opposite directions with both patterns tending to zero. Thus a single positive lower bound for $h_n(0)$ rules out matches in this band. In the original coordinates the band from the critical circle to the enclosing circle has width at most $\pi/k$.

## 1. A local consequence of the circle argument

For the proof of (1) let $H_n$ solve
$$
      -\Delta H_n=1\quad\text{in }B_L\setminus C_n,\qquad
                  H_n=0\quad\text{on } C_n\cup\partial B_L .
$$
Use zero extensions. The maximum principle gives $0\le H_n\le L^2/4$ by comparison with the torsion function of the disk. Testing with $H_n$ bounds its $H^1$ norm uniformly. Pass to a weak $H^1$ and strong $L^2$ limit $H$.

We use the following observation at almost every $z\in S_p$ with positive trace $H(z)$. Suppose real solutions $v_n$ on the smaller configurations have the uniform large-component count of [Section 1 of the disk doubling proof](doubling-through-perforated-disks.md) on a fixed enclosing disk. They may be divided by arbitrary positive factors. Suppose they are uniformly bounded on compact subsets of the open radial segment from a point of the gap to $z$, with bounds also on fixed small neighborhoods of those compact subsets. Then they are uniformly bounded on **a fixed disk about $z$**.

Here are the details. Choose $z$ where the disk averages of $H$ tend to its positive trace value. This is possible almost everywhere on the circle. For instance, in normal coordinates the average difference from the trace at equal angle in a box of size $r$ is bounded by a constant times the $L^2$ norm of the radial derivative in the box by the fundamental theorem on radial lines and Cauchy–Schwarz. That norm tends to zero. Apply one-dimensional differentiation to the trace. Thus every sufficiently small annulus $s<|x-z|<2s$ has average $H$ bounded below by a fixed positive number. On any finite list of such disjoint dyadic annuli the same is true of $H_n$ for all large $n$. The uniform upper bound gives a fixed positive logarithmic length of radii on each annulus where $\max H_n$ on the circle is at least a fixed $2\tau>0$. The radii where the oscillation exceeds $\tau$ have bounded total logarithmic length by the angular energy argument of [Section 4 of the doubling proof](doubling-through-perforated-disks.md). Use a sufficiently long **fixed** list. We get circles about $z$ in a fixed positive radius interval, with $H_n\ge\tau$ on the whole circle, of uniformly positive total radius measure.

Take the upper radius small enough that the central solids are absent in the relevant patch and the small-disk comparison in Section 3 of the doubling proof applies. We can select any fixed finite number of these circles with pairwise radius separation bounded below, by successively removing intervals of sufficiently small fixed length about the selected radii. Their radial starts on the segment in the hypothesis have a common neighborhood with a uniform field bound. Use Sections 2–3 of that proof. In place of the harmonic function there use $H_n/\max(1,L^2/4)$ and reduce the positive threshold accordingly. The only change is that the lower bound on the Laplacian of the truncated difference in (2) of that proof becomes $-10-1$ or better, which gives the same argument on small balls. Hence at least one circle has bounded maximum, and the comparison principle gives the desired local bound. The same reasoning works for finitely many sequences, shrinking the resulting disk to the smallest one.

## 2. Application to the three measured combinations

Take any subsequence and extract further for convergence of the material in Hausdorff distance and convergence in the far exterior, as in the [three-field proof](three-real-fields-near-the-crossing.md). We recall the precise assertions used.

* Under the hypotheses of Theorem 1 every ray except at most countably many has first contact with the limiting common material at radius $p$. This is the theorem of that proof, including its use of divided differences for coalescing directions.
* Choose three real measured combinations independent in the far exterior limit. For distinct nonopposite limits this follows from the four distinct signed incident frequencies. For coalescing directions take the first wave and the angular divided difference, whose new incident term is $i(d^\perp\cdot x)e^{id\cdot x}$ in the limit. Exterior bounds and convergence for the divided difference are given by [Section 1 of the inner arc proof](continuation-across-one-inner-arc.md). For opposite limits a real relation $\Re(\alpha U_1+\beta U_2)=0$ in the limit requires $\beta=-\bar\alpha$ by the incident terms. It also kills the corresponding outgoing sum by radiation. Two independent relations would exhaust this real plane of coefficients and force both limiting scattered fields to vanish.
* Orthonormalize the three real fields on the gap $\operatorname{int}W_n\setminus K_n$. For each of the resulting rows the large-component count is uniform and the fields converge on compact clear accesses from the gap to independent combinations of the four circular modes. Indeed, for the count and doubling divide each row by its coefficient length in the three chosen combinations. Each subsequential unit coefficient limit gives a nonzero smooth limit in the far exterior. This gives the count and fluid disk estimates irrespective of the original coefficient lengths. Gap compactness and continuation give the stated convergence as in Section 1 of the three-field proof.

If the trace of $H$ were positive on a set of positive length, choose a point $z$ there where Section 1 applies, with first hit $p$, also excluding the finite angle exceptions of [Section 2 of the three-row transition proof](three-rows-at-the-transition.md). The three normalized rows are bounded in a fixed disk about $z$ by Section 1. This is precisely the local contradiction of Sections 2–3 of that proof. To recall the test, after a fixed basis change the three limiting rows are a projection of the four circular modes. At the selected angle the projected value at the first contact and the two projected derivative columns at the inner and outer zeros are linearly independent over $\mathbb C$. Stopping at the first fixed small change of gradient, the local comparison forces the value into the span of the two columns. The proof uses only the three local bounds and convergence along the clear access, as specified there also for opposite limits. This contradiction proves that every subsequential $H$ has zero trace on $S_p$.

## 3. From one Poisson solution to all test functions

By compactness of the interior trace into $L^2(S_p)$ we have $\|H_n\|_{L^2(S_p)}\to0$. Suppose (1) fails. Pass to real functions $f_n$ of bounded $H^1$ norm with nonzero limiting trace, by taking a subsequence and using the same compactness. Multiply by a fixed smooth cutoff supported inside $B_L$ equal to one near $S_p$, and truncate to $[-1,1]$. These operations preserve boundedness of the norms and a nonzero limiting trace. Denote the resulting functions by $g_n$.

For $0<\epsilon<1$ minimize
$$
              \|z-g_n\|_2^2+\epsilon\|\nabla z\|_2^2
$$
over $H^1_0(B_L\setminus C_n)$ with zero extensions. The input $g_n$ belongs to this space by the trace theorem for each configuration. The minimizer $z_n$ satisfies $z_n-\epsilon\Delta z_n=g_n$, so comparison gives $|z_n|\le H_n/\epsilon$. Testing the minimum against $g_n$ yields
$$
               \|z_n-g_n\|_2\le C\sqrt\epsilon,\qquad
                          \|\nabla z_n\|_2\le C .
$$
For each fixed $\epsilon$ the trace of $z_n$ tends to zero. The trace inequality on a fixed collar gives $\|z_n-g_n\|_{L^2(S_p)}^2\le C\|z_n-g_n\|_2\|z_n-g_n\|_{H^1}$, by normal integration with a cutoff. Letting $\epsilon\downarrow0$ contradicts the nonzero trace limit. This proves (1).

A bounded-energy cutoff $\chi_n$ on a patch, equal to one on material there and tending to zero in $L^2$, would violate (1) by testing with $\zeta(1-\chi_n)$ for a smooth cutoff $\zeta$ supported in that patch with nonzero trace. The harmonic functions $h_n$ have bounded energy by radial comparison. Their trace therefore tends to zero. In $B_p$ they are nonnegative subharmonic by zero extension and are bounded above by the harmonic extensions of those traces. Thus they tend to zero on each compact part of $B_p$. Convergence is uniform up to $S_p$ as well. Indeed a subsequential weak $H^1$ limit vanishes in $B_p$ and has mean tending to zero on disks shrinking about any point of $S_p$. For the latter assertion apply the scaled Poincaré inequality and use that the limit is zero on a fixed fraction of each disk and its gradient energy there tends to zero. At moving centers tending to that point apply the submean bound for $h_n$ on a fixed small disk, pass to the limit by strong $L^2$, and then decrease the radius. This proves (2) under Theorem 1.

## 4. Arbitrary directions in the band of width $\pi$

We prove Theorem 2 without a lower bound for either far field. Suppose (2) fails on a subsequence. By the submean and compactness argument at the end of Section 3, a further subsequential limit of $h_n$ is nonzero inside $B_p$. By [the early contact lemma](high-angular-orders-and-arbitrary-surrounding-material.md), Lemma 2, every ray except countably many is clear of the Hausdorff limit of the common material up to radius $p$ (excluding $p$). This assertion holds for all the incident pairs in Theorem 2. On compact initial segments of these rays the $h_n$ converge locally smoothly to a nonnegative harmonic function, and all these segments are in the same limiting open component as the origin. Their union has full area in $B_p$. The strong maximum principle therefore gives $h_n(0)\ge c>0$ along the subsequence.

Write $\widetilde h_n$ for the harmonic function with the additional zero condition on $K_n$. Fix $a<a'<s<b$, so $K_n\subset B_{a'}$ eventually. On $|x|=s$ let $m_n=\max h_n$ and take a maximizing point $x_n$. Then $m_n\ge h_n(0)$. The difference $h_n-\widetilde h_n$ is nonnegative and at most $m_n$ by comparison since $h_n$ is harmonic in $B_s$. Outside $B_{a'}$ it is at most $m_n\log(L/|x|)/\log(L/a')$, by comparison also on the common material. Consequently
$$
          \widetilde h_n(x_n)\ge c\left(1-\frac{\log(L/s)}{\log(L/a')}\right)
                                     =:\eta>0.                     \tag{3}
$$
From $x_n$ a path with $\widetilde h_n>\eta/2$ reaches beyond radius $R$ by the maximum principle.

Let $U_n$ be the first physical total field for $K_n\cup C_n$. The [doubling theorem](doubling-through-perforated-disks.md) applies to both entries and every unit real combination of $\Re U_n,\Im U_n$, uniformly in the first direction by rotation. In particular:

* On the gap, the $L^2$ norm of each such combination is bounded above and below by positive constants independent of $n$. Indeed use the fixed-scale bounds at $x_n$ on a disk well inside the gap, taking a smaller fixed radius by doubling. The lower supremum bound implies a lower $L^2$ bound by interior estimates. For the upper bound on the gap norm, otherwise divide by a diverging gap norm. Gap compactness would give a nonzero unit eigenfunction on the limiting annulus vanishing on an interior disk, impossible. Pass to a limit of the $x_n$ for this argument.
* On fixed-radius disks centered along the high-value path in $\overline B_R$, $|U_n|$ is uniformly bounded, with the same radius for all centers. We may take a subpath joining $S_p$ to $S_R$ in the closed band.

The $L^2$ norms of $U_n$ on a fixed larger disk $B_{L'}$, $L'>L+2$, must tend to infinity. Otherwise the two quadratures, with the gap lower bound, give a two-dimensional space of locally bounded gap-normalized rows, contrary to [Theorem 2 of the two-bounded-fields proof](two-bounded-fields-exclude-the-critical-circle.md). Bounds farther out follow from the uniform exterior estimate. This step uses both matched patterns even though the quadratures come from the first one.

Take an unbounded quadrature on a subsequence and divide it by its norm on $B_{L'}$, giving a real field $v_n$ of norm one there. By the usual cutoff energy estimate on the zero extensions it has bounded $H^1$ norm there: use a cutoff equal to one on that disk, supported slightly farther out where the normalized fields tend smoothly to zero. Pass to a strong $L^2$ and weak $H^1$ limit $v$. It vanishes in $|x|>R$ by the exterior estimate and in $|x|<p$ by the gap bound, zero extension and continuation along the clear initial segments given by the early contact lemma. It has norm one. Testing by the field times the squared cutoff and using weak lower semicontinuity gives
$$
                            \int|\nabla v|^2\le\int |v|^2 .         \tag{4}
$$
Take a Hausdorff limit of the compact subpaths in the closed band. It meets every circle of intermediate radius, and $v$ is zero in a fixed neighborhood of that set by the second bound above.

For completeness put $w(r,\theta)=\sqrt r\, v(r,\theta)$. Then
$$
  \int |\nabla v|^2=\int_p^R\int_0^{2\pi}
              \left(|w_r|^2+\frac{|w_\theta|^2-|w|^2/4}{r^2}\right)
                  d\theta\,dr,\qquad
   \int |v|^2=\int_p^R\int_0^{2\pi}|w|^2\,d\theta\,dr .
$$
The traces vanish at both ends by the support of the $H^1$ limit. For almost every $r$ the angular slice vanishes on a nonempty open interval. Cutting there gives $\int |w_\theta|^2\ge\frac14\int |w|^2$, strictly for each nonzero slice since the remaining length is less than $2\pi$. The radial Dirichlet inequality therefore gives
$$
                        \int|\nabla v|^2>
                           \frac{\pi^2}{(R-p)^2}\int|v|^2 ,
$$
contradicting (4) even when $R=p+\pi$. This proves Theorem 2. $\square$

**What worked.** Positive trace of the Poisson solution supplies enough circles to bound the measured fields near a single contact. For the band argument, lower and upper field bounds along a path now come from one harmonic value. A prescribed open passage with controlled material is unnecessary.

**Limits.** In the case of opposite limiting directions and two vanishing far fields, Theorem 2 concludes (2) in the indicated band. It does not give (1) in that case. Even (1) allows very dense material converging to an impermeable circle. The central walls and fixed clearance assumptions still matter. [Checks](check_critical_traces.py) concern the approximation, the harmonic comparison and the energy constants.
