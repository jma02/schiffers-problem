# Opposite waves when one projection stays compact

Let $G$ be the exterior of $m\ge2$ pairwise disjoint closed disks in the plane. Suppose $f$ is rational, regular and one-to-one on the closed exterior with $f(z)=az+O(1)$, $a\ne0$, at infinity. The bounded sound-soft solid $D$ has exterior $f(G)$. Use the double $Z$, the reflected tiles and the two physical maps $f,f^\#$ of [the shared projection proof](several-poles-over-the-same-point.md). Assume all finite poles in both planes lie in open tiles and project away from the two ordinary infinities. Arbitrary finite orders and coincidences between their projections are allowed. Delete the ordinary infinities and all the auxiliary points (finite pole projections) to obtain $Z^o$.

Suppose a distinct bounded sound-soft $C^2$ competitor with connected exterior gives the same far fields at fixed $k>0$ for two opposite incident waves. Rotate the physical coordinates so the directions are $1,-1$ and write $A=ik/2$. On the parameter disk of an off-wall common zero arc reached in the original exterior or a first reflected tile, let $P,Q$ be the projections to $Z^o$, with their specified lifts, as in Section 1 of the shared projection proof. Include both physical conjugates in the common identities. Either projection can be taken first. Let $M$ be a fixed sufficiently large multiple of one plus the two smoothed cylindrical distances from the field anchors to the lifts. The metric is cylindrical at every deleted point.

In a reflected ordinary end of the first projection use the large physical coordinate $T$ and its **nonempty** reduced list from infinity toward the actual argument. Write
$$
 X_0=T,\qquad X_i=u_i+v_i/T+w_i/T^2+\cdots\quad(1\le i\le l),
 \qquad v=v_1 .
$$
Fix a physical anchor $b_0$ and define
$$
       B=3w_1-\sum_{i=1}^l v_i(u_{i+1}-u_{i-1}),\qquad
                              u_0=0,\quad u_{l+1}=b_0 .                  \tag{1}
$$
Here $u_0=0$ is only a convention for the sum. All finite coordinates over an ordinary end are uniformly bounded on fixed reciprocal disks. Their positive order coefficients up to each fixed order are $O(\rho^i)$ for a fixed $\rho<1$, by contraction and separation from the limit set as in (6) of [the rational image theorem](rational-images-of-several-disks.md). No finite pole projects to these charts. Thus replacing $b_0$ by any other bounded final argument at infinity changes (1) by $O(\rho^l)$.

**Theorem.** Fix $\eta>0$. There is $l_\eta$ such that for lists satisfying
$$
           v\ne0\qquad\text{or}\qquad
                 (v=0,\ l\ge l_\eta,\ |B|\ge\eta)                        \tag{2}
$$
and any fixed compact region $K\subset Z^o$ one has
$$
          Q\in K\qquad\Longrightarrow\qquad
                  \log|AT|\le C_{\eta,K}\log(2+M).                        \tag{3}
$$
The bound is uniform over the two lifts. In particular it does not deteriorate as $T$ approaches the real axis.

The last point is the difficulty. When $T$ is nearly real neither of the two plane exponentials need be large. We center a new averaging domain at the very point in question. Its two ordinary cutoffs have **different** logarithmic sizes.

## 1. Ordinary coordinates of different sizes

For two nonempty ordinary lists on fixed determinations consider a sector graph of common zeros
$$
                            S=T+C_*+o(1)                                  \tag{4}
$$
at infinity. Here $S$ is the second unfolded ordinary coordinate. Under (2) we claim
$$
                                |C_*|\le C_\eta .                          \tag{5}
$$
Indeed the [opposite-wave comparison, Section 1](opposite-waves-at-two-reflected-ends.md) applies to the two lists. The estimates on fixed ordinary rays used there are unchanged with additional punctures, since all nonroot vertices over either ordinary point are finite. The comparison uses the nonzero difference of one outgoing field and the physical conjugate of the other to continue the common identity through a half-turn. It gives equality $v=v'$ of first coefficients. When $v\ne0$, (3) there bounds the shift since the nonzero first coefficients range over a finite set and the second coefficients of the log traces are bounded. The latter follows directly from (1) with the actual bounded opposite value and the summable derivative estimates, also after the fixed first-step translations there.

When $v=0$ use (2)–(6) of [the area calculation](the-area-identity-at-critical-centers.md). Only the vanishing of the two selected first coefficients is used in that calculation. Denote by $\widetilde B$ the sum (1) using the actual opposite limiting value. The two even logarithms start with $2\widetilde B/T^3+J/T^4$ and $2\widetilde B'/S^3+J'/S^4$. The fourth coefficients there are uniformly bounded by the same geometric sums. Thus $\widetilde B=\widetilde B'$ and $J-J'+6\widetilde B C_*=0$. Choose $l_\eta$ so $|\widetilde B-B|\le\eta/2$ for every possible opposite ordinary endpoint. This proves (5).

Here is the quantitative separation we will use. For some sufficiently small fixed $\epsilon>0$, suppose along a sequence $H\to\infty$ that $\log(2+M)=o(H)$ and
$$
 \begin{split}
   (1-\epsilon)H-O(1)&\le\log|AT|\le(1+\epsilon)H+O(1),\\
            \log|AS|&=(1-2\epsilon)H+O(1),\qquad
                   |\Re(AS)|\ge\delta |AS|                               \tag{6}
 \end{split}
$$
for fixed $\delta>0$. With (2) and a nonempty ordinary list at $S$ this is impossible.

To verify the uniformity, the signed rate and leading trace estimates of [the path proof, Section 2](one-wave-pairing-of-all-ends.md) and [the double comparison, Section 1](comparing-the-two-projections-on-the-double.md) have thresholds polynomial in $M$ and the inverse angular margin. The compact accesses here avoid all the punctures. Their intermediate coordinates are uniformly bounded on compact charts by rationality and contraction, so the same estimates hold. Choose margin $e^{-4\epsilon H}$, which is smaller than $\delta |S|/|T|$ eventually. Take $\epsilon$ so small that every required polynomial in $M e^{4\epsilon H}$, including the error numerators below, is $o(e^{(1-2\epsilon)H})$. There are only fixed exponents in these estimates. Then $|\Re(A(T-S))|\le C$, and with $\alpha=A$ or $-A$ chosen for growth both real rates are at least $\delta|AS|/2$. The divided common equation has the two leading terms
$$
                     (-1)^l e^{\alpha u_1}
                 +(-1)^{l'} e^{\alpha(S-T+u'_1)}
$$
up to $o(1)$. Taking a logarithm with its selected period gives $S=T+C_*+o(1)$ with the two displayed leading terms canceling exactly at displacement $C_*$.

This shift belongs to an actual graph (4) on these now fixed histories. Move $T$ from the selected point forward in a small cone about the direction of maximal signed growth. The real rates of $T,T+C_*$ are bounded below by a fixed multiple of $\delta|AS_{\rm initial}|$ plus a fixed multiple of the distance moved. Their moduli are bounded by $O(|T_{\rm initial}|)$ plus the distance moved. The same small angular margin therefore suffices on a fixed small tube about the graph, decreasing it by a constant factor if needed. There are only bounded extra turns, and the polynomial error divided by the smaller size stays small and tends to zero at infinity. One can keep the initial compact accesses and change just the terminal rays and cutoff angles. Rouché on transverse circles of fixed small radius about $C_*$ gives a unique simple zero in each fiber. This graph contains the joint germ and all identities continue on it. Thus (5) applies. But (6) requires $|C_*|\to\infty$.

## 2. An average centered at a possible violation

If (3) fails, choose centers $x_0$ on the parameter disk with $H=\log|AT(x_0)|\to\infty$, $Q(x_0)\in K$ and $\log(2+M(x_0))=o(H)$. Use the $\epsilon$ of (6). Take the component through $x_0$ with the following cuts.

* Keep $P$ in its one ordinary chart, on the selected lift, with $(1-\epsilon)H<\log|AT|<(1+\epsilon)H$. Its reduced list stays fixed.
* At both ordinary punctures of $Q$ cut at $\log|AS|=(1-2\epsilon)H$. At every auxiliary puncture of $Q$ cut the log height at $3H$ using a fixed reciprocal local chart.
* After a disk automorphism centering $x_0$, impose an artificial circle sufficiently near radius one.

Bounded perturbations to regular levels are harmless. Write brackets for integration against harmonic measure at $x_0$. We record the needed uniform estimates.

First, each hyperbolic distance measured from its **current** central lift has mean $O(1+H)$. Indeed the fixed Poisson solution for hyperbolic Laplacian one is $O(1+H)$ under these cuts and controls the mean of the disk radial function centered at that lift. Likewise the cylindrical length mean satisfies
$$
                 \langle M\rangle\le C(1+M(x_0)+(1+H)^3).
$$
For example integrate $|\Delta L|\le C(1+H)^2\lambda^2$ for each smoothed distance $L$ as in Section 3 of the path proof, using the pulled back hyperbolic density $\lambda$ and the Poisson solution. These bounds apply on the relatively compact cut domains. At fixed $H,x_0$ take the artificial circle close enough for its boundary mass to be $o(1)$ by Section 4 there. In detail the sum of the two recentered radial functions tends to infinity on almost every radius by normalization of the joint curve and the radial limits of bounded holomorphic maps. Simultaneous interior limits would give an interior lift of the approaching radius by the proper finite normalization over compact sets and an evenly covered final neighborhood. The circle measure is dominated by normalized angular measure. Thus its mass can be made arbitrarily small by the mean bound. We may discard $M>H^2(1+M(x_0)+(1+H)^3)$ at cost $o(1)$, leaving $\log(2+M)=o(H)$ uniformly.

Second, on $Q$ the means of all puncture heights differ by $O_K(1)$. As usual take a harmonic difference of logarithmic singularities on $Z^o$ via the compact Poisson equation. Its value at $Q(x_0)$ is bounded. Empty ordinary lists on a $Q$ cut have mass $o(1)$ even though the central lift can vary. For detail use the integer-cover harmonic function $I$ in [the short-list argument, Section 2](one-wave-three-or-more-disks.md). Its gradient is bounded in the punctured hyperbolic metric. Thus
$$
                     \langle (I-I(x_0))^2\rangle\le C(1+H)
$$
by the same Poisson solution. If $h_e$ is the smoothly cutoff ordinary height restricted to the original tile, that proof constructs a convex function $\psi$ with bounded derivative such that $C\psi(I)-h_e$ is subharmonic. The mean gives
$$
          \langle h_e\rangle\le h_e(x_0)+C'\langle|I-I(x_0)|\rangle
                        \le O_K(1)+O(\sqrt H).
$$
This proves the assertion without bounding the central tile index.

Third, the portion of the two $P$ cuts where $|\Re(AT)|<\delta|AT|$ has mass at most $C\delta+o_\delta(1)$ for each small fixed $\delta>0$. Take a smooth periodic function of the angle, between zero and one, equal to one on these arcs and supported on arcs of total length $O(\delta)$. Prescribe it on both circles of the annulus in $AT$. The harmonic extension is nonnegative throughout. Its value at the central log radius is $O(\delta)+o_\delta(1)$, since the Fourier modes of order $n\ne0$ decay there by $O(e^{-|n|(\epsilon H-O(1))})$. Pull back and take the mean. The analogous bound holds on the two ordinary $Q$ cuts. In each chart use the Poisson extension of the angular data to $|AS|<e^{(1-2\epsilon)H}$ and extend it by its constant Fourier coefficient outside the chart, cutting off the difference in a fixed transition annulus. The result is nonnegative, with compact Laplacian error $O_\delta(e^{-(1-2\epsilon)H})$ in the hyperbolic metric, because the nonconstant terms and two derivatives are this small in the transition chart. Its initial value is $O(\delta)+o_\delta(1)$ since $Q(x_0)\in K$. The integrated error is $o_\delta(1)$ by the hyperbolic mean bound.

## 3. Contradiction between the height means

Ordinary $Q$ cuts outside the discarded sets and angular arcs are impossible by (6). On regular $P$ cuts the larger signed rate at $P$ is at least $\delta|AT|$. If $Q$ is compact or ordinary then its ordinary size is at most $e^{(1-2\epsilon)H+O(1)}$. The fixed-margin dominance in the path proof excludes this, including empty lists since $P$ is reflected. If $Q$ is auxiliary with log height $j$, the general finite-order estimate of [the deep pole proof, Section 3](deep-poles-at-many-projected-points.md) gives
$$
                    \log|AT|\le C_1 j+C_2\log(2+M)+C_\delta .             \tag{7}
$$
Only the growing sign at $P$ is needed in that estimate. To recall the coarse bound, at radius $e^j$ all arguments in the auxiliary terminal walk and their radial derivatives are bounded by $C e^{Cj}$ for the finite set of pole orders. On the entire remainder of that ray the length in physical coordinates of each step is at most $C e^{Cj}$. The compact prefixes and the triangular integral equations therefore cost at most a polynomial in $2+M$ and $e^j$ in positive logarithm, by the weighted path estimate. If $|T|$ exceeds a sufficiently large such polynomial, the last ordinary integral on the growing ray has relative error $O(e^{Cj}|T|^{-2}\exp(Ce^{Cj}|T|^{-2}))$ on its final half, and all earlier terms have strictly smaller exponential rate. This is the bounded first coordinate comparison in (4) of [the nonparallel theorem](two-nonparallel-waves-without-a-derivative-test.md). It proves (7) even if the last auxiliary argument is large.

Consequently outside mass $C\delta+o_\delta(1)$ every boundary point has $Q$ in an auxiliary end at height at least $cH$, with $c>0$ independent of the fixed margin. This includes a cut triggered by that auxiliary end itself. If there are no auxiliary punctures this already gives a contradiction. Otherwise the sum of the auxiliary height means is at least $cH(1-C\delta-o_\delta(1))$, while each ordinary height mean of $Q$ is at most $(H+O(1))(C\delta+o_\delta(1))$. They must agree up to $O_K(1)$ per puncture. Choose $\delta$ sufficiently small and let $H\to\infty$. This contradiction proves (3).

## 4. Consequence for a fixed pair of lifts

Fix the reflected ordinary and an auxiliary lift of the two projections. Write $U,V$ for their positive harmonic half-plane heights on the original parameter disk, normalized to agree up to bounded errors with $h=\log|AT|,j$ respectively in deep charts. Under (2), either their representing measures have a nonzero common singular part or
$$
                 h\le C_\eta\log(2+M)
          \qquad\text{wherever both }U,V>a                               \tag{8}
$$
for a fixed sufficiently large $a$, uniformly in the lifts.

Take the component of $U,V>a$ containing an arbitrary point $x$ under consideration. It is simply connected by the minimum principle. In its conformal disk centered at $x$ write $z=\log(AT)$ and $w$ for the log of the large auxiliary parameter, with real parts $h,j$. As in Section 1 of the nonparallel theorem, $M$ is bounded on this disk by a fixed multiple of $2+M(x)+|z-z(x)|+|w-w(x)|$ by cylindrical paths. There is a positive harmonic majorant $L$ for a sufficiently large multiple of $\log(2+M)$, with absolutely continuous boundary measure and $L(x)\le C_\eta\log(2+M(x))$. Indeed take the logarithm of the sum of squares of the three displayed terms, with a fixed increase in the constant. This is subharmonic and its means have the required bound by the half-power estimates for the two right half-plane maps. Its circular $L^2$ means are bounded for fixed $x$ by the same estimates. Use the harmonic extensions from increasing circles. The subharmonic function being majorized is continuous up to any interior boundary point of the component in the original disk.

We claim $h\le C_1 V+L$ after enlarging constants. If this fails, take a component where $h-C_1 V-L>0$, simply connected by harmonicity. It cannot end at the interior boundary of the simultaneous charts, since either $U=a$ or $V=a$ there. At the latter the second projection is in a fixed compact set, and (3) applies. Choose strict slack in the majorant. Inside this smaller component (7) implies $|\Re(AT)|<|AT|/2$, since otherwise one sign grows with fixed margin. Thus the imaginary part of $z$ stays in a bounded interval on the component. On a conformal disk there, $h$ has bounded circular second moments by the conjugate harmonic identity applied to $(z-z(0))^2$. Also $0<V\le h/C_1$.

Almost every radius of this last disk gives finite limits of both lifted log coordinates, by the half-power estimates. The two lifts thus converge to interior points of their covering disks. The normalization and lifting argument in Section 2 gives a limit on the component boundary inside the original parameter disk. There the positive harmonic difference tends to zero, by the strict slack above and continuity in the simultaneous chart. It has bounded circular second moments by domination by $h$. Its mean must therefore be zero, a contradiction. This proves the claim.

Return to the first conformal disk. The same radial argument and (3) bound the absolutely continuous part of $U-a$ by the boundary density of $L$ after an adjustment of constants. Its singular part is dominated by $C_1$ times that of $V-a$ by the claim. If that part is zero, evaluation at $x$ proves (8). Otherwise its Poisson integral, extended by zero off the component, is a nonzero subharmonic function on the original parameter disk dominated by both $U$ and $C_1V$. It goes to zero at the interior component boundary by the two dominations before extension. Its least harmonic majorant has nonzero singular part, since a positive harmonic function with absolutely continuous measure remains absolutely continuous under conformal restriction, by truncating its density. This supplies the asserted common singular part.

**What worked.** Centering at a proposed violation allows the ordinary cutoff on the second projection to be slightly smaller than the entire first annulus. An attempt to match the growing rates there would force an unbounded shift on an actual sector graph. The compact estimate then supplies the missing boundary control in the two-lift argument. [Checks](check_opposite_compact_projection.py) address the exponents, annulus means and shift identities.

**Limits.** This is an estimate for a hypothetical common curve. It neither eliminates a common singular part nor controls the lists where both coefficients in (2) are too small. No probabilistic choice of incidence is involved.
