# A square summability test for one prescribed wave

Let $G$ be the exterior of $m\ge3$ disjoint closed disks, including infinity, and $\Lambda$ the limit set of their reflections. A tile of depth $l$ is a copy of the exterior reached by $l$ substitutions without adjacent cancellation. Let $f$ be regular and injective on the closed original exterior, single valued and holomorphic on $\mathbb C\setminus\Lambda$, with $f(z)=az+O(1)$, $a\ne0$, at infinity. Let $D$ be the bounded solid with exterior $f(G)$, omitting infinity.

**Theorem.** There exist $h_0,\tau>0$ depending only on the circles with the following property. Let $A(l)\ge0$ be nondecreasing with
$$
                    \sum_{l\ge1}\frac{A(l)^2}{l^2}<\infty .               \tag{1}
$$
One may choose a compact $E\subset\Lambda$ meeting at most $C e^{h_0 n}$ nested disks at every depth $n$. Suppose on each closed tile of depth $l\ge1$,
$$
              |f(z)|\le C \exp(A(l))\big(1+\operatorname{dist}(z,E)^{-\tau}\big).
                                                                            \tag{2}
$$
For $E=\varnothing$ omit the distance term. Then for **every** $k>0$ and **each** $d\in S^1$, equality of the complex sound-soft far fields at $(d,k)$ with any bounded $C^2$ competitor with connected exterior implies equality of the solids.

For example the depth term may be
$$
              A(l)=C\,\frac{\sqrt l}{(\log(2+l))^{1/2+\epsilon}},
                      \qquad \epsilon>0,
$$
increasing finitely many early values or taking the running maximum as needed. This bound eventually exceeds every fixed $C' l^\beta$, $\beta<1/2$. The earlier [growth theorem](a-larger-growth-class-on-the-reflected-tiles.md) already allows all such smaller powers without continuity. For the extra distance term we remove the Hölder assumption from [the sparse set theorem](one-wave-with-unbounded-reflected-values.md). There is no regularity requirement at points of $\Lambda$ beyond the size control off it.

The proof uses [the polynomial growth argument](a-single-wave-with-polynomial-growth-on-reflected-tiles.md) once its bounded second moment and exponentially accurate good parts are established. The new estimate uses the distribution of the path lengths in the exceptional contributions, where bounding them all by their maximum would lose part of (1).

## 1. Choosing the two integer cutoffs

Use successive Dirichlet means at log heights $H=2^j$, starting with any sufficiently large $j_0$, as in Section 3 of the growth theorem. Fixed small level adjustments to avoid critical cuts are understood, and the nominal dyadic heights are used in the estimates. Use the notation $D_*,L$ for the sums of the hyperbolic and cylindrical distances plus constants, respectively, denoted by $D,L$ in that theorem. The exponential moment and path estimates (2)–(3) there give
$$
 \int\big(e^{cD_*/H}+e^{c L/H^3}\big)\,d\mu_H\le C,\qquad
     \#\text{ crossings}\le C D_*,\qquad
                    \text{compact lengths}\le C D_* L .                  \tag{3}
$$
The means include previously stopped mass. The access uses the geodesic modified by cutoff turns. The bounds use only the geometry of the punctured double and hold with additional stops since the positive superharmonic majorants at height $H$ apply throughout preceding domains.

Take a fixed large $C_0$ so that $A_0(t)=1+A(\lceil C_0(1+t)\rceil)$ accounts for every depth in any reduced subwalk of such an access, including adjacent tiles for the chart estimates. We have
$$
             \sum_{i\ge0}2^{-i} A_0(2^{i+1})^2<\infty
$$
by (1) and monotonicity, grouping into dyadic intervals. In particular $A_0(t)=o(\sqrt t)$. For any fixed $b>0$ put
$$
              F(H)=\sup_{t\ge0}\big(b A_0(t)-c t/H\big)_+ .
$$
It is finite, nondecreasing, and
$$
                     \sum_{H=2^j,\ j\ge0}\frac{F(H)}H<\infty .             \tag{4}
$$
Indeed for $2^i\le t<2^{i+1}$ the contribution is bounded by $b A_0(2^{i+1})$ and is positive only if $H>c2^i/(b A_0(2^{i+1}))$. Summing the reciprocals of those dyadic $H$ gives at most $2b A_0(2^{i+1})/(c2^i)$. Sum over $i$, adding the bounded cost of $t<1$. In particular,
$$
                    \int e^{b A_0(D_*)}\,d\mu_H\le C e^{F(H)} .            \tag{5}
$$

Fix a small exponent $h_0$ so $e^{h_0}q<1$ for the geometric constant $q<1$ in the forbidden string estimate (3) of the sparse set theorem. Put $\lambda=-\log(e^{h_0}q)>0$. Take $b$ large enough for the fixed polynomial powers in Section 2 below. Use integers
$$
           n(H)=\left\lceil K_0(\sqrt H+F(H))\right\rceil,\qquad
                         d(H)=n(2H),                                     \tag{6}
$$
where $K_0$ is sufficiently large. By (4), both are $o(H)$ and their ratios to $H$ are summable over the successive heights. Their roles are as follows.

* When $E$ is nonempty, use the seam stops of Section 1 of the sparse set theorem. From each length $n(H)$ prefix of $E$ delete the first two and last two letters. Stop before a reduction of any subwalk first contains one of the resulting strings or its reversal. This trimming anticipates the use of adjacent charts. These are fixed separating lines on the two covers. The conjugate set uses the same labels. Since $n(H)$ is nondecreasing and a longer trimmed prefix contains the shorter one, points continued from the preceding height still satisfy the restrictions.
* At a regular main cut retain for continuation only points with both list depths at least $d(H)$. From the second stage onward stop at returns to the original rim of **either** projection. The threshold $d(H)$ anticipates the cost at the next height.

Use otherwise the ordinary diamond cuts, artificial circle, tip exceptions and path exceptions of the growth theorem. Specifically discard $D_*>K H^2$ or $L>K H^4$ on the new boundary at cost $O(e^{-6H})$ by (3) with fixed large $K$. On the remaining part the newly stopped seams have mass at most
$$
                        C(1+H^2)^2 e^{-\lambda n(H)}.                    \tag{7}
$$
Indeed for distance at most $K H^2$ use the positive harmonic majorants of the sparse set theorem directly, increasing the constant for $K$. The estimate is for prescribed strings in either orientation. Trimming changes $q^{n(H)}$ by just the fixed factor $q^{-4}$. The large-distance error there is already discarded. At a regular main cut both ordinary heights are at least $H/2$ by the comparison checked below. The mass lost by the depth threshold is $O(d(H)/H+H^{-1/2})$ by (4) of the growth theorem including the depth zero estimate. At the next stage the new return mass is at most $2q_1^{d(H)-1}$ with $0<q_1<1$ by the return barrier (6) of [the branching argument](one-wave-three-or-more-disks.md). In particular at height $H$ after the first stage it is at most $2q_1^{n(H)-1}$. All these losses are summable with tails tending to zero. Thus the retained mass stays above $1/2$ for large enough initial height, with the same summable artificial circle and tip losses as before.

## 2. The second moment

Rotate to direction $1$ and use the field and its physical conjugate on the parameter disk of an off-wall zero arc. Write $\Phi$ for the holomorphic difference of the two real-normalized primitives in Section 1 of the polynomial growth argument. Its real part differs by a bounded amount from the real part of the difference of the ordinary phases, smoothly cut off away from the ends. Its complex difference from these principal terms is $O(1+D_* L)$ by (3). These estimates concern the fixed differential on the compact double.

On the retained sides of the seam cuts the finite coordinates on compact and reflected charts, including their required first derivatives, have bounds
$$
               B_H=C_f\exp\big(A_0(D_*)+\tau |\log\eta|\, n(H)\big)         \tag{8}
$$
for a fixed separation factor $0<\eta<1$. Indeed the distance to $E$ is at least $c_0\eta^{n(H)+2}$ by the nested disk separation in [the limit set proof, Section 2](poles-on-the-reflection-limit-set.md). Every reflected chart reached in the recursion uses a reduction of a subwalk. Allow one extra step at either end for enlarged charts. Even after reductions, a length $n(H)$ nesting prefix of $E$ in such an extension would leave its trimmed interior inside the old reduced word, contrary to the stop rule. At seam endpoints work from the retained side. Cauchy estimates in those charts then give (8). When $E$ is empty just omit its term. The direct coordinate near infinity is treated separately as in the ray estimates.

On the part outside the path exceptions $\log B_H=o(H)$ uniformly, since $D_*\le K H^2$ and $n(H)=o(H)$. The proof of the ray estimate in Section 3 of the growth theorem applies with the numerical bound (8) and polynomial path lengths. Specifically its threshold and the numerator of the relative error on the growing rays are bounded by
$$
                   C_f\big((1+H) B_H/\delta\big)^P                         \tag{9}
$$
for a fixed exponent $P$ and inverse angular margin $1/\delta$. The exponent can be fixed before choosing $b,K_0,\tau$. This follows by the weighted Volterra estimates in Section 1 of [the double comparison](comparing-the-two-projections-on-the-double.md). Finite-coordinate differentiation costs a fixed polynomial in the coordinate bound divided by angular margin times ray size. One takes the starting radius polynomially large to absorb it. Compact history costs in positive log and the sum over the polynomial number of steps are again polynomial. No expansion on an infinite list is used.

Thus on the regular diamond edges of scale $e^H$ one can use $\delta$ a small fixed multiple of $e^{-\epsilon H}$ with $P\epsilon<1/4$. The two signed real rates must agree to bounded error when both lists are nonempty, since the first target constants come from a fixed finite set. On the first stage only, an empty list can cost an additional $O(B_H)$ from the opposite argument in the incident exponential, still $e^{o(H)}$. In both cases each height is at least $H/2$ on these edges for sufficiently large initial height. From stage two onward both lists are nonempty by the return cuts, giving $|\Re\Phi|\le C$ on regular edges. The small-rate tips have mass $O(e^{-4H})$ by the diamond estimate of [the path proof, Section 4](one-wave-pairing-of-all-ends.md) with its integer power chosen after $\epsilon$. On tips, artificial circles and path exceptions use $|\Re\Phi|\le C e^H$, at summable square cost.

On a return or a forbidden seam one projection is compact. By (9) with a fixed small angular margin $\delta_0$, if the other size exceeds the polynomial threshold, a real rate with that margin cannot be balanced. Otherwise use the threshold itself. Hence on these stops, excluding the path exceptions,
$$
             |\Re\Phi|\le C\delta_0|\Phi|+
                        C_{f,\delta_0}(1+H)^P B_H^P,                     \tag{10}
$$
enlarging $P$ to cover the primitive error. The first term will be absorbed. To estimate the second choose $b=4P$ in (4)–(6) and put
$$
            \lambda_*=\min(\lambda,-\log q_1)>0 .
$$
By (5), (7), (8) and Cauchy–Schwarz, the integral of the **square** of the second term over both kinds of new stops is at most
$$
 C_{f,\delta_0}(1+H)^{2P+2}
       \exp\left(\frac{F(H)}2+
            2P\tau |\log\eta|\, n(H)-\frac{\lambda_* n(H)}2\right).       \tag{11}
$$
Take $K_0$ large with $1/(2K_0)\le\lambda_*/8$ and then $\tau$ small enough that $2P\tau |\log\eta|\le\lambda_*/8$. The exponent is at most $-\lambda_* n(H)/4$, so (11) is summable. These choices use only the geometric constants and the fixed polynomial exponents.

Summing the stopped contributions, counting each only once, and including the latest main edges gives
$$
           \int(\Re\Phi)^2\,d\mu_H\le C_{f,\delta_0}
                           +C'\delta_0^2\int |\Phi|^2\,d\mu_H .
$$
The first stage has fixed finite cost. Since $\Re(\Phi^2)=2(\Re\Phi)^2-|\Phi|^2$ has unchanged mean at each replacement, choosing $\delta_0$ sufficiently small gives
$$
                           \sup_H\int |\Phi|^2\,d\mu_H<\infty .            \tag{12}
$$

## 3. Returning to the one-wave proof

As in Section 1 of the polynomial growth argument retain good parts of mass at least $2/5$ with fixed positive angular margin and $|\Phi|\le H^2$ for large $H$. Both ends there have size comparable to $e^H$. In the ordinary physical coordinates $T,S$ the primitive estimate gives $|T-S|\le C(1+H)^b$ for a fixed exponent, and the leading exponential comparison gives
$$
           \operatorname{dist}\big(\exp(ik(T-S)/2),\mathcal B\big)
                           \le \exp(-H+o(H))
$$
for a fixed finite set $\mathcal B\subset\mathbb C^*$. Indeed (9) at a fixed margin costs $\exp(o(H))$.

These are the hypotheses used to obtain the polynomial relation (4) of the polynomial growth argument. The good logarithmic bound there becomes $-4LH+o(H)$ for fixed denominator order $L$, still strictly sufficient. The Green identity for successive means gives bounded integrated squared derivative of $\Phi$ by (12) and integrated squared derivative of either projection at least $c_U H$ over each fixed interior coordinate disk $U$, by (5)–(7) there. All subsequent comparisons of the roots of the polynomial relation, equality of differentials, and continuation back to the physical walls in Sections 2–5 there use only the fixed surface and fixed finite paths. The map is holomorphic on each such finite tile neighborhood by assumption. Thus that proof gives $D'=D$ here as well.

**What worked.** The square cost on a rare return involves a moment of the depth bound, which (5) estimates before any uniform cutoff. This allows an adaptive depth threshold (6) with a summable loss. The same threshold pays for the forbidden string cuts. [Checks](check_growth_summability.py) verify the dyadic estimate, the margins in (11) and the threshold accounting.

**Limits.** This argument requires (1) and a small exponent for the extra distance term. It gives no allowance for additional poles away from the limit set. In particular (1) fails for $A(l)=C\sqrt l$ with $C>0$.
