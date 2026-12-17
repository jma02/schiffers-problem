# Two repeated values are necessary at the same pole

Keep the planar geometry of [the reflection list theorem](varying-the-end-of-a-reflection-list.md). Thus $D$ has exterior $f(G)$, where $G$ is the exterior of $m\ge2$ disjoint closed disks, $f$ is rational, regular and injective on the closed exterior with a simple pole at infinity, and the finite poles of $f,f^\#$ are simple, in open reflected tiles, with pairwise distinct projections away from the two infinities. **Make no assumption on the neighbor values.**

**Theorem.** Fix $k>0$ and two nonparallel prescribed directions. If a distinct bounded sound-soft $C^2$ competitor with connected exterior gives the same complex far fields for these waves, then at a single finite pole there are five different neighbors
$$
                         C,\ B_1,\ B_1',\ B_2,\ B_2'
$$
such that the limiting values satisfy
$$
 b_{B_1}=b_{B_1'},\qquad b_{B_2}=b_{B_2'},\qquad
                       b_C,\ b_{B_1},\ b_{B_2}\ \text{pairwise distinct}.
$$
All four neighbors other than $C$ must be exceptional at $k$ in the sense of (1) of [the nonparallel theorem](two-nonparallel-waves-without-a-derivative-test.md). Up to interchanging the two pairs,
$$
          \frac{b_C-b_{B_1}}{b_C-b_{B_2}}
                   =\left(\frac{\bar d_1}{\bar d_2}\right)^2 .
$$

In particular any two prescribed nonparallel directions suffice at **every** frequency for $m\le4$. For any $m$ the same conclusion holds if at each pole at most one value repeats, regardless of its multiplicity.

The issue is that two different neighbors with the same value can contribute to one leading exponential. Their combined coefficients need not agree for the two signs of a wave. We show that agreement for **one** wave already suffices. We use order five instead of order four.

## 1. A signed pair at one value

Use the two lifts with common singular part in Section 1 of the reflection list theorem, one ordinary with nonempty list of length $l$, the other at a finite pole with bounded final argument. By Section 2 of the nonparallel theorem there are two distinct leading values, one for each wave, different from the exit value $b_C$. Their differences from the exit satisfy the displayed angle relation. Each has at least one exceptional member. Suppose one value has just one exceptional member, and use that wave and its physical conjugate for the signed pair below.

We check carefully the part of the previous comparison still available. For each signed field the summed odd part at its leading value is nonzero and has a Laurent series in $S$, $X=S^2$, by (4)–(5) of [the grouping proof](coincident-neighbor-values-at-a-pole.md). Its first nonzero term has an odd integral power $2n+1$. The calculation (2)–(3) of [the sine test](sine-test-at-an-intermediate-pole.md) gives the factor $S^n$ on the growing exponential using only this series. The strict gaps are between distinct values. Neither calculation needs a unique exceptional member. For both waves the available zeros therefore obey the logarithm comparison with $n\log S$ at the end of Section 2 of the nonparallel theorem. On overlapping growing disks, subtracting at two offsets makes the difference of the log terms divided by the respective incident coefficients lie within $o(1)$ of a discrete lattice. Density of available offsets forces $n_1/\alpha_1=n_2/\alpha_2$ for the signed coefficients, so both integers vanish by nonparallelism. This applies to all sign choices.

The continuation through overlapping growing sectors in Section 1 of [the fourth order comparison](fourth-order-comparison-at-two-different-ends.md) consequently gives a common expansion
$$
        T=a_* S+D_*+L_1/S+L_2/S^2+\cdots .                               \tag{1}
$$
It uses the nonzero leading constants and the expansions for each sign separately. For the selected wave use the coefficients $\alpha,\beta$, $\mu=\beta/\alpha$, and $\Delta=b_C-b_{B}$ for its leading value. Then $a_*\ne0$ and $\mu/a_*^2=1/(4\Delta)$. For these two signs the unique exceptional member gives the vanishing-change identity for the odd part by (8) of the grouping proof. Since $n=0$, the sine condition and the uniqueness argument in Section 1 of [the all-pairs proof](eliminating-the-intermediate-pole-resonances.md) apply. Thus the two normalized logarithms of the pole contributions with fixed final opposite argument are interchanged by $S\mapsto-S$. No conclusion about this symmetry is required for the other wave.

On the ordinary list use the frozen logarithms $O_\sigma(T)$ and $x=1/T$ from (1) of the reflection list theorem. Define $B$ there and $H,J,K$ here by
$$
 \frac{O_+-O_-}{2\beta}=2vx+Bx^2+O(x^3),\qquad
 \frac{O_++O_-}{2\mu}=2v x^2+H x^3+J x^4+K x^5+O(x^6).                  \tag{2}
$$
The initial terms follow from (6) of the fourth order comparison. All coefficients in (2) have continuous infinite-list limits with exponentially small tail errors by the matrix estimates in Section 1 of the reflection list theorem, now modulo $x^6$.

Consider any limit of these pairs with $l\to\infty$, passing to a subsequence with the same selected wave, starting half, leading value, exit and $a_*$. All these choices range over finite sets. We claim that the limiting ordinary list satisfies
$$
 \begin{cases}
 H=0,& v=0,\\
 K-4D_0 J+16vD_0^3-4v a_*^2 L=0,\quad
 D_0=H/(4v),\quad L=(2vD_0-B)/(4\Delta),& v\ne0 .
 \end{cases}                                                             \tag{3}
$$

Indeed in (5) of the fourth order comparison average the two signs and divide by $\mu$. With the pole side's final opposite argument held at $u_l$, its odd powers of $1/S$ vanish. The actual argument $X_l(T)$ agrees with this constant up to $O(\rho^l)$ in the relevant positive order coefficients in $1/T$, $0<\rho<1$. The last operation on that side starts at degree three. On the ordinary side the last derivative itself costs $O(\rho^l)$. At degree three the error in the averaged identity is therefore exponentially small in $l$ once $D_*$ is bounded. To avoid assuming such a bound, observe first that the ordinary degree two even coefficient $2v$ is independent of the last argument, whose degree two contribution is odd in the sign. Hence the degree three identity is exactly
$$
                     H-4vD_*=O(\rho^l)
$$
with a uniform constant, even for unbounded $D_*$. This proves the critical case. For $v\ne0$ we have $D_*\to D_0$. Taking the difference of the signs at degree two as in (7) of the fourth order comparison gives $L_2\to L$. The coefficient $L_1$ is bounded by the degree one equation for the selected wave.

Through degree five the last argument errors in the averaged identity are now $o(1)$ in the coefficients. Indeed the pole side needs only the first two coefficients of $X_l(T)-u_l$ after (1). On the ordinary side a frozen finite argument first affects the even part at degree three, so the change of argument through degree two suffices, with bounded coefficients. Only bounded $D_*,L_1,L_2$ are used. In the coordinate $1/(T-D_*)$, the cubic coefficient tends to zero and the fifth tends to
$$
           K-4D_0J+6D_0^2 H-8vD_0^3=K-4D_0J+16vD_0^3 .
$$
Upon inserting (1), the degree two term contributes $-4v a_*^2 L$ to the fifth coefficient after multiplication by $a_*^5$. The fourth term gives no fifth power since there is no constant shift left. This proves (3).

## 2. The fifth order variation

Use the boundary means, limiting measures and notation of Sections 2–4 of the reflection list theorem. For an infinite list fix its first letter and starting half and let $\theta$ be the coordinate of its limiting point used there. In the variation (5)–(6) of that proof the first order changes of $(B,H,J,K)$, divided by $\varepsilon A$, have coefficients
$$
          1,\quad 2,\quad 6\theta_u,\quad
          12\theta_u^2+8\kappa+24/\alpha^2+16\mu v .                     \tag{4}
$$
Here this statement means multiplication by $\varepsilon A$ with error $O(|\varepsilon|^2)$, also when $A=0$.

We give the additional moment calculation. In the notation of that variation let $h$ be the backward displacement. The derivative in the integral, with $s=\theta_u+h$, now has expansion
$$
       -x^2-2s x^3-3(s^2+\kappa)x^4-4(s^3+2\kappa s+\kappa')x^5
                       +O(x^6).
$$
Indeed expand $1/(T-\theta_u-\kappa/T-\kappa'/T^2+\cdots)$, differentiate and shift. The additional constant $\kappa'$ comes from the next coefficient of the inverse physical map. The normalized earlier to final trace ratio needed through degree three is
$$
 1+2\sigma\beta v h x^2+
   \big(2\sigma\beta v h^2+2(\sigma\beta B+2\mu v)h\big)x^3+O(x^4).       \tag{5}
$$
This follows by substituting $x/(1-hx)$ into the logarithm with the first two coefficients from (6) of the fourth order comparison, then subtracting the endpoint. For an input trace in the tail, $B$ in (5) may be taken to be the corresponding partial coefficient. Its sign-independent counterpart $2\mu v$ is unchanged by all finite transfers since their degree two terms are odd in the sign. The term involving the partial $B$ in (5) drops out of the even result, since it has one factor $\sigma$ and the first moment is sign independent. Thus variations of partial coefficients introduce no further terms.

Multiply the displayed derivative by (5) and $p$, replace $h^n$ by $n!/(\sigma\alpha)^{n+1}$, average over the signs and divide by $\mu$. The terms at degrees three and four are $2$ and $6\theta_u$. In degree five the differentiated coordinate alone gives $12\theta_u^2+8\kappa+24/\alpha^2$ and the normalized ratio adds $16\mu v$. The same edge sum and summable quadratic errors as in Section 2 of the reflection list theorem apply. This proves (4).

The argument of (10)–(11) there now says that whenever a polynomial in $B,H,J,K,\theta$ vanishes on a set of lists, its derivative by
$$
 {\cal D}=\partial_B+2\partial_H+6\theta\,\partial_J+
              (12\theta^2+8\kappa+24/\alpha^2+16\mu v)\partial_K
$$
vanishes at almost every point of that set in the limiting measure. For the double pole in that argument there are still at least three distinct neighbor values at the selected pole. The two labels with different values outside the disk label containing the pole exist even if one value repeats.

The first case of (3) has zero mass since $\mathcal D H=2$. In the second case $\mathcal D D_0=1/(2v)$ and $\mathcal D L=0$. Applying $\mathcal D$ three times to the left side gives $12/v^2$, from the cubic alone. Hence this case too has zero mass. The finite union over choices of the selected data in (3) has zero mass.

If the theorem's necessary condition fails, every required pair of lifts with common singular part has an available wave as in Section 1. The ordinary height mean paired with auxiliary ends is then $o(H_{\rm cut})$ at cutoff height $H_{\rm cut}$ by the same domination of limiting measures as in Section 5 of the reflection list theorem. That section's compactness argument and return to the physical obstacles give $D'=D$. This proves the theorem.

**What worked.** One signed pair has an even expansion at the pole after averaging. The third and fifth coefficients on the ordinary side then give a cubic test, independently of the other wave's normalized amplitudes. The [symbolic checks](check_fifth_order_list.py) caught the factor $a_*^2$ in the translated fifth coefficient and verify the variation and third derivative.

**Limits.** A second nonparallel direction is still used to match the growing sectors and leading powers. If both selected values have multiple exceptional members, this argument does not establish the symmetry for either one. The necessary condition gives no counterexample.
