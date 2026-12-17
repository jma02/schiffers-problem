# A positive fraction of bounded shifts suffices

Use $m\ge3$ and the hypotheses of [the limit set theorem](poles-on-the-reflection-limit-set.md), including its general growth condition (1), **without** any extra poles off $\Lambda$. Rotate so the first prescribed direction is 1. Use that wave alone, or it and the opposite wave, including physical conjugates in either case. Let $A=ik/2$. For a real off-wall zero arc on an exterior or first reflected determination use the normalized common curve, its parameter disk and projections $P,Q$ to the twice-punctured double $Z^o$ as in [the comparison at two reflected ends](opposite-waves-at-two-reflected-ends.md). At the two ends of the double use the unfolded large physical coordinates $T,S$ on the respective projections.

**Proposition.** There are Dirichlet means $\mu_H$ at a fixed origin on the parameter disk, with log height cutoff $H\to\infty$, having the following properties outside mass $o(1)$. Both projections are on reflected ordinary ends of size comparable to $e^H$, and
$$
       |S-T|\le e^{o(H)},\qquad
       S=T+C_*+O(e^{-H+o(H)}),\qquad e^{A C_*}\in\mathcal B                \tag{1}
$$
for a fixed finite set $\mathcal B\subset\mathbb C^*$. Each $C_*$ is realized by a common sector graph as in (2) of the reflected-end comparison. Unless the projected germ lies on a compact analytic curve in $Z\times Z$, for every fixed $M$ the mass on this part with $|C_*|\le M$ tends to zero.

Consequently a distinct matching obstacle would require an arc with this escape property. Indeed compactness for all the relevant arcs implies equality of the two pullback differentials and recovery of the obstacle, as in [Section 1 of the shared projection proof](several-poles-over-the-same-point.md). That argument on compact curves uses only fixed finite lists and ordinary end charts when there are no auxiliary punctures. All means below are deterministic inequalities for a fixed choice of measurements.

## 1. Cutting at seams

We adapt [Section 4 of the single-wave estimates](one-wave-pairing-of-all-ends.md). Set $R=e^H$, $R_0=e^{H^{3/4}}$ and let $Z_1,Z_2$ denote $AT,AS$ in the end charts, smoothly cut off to zero elsewhere. On the original tile of either projection cut at $|Z_i|=R_0$. On all other tiles use
$$
               |\Im Z_i|+K|\Re Z_i|=R                                    \tag{2}
$$
with $K$ large and fixed below. The cuts are pulled back from the two disk covers with the field anchors as bases. Impose an artificial parameter circle near radius one with mass at most $R^{-4}$, using radial divergence as in the cited proof. Take the component containing the origin. We add the following cuts **before taking harmonic measure**.

The lifts of the seams in a covering disk are disjoint hyperbolic lines with uniformly separated collars, because the seams are fixed by the antiholomorphic reflection. They divide the disk into regions with a tree of adjacencies. The geodesic from the base to a point crosses exactly the separating lines, in order. The list of their labels may contain reversals after projection to the reflected tiling. For either cover, stop at the first separating line for which adding its crossing would do one of the following.

1. The number of crossings would exceed $H B(H)$ with $B(H)\to\infty$ sufficiently slowly, $B(H)\le H$.
2. The walk so far would contain a forbidden string of length $n=\lceil K_0\log H\rceil$ **in a reduction of a subwalk**. Use the prefixes of the exceptional set in (1) of the limit set theorem and their reverses as there.

These are fixed lines in each disk, since the list to each region is unique. Equivalently cut away the open half-planes beyond the first excluded crossings, taking the component on the base side. For large $H$ the initial origin is on the retained sides. Seam lines are locally finite. Preimages of a cut through a critical point still have exterior sectors by the local power map. Take regular levels of the other cuts, which can be chosen tending to infinity. These give relatively compact regular averaging domains. On a seam cut the projection reaching it is in the compact part of the doubled surface.

Write brackets for the resulting harmonic measure. Let $D$ be one plus the two hyperbolic distances from the bases, and $L$ one plus the corresponding smoothed cylindrical distances. By [the distance estimates, Section 1](a-larger-growth-class-on-the-reflected-tiles.md),
$$
                  \langle e^{c D/H}+e^{c L/H^3}\rangle\le C .             \tag{3}
$$
Applying the barriers of that argument on these smaller domains is legitimate because all intermediate heights have the same upper bound. The first new seam cut has mass $o(1)$ by the collar bound and (3). For the second use (2) in the limit set theorem with distance bound $H^2$, applying (3) to discard the complement. A crossing right at the endpoint can be counted by including both incident tiles there. The allowance of bounded tree distance in that angular proof covers it. Thus the second mass is at most
$$
                 C(1+H^2)^2\exp(o(n))q^n+o(1)=o(1)
$$
for $q<1$ and sufficiently large $K_0$. The original tile cut also has mass $o(1)$. In fact the short-list argument of [the branching proof, Section 2](one-wave-three-or-more-disks.md) with depth zero bounds its height mean by $O(\sqrt H)$, and its height is $H^{3/4}+O(1)$.

On **all** cuts outside $L>H^5$ the geodesic accesses modified by cutoff turns have lengths bounded by a polynomial in $H$ by the distance estimates. All compact and terminal bounds for their finite coordinates, including intermediate coordinates, are $\exp(o(H))$ by Section 2 of the limit set theorem. In using its (3) take $B(H)$ slowly enough for the crossing bound here. At an excluded seam approach from the retained side, using one adjacent tile for Cauchy bounds. One added letter in nesting order can only extend a previously allowed prefix of length less than $n$ or leave its first $n$ letters unchanged, apart from shortening by cancellation. The distance lower bound used there thus changes by at most a fixed factor. The mass with $L>H^5$ is $O(e^{-cH^2})$.

## 2. The second moment and the ordinary shifts

Let $\Phi$ be the holomorphic difference on the parameter disk of primitives of the differential with purely imaginary periods and principal parts $d(AT)$ at both ends of $Z$. For $V=Z_1-Z_2$,
$$
           |\Re(\Phi-V)|\le C,\qquad |\Phi-V|\le C L .                   \tag{4}
$$
The real parts have bounded regular remainders by normalization. For the second estimate integrate on the shortest cylindrical paths with cutoff turns and terminal rays as in Section 3 of the single-wave estimates. The primitive depends on the lift, so this path need not be the geodesic used for the field. We claim
$$
                         \langle |V|^2\rangle\le e^{o(H)} .                \tag{5}
$$

The signed rate comparison in [Section 1 of the double comparison](comparing-the-two-projections-on-the-double.md) applies with threshold a fixed polynomial in the numerical size bounds and the inverse angular margin, as verified in Section 3 of the earlier distance estimates. On (2) away from $|\Re Z_i|\le R^{1-\tau}$ at the triggering end, use margin a fixed multiple of $e^{-\tau H}$ with $\tau>0$ sufficiently small. The polynomial threshold is smaller than a fixed small multiple of $R$ since every other input is $\exp(o(H))$. Outside $L>H^5$, the two signed rates then agree up to $O(1)$ and are both at least $R^{1-\tau}/2$ in magnitude. On the tip parts use the tip function in Section 4 of the single-wave estimates with integer power $J$ satisfying $\tau J>5$ and $K>4J$ in (2). Their mass is $O(R^{-4})$. At ties one can give priority to artificial and then seam or original cuts. On all pieces of mass $O(R^{-4})$ the trivial $O(R)$ bound for $V$ suffices.

On the new seam cuts and the original cuts there is a small projection, of size at most $O(1+R_0)$ in $Z_i$. On $L\le H^5$ take any fixed small angular margin $\delta>0$. If the larger size exceeds twice the smaller and the threshold for this margin, either the real parts match up to a constant or both have modulus at most $\delta$ times the larger size. Here a genuinely large end above $2R_0$ is reflected. Otherwise both sizes are bounded by $\exp(o(H))$. Thus
$$
                          |\Re V|\le 4\delta|V|+e^{o(H)}
$$
on these cuts. In particular the seam cuts do not require the square of an exponential in $H$ times their small mass. Now (4), the mean identity for $\Re(\Phi^2)$ and (3) give
$$
            \langle |V|^2\rangle\le C\langle(\Re V)^2\rangle+C(1+H)^6.
$$
Taking $\delta$ small and absorbing its squared contribution proves (5).

Consequently $|S-T|\le e^{o(H)}$ outside mass $o(1)$ on regular main cuts, by taking a factor $H$ above the square root of the bound in (5). Both sizes are then comparable to $R$. For (1) omit also the portion $|\Re Z_i|<R/H$ of the triggering edges, of mass $o(1)$ by the smoothed tip function of [Section 4 of the branching proof](one-wave-three-or-more-disks.md). With this margin the relative errors of both growing terms are $e^{-H+o(H)}$. Their coefficients are $(-1)^l e^{\alpha u}$ and $(-1)^{l'} e^{\alpha u'}$ in the notation of the reflected-end comparison, from fixed finite sets. Taking a logarithm with the appropriate period gives (1). The growing cone there still gives a common graph since the inverse initial margin costs only a polynomial in $H$, and the two sizes remain comparable as one moves forward. This uses one signed scalar equation and continuation of the other identities. The conclusion through (1) works with the first wave alone.

## 3. Two orders of contact in one count

Suppose along a subsequence a mass at least $\rho>0$ on the part of (1) has bounded shifts. These shifts belong to a **fixed finite set** $\mathcal C$ by the exponential condition in (1). Write $n_0=|\mathcal C|\ge1$. At each of the four ordered pairs of ordinary punctures, use local parameters $s=1/T,\ t=1/S$, and put
$$
          y=t-s,\qquad W(s,y)=\prod_{c\in\mathcal C}(y+c s^2).
$$
On the part of (1) one has $|s|,|t|\asymp e^{-H}$ and $|y|\le e^{-2H+o(H)}$. Thus $|W|\le e^{-2n_0 H+o(H)}$. On the specified fraction the better bound is $e^{-(2n_0+1)H+o(H)}$ since one factor is at most $e^{-3H+o(H)}$.

Take products of meromorphic functions on $Z$ of pole order at most $N$ at the two ordinary punctures, with no other poles. Their span has dimension $(2N+1-g)^2$ for large $N$, with $g$ the genus. At each ordered pair clear both denominators by $(st)^N$. For a small fixed $\eta>0$ let
$$
          a=\lfloor(2-\rho\eta/2)N\rfloor,\qquad
          b=\lfloor(2-\rho\eta/2+\eta)N\rfloor .
$$
In the expansion in $s^i y^j W^l$, $0\le j<n_0$, require a zero coefficient if
$$
       i+2j+2n_0 l<a\qquad\text{or}\qquad i+2j+(2n_0+1)l<b .               \tag{6}
$$
As in Section 6 of the branching proof, first truncate in total degree before $b$ and divide successively by the monic polynomial $W$ in $y$. The remainder already obeys both estimates. The first requirement costs at most $a^2/4+O(a)$ conditions because $j+n_0l$ runs over the nonnegative integers once. Extra conditions have $l<b-a$ and there are at most $b-a-l$ further indices $i$ per $j,l$. The combined cost at all four pairs is at most
$$
             a^2+2n_0(b-a)(b-a+1)+O(a).
$$
Its leading coefficient in $N^2$ is $(2-\rho\eta/2)^2+2n_0\eta^2<4$ for sufficiently small $\eta$. This strict inequality holds however small the fixed fraction is.

Choose $N$ large enough for a nonzero product combination obeying (6) and with $a+\rho(b-a)>2N$. On the part of (1) its pullback has log modulus at most $(2N-a)H+o(H)$, improved to $(2N-b)H+o(H)$ on the specified fraction. Elsewhere the bound $2NH+O(1)$ costs only $o(H)$ in the mean. Therefore the upper log mean tends to minus infinity. All averaging domains contain a fixed subdisk so a finite zero at the origin can be removed at bounded cost. The subharmonic mean inequality forces identical vanishing and gives a compact equation for the projected germ. This proves the proposition.

**What worked.** Cutting at the first excluded seam leaves a small coordinate there, so the weak second moment (5) survives. The price of improving the contact on one fixed fraction is quadratic in the gain in (6), while the improvement in the log mean is linear. [Checks](check_positive_shift_fraction.py) cover the integer counts, contact orders and the moment absorption.

**Limits.** This is a necessary condition for a noncompact curve. It does not by itself rule out escape of the shifts.
