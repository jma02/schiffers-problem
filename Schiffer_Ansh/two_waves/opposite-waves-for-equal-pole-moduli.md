# Opposite waves for equal pole moduli

**Theorem.** Let the planar sound-soft Jordan obstacle $D$ have rational exterior map $f$, regular and univalent on the closed unit exterior in the sphere. Suppose $f$ has simple poles at infinity and zero, with leading coefficient $a$ at infinity and residue $b_1$ at zero, where $|a|=|b_1|$. Put $c=a/\bar b_1$. Fix $k>0$ and $d\in S^1$ in complex notation. Assume
$$
                                \sqrt c\,\bar d\notin\mathbb R .           \tag{1}
$$
Then equality of the full complex sound-soft far fields at $d,-d$ with those of any bounded $C^2$ sound-soft competitor with connected exterior implies equality of the obstacles. No restriction is made on the other poles. Condition (1) excludes just one unoriented line and allows the line perpendicular to it.

The [nonparallel theorem](two-nonparallel-waves-for-every-simple-center.md) has no corresponding angular restriction. Here a field in which the incident terms cancel provides the comparison at both signs. We give the reduction because at equal moduli the two projected poles need not be ordered by distance.

## 1. Fixing the two ends of the continued curve

Use the notation of [the opposite wave proof for larger residue](opposites-with-large-residue.md). Thus
$$
  X=f(1/t)-f(1),\quad Y=\overline{f(\bar u)-f(1)},\quad
  \alpha=ik\bar d/2,\quad\beta=ikd/2,\quad \lambda=k^2/4,\quad
  \sigma=c\alpha,\quad\gamma=\beta/c .
$$
The two fields $U_\pm$ have incident terms $e^{\pm(\alpha X+\beta Y)}$ in these translated coordinates. Given a distinct match, take the continued common curve through an off-rim arc for the fields and their physical conjugates. The continuation from the real plane of
$$
                          W=U_+-\overline{U_-}
$$
vanishes on that curve. It is nonzero as a solution by the incoming and outgoing radiation conditions and Rellich uniqueness. Both traces at the pair $t=u=0$ are small, bounded by $C e^{C\sqrt R}$ at modulus $R$ on fixed accesses. This is the cancellation argument of [Section 3 of the displacement proof](opposites-at-zero.md), which uses the two simple poles and works for every $c\ne0$. Translating either anchor a fixed distance along the continuation preserves smallness by rectangular integration.

We verify the omitted angle estimate (7) in Section 2 of the [fixed lift argument](fixed-lifts-with-shared-poles.md). In that estimate use its translated variables $x=X-X_0,\ y=Y-Y_0$, and
$$
              T^2=-\lambda xy,\qquad s=T/x,\qquad
              h=\alpha/s,\qquad j=-\sigma s/\lambda .
$$
A violating sequence has $|y/x|$ in a fixed bounded interval of sufficiently large ratios, with $T$ near the positive ray and $\arg(\sigma y)$ near $\pi/2$ modulo $\pi$. Thus $|h|\ll1$, $|j|\gg1$ and $j$ has argument near $\pi/2$ modulo $\pi$. These strict bounds persist on a sufficiently small ratio disk. Choose the sign with limiting real part of $\sigma y/|T|$ nonpositive, changing $\sigma$ and $\alpha$ together if necessary. The real part of $(j+1/j)T$ then has a strict linear gap below $2\Re T$. Thus the angular formula (5) of that argument holds with exponentially small normalized error, including on a small product of a ratio disk and a sector of $T$. Its amplitude is nonzero by the separate horizontal pole since $\alpha\ne\gamma$ under (1).

Choose the circle and a fixed determination as there, using a chain in the log plane to the horizontal pole as in [Section 2 of the larger residue argument](large-residue-at-zero.md). This construction needs the single signed field only. It gives common zeros with $|T|\to\infty$ along a fixed ray in the sector and with a limiting ratio in the indicated disk. Now use $W$ on that fixed determination. By [the second integral proposition](the-second-integral-when-the-angular-amplitude-vanishes.md), it gives an angular comparison with possible branch point $2$ or $-2$ and no other finite obstruction. The vertical point $p(j)=1-(j+1/j)/2$ is nonreal. Take the segment to it, stopping instead at the horizontal point $p(h)$ if this lies earlier on the segment. They cannot coincide, since $|h|\ne|j|$ and $hj=c\bar d^2\ne1$. The selected nonreal point is a single pole projection, possibly with a logarithmic remainder. The comparison integral for $W$ is regular through it. Thus the single pole contradiction of Section 3 of the larger residue argument applies. For a vertical pole the slit contributes only $O((1+\log |T|)/|T|)$ relative to the residue. This proves the omitted angle estimate without separating the two signs by their projected distances.

Consequently Sections 3–4 of the fixed lift argument give the fixed pair alternatives at $t=0$ with $u=0$ or an additional growing end. As in Section 1 of the larger residue opposite wave proof, [the additional growing ends](rational-exteriors-with-multiple-poles.md) are excluded using the opposite waves. The two remaining charts at $t=u=0$ have comparable $|X|,|Y|$ at the centers of the all-scale comparison. This follows by a bounded phase rotation of the dominant exponent in the unequal-size estimates. All these steps use just the small trace bounds after subtraction, the exponential reflected bound and the omitted angle estimate.

## 2. Making the angular comparison on both determinations

Return to untranslated variables. Set
$$
       T^2=-\lambda XY,\quad s=T/X,\quad
       s_{\rm d}=ik/(2\sqrt c),\quad S=s/s_{\rm d},\quad q=\sqrt c\,\bar d .
$$
At each of two successive choices of the sign of $T$ take $T$ positive as in Section 2 of the larger residue argument. Pass to an initial limiting ratio $S_0$ on each, with the two limits negatives of one another. We have $|S_0|=1$. Indeed the moduli of $h=\alpha/s$ and $j=-\sigma s/\lambda$ have product one. If one exceeds one, a bounded simultaneous rotation of $X,Y$ gives a strict dominant residue for the larger one, as in Section 1 of the [equal modulus argument](equal-residue-at-zero.md).

For the two signs the spectral sets in units of $s_{\rm d}$ are
$$
                         \{q,\bar q\},\quad\{-q,-\bar q\}.                 \tag{2}
$$
Suppose first that a set misses $S_0$. Use that sign to fix a circle in the log ratio and a determination in a thin sector of positive $T$ as in Section 2 of the larger residue argument. Its horizontal pole gives the quantitative estimate there and both singularities permit small outward deformations away from the saddle. This gives a sequence of actual common zeros with $T\to+\infty$, $S\to S_*$ in an arbitrarily small preassigned neighborhood of $S_0$.

The only exception to this circle choice is $q=\pm i$, $S_0=\pm i$. We supply the choice there. In the coordinate $z=\log(S/S_0)$, fix a sufficiently small closed annulus $r\le |z|\le 2r$, with $r>0$ independent of the initial size $K$. On its right half use the sign whose horizontal pole is at $S_0$. On the left half use the other sign, whose vertical point is at $S_0$.

* On the right the ratio of horizontal pole radius to saddle radius is $e^{-\Re z}\le1$, and on the left the corresponding vertical ratio is $e^{\Re z}\le1$. The other pole in each inversion pair stays near the opposite angle. Each point of the half-annulus is therefore in a neighborhood where the selected angular formula has an exponentially small normalized error. In the strict interior of the radius inequality the corresponding pole stays enclosed. At equality the nonzero angle permits a small outward bulge. The second pole can always use such a bulge. The compact half-annuli have finite covers by these neighborhoods with uniform positive margins, also for a small sector of $T$.
* On each patch the selected saddle amplitude continues along a fixed chain to its isolated horizontal pole, avoiding the vertical point and all other copies on the log plane. Use the Jensen and Harnack bounds on a slightly smaller patch as in Section 2 of the larger residue argument, and take finitely many such smaller patches covering the two half-annuli. Thus the total number of zeros to avoid in these estimates is $K^{o(1)}$. Exclude the intervals of radii within $K^{-1/10}$ of their distances from zero. A circle remains, and on its respective pieces the selected amplitudes satisfy the same lower and logarithmic derivative estimates as in the cited circle proof. This excludes **common** zeros from the side, since every point has one valid field there.

The initial point is inside, and proper projection of the curve in this cylinder gives the required sequence in this case too. At the two indices we use the same initial log ratio center after accounting for the sign, and the radii can be arbitrarily small.

We claim that on both fixed sequences
$$
                          S_*=S_0\in\{1,-1\}.                             \tag{3}
$$
If one set in (2) misses $S_0$, its two projections at $S_0$ are in $(0,2]$, at least one strictly less than $2$. For $S_*$ sufficiently close, if they are distinct, the projection of lesser modulus is accessible by a segment missing the other, $2$ and $-2$. In case of equal moduli use either. The same estimate as in Section 1 with $W$ gives a contradiction. Since each set has two distinct elements, equality of their projections implies $S_*^2=1$ by (1) of the [nonparallel proof](two-nonparallel-waves-for-every-simple-center.md). The initial neighborhood can exclude both such values unless $S_0$ itself is one, proving (3) in this case.

In the exceptional choice of circle, if $S_*\ne S_0$, use the sign prescribed above according to the half-plane of $\log(S_*/S_0)$. The same angular estimate holds near that point. The nonzero projection closest to zero is again isolated, contradicting the comparison with $W$.

There remains $S_*=S_0=\pm i$ in the exceptional choice. Use the integral for $W$ on this fixed sequence. Its scaled polynomial forces, on a subsequence,
$$
                   \sqrt{2T}\log(S/S_0)\longrightarrow b
                              \quad\text{real or purely imaginary}.
$$
Choose the sign with horizontal pole at $S_0$. Just that pole is at the limiting saddle. The shifted-circle calculation (4) of the equal modulus argument gives for the field divided by $e^{2T}$ a nonzero constant factor times
$$
                   \int_0^\infty e^{-b' t-t^2/2}\,dt ,
                             \qquad b'=b\ \text{or}\ -b .
$$
The proof works for complex $b$ by taking the outward shift larger than $|b|+2$. The Gaussian domination and the Laplace integral for the reciprocal on the shifted line remain valid. For real $b$ the integral is positive, and for purely imaginary $b$ its real part is $\sqrt{\pi/2}\exp(-|b|^2/2)>0$. This contradicts the zero identity and completes (3).

## 3. Both signs determine the same displacement

At (3) neither signed set meets the saddle. For each sign the two poles project together to $p_0=1-\Re(\pm q/S_*)$ strictly between zero and two. The comparison from $W$ is available through **each** such point, since its only other possible finite branch value is $2$ or $-2$. It does not matter if the signs give the same projection. Both physical amplitudes and the comparison integral have a common formal root on this sequence. This follows from the simple scaled roots as in Section 2 of the second integral proposition. In particular the finite segment argument (8) of the larger residue proof applies to each sign, with the comparison supplied by $W$.

Now use Sections 3–4 of the larger residue proof with the separated spectral angles and the matching diagonal deformations in Section 3 of the equal modulus proof. The two inverse points for each sign are distinct by (1). Their residues give the normalized difference (10) there, and the vertical slit has the bounds (11). These statements concern the signed field alone after the regular comparison. In particular they are unchanged when the second integral for $W$ uses the hyperbolic cosine. The common formal displacement $X-P(Y)$ from $P(Y)=cY+\Delta(Y)$ satisfies for $D_0=\alpha-\gamma$ the two expansions
$$
   C-\frac{\gamma C}{cD_0}\Delta'
      +\left(\frac{\gamma^2 C^2}{2c^2 D_0^2}
                          \ \pm\ \frac{\alpha\gamma C}{c^2 D_0^3}\right)\Delta''
                         +o(|Y|^{-m-2}),
$$
by (14) of that proof. Here $\Delta(Y)=\delta_0+d_mY^{-m}+O(Y^{-m-1})$ has $d_m\ne0$. Indeed some additional pole must be present by rim regularity, and the two coordinate maps have different additional pole sets. Subtracting gives $C=0$. The simple zero in displacement makes the formal graph agree with the diagonal at every order.

Finally use the last two paragraphs of Section 3 of the equal modulus proof on the two consecutive determinations. The difference from a matching determination has small traces. Its vanishing formal expansion on the exact diagonal gives exponential decay on both real tails of the lifted square root. The half-plane argument gives exact vanishing on the diagonal. The actual signed amplitude has a nonzero pole and the central Hermite root is simple, so the nearby common graph coincides with that diagonal. Continuation of $t=u$ back to the real arc contradicts its being off the rim. This proves the theorem.

**What worked.** The additional integral for $W$ gives a regular comparison on each determination separately, also at the larger of the two positive projections. The two signs can enforce the circle bound on complementary halves even if neither works at the center. [Checks](check_equal_opposites.py) cover the projections, the two circle choices and the imaginary Gaussian limit.

**What remains.** On the excluded line $\alpha=\gamma$ and the distinct-residue displacement calculation fails. This argument also requires simple poles at the two ends.
