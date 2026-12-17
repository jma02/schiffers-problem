# Two prescribed waves for rational images of multiply connected exteriors

We allow isolated poles of the conformal map inside the disks in the [noncircular array theorem](two-waves-for-noncircular-images-of-disk-arrays.md). They can occur at **any finite reflection depth**. A pole can be encountered only in the middle of the continuation, with a finite physical coordinate on the final sheet. We prove an explicit necessary condition for an ambiguity in terms of the values and derivatives of the rational map. In particular for each map satisfying the geometric hypotheses below, any two distinct prescribed directions suffice outside a locally finite set of positive frequencies. We also give tests valid for every frequency.

## 1. Geometric data and statement

Let $G$ be the exterior, including infinity, of $m\ge2$ pairwise disjoint closed disks of centers $z_i$ and radii $r_i$ in the plane. Let $f$ be rational, one-to-one and regular on the closed exterior, with $f(z)=az+O(1)$, $a\ne0$, near infinity. Let $D$ be the bounded solid whose exterior is $f(G)$, with infinity omitted. Use $f$ in the first plane, $f^\#(w)=\overline{f(\bar w)}$ in the second, and the changes
$$
        z\longmapsto\bar z_i+\frac{r_i^2}{z-z_i},\qquad
        w\longmapsto z_i+\frac{r_i^2}{w-\bar z_i}.                          \tag{1}
$$
A list of steps is reduced if consecutive indices differ. Unfold the reflected copies of the exterior in each plane onto the double $\mathcal Y$ obtained by gluing the two closed exteriors along their circles. See [the reflection construction, Section 1](every-finite-disk-array.md). In particular points not in the limiting set of the nested disks and not on the joining circles lie in open tiles. Each projects to one of the two open halves of $\mathcal Y$. Write $p_z,p_w$ for the two infinities there.

Assume the following.

* All finite poles in the two planes are simple, in open tiles and project to pairwise distinct points of $\mathcal Y$ different from $p_z,p_w$. Count the poles of $f$ and $f^\#$ together.
* For either starting plane take the inverse exterior coordinate at a physical infinity $S$, apply a nonempty reduced list and take the physical map in the destination plane. After $j$ steps write the result as $u_j+v_j/S+O(S^{-2})$. As in the noncircular array theorem, assume
$$
                v_1\ne0,\qquad |v_l|\ne|v_1| \quad(l\ge2)                 \tag{2}
$$
for every list of length $l$, comparing to its own first step.
* At each finite pole $A$ of either physical map write $X$ for the value of that map. Apply each one of (1) to the parameter near the pole, then the physical map in the opposite plane. For these $m$ neighbors write
$$
                 B(X)=b_B+c_B/X+O(X^{-2}).                                \tag{3}
$$
Assume the $b_B$ at this pole are pairwise distinct. They are finite by the first hypothesis. In particular if the pole is at $z=t$ with residue $r$, then $b_B$ is the value of the composition $f^\#(\bar z_i+r_i^2/(z-z_i))$ at $t$ and $c_B$ is $r$ times its derivative there. Use the conjugate formula in the other plane.

Write $p=k^2/4$. Call a neighbor exceptional at $k$ if for some half-integer $\nu\in\mathbb Z+1/2$
$$
                       \Phi_\nu(-pc_B)=0,\qquad
       \Phi_\nu(t)=\sum_{n\ge0}\frac{t^n}{n!(\nu+1)\cdots(\nu+n)} .          \tag{4}
$$

**Theorem.** Fix $k>0$ and distinct unit complex numbers $d_1,d_2$ in advance. Suppose a bounded sound-soft $C^2$ competitor $D'$ with connected exterior satisfies
$$
       u^\infty_D(\hat x,d_j,k)=u^\infty_{D'}(\hat x,d_j,k)
                \qquad(\hat x\in S^1,\ j=1,2).
$$
If $D'\ne D$, then at some finite pole there are a neighbor $C$ and two exceptional neighbors $B_1,B_2$ different from $C$ such that
$$
                  \frac{b_C-b_{B_1}}{b_C-b_{B_2}}
                          =\left(\frac{\bar d_1}{\bar d_2}\right)^2.        \tag{5}
$$
For opposite directions $B_1=B_2$ is allowed. This is a necessary condition only.

Thus any of the following gives uniqueness.

1. For arbitrary distinct directions, including opposites, it suffices that (4) never hold. This includes $p\max_B|c_B|<(\log 2)/2$. For fixed $f$ the possible exceptional frequencies form a locally finite subset of $(0,\infty)$ by the bound at the end of [the intermediate pole lemma](passing-through-one-intermediate-pole.md).
2. For nonparallel directions (5) requires **different** neighbors with equal distances from $b_C$. Consequently with two disks all nonparallel pairs work for **all** $k$. The same conclusion holds for any number of disks if at each pole the distances from each $b_C$ to the other neighbor values are distinct. Even without this condition only finitely many ratios $d_1/d_2$ can remain.

**Example.** Take unit disks centered at $0,6$ and $f(z)=z+1/(100(z-1/2))$. The divided difference of the perturbation on the closed exterior is bounded by $1/25$, also on the diagonal. The pole projects to $2$ on the opposite half and its conjugate to $2$ on the first half. The first coefficients have modulus at least $24/25$. Subsequent parameter images of infinity lie within $1/5$ of their final center, with parameter derivative in $1/S$ bounded by $25^{1-l}$ there at infinity. At such points $|f'|\le 10/9$, so (2) holds. The two neighboring parameter values of the pole are $2$ and $64/11$, with distinct physical values, and $|c_B|\le 1/25$ by (3). Thus all nonparallel pairs suffice for all $k$, and all distinct pairs suffice at least for $0<k\le5$.

## 2. Continuation and choice of two fixed lifts

Delete $p_z,p_w$ and the finitely many projections of the finite poles from $\mathcal Y$. Call the last punctures auxiliary. Over an auxiliary puncture unfold from the half containing it. The possible parameter germs, in both planes together, are indexed by reduced words from this point. They form a tree with the original germ as root and the steps (1) as edges. Indeed different reduced lists land in disjoint open tiles in a given plane, and a repeated last step returns to the preceding vertex. The choice of punctures gives exactly one vertex $A$ where the physical map has a pole. This is not the root. Use $1/X$ of (3) as local parameter on the base at this puncture. In particular the vertex $A$ has coordinate exactly $X$, all other coordinates are holomorphic in $1/X$, and the neighbors of $A$ are exactly (3). At $p_z,p_w$ use the reciprocal of the corresponding original physical coordinate $S$. Only the root is large there.

We check uniformity over the tree. The limit set of nested disks is compact and disjoint from the finitely many poles. All sufficiently deep images, from either closed original exterior, lie in a fixed neighborhood of that set avoiding the poles. This follows from the geometric diameter bound in Section 1 of the noncircular array theorem. On the shorter lists remove the indicated inverse images of the punctures. Consequently on compact parts of the punctured double all the physical maps and first derivatives in compact charts are uniformly bounded. This also holds across the seams by unfolding from the two neighboring exteriors. Near each puncture every finite coordinate has a uniform bound, with derivative $O(|X|^{-2})$ in $X$ or $O(|S|^{-2})$ in $S$, by the same separation and Cauchy's estimate on smaller disks. For the ordinary punctures we retain
$$
 |X_j(S)-u_j|\le C\rho^{j-1}/|S|,\qquad |X_j'(S)|\le C\rho^{j-1}/|S|^2
                           \quad(j\ge1),\qquad 0<\rho<1,                  \tag{6}
$$
by contraction before applying the uniformly regular bounded maps on deep images. Here regularity for the estimate means a bounded derivative, which can vanish. In particular (2) requires only finitely many comparisons once a geometric bound is available.

Use the complexified total fields and their physical conjugates, with independent physical coordinates and a common real exterior anchor $b$ in both coordinates. Put $\alpha_j=ik\bar d_j/2$, $\beta_j=ikd_j/2$. For each $j$ the incident exponential has the two choices of coefficients $\pm(\alpha_j,\beta_j)$. Use the characteristic formula (3) in the reflection construction with physical differentials, exactly as in Section 2 of the noncircular array theorem. This continues the fields to the product of disk covers of the punctured double. Extra deleted points create no difficulty in pairing the path up to a crossing with its conjugate, since the deletion set is conjugation invariant. The original traces use contours on the material side of the analytic boundaries. The compact length and crossing cost $M$ of [the fixed lift argument](any-two-directions-for-every-planar-disk-array.md) still gives a bound $\exp(C M^C)$ on all compact histories, by the preceding uniform derivative estimates and ordered integration.

At the ordinary ends the estimates for the signed incident terms, scattered terms and reflected leading terms of the noncircular array theorem are unchanged by (6). At an auxiliary end the original trace is regular since the root lies at a finite point of the original exterior. Unfolding the successive trace equations gives precisely a walk in the above tree. On the terminal path use (1)–(2) of the intermediate pole lemma, with $b_*=b$. In each of those equations the source consists of the anchor term and integrals on the compact prefixes. Before substitution of the two coordinates these are entire solutions $H_{12}=-pH$ by the series for the kernel and its derivatives. At most one coordinate is large. Hence their modulus is bounded by $\exp(CM^C+C\sqrt{|X|})$.

Two estimates follow for the terminal total traces at these ends.

* For variable histories their modulus at radius $r=|X|$ is at most $\exp(CM^C+Cr)$. Indeed in the radial norm with weight $e^{-\gamma r}$ for a fixed $\gamma>0$ the operators and inverses are bounded uniformly. The bounded-coordinate kernel and the constant-convolution calculation of Section 2 of the reflection construction use only the uniform derivative bounds above. Increase the cutoff once. The cost of $O(M)$ steps is absorbed in $\exp(CM^C)$. On the root the original compact trace bound extends uniformly to the puncture by the exterior layer formula.
* On each fixed access the sharper bound is $\exp(C(1+|\arg X|+\sqrt{|X|}))$ by (8) of the intermediate pole lemma, whose proof of this bound includes all the intermediate vertices, even $A$. Here the basepoint is fixed before any variable number of final turns. On the root, continuation in a chart of the deleted point is single valued, also after a compact history in the original exterior by the layer formula. Derivatives on smaller charts satisfy the corresponding estimates by Cauchy's formula.

Suppose a regular real analytic arc of common zeros off the original parameter circles is reached by physical continuation in the original or a first reflected tile. Work away from punctures and critical points. Normalize the closed irreducible common zero curve through its complexification in the product of disk covers and pass to its universal disk. The two projections are nonconstant. We spell out how Sections 1–4 of the fixed lift argument select a pair in the presence of the extra ends.

* The estimates (1)–(2) there hold with the enlarged finite set of punctures. In fact the hyperbolic Poisson construction of Section 3 of the reflection construction includes one negative log-log term at **each** puncture, with the same positive multiple of the selected height. This bounds the distance means by a constant plus a constant times the means of any chosen height. The differences of height means are bounded. The access length majorants use disjoint cusp neighborhoods and the same summable angle bounds. For innerness one can test just an ordinary puncture when the other projection stays compact. There the angular confinement (3) of the fixed lift argument follows from the unchanged leading terms. In the nonparallel case use both directions, which exclude the whole large-height region in that test.
* Fix an individual first lift at $p_z$ in the original tile. Write $T$ for the first physical coordinate there. Every second lift over $p_z$ is reflected. For that transition, and indeed for any reflected ordinary second end, the growing-angle exclusion (4) of the fixed lift argument holds by Section 2 of the noncircular array theorem. Its proof uses (6), cancellation of retracings, and the comparison (2) to force one step and the original circle identity. For nonparallel waves one of the signed rates always has a fixed positive margin relative to the larger size. Thus the two angle restrictions in (6) of the fixed lift argument still apply. Any resulting identity of an original parameter circle would continue back to the arc and contradict its choice.
* On the component of large first harmonic height, use the angle restrictions over $p_z$ to bound the means of that second height as in Section 3 there. Hence all second height means are bounded. Form $P$ there using **all** second lifts. The bound (7) there is unchanged. Indeed the auxiliary size is at most $C e^P$ in its chart. On subtracting the incident term, the variable-history estimate just proved, the possible vertical incident term and the kernel together add at most
$$
        C M^C+C(1+e^P+\sqrt{|T|(1+e^P)})
$$
in positive logarithm, in addition to the arbitrarily small positive rate times $|T|$ allowed for the first trace. This suffices for the same angular confinement and harmonic majorization. The singular part argument therefore supplies **one fixed second lift** with nonzero common height measure on the original parameter disk.
* An ordinary reflected partner is impossible by the bounded rotation in Section 4 there. An ordinary direct partner is impossible by the two small scattered traces and the oscillatory estimate there, applied to one field and its physical conjugate. For an auxiliary partner ending at $A$, both physical coordinates grow. Sections 2–3 of [the two growing coordinates proof](rational-exteriors-with-multiple-poles.md) apply with pole order one. To check the inputs, translate $T,X$ by $b$ and divide each signed solution by its incident value at $(b,b)$. The first trace has the incident exponential plus a small remainder, and the second **total** trace is small. The small terms have bound (2) there, including the angle cost just verified. Each terminal physical coordinate has a simple pole and a full inverse log chart. Compact prefixes end with bounded physical coordinates and finite variation. These are exactly the inputs for the physical angular integrals, the comparison of the height ratio and the two consecutive phases (5) there. For nonparallel directions the two distinct incident poles give a contradiction. For opposite directions the nonzero difference of one outgoing field and the conjugate of the opposite field has two small traces, giving the contradiction by the consecutive phases. The difference cannot vanish identically since the same scattered field would be both incoming and outgoing and the incident wave cannot vanish on the physical wall.

We are left with a fixed second lift at an auxiliary puncture **ending at a finite vertex**. Write $Y(X)$ for that last physical coordinate, so $Y'(X)=O(|X|^{-2})$.

## 3. Estimates at a finite vertex

Use $z=\log T$, $v=\log X$ with all previous turns retained. The [comparison on every scale](affine-comparison-on-every-scale.md) applies to the two fixed lifts. The height measures are singular, their common part is nonzero, and simultaneous interior limits of the two projections on a radius are impossible by normalization and covering. The physical log charts differ from the half-plane coordinates by constants and holomorphic errors exponentially small in height. Thus (1)–(3) there give centers with
$$
 R=\Re v_c\to\infty,\quad v_c=R+o(R),\quad z_c=qR+o(R),\quad
       H=\Re z_c,\quad \tau=e^H,\qquad q>0 .
$$
For $1\le d\le(1-q_0)R$ with any fixed $0<q_0<1$, on each fixed smaller fraction of the disk $|v-v_c|<d$, the points without a common zero satisfying
$$
                         z=z_c+q(v-v_c)+o(d)                               \tag{7}
$$
have projections on **each** axis of length $o(d)$ uniformly in $d$. In particular choose a bounded displacement rotating $T$ into a growing direction for a signed field. Since the second coordinate stays bounded, the positive log bound on the scattered part is $C(1+R+\sqrt{|T|}+\sqrt{|X|})$ by the fixed trace bounds and characteristic formula. This gives
$$
                  H\le R/2+C,\qquad 0<q\le1/2 .                           \tag{8}
$$
Pass to a subsequence on which $\exp(i\Im z_c)\to\zeta$ and $\exp(i\Im v_c)\to\omega$.

Fix a field with coefficients $\alpha,\beta$, and denote its final total vertical trace based at $b$ by $h(X)$. We need the following upper estimate locally uniformly for bounded complex offsets $w$:
$$
        \tau^{-1}\log^+|h(e^{v_c+w})|
             \le \max(0,\Re(\alpha\zeta e^{qw}))+o(1).                    \tag{9}
$$
We give the path argument, to avoid assuming the common zero projects onto a full disk.

Take a continuous polygonal path of length $O(R)$ in $v$ starting at $\Re v=1.5H$, with $\Re v\ge1.4H$ and an available choice of $z$ for each point, $|T|\le C\tau$ and $|z|+|v|=O(R)$. On the path at each such choice the zero equation reads
$$
 h(e^v)+\int_{\text{path up to }v}
      J_s(Y(e^v)-Y(e^{v'}),T-b)\,h(e^{v'})\,dY(e^{v'})
                  =-e^{\alpha T+\beta Y(e^v)}+O(\exp(o(\tau))).           \tag{10}
$$
Here $J$ is (1) in the intermediate pole lemma. To verify this, use the characteristic formula for the scattered part. The vertical prefix up to the start costs $C(1+R+e^{0.75H})$ in positive logarithm using radial access after turns at the cutoff. The horizontal scattered trace costs $C(1+R+\sqrt\tau)$, and the prefix kernels add at most a polynomial factor times $\exp(C\sqrt\tau)$ since the actual vertical path stays bounded. Replacing the scattered trace by the total trace on the displayed part only adds a bounded trace and its integral. Indeed the total variation of $\mathcal Y$ there is $O(R e^{-1.4H})$, and the kernel derivative has modulus at most $C\tau$ since its two arguments have product $o(1)$. In particular the integral is $o(1)$ times the maximum modulus of $h$ on the path. No continuity in $z$ is used.

For the path to a bounded offset, write $v=v_c-s+i y$. Use the rectangles (14) of [the full-turn argument](any-number-of-nonzero-simple-poles.md), with $q_0=q/4$ in (7). Namely start with $\ell_0=R-1.5H$ and halve the scale until $L\le\ell_j<2L$ for a large fixed $L$. In
$$
          \ell_j/3\le s\le(1+q/32)\ell_j,\qquad |y|\le q\ell_j/32
$$
use horizontal lines avoiding the missed imaginary projections and vertical connectors in the overlaps avoiding the missed real projections, with $d_j=(1+q/4)\ell_j$. These disks are allowed by (8) and $H=qR+o(R)$. The lines give $\Re z\le H-qs/2$ there. Switch to a fixed disk containing these last rectangles and the desired bounded offsets at $0.7\ell_j\le s_f\le0.8\ell_j$, choosing $s_f$ outside both missed real projections. Move vertically there and then horizontally to the target on a good horizontal line. On the earlier path the positive rate divided by $\tau$ is at most $|\alpha|e^{-q L/6}+o(1)$. On the last horizontal segment the positive part of the limiting real exponent divided by $\tau$ is largest at the target by (7). By (10) and absorption of the integral, this proves (9) on all such horizontal lines with the additional $|\alpha|e^{-q L/6}$ error.

For targets on a good vertical line use a good horizontal line ending there within $o(1)$ of the desired height, then the short vertical segment. This gives the same bound by uniform continuity of the limiting rate. Surround any remaining target by a rectangle of good lines at distances $o(1)$, possible since both missed projections have lengths tending to zero in this fixed disk. The maximum modulus principle applies to $h$ throughout the rectangle. Letting $L$ increase proves (9).

We will also use a lower estimate with concentration on a single angle. Choose $|\theta_*|\le\pi/q$ with $\alpha e^{i\Im z_c+iq\theta_*}=|\alpha|$. Use precisely the path of Sections 4–5 of the full-turn argument, ending at real displacement $o(1)$ in a vertical segment with $y$ ranging from some $y_b\in[\theta_*-0.2,\theta_*-0.1]$ to $\theta_*+2\pi+0.1$. Its construction uses only (7)–(8) and gives a strict loss in the real exponent before this segment. On it the limiting normalized rate is $|\alpha|\cos(q(y-\theta_*))$ up to $o(1)$, with a single maximum by (8). Put $M_h=\max_{\rm path}|h|$. Then (10) gives
$$
                M_h\ge\exp((|\alpha|-o(1))\tau).                          \tag{11}
$$
The ratio $|h|/M_h$ tends uniformly to zero off any fixed neighborhood of $\theta_*$ on the segment and before the segment. A maximizing point $v_m$ therefore starts a whole positive turn on this segment, and its angle displacement is $\theta_*+o(1)$.

## 4. Reading the incident direction from a change after one turn

Use (5), (7) and (12) of the intermediate pole lemma. Their derivation does **not** require the coefficient condition (3) there. The finite history gives the same exit neighbor $C$ for both measured fields. Retain the notation $g,Q_B,I$ of that lemma. Along the maximizing path above, (5) there gives
$$
                         g=\epsilon h+o(M_h).
$$
Indeed the prefix contributes $\exp(o(\tau))$ by (8) there and the remaining reciprocal path has variation $O(R e^{-1.4H})$. Start (12) there at $X_m=e^{v_m}$ and use $n=1$. After division by $M_h$ the integral on its left tends to zero by dominated convergence, since $|J_s\,dC|\le C' d\theta$ on the turn. The endpoint value of $g$ divided by $M_h$ tends to zero, whereas the starting modulus divided by $M_h$ tends to one. Thus for
$$
 D_{B,n}(X)=\int_X^{X^{[n]}} I(-p(C(X)-b_B)(X-t))\,dQ_B(t)
$$
we have
$$
               \left|\sum_{B\ne C} D_{B,1}(X_m)\right|
                                 =(1+o(1))M_h.                             \tag{12}
$$

If $q<1/2$, (9) gives (4) of the intermediate pole lemma with $n=0,1$, since $\tau=o(e^{R/2})$. This is also true if $\tau/e^{R/2}$ tends to zero on a subsequence. Then (6) there contradicts the same maximizing turn, or directly all the integrals in (12) vanish. Therefore pass to a subsequence with
$$
               q=1/2,\qquad \tau/e^{R/2}\to\lambda>0
$$
using (8). For a disk of offsets on which $\Re(\alpha\zeta e^{w/2})<0$, the same inequality holds at $w-d$ and $w-d+4\pi i$ for every real $d\ge0$. By (9) the hypothesis (4) there holds for two turns. Section 4 there, **up to** its use of the coefficient condition, shows that each $Q_B$ is invariant under two turns, has no negative integral powers, and if it has an odd half-integral power then its highest such exponent satisfies (4) here. The polynomial part contributes nothing to (12).

Let $\mathcal B_\alpha$ consist of the indices with a nonzero one-turn transform (4) in [the turn lemma](detecting-a-turn-around-an-intermediate-pole.md). Those with zero transform contribute identically zero by Section 1 of that proof. Thus $\mathcal B_\alpha$ is nonempty by (11)–(12) and consists only of exceptional neighbors. Put $\kappa_B=-p(b_C-b_B)$ and define
$$
              L(w)=\max_{B\in\mathcal B_\alpha}
                         2|\Re\sqrt{\kappa_B\omega e^w}|.
$$
We claim
$$
                   L(w)\le\lambda|\Re(\alpha\zeta e^{w/2})|                \tag{13}
$$
at every fixed $w$. First bound the positive log of $|\sum_B D_{B,1}|$ at $X=e^{v_c+w}$, divided by $e^{R/2}$. Its upper limit is at most the right side of (13), locally uniformly in the sense of (9). To see this, transfer (9) from $h$ to $g$ via (5) of the intermediate pole lemma using the radial path there, stopping first at the radius $e^{-L_0}|X|$ for fixed large $L_0$. The early part costs $O(e^{-L_0/2})$ on this scale, and the limiting positive rate is nondecreasing on the outward part. Use the same detour on the left of (12) of that lemma for one turn. This time the two radial parts have **opposite** real limiting rates by $q=1/2$. On the inner circle use (8) there, with the same $O(e^{-L_0/2})$ cost. Kernel and length factors depending on $L_0$ have vanishing log cost on this scale. Send $L_0$ to infinity after the upper limit to obtain the asserted bound.

If (13) failed on an open disk, shrink it so one term is strictly largest with positive gap to the proposed bound and to all others. This is possible by the pairwise distinct nonzero $\kappa_B$. On this disk the saddle lower estimate (7)–(9) in Section 2 of the turn lemma gives, at a sequence of offsets, log modulus divided by $e^{R/2}$ equal to $L(w)+o(1)$ for that term. Section 3 there bounds the others with a strict loss, a contradiction. This proves (13).

At an offset where $\Re(\alpha\zeta e^{w/2})=0$, every term on the left of (13) must vanish. Hence for every $B\in\mathcal B_\alpha$,
$$
             2\sqrt{\kappa_B\omega}=t_B\alpha\zeta,
                 \qquad t_B\in\mathbb R,\quad |t_B|\le\lambda.
$$
On the other hand Section 3 of the turn lemma gives the upper bound $L(v_m-v_c)+o(1)$ for the scaled log modulus in (12). By (11)–(12) it is at least $\lambda|\alpha|-o(1)$. The offset has real part $o(1)$, so $\max_B |t_B|=\lambda$. We have proved that **some** exceptional neighbor satisfies
$$
                      4\kappa_B\omega=\lambda^2\alpha^2\zeta^2.            \tag{14}
$$
The centers, limits and second lift are common to both fields. Apply (14) to each on that same subsequence, allowing different maximizing paths, and divide. This proves (5) whenever an off-circle arc is reached.

## 5. Returning to the real obstacles

If (5) is impossible, no such arc exists. We recall the last step of Section 2 of the noncircular array theorem. If the competitor extends outside $D$, a last exit into the common unbounded exterior gives a boundary patch in the physical exterior. Equality of fields there follows from Rellich uniqueness. The patch contains a regular real analytic zero arc by the local planar Helmholtz nodal description applied to a nontrivial real part, and the other traces vanish there as well. Pull back through the exterior coordinate, avoiding the finitely many extra punctures. This contradicts the exclusion.

Otherwise the competitor is contained in $D$. At a contact with an original wall, the analytic continuation across the wall agrees with the competitor fields on the exterior side. In a small ball the competitor exterior on that side of its own boundary is connected. Hence the competing boundary patch is a common zero patch of the continuation. Unless the contact set is open in the original wall, this yields an off-circle arc in a collar. The contact set is closed, so every met wall is retained in full and encloses material by connectedness of the competitor exterior.

For a missed wall, start in the free collar and continue inside its first reflected tile toward the ordinary reflected infinity. Avoid the finitely many deleted points and critical points on the way, with a final inverted ray chosen so a signed exponential grows. The image is locally regular along the path, so first contact with competitor material before the endpoint gives a forbidden arc by the same boundary argument. Otherwise the path stays in free fluid and has finite physical length to its limiting point. The competing field and its first derivatives stay bounded, including at a limiting boundary point by $C^2$ boundary regularity. Differentiating the characteristic formula on the paired paths gives bounded traces by Gronwall as in Section 7 of the reflection construction. This contradicts the first-reflection growing exponential. Thus no wall is missed and $D'=D$. This proves the theorem.

**What worked.** The two radial parts of a turn have opposite limiting signed rates exactly at height ratio $1/2$. The upper bound from the zero equation and the lower bound at the trace maximum then determine the complex number in (14), including its magnitude. [Checks](check_several_disk_images.py) verify the scale and angle comparisons and the geometry on concrete rational examples.

**Scope.** The theorem requires the indicated rational parametrization of the true obstacle and conditions on its poles, first coefficients and neighbor values. It places no such condition on the competitor. A match in (5) alone produces neither a common zero arc nor a competing obstacle.
