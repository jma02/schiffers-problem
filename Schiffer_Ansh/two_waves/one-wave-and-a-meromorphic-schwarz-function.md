# One prescribed wave and a meromorphic Schwarz function

Let $D$ be a bounded sound-soft solid in the plane with connected exterior and finitely many disjoint regular analytic Jordan boundary curves. Suppose one meromorphic function $S$ on the exterior, continuous up to the boundary there, satisfies
$$
              S(z)=\bar z\quad(z\in\partial D),\qquad
              S(z)=\sigma z+O(1)\quad(z\to\infty).                        \tag{1}
$$
The orders and the number of its finite poles are unrestricted. Fix $k>0$. Identify a unit direction $d$ with a complex number of modulus one.

**Theorem.** Let $D'$ be any bounded admissible $C^2$ sound-soft solid with connected exterior.

1. If $|\sigma|<1$, then for **every single prescribed** $d$,
$$
   u^\infty_D(\hat x,d,k)=u^\infty_{D'}(\hat x,d,k)
                    \quad(\hat x\in S^1)\quad\Longrightarrow\quad D=D' .
$$
2. For **every** $\sigma$, equality of the two full complex patterns for any two distinct prescribed directions implies $D=D'$. Opposites are included.

For example, suppose the exterior is parametrized regularly and one-to-one on the closed unit exterior by a rational map $f$, with
$$
                 f(w)=a w+O(1)\quad(w\to\infty),\qquad
                 f(w)=b/w+O(1)\quad(w\to0).
$$
Then $S(f(w))=\overline{f(1/\bar w)}$ gives $\sigma=\bar b/a$. Thus one wave suffices for every such map **finite at zero**, and also when $0<|b|<|a|$. This imposes no restrictions at any other pole. The case $|b|\ge|a|$ cannot simply be discarded by an area bound on the Laurent coefficients at infinity.

For a concrete example take
$$
           f(w)=w+\frac{b}{w}+\frac{1}{10000(w-1/2)^3},
                          \qquad b=0\ \text{or}\ 1/4 .
$$
The divided difference of the polar terms has modulus at most $b+48/10000<1$ on the closed exterior, including the derivative on the diagonal. The function $S$ has a third-order pole at $f(2)$ and $\sigma=b$. The first assertion applies in both cases.

We use the [proof on the double](two-prescribed-waves-on-the-double-of-the-exterior.md), the [arbitrary order proof](rational-exteriors-with-multiple-poles.md) and the [proof for several segments](one-wave-near-several-collinear-segments.md). The new one-wave steps are the treatment of two opposite signed poles when only **one** characteristic trace has an incident term, and a quantitative estimate from just the two signs when **both** traces have incident or reflected terms. The second and third sections below concern the signs of a single measured field. Its physical conjugate is available at its zeros, with no information about the outgoing solution for the reverse illumination.

## 1. Reduction and finite poles of any order

Let $\Sigma$ be the compact double of the exterior, $\tau$ its antiholomorphic reflection, $P$ front infinity and $Q=\tau P$. Translate by a boundary point, removing the constant incident phase. Write $A$ for the extension of the translated physical coordinate using the conjugate of (1) on the back, and $B(t)=\overline{A(\tau t)}$. These are meromorphic by gluing across the boundary. The poles of $A$ are $P$, possibly $Q$, and points $s_j$ on the back of orders $m_j$. The poles of $B$ are the reflected list, with $r_j=\tau s_j$. At $s_j$, $B$ is finite and regular by exterior univalence. At $r_j$ the same is true of $A$.

If there are no $s_j$, the genus is zero. Indeed $A$ has degree one or $A,B$ have the same two simple poles. In the latter case cancel the pole at $P$ by a linear combination. A constant result would put the boundary in a line or a point, and a nonconstant one has degree one. In genus zero there is just one rim. Uniformize the front by the unit exterior with infinity fixed, extending to its double by reflection. The map is then $aw+b_0+b/w$, giving a disk or ellipse, covered by the [one-wave ellipse proof](../scratchpad/soft-ellipse-all-k.md). Henceforth at least one $s_j$ exists.

Delete $P,Q,r_j,s_j$ to form $E$. Use the two covering disks, and put
$$
 X=A(t),\quad Y=B(u),\qquad
 \alpha=ik\bar d/2,\quad\beta=ikd/2,\qquad \lambda=k^2/4.
$$
If $\sigma\ne0$ the diagonal at $P$ is
$$
           X=cY+\Delta(Y),\qquad c=1/\sigma ,                            \tag{2}
$$
where $\Delta$ is holomorphic at infinity and nonconstant by the additional poles. The signed exponents are $\pm(\alpha X+\beta Y)$. Use Section 1 of the double proof for the continuation and the off-diagonal arc if $D'\ne D$. Neither proof uses simplicity of the additional poles. The diagonal integral on compact paths has no division by either derivative. The comparisons between paths on the two halves use the native physical germ and changes with one small entire trace. The first-contact argument avoids a finite set of critical and exceptional values. It gives a simultaneous analytic arc for the field and its conjugate, and for any second field and its conjugate if measured.

We verify the changes required for pole orders $m_j>1$. Here a small trace at physical pole size $L$ is bounded by $\exp(C(1+\ell+\sqrt L))$ on bounded final angular windows, with compact prefix length $\ell$ including turns at cutoff circles.

* All compact access bounds in Section 1 of the double proof are unchanged. At $P$ horizontally and $Q$ vertically subtract the ordinary incident traces. When the other coordinate there is finite use the ordered primitives of the arbitrary order proof. When it has a simple pole the [small trace estimate](equal-pole-small-traces.md) applies since the diagonal is (2) or its exchanged conjugate. The reflected trace at $u=P$ in (2) differs on other determinations by small traces.
* At $s_j$ the native vertical trace along the back is regular, since $B$ is regular. At $r_j$ use the horizontal trace along the front. For the opposite trace and all changes use (2) of the arbitrary order proof. The terminal parameter can be chosen as the inverse $m_j$-th root of the pole coordinate. The two lengths in the ordered primitives on the final ray are $O(1+L)$ and $O(1)$, giving the same square root bound. This use of a single terminal ray after compact turns avoids a bounded-kernel assumption on shrinking circles around a multiple pole.
* In the finite-coordinate comparison at $u=s_j$ set $y=B(u)-B(s_j)$, $P_j(y)=A(u)$, so $P_j$ has order $m_j$ there. The vertical trace splits as a regular germ plus $M(0,y)$ with $M$ entire in $X$,
$$
                    M_{Xy}=-\lambda M,\qquad M(P_j(y),y)=0 .
$$
Indeed compare the access with the native back access by the loop decomposition in Section 1 of the double proof, starting at the boundary base. The changes with entire vertical trace contribute regular terms. For those with entire horizontal trace use rectangular integration from that base to the lifted $y$, which is entire in the first coordinate for each fixed second path and has zero diagonal on the simultaneous continuation. Their sum is $M$. The splitting is fixed before further turns, and the bound on compact $X$ disks at the cutoff circle after $n$ turns is $\exp(O(1+n))$ by the compact path bound. This verifies all three inputs preceding Section 1 of the [finite-coordinate proposition](repeated-poles-at-finite-coordinates.md), including its characteristic identity (4).

On the universal disk of the normalized common zero curve write $\xi,\eta$ for the lifted projections and $t,u$ for their values in $E$. As in Section 2 of the double proof the projections are inner. Center on the real arc so $u(\bar\zeta)=\tau t(\zeta)$ and $t(0)\ne u(0)$. For a fixed lift of $t=P$ let $H$ be its harmonic height. The measure representing $H$ is nonzero and singular.

In the cases of the theorem that measure is absolutely continuous relative to the sum over all second lifts of punctures. Here are the precise inputs.

* For $\sigma=0$ use the [one-wave fixed lift proof](one-wave-paired-lifts.md). The ordinary reflected comparison has $A$ simple at $P$, $B$ finite and nonconstant there, with any order of the first nonconstant term. The [one-wave separation proof](one-wave-original-reflected-end.md) is local in those coordinates. It also excludes the pair $t=u=P$ in this case.
* For $0<|\sigma|<1$ use Sections 2–4 of the [shared pole proof](fixed-lifts-with-shared-poles.md) with $|c|>1$. With two directions the omitted angle estimates and reductions for every $c$ are those listed in Section 2 of the double proof.
* In every case use the surface distance estimate and the bounded difference of height increments from Section 2 of the double proof, valid at every puncture irrespective of pole orders. On the first projection in a deep lift use any other puncture. For the second projection use the mean height bound at $P$. In passing to individual lifts replace the sum of truncated second heights by
$$
                     \sum_b m(b)(V_b-A_*)^+ ,
$$
where $V_b$ is the height of a specified second lift, $A_*$ the cutoff, $m(b)=m_j$ over $s_j,r_j$ and one otherwise. As in Section 1 of the arbitrary order proof the majorants still have summable central values, since the weights are bounded. The sum controls the log of the largest physical pole size up to an additive constant. This gives the stated absolute continuity, with no change to null sets.

The pair $u=Q$ is excluded by the two ordinary traces and [Section 4 of the all-scale comparison](affine-comparison-on-every-scale.md). The pair $u=s_j$ is excluded by the finite-coordinate proposition just verified. We next rule out $u=r_j$ with a single wave.

## 2. A single signed pair at two growing coordinates

Suppose that fixed lifts of $t=P$ and $u=r_j$ share nonzero measure. Only the horizontal trace has the incident term, and the vertical total trace is small. By Section 2 of the arbitrary order proof there is a sequence on fixed determinations with
$$
                 T=\sqrt{-\lambda XY}\to+\infty,\qquad
                 s=T/X\to s_*\ne0                                     \tag{3}
$$
and a convergent lifted log ratio. We need just one of the two sequences (5) there. To see that no second wave was used, the holomorphic half-plane coordinate for the second lift is multiplied by $m_j$, so that its real part agrees with $\log|Y|$ up to bounded error. The case of first-to-second density above one is excluded by a rotation making one signed horizontal exponential grow. The case below one is excluded by the [equal-density proof](equal-densities-at-two-growing-coordinates.md) with the inverse root estimates (4) of the arbitrary order proof, using one incident pole. At equal density the exclusion of a side circle in the log ratio in [Sections 2–3 here](every-ordinary-pole-requires-a-finite-coordinate.md) uses one favorable sign. Proper projection inside the resulting cylinder gives (3). These are all local steps on the specified lifts.

The angular formulas are those of [Section 1 of the incident pole comparison](different-poles-of-the-two-angular-integrals.md) with large parameter $2T$. The amplitude of sign $a=\pm\alpha$ is meromorphic in $\log s$ with the single pole term $a/(s-a)$ modulo an entire function of $\log s$. In particular neither amplitude is identically zero. Write
$$
             h=\alpha/s_*,\qquad
             p_\pm=1\mp(h+1/h)/2 .
$$
When both signs permit the angular estimate (3) of that comparison, distinct projected poles away from $0,2$ give a contradiction. Indeed if nonreal, the segment to one misses the other since their sum is two. If real take the lesser projection, using the negative ray convention in [the opposite-direction proof following (9)](opposite-waves-for-rational-exteriors.md) when necessary. We verify the exceptional configurations and the availability of the estimates.

* If $|h|<1$ both signs are allowed with both poles inside their respective circles. The two projections are distinct and different from $0,2$.
* If $|h|=1$ and $h\ne\pm1$, make a small outward bulge at each separated pole. If $h=\pm i$ both projections equal one. Here the two inverse values are reciprocal and distinct. Their locations as functions of $y=\log(s/s_*)$ are $1\mp(he^{-y}+e^y/h)/2$, with opposite nonzero derivatives at zero. Both pole terms are meromorphic. The [two poles lemma](two-poles-with-the-same-angular-projection.md) applies on the positive sequence (3), with $p=1$ and any $1<L<2$ in its notation. This supplies the contradiction missing from comparison of the two projected values alone.
* If $h=\pm1$ take first the pole opposite the saddle. Its regular angular estimate forces $\sqrt{2T}\log(s/s_*)$ to have a finite real subsequential limit by the scaled Hermite estimate in Section 2 of the incident pole comparison. For the other sign there is just one pole at the saddle. The [shifted-circle calculation (4)](equal-residue-at-zero.md) gives a nonzero multiple of $\int_0^\infty e^{-bt-t^2/2}\,dt$ with real $b$ for the limit after division by $e^{2T}$. The vertical trace is small and contributes only a regular term of order $T^{-1/2}$. Thus vanishing is impossible.
* Suppose $|h|>1$. For real $h$ one signed residue dominates since $|h+1/h|>2$. Otherwise choose a sign with $\Re(\pm h)\le0$. The contour enlargement in Section 1 of the incident pole comparison gives a regular angular estimate on a neighborhood of the limiting ratio in a small sector about positive $T$. Its amplitude vanishes at $s_*$ by Gaussian scaling. Take a small closed log-ratio disk centered there with no other zero and none on its boundary. The angular estimate gives no zeros on the side for all sufficiently large $|T|$. Proper projection of the common curve inside the cylinder now gives a sequence on any sufficiently close ray with the **same** limiting ratio $s_*$, since the amplitude must vanish at every limit. Choose a ray avoiding $\Re((\pm(h+1/h)-2)T)=0$ for both signs. A strict excess for either sign gives a dominant residue. In strict deficit for both signs the two angular estimates apply by the inversion contours of [Section 1 here](fixed-lifts-with-shared-poles.md). The pole angles stay separated from the saddle since $h$ is nonreal. The projected points are nonreal and distinct. The single pole comparison on this fixed ray gives the contradiction as in Section 3 of [the larger residue proof](large-residue-at-zero.md).

This excludes every $r_j$. In particular the theorem for $\sigma=0$ follows, since there is no second lift left to carry the measure of $H$.

For the **two-wave** conclusion with $\sigma\ne0$, the only remaining pair is $t=u=P$. Now apply Section 2 of the double proof from the shared pole comparisons onward. The local inputs are exactly (2), the small changes at these poles and the two signed pairs. This leaves only opposite directions with $c=d^2$. Sections 3–4 of the double proof settle that case using both illuminations. They need an additional puncture for a space of meromorphic functions, and the construction there prescribes its own pole orders independently of those of $A,B$. The needed absolute continuity and majorant hold with all the heights included as above. In particular we do not require any other pole to have order one.

## 3. The remaining pair for one measured wave

Assume $|c|>1$. At $P,P$ put
$$
 T^2=-\lambda XY,\qquad s=T/X,\quad s_{\rm d}=\frac{ik}{2\sqrt c},\quad
 R=s/s_{\rm d},\qquad h=\alpha/s,\quad j=-c\alpha s/\lambda .
$$
Then $R^2=cY/X$, $h=\sqrt c\,\bar d/R$ and $j=\sqrt c\,\bar d R$. Reversing signs negates both $h,j$. The two exponents up to a constant are $(h+1/h)T,(j+1/j)T$. Use the two inversions of [Section 1 of the shared pole proof](fixed-lifts-with-shared-poles.md) and the untranslated amplitude of [(4) here](large-residue-at-zero.md). The spectral singularities are $\alpha$ and $\beta/c$, with residue one and nonzero residue $\exp((\alpha-\beta/c)\Delta(\infty))$ in the angular differential. The second pole can have a logarithmic remainder. The corresponding formulas hold with both signs reversed.

We now prove a contact estimate. Use Sections 1–2 of the [contact argument](two-waves-for-all-rational-exteriors-with-simple-center.md) on the surface, precisely as in Section 4 of the [several segments proof](one-wave-near-several-collinear-segments.md). In the error $\mathcal E$ sum the heights over **all** punctures as in Section 2 of the double proof. The mean, majorant and comparison arguments there use only the distance bounds, bounded differences of height increments, the omitted angle estimate and absolute continuity already proved. Thus on a component of $H>A_1$, to prove $L\ge l(H-A_1)$ for a nonnegative superharmonic $L$ as in (13) of the several segments proof, it suffices to have $L\ge lH-O(1)$ at the selected points. They have fixed lifts, logarithms with arguments $o(H)$ and the near-affine comparison on arbitrarily large fixed disks, including selection with $L$ below any putative strict deficit as in (8) of the contact argument. The unequal-size estimates of [Section 2 here](simple-pole-at-zero.md) force slope one and comparable sizes by a bounded rotation to make the larger signed term grow. Consequently we can select any fixed phase of $T$ on these disks, with $K=|T|$, $\log K=H+O(1)$, compact access cost $\ell=o(H)$ and ratio changing by $o(1)$. We claim that for a suitable such phase we have
$$
                            \min_\pm|R\mp1|=O(K^{-1/20}).                  \tag{4}
$$


First $R$ tends to the set $\{1,-1\}$ by the final comparison of the shared pole proof. Indeed $|hj|=|c|>1$. For a limiting value of $h$ or $j$ with modulus greater than one, the sum of that value and its reciprocal lies outside $[-2,2]$. There is an open interval of simultaneous phase rotations for which the associated exponent is above $2|\Re T|$ by a linear margin. By [Section 2 of the simple pole proof](simple-pole-at-zero.md) this is impossible unless both moduli are greater than one and
$$
                               h+1/h=j+1/j
$$
at the limit. Otherwise we may avoid equality of real parts and a single residue dominates. Since $hj\ne1$ this forces $h=j$, as required.

Pass to a limit $R_0=\pm1$. Choose the square root convention and signed field so that for some fixed ray $T=K e^{i\theta}$, $|\theta|<\pi/2$, we have, writing $d$ for the signed direction,
$$
             \Re((w+1/w)e^{i\theta})>2\cos\theta,\qquad
                         w=\sqrt c\,\bar d/R_0 .
$$
Such a choice exists since $|w|>1$, and the sign can be reversed. Use the comparison points on this ray. For this sign both exponents are strictly above the background on a fixed small product of an angular interval and a log-ratio disk about $R_0$. For the **other sign** both are strictly below. Both limiting pole ratios of the other sign are $-w$, separated in angle from the positive ray, since negative real $w$ is impossible for the displayed inequality. Thus the other sign gives the angular estimate (5) of the larger residue proof uniformly in this neighborhood. For clarity, on each swept slit the real exponent has the form $A r+B/r$ between its endpoints. The pole endpoint has strict deficit and the circular endpoint has a strict angular gap. The maximum is bounded by the larger of zero and the endpoint values. This proves the requisite gap also for the logarithmic remainder. The small changes have the same saddle expansion with compact prefix factor $e^{O(1+\ell)}$ by the two inversions. The amplitude continues to its isolated horizontal pole since $|\alpha|\ne|\beta/c|$.

Choose two circles in $\log(R/R_0)$ as in Section 2 of the several segments proof, an outer one in a small fixed interval and an inner one of radius in $[K^{-1/20},2K^{-1/20}]$. That selection used the nonzero horizontal pole and $K^{o(1)}$ bounds on the number of zeros on a fixed disk. Here one uses a chain to that pole avoiding the distinct vertical singularity, exactly as in Section 2 of the shared pole proof. The excluded radial lengths are $K^{-1/10+o(1)}$, and on the remaining radii the regular saddle estimate excludes common zeros all the way out in the sector $|T|>K/2$.

If a selected point is in the annulus, fix its determination and project the full normalized curve there onto that sector by properness. The candidate limiting ratios are zeros of the other sign's amplitude, a finite list. At each candidate $h+1/h$ and $j+1/j$ differ, since equality forces $R^2=1$ and the annulus excludes both values. Choose a ray in the sector avoiding equality of the two real exponents at all candidates. At a subsequential limit on that ray both residues of the first sign are strictly above the background and just one is largest. Formula (5) and the horizontal estimate in Section 2 of the simple pole proof exclude vanishing. Thus the selected point lies inside the inner circle, proving (4).

Take the same local parameter $z_P$ of $\Sigma$ at $P$ for both projections. Since $A=a_1/z_P+O(1)$ and $B=b_1/z_P+O(1)$ with $a_1=c b_1$, (4) gives
$$
    |z_P(t)|,\ |z_P(u)|\asymp e^{-H},\qquad
             |z_P(t)-z_P(u)|\le C e^{-21H/20}.
$$
This is (14) of the several segments proof. Apply Section 5 there on $\Sigma$. To specify the transfer, (12) there for the majorant of $h_Q(u)$ uses only the bounded difference of increments for $P,Q$. The absolute mean bound for the error in (11) there follows from Section 2 of the double proof. Choose $N=1000(g+1)$ for genus $g$, so $(21/20)(N-2g)>N$. The vector estimate (15)–(17) works also for $g=0$, with residual degree zero and the space after imposing one more zero trivial. It gives $(h_P(t)-h_P(u))^+\le C\mathcal E$, and the reflected direction at $Q$. The two Taylor conditions on $\mathcal L(NP)\otimes\mathcal L(NQ)$ give an identical meromorphic relation by the same Jensen inequality. On the compact normalization one deletes also the fibers above all $r_j,s_j$ before taking the disk cover. At a cusp over $t=P$ the error is still of smaller order than its height by (9) of the double proof, including if the second projection tends to another puncture. The two fibers over $P$ must therefore agree with equal orders, and likewise at $Q$. The exponent $21/20>1$ gives matching leading terms at $P$. The harmonic function with opposite logarithms at $P,Q$ is regular at every additional puncture, so the final harmonic argument forces $t=u$. This contradicts the original arc and completes the proof.

**What worked.** A single wave gives both signs on the complex zero curve. In Section 2 the only collision of the two projections has two different meromorphic poles, with opposite derivatives after projection. In Section 3 the growing sign locates the limiting ratio, and the regular integral for the other sign supplies the circles needed to control the rate. The two-wave result uses the separation at arbitrary finite pole orders on a surface of any genus.

**Limitations.** When $|\sigma|=1$, a reflected pole at a coincident projection can carry a logarithmic remainder. The meromorphic two poles lemma from Section 2 does not cover that comparison. When $|\sigma|>1$, both limiting moduli in Section 3 can be less than one. Neither limitation affects the two-wave assertion. The hypothesis of a single meromorphic function (1) on the exterior remains essential to this argument. The [checks](check_meromorphic_schwarz.py) verify identities and parameter bounds only.
