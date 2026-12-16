# Two nonparallel waves when the rational exterior has a simple pole at zero of residue smaller than the leading coefficient

**Theorem.** Let $D$ be a planar sound-soft Jordan solid with exterior map
$$
 f(w)=a w+b+\frac{b_1}{w}+
        \sum_{j=1}^N\sum_{\ell=1}^{m_j}\frac{c_{j,\ell}}{(w-p_j)^\ell},
       \qquad 0<|b_1|<|a|,\quad 0<|p_j|<1 ,
$$
regular and one-to-one on the closed exterior in the sphere. Use distinct $p_j$ and $c_{j,m_j}\ne0$. Fix $k>0$ and any **two nonparallel** directions $d_1,d_2$ in advance. Then equality of the two full complex far fields with those of any bounded sound-soft solid $D'$ with $C^2$ boundary and connected exterior implies $D=D'$.

The [nonzero-pole theorem](rational-exteriors-with-multiple-poles.md) covers the separate case of no pole at zero. The only new case has $N\ge1$. We give the proof for that case. For $N=0$ one has an [ellipse](../scratchpad/soft-ellipse-all-k.md).

Write
$$
 X=A(t)=f(1/t)-f(1),\qquad Y=B(u)=\overline{f(\bar u)-f(1)},\qquad
   \alpha=ik\bar d/2,\qquad \beta=ikd/2,\qquad \lambda=k^2/4 .
$$
Use both signs of $(\alpha,\beta)$ for each direction by taking physical conjugates. Normalize incident terms at the base point, giving $e^{\alpha X+\beta Y}$. At $t=u=0$ the original diagonal in the lifted coordinates has the form
$$
             X=P(Y)=cY+\delta(1/Y),\qquad c=a/\bar b_1,\quad
             \delta_0=\delta(0),\qquad |c|>1,                              \tag{1}
$$
with $\delta$ holomorphic near zero. Indeed inversion of the simple pole of $B$ gives the expansion. The residue $b_1$ at zero can differ from the coefficient of $w^{-1}$ at infinity. We assume $|b_1|<|a|$ explicitly. The familiar area inequality for the coefficients at infinity alone would not imply it. For example $f(w)=w+2/w-2/(w-\epsilon)$ is univalent and regular on the closed exterior for small $\epsilon>0$, by the divided difference bound on $-2\epsilon/(w(w-\epsilon))$. The displayed family in the theorem includes $w+1/(4w)+1/(100(w-1/2)^2)$ by the same bound.

## 1. Reduction to the original pair of poles

Use the continuation and normalized curve in [Section 1 of the nonzero-pole proof](rational-exteriors-with-multiple-poles.md). The same off-rim arc reduction applies to $D'\ne D$. We specify the estimates needed because the two coordinates of the diagonal now have poles together at $0$ and $\infty$.

Call a trace small in $X$ if bounded by $\exp(C(1+\ell+\sqrt{|X|}))$ for compact prefix length $\ell$, counting extra turns at a cutoff circle, and likewise in $Y$. The [small trace proposition](equal-pole-small-traces.md) proves that the horizontal trace at $t=0$ and the vertical trace at $u=\infty$ are the incident traces plus small terms. At $u=0$ the vertical trace differs from the direct reflected one by a small term. On a fixed direct access this reflected trace grows at most exponentially in $|Y|$, by ordered primitives with the two simple poles, as in [Section 2 of the centered continuation proof](../scratchpad2/rational-centered-continuation.md). The same statements hold with roles exchanged. At all additional ends the proofs of (2) of the nonzero-pole theorem and of the splitting (3) in the [finite-coordinate proposition](repeated-poles-at-finite-coordinates.md) are unchanged. Indeed the compact continuation using the two spaces of germs with a small entire edge is independent of the pole orders. On those final rays just one coordinate has a pole.

Here are details of the fixed-lift reduction. The innerness argument of [Section 1 here](one-wave-inner-projections.md) uses only the ordinary exterior trace when the other projection stays compact. Thus the projected maps are inner and each lifted harmonic height on the parameter disk has a nonzero singular measure. Fix one lift of $t=0$ with height $H$, and apply the [fixed lift proof, Section 3](one-wave-paired-lifts.md) on each component over $H>A_0$. For the bounded means needed there use the *exterior* puncture $u=\infty$. In the notation of [Section 2 of the paired cusp estimate](paired-cusps-of-a-common-zero-curve.md) we have
$$
                  h_\infty(u)\le H+C E_0,\qquad
           \log |X|\le S_*(u)+C E_0,                                      \tag{2}
$$
up to additive constants. Here $h_\infty(u)=\log^+|u|$, $S_*$ is the sum of the truncated lifted heights over all punctures of $u$ with weight $m_j$ at $\bar p_j,1/p_j$ and one at $0,\infty$, and $E_0$ controls the log of the compact history lengths as in that estimate. For the first inequality if $|Y|$ dominates $|X|$ and the history costs by sufficiently large factors at $u=\infty$, the two small scattered traces give log cost $C(1+\ell+\sqrt{|X|}+\sqrt{|Y|}+\sqrt{|XY|})$, whereas a signed vertical incident exponent has real part at least $c_* |Y|$ before the horizontal contribution, by nonparallelism. For the second inequality use the horizontal growing sign, with the log cost after subtraction bounded by
$$
                   C(1+\ell+\sqrt{|X|}+e^{S_*}+\sqrt{|X|e^{S_*}}).
$$
This includes the exponential reflected trace at zero.

The first projection stays in one horoball and $H$ has bounded circular means on each component in its disk coordinate. Thus (2) and the Poisson comparison at $u=\infty$ give bounded means of the second projection distance by absorbing the logarithmic term of $E_0$ as in the paired cusp estimate. This gives an absolutely continuous majorant for $E_0$ and bounded means of every puncture height of $u$, using harmonicity of $\log|u-p|$ at omitted finite $p$. The summable majorants of the truncated heights and passage back to the original parameter disk in the fixed lift proof now apply to the second inequality of (2). Some fixed lift in the second coordinate shares nonzero measure with the chosen first lift.

The two ordinary exterior ends $t=0,u=\infty$ are excluded by the oscillatory estimate in [Section 4 of the all-scale comparison](affine-comparison-on-every-scale.md) with the two small scattered traces. At $u=1/p_j$ apply the finite-coordinate proposition. At $u=\bar p_j$ apply Sections 2–3 of the nonzero-pole proof, which only use the incident horizontal trace plus a small error, a small vertical trace, the two local pole charts and the common measure. It remains to rule out a common part at
$$
                              t=0,\qquad u=0 .                             \tag{3}
$$
Here both $X,Y$ have simple poles.

## 2. Comparing the two exponential terms

In (3) put $\sigma=c\alpha$, $\gamma=-\lambda/\sigma=\beta/c$. We detail the asymptotic comparison. The two exponents, apart from a constant in the second, are
$$
                      E_1=\alpha X+\beta Y,\qquad E_2=\gamma X+\sigma Y .
$$
For comparable large $|X|,|Y|$ put $T^2=-\lambda XY$ and set
$$
           h=\alpha X/T,\qquad j=\sigma Y/T,\qquad
                E_1=(h+1/h)T,\qquad E_2=(j+1/j)T .                         \tag{4}
$$
Thus $|hj|=|c|>1$. Use either continuous square root. Along sequences with fixed limiting phases and ratio of moduli, the background terms have upper log bound $2|\Re T|+o(|T|)$ if the previous turns cost $o(|T|)$. The first term can exceed this bound only for $|h|>1$ in the limit, in which case it contributes $e^{E_1}$. The second can exceed it only for $|j|>1$ in the limit, in which case, whenever $\Re E_2$ exceeds the bound by a fixed positive multiple of $|T|$, it contributes
$$
                       -e^{(\alpha-\gamma)\delta_0+E_2}(1+o(1)).           \tag{5}
$$
More precisely, for each term with limiting modulus greater than one the upper log bound is the maximum of the background and its real exponent, up to $o(|T|)$. These estimates are uniform on sufficiently small closed phase and ratio neighborhoods with the indicated strict margins.

We verify the statements. An individual field at the specified pair differs from one obtained by fixed direct accesses by a solution with two small traces. This is a comparison on a bounded interval of final angles. The previous turns can all be placed at cutoff circles. By the characteristic formula this difference has modulus at most
$$
             C\exp(2|\Re T|+C(1+\ell+\sqrt{|X|}+\sqrt{|Y|})) .             \tag{6}
$$
Indeed use compact prefixes at bounded physical coordinates and radial segments along $X,Y$ respectively. In each kernel the product under the square root is a real multiple in $[0,1]$ of $-\lambda XY$ plus $O(1+|X|+|Y|)$. The integral formula for $I_0$ gives the bound since $|\Re\sqrt{z+w}|\le|\Re\sqrt z|+\sqrt{|w|}$. Cauchy bounds the trace derivatives on the terminal segments. The compact initial pieces may equivalently be included by transporting the data to fixed terminal anchors. The bound also holds for differences of histories at the *same physical arguments* after a turn, by applying the small-trace assertion at each end with the opposite anchor fixed.

For direct accesses take an initial vertical coordinate $Y_0$ sufficiently far out in the chosen direction. Use $y=Y-Y_0$ and horizontal anchor $X=0$. The horizontal data are $e^{\alpha X+\beta Y_0}$ plus a small trace by compact transport. The horizontal derivative of the exponential in the characteristic formula contributes
$$
 \frac{e^{\beta Y_0}}{2\pi i}\oint e^{w X-\lambda y/w}
                           \frac{\alpha}{w-\alpha}\frac{dw}{w}
$$
on a circle enclosing zero and $\alpha$, as in (15) of the [trace formula](rational-exteriors-and-algebraic-arcs.md). Moving it to radius $\sqrt{\lambda |y|/|X|}$ crosses the pole precisely when $|\alpha|$ exceeds that radius. The circle itself costs $2|\Re\sqrt{-\lambda Xy}|$ in the log up to logarithmic factors, by maximizing the real part on the circle. At equality in the limit displace the radius by an arbitrarily small fixed relative factor and let that factor tend to zero. Then the pole exponent is also bounded by the background up to $o(|T|)$. This proves the first assertion.

For the vertical data $L(Y)=U(0,Y)$ use the transform
$$
                    H(v)=\int_0^\infty e^{-v y}L(Y_0+y)\,dy
$$
along the chosen ray, with its complex differential. Rotating the two coordinates oppositely reduces this notation to the positive ray. By the [equal-order Laplace test](../scratchpad2/equal-track-laplace-test.md), this continues along every path avoiding zero and $\sigma$, with
$$
       H(v)=\frac{-e^{(\alpha-\gamma)\delta_0+\sigma Y_0}}{v-\sigma}
                                     +O(1+|\log|v-\sigma||) .              \tag{7}
$$
Indeed start at $X_0=cY_0+\delta_0$, where the horizontal edge on the matching access is the plane plus a small trace. The pole coefficient at that anchor is $-e^{\alpha X_0+\beta Y_0}$. Transport to zero multiplies it by $e^{\lambda X_0/\sigma}$ by (2) of the centered continuation proof. This yields (7). The estimate applies on each fixed radial approach after a compact access. The same bound after removing the pole holds on a bounded interval of local arguments, by the integral equation (5)–(6) of the equal-order test, integrating the simple pole first to a radial point and then along a bounded-angle arc of that radius.

The vertical contribution including the constant anchor is the inverse transform of $e^{-\lambda X/v}H(v)$. This follows first on the initial ray by taking the Laplace transform of the characteristic formula, using the series for its kernel. We explain its contour estimate to account for the logarithmic term in (7). Choose a central direction of $y$ and tilt both ends of the inversion line slightly into the half-plane of decay for $e^{v y}$. At large $|v|$ the transform is $O(1/|v|)$ in a sector extending slightly past the two imaginary directions relative to $y$, by integration by parts on slightly rotated terminal rays with exponential bounds. This justifies the tilt by closing arcs, initially on the central ray, and the resulting integral continues to nearby angles by absolute convergence. For example on a connecting arc of radius $L$ centered at the original line's real intercept in rotated coordinates, the decay after removing the constant factor is bounded by $\exp(-c L |y|\theta)$ at angular displacement $\theta$ from the vertical.

In this sector move to the circular arc of radius $\rho=\sqrt{\lambda |X|/|y|}$ and the two radial tails to infinity at the tilted angles, chosen off the pole angle. Start with the inversion line far enough right to keep $\sigma$ to its left in rotated coordinates. When the pole is swept, slit along its radius from the circle to $\sigma$. The sector with the slit has a single determination by continuation from the outer arc. On the circle the real exponent is at most $2|\Re\sqrt{-\lambda Xy}|$. On the radial tails it has the form $A t+B/t$ for $t\ge1$ with $A$ strictly negative of order $|y|$ at comparable scales. It cannot exceed the larger of zero and its initial value. The integrals at infinity converge with the corresponding bound up to polynomial factors. If $|\sigma|/\rho\to1$, displace the radius slightly as for the horizontal term.

Along the slit use $v=t\sigma$, $\rho/|\sigma|\le t\le1$. Again the real exponent is $A t+B/t$, now with $A=\Re(\sigma y)$ and $B=\Re(\gamma X)$. Its maximum is bounded by the larger of zero and the endpoint values, since it is convex for $B\ge0$, increasing for $B<0\le A$, and negative otherwise. If the value at $1$ exceeds the background by a fixed linear margin, then $A>0$ and the pole angle is inside the swept sector. In fact for $|\sigma|>\rho$ and $A\le0$, a positive endpoint value has $B>0$ and the function decreases. With the strict margin the derivative at $1$ is positive of order $|T|$ and the maximum there is strict. The residue gives the main term in (5). The logarithmic remainder on the two sides costs $O((1+\log |T|)/|T|)$ relative to it, by integration near that endpoint. The small closing circle contributes only the residue in the limit. This verifies the second assertion, also when the pole is outside the tilted sector, since then $A<0$.

We will also need $|X|=o(|Y|)$. If $\Re(\sigma Y)\ge\epsilon |Y|$ and $\ell=o(|Y|)$, (5) dominates the entire field. In the vertical argument take a fixed small circle of radius below $\min(\epsilon/4,|\sigma|/2)$. Its log cost is at most $\epsilon |Y|/3$ for large $|Y|$ and the pole has a strict linear margin. The horizontal data and the small errors cost $O(1+\ell+|X|+\sqrt{|Y|}+\sqrt{|XY|})$ in the logarithm. In the reverse case $|Y|=o(|X|)$ a growing signed horizontal plane dominates for nonparallel directions by the exponential bound for the entire vertical trace after subtraction and the small horizontal remainder.

## 3. Locating the zero curve

Apply the [all-scale comparison](affine-comparison-on-every-scale.md) at (3) in $z=\log X$, $v=\log Y$. Both are simple charts. For a positive finite differentiation ratio $q$ of the two height measures at a common point we have centers with $\Re v_c=R\to\infty$, $\Re z_c=qR+o(R)$, imaginary parts $o(R)$, and on any fixed disk of the comparison
$$
                        z-z_c=q(v-v_c)+o(1).
$$
The two missed projections have length $o(1)$. The dominance assertions at the end of Section 2 imply $q=1$ and $|Y/X|$ bounded above and below at the centers. Otherwise one of the two unequal-size estimates applies on a subsequence. For the vertical growing sign, the two nonparallel directions give $\max\Re(\sigma Y)\ge\epsilon |Y|$ among the signed fields. The same holds for $\alpha X$ horizontally. All previous turns cost only $O(1+R)$.

Pass to a subsequence with $Y/X\to r\ne0$. On a fixed disk of radius $40$ every limiting simultaneous phase rotation is available along zeros with that same limiting ratio, by the missed-projection estimate. We claim $r=1/c$. In (4) fix a limiting square root so the limiting $h,j$ are fixed as the phase of $T$ varies. At least one has modulus strictly greater than one. For any $w$ of modulus greater than one, $w+1/w$ lies outside the real interval $[-2,2]$. Thus for an open interval of phases $\theta$,
$$
              \Re((w+1/w)e^{i\theta})>2|\cos\theta|.
$$
Use this for a term with modulus greater than one. If the other term also has modulus greater than one and the coefficients are different, choose such a phase avoiding equality of their real parts. The largest term then has a strict linear margin, contradicting the zero by Section 2. Hence both have modulus greater than one and $h+1/h=j+1/j$. Since $|hj|>1$ this gives $h=j$, or $r=1/c$.

Put $T=\sqrt{-\lambda c}\,Y$ from now on, with one fixed square root. For $X/Y\to c$, this differs from the corresponding root in (4) by $o(|Y|)$. For direction $i$ let $w_i=\alpha_i c/\sqrt{-\lambda c}$. Both limiting moduli for that direction equal $\sqrt{|c|}>1$. At least one $w_i+1/w_i$ is nonreal since the directions are nonparallel and $|w_i|>1$. Label that direction first. Choose the sign of the first field so it has a strict linear margin above the background at $\arg T=\pi/2$. Near this angle the other direction also has a sign with strict margin after a possible arbitrarily small fixed tilt. Indeed for a real coefficient its modulus is greater than two, so either side of $\pi/2$ permits this after choosing a sign. Choose a common tilted angle sufficiently close to $\pi/2$ and take zeros approaching it by the fixed-disk comparison.

At these zeros (5) and the horizontal contribution imply, for the two chosen signs,
$$
         \exp\big((\alpha_i-\beta_i/c)(X-cY-\delta_0)\big)=1+o(1).
$$
Taking log moduli gives $X-cY-\delta_0=o(1)$. Indeed $\beta_i=-\bar\alpha_i$ and the real-linear map $w\mapsto w+\bar w/c$ is invertible since $|c|>1$. Its two values at the nonparallel $\alpha_i$ give independent real linear forms. In particular $X=P(Y)+o(1)$.

## 4. From exponential closeness to exact coincidence

Let $U_+$ denote the first signed field just chosen and $U_-$ the other sign of the same field, continued on the two determinations. In the following argument we **fix one sufficiently far zero** from the last sequence and retain its actual lifts. Let $\mathcal S$ be a small angular sector about $\arg T=\pi/2$ containing the tilted angle, with a uniform strict margin for $U_+$. The tilted angle may be chosen as close to the center as needed. For $X=P(Y)+b$ with $|b|$ small, uniformly on this sector,
$$
 e^{-\alpha P(Y)-\beta Y}U_+(P(Y)+b,Y)
                         = e^{\alpha b}-e^{\gamma b}+o(1).                \tag{8}
$$
The coefficients agree because $P(Y)-cY=\delta_0+O(1/Y)$. The estimates of Section 2 are uniform from half the selected radius outwards as the selection tends to infinity. Indeed direct ray accesses can be chosen in a fixed angular range, with only $O(1+R)$ additional compact cost for the selected lifts, while the selected radius is exponential in $R$. Thus on a sufficiently small fixed circle about $b=0$ Rouché's theorem gives a unique simple zero $b(Y)$ on the whole truncated sector. It is holomorphic and includes the selected point. The other identities hold on this branch by the identity theorem from the normalized curve, since the local zero set of $U_+$ is a regular graph.

At $b=0$ the value of **either** field differs from zero by at most (6) with $2|\Re T|+O(1)$ in place of its first term. Indeed the matching diagonal determinations have exact value zero, and changing the determinations changes each trace by a small one. This comparison applies throughout every fixed bounded interval of lifted angles, using the matching simultaneous access for each point. By (8) and the derivative bound away from zero near its simple root, for a fixed $d>0$ we have
$$
                              |b(Y)|\le C e^{-d |T|}                       \tag{9}
$$
throughout a slightly smaller sector still containing the central ray. On this sector the opposite field $U_-$ on a fixed small $b$ disk has upper log bound $2|\Re T|+o(|T|)$ by Section 2, since both signed exponents have negative real parts. Cauchy's estimate and $U_-(P(Y)+b(Y),Y)=0$ now give
$$
               |U_-(P(Y),Y)|\le C e^{-d |T|/2}
$$
on a still narrower sector about the central ray.

In fact $U_-(P(Y),Y)=0$ identically on these determinations. On the half-plane $\Re T>A$ for a sufficiently large fixed $A$, this holomorphic function has modulus $\le C\exp(2\Re T+C\sqrt{|T|})$ by the diagonal difference bound. Multiply by $\exp(-2T-C'\sqrt T)$ with $C'$ large. The result is bounded and decays exponentially on the positive imaginary tail of the boundary line. A nonzero bounded holomorphic function on this half-plane that extends through its finite boundary points cannot do so. Map a nonzero interior point to the disk origin and use Jensen's formula and Fatou on the negative log after scaling the bound to one. The weight on the line is comparable to $(1+|\Im T|^2)^{-1}$, for which the negative log would have infinite integral. This proves the identity, which continues to the sector.

We include the final step because zeros on two very close graphs alone do not give equality of those graphs by the identity theorem. Suppose $b$ in (9) is not identically zero. Write
$$
         U_-(P(Y)+w,Y)=\sum_{n\ge0} a_n(Y) w^n,\qquad a_0=0 .
$$
On a narrower fixed sector and for large $|T|$, $|a_n|\le C e^{C|T|}\rho^{-n}$ for a fixed $\rho>0$. The mixed equation yields
$$
       (n+1)(n+2)P'(Y)a_{n+2}=(n+1)a_{n+1}'+\lambda a_n .                  \tag{10}
$$
Here $P'(Y)\to c\ne0$. The second identity divided by $b$, extended across its isolated zeros, is
$$
                      a_1=-\sum_{n\ge2}a_n b^{n-1}.                       \tag{11}
$$
For each positive integer $l$, (11) implies $|a_1|\le C_l e^{(C-ld)|T|}$ on a slightly narrower sector. To see this inductively, if the bound holds at $l$, (10) and Cauchy on fixed-radius disks give the same exponent for each of $a_2,\ldots,a_{l+2}$ on a smaller sector. Their contribution gains at least $d$ by (9). The tail from $n=l+3$ gains $(l+2)d$ relative to the initial bound. Start with $l=0$. The sector losses can be taken summable, leaving a fixed open subsector for all $l$.

Consequently $a_1$ decays faster than every exponential there. This persists at the opposite ray. For detail, rescale $T=L z$ on a fixed lifted annulus $1/2<|z|<2$ covering an angular interval from the central ray to the opposite ray, with margins. On compact subsets the continued coefficient is bounded by $\exp(C' L)$ by the original exponential bounds and the characteristic formula. On an initial fixed disk it is bounded by $\exp(-M L)$ for every fixed $M$ for large enough $L$. Use a finite chain of overlapping disks and the three-circles theorem. Each step bounds the log on a larger concentric disk by a fixed convex combination of the small-disk log and $C'L$, with strictly positive weight on the small-disk bound. The next small disk is inside that larger disk. The claim follows by taking $M$ arbitrarily large. But at the opposite ray $U_-$ satisfies (8) with signs reversed, so its $w$ derivative at zero has exponential growth with nonzero leading multiplier $-\alpha+\gamma$. This contradiction proves $b=0$.

Thus $X=P(Y)$ on an open branch, or $t=u$ by the local simple pole inverse. The identity continues on the normalized curve to the proposed off-rim physical arc, where $u=1/\bar t$, forcing $|t|=1$. This contradiction proves the theorem.

**What worked.** The residue condition ensures that at least one of the two exponentials is visible above the angular integral for some phase. Two directions then fix the constant displacement. The mixed equation (10) rules out a second branch exponentially close to the original one.

**Where this stops.** Only nonparallel directions are covered here. The condition on the residue at zero is essential to the growth comparison in this proof. The result does not address an arbitrary smooth wall or a multiple pole at zero.

[Checks](check_simple_origin.py) test the phase comparison, the transport coefficient, the angular margin and the derivative recurrence.
