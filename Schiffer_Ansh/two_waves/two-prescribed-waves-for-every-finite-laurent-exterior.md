# Two prescribed waves for every finite Laurent exterior

**Theorem.** Let $D$ be a planar sound-soft Jordan obstacle whose exterior is parametrized by
$$
             f(w)=aw+a_0+\sum_{r=1}^m b_r w^{-r},\qquad a\ne0,
$$
regular and one-to-one on $|w|\ge1$ including infinity. For every $k>0$ and every two distinct unit directions $d_1,d_2$ fixed in advance, including $d_2=-d_1$,
$$
 u^\infty_D(\hat x,d_i,k)=u^\infty_{D'}(\hat x,d_i,k)
       \quad\text{for all }\hat x\in S^1,\quad i=1,2
                  \quad\Longrightarrow\quad D'=D .
$$
Here $D'$ is any bounded admissible sound-soft solid with $C^2$ boundary and connected exterior. In particular it need not have any prescribed parametrization.

The [result for at most a simple pole at zero](two-waves-for-all-rational-exteriors-with-simple-center.md) deals with $m\le1$. Take $m\ge2$, $b_m\ne0$. The point of the proof is to turn a comparison of two measures at infinity into an exact circle equation for a real zero arc. The [Fourier commutator](../scratchpad2/finite-level-commutator.md) will then exclude that circle.

## 1. Continuation and a boundary observation

Use
$$
 t=e^{-z},\quad u=e^{-v},\quad X=f(e^z)-f(1),\quad
 Y=f^\#(e^{-v})-f^\#(1),\qquad f^\#(w)=\overline{f(\bar w)} .
$$
By the [centered continuation, Section 1](../scratchpad2/rational-centered-continuation.md), each total field and its physical conjugate, expressed in these coordinates, is holomorphic on all of $\mathbb C^2$ in $(z,v)$. Indeed the only deleted parameters are zero and infinity. Write $G$ for any such continuation. The physical slice is $v=-\bar z$ and the original wall has $z=v$. We have
$$
                      G(z+2\pi i,v+2\pi i)=G(z,v).                    \tag{1}
$$
Both sides agree on the open physical exterior in the real slice, where the field is single valued. This gives the identity by holomorphy.

Suppose there is a different match. By [the last-exit and interior-contact argument](rational-exterior-degree-two.md#5-comparison-with-the-competitor) there is a reached real analytic arc of common zeros in the physical slice with $\Re z\ne0$. To recall why, if part of $D'$ lies outside $D$, a last exit from $D'$ in the exterior of $D$ gives a wall patch by Rellich's lemma. For $D'\subset D$ the fields continue through the original rim. At contact they agree with the competing fields on the nearby fluid side. Either there is an off-rim patch or contact is open and closed on the rim, forcing equality by connected exterior. In the strictly contained case join the inner rim collar to a preimage of an interior point of $D'$ in $0<|w|<1$, avoiding the finitely many critical points. Such a preimage exists by rational surjectivity and exterior univalence. At first contact the local chart is regular and continuation gives the wall patch. In each case a nontrivial real quadrature supplies a regular analytic subarc by the local structure of Helmholtz zeros.

For the measure comparison delete also the regular parameter $1$ on each side. Use the disk covers of the thrice punctured sphere. In their product take the closed irreducible common zero curve through the lifted arc, normalize and take its universal disk $\mathbb D$, as in [the lifted curve construction](paired-cusps-of-a-common-zero-curve.md). Both disk projections are nonconstant. Use the logarithms determined by the arc. On $\mathbb D$ put
$$
                  h=\Re z,\qquad j=\Re v,\qquad l=z-v,\qquad
                  E=1+\log(1+|l|^2).
$$
In particular $h=-\log|t|$, $j=-\log|u|$ and $E$ is subharmonic.

We use the following fact on any conformally parametrized subdomain of $\mathbb D$, including the disk itself. **On almost every radius where both $t,u$ have limits on the sphere, the conformal map has an interior limit in $\mathbb D$.** In fact limits at punctures are exceptional. The corresponding projection into a covering disk must eventually stay in one lifted punctured neighborhood, tending to its point of tangency. There are only countably many such points, and a bounded nonconstant holomorphic function takes any specified radial boundary value on a null set. At two ordinary limits both covering projections converge inside their disks by using small evenly covered neighborhoods. The normalized curve then has a limit by properness over compact sets and finiteness of the fiber, since the cluster set of a path in a compact set is connected. Lifting in a final evenly covered neighborhood gives the assertion. For a proper subdomain such an interior limit lies on its boundary. On the original disk itself simultaneous convergence is thus impossible almost everywhere.

## 2. Estimates on one component at zero

For a specified lift at $t=0$ let $H$ be its positive harmonic height composed with the first projection. This is the real part of the half-plane coordinate normalized so $H=h+O(1)$ on the deep horoball, as in [the density bound](a-density-bound-for-a-higher-order-center.md). Take a component $\Omega$ of $H>A$ for a large fixed $A$. It is simply connected by the minimum principle. Use a conformal disk onto $\Omega$ about an arbitrary center $x$. All constants below are independent of this center, component and lift. Here
$$
                    h_0=\log|X|=h+O(1)=H+O(1)>0.
$$

We first prove, for circular means of any radius less than one in this conformal disk,
$$
       \langle(-j-h)^+\rangle\le (-j(x)-h(x))^+
                                      +C(1+\langle E^2\rangle).         \tag{2}
$$

Normalize the incident wave at $f(1)$ so its two signs are $\exp(\pm(\alpha X+\beta Y))$, with $\alpha=ik\bar d/2$, $\beta=ikd/2$. The other sign comes from the physical conjugate. Only one direction is needed in (2). Near $u=\infty$ put $y=\log|Y|=-j+O(1)$. Fix $L=10^7$. For large fixed $A_1$ and then sufficiently large $C_0$ we have the following facts.

* If $y>C_0 E$ and $y-h_0>A_1$, then $\arg(\beta Y)$ is within $1/8$ of $\pi/2$ modulo $\pi$.
* In this region with $y-h_0<A_1+2L$, the product $XY$ cannot be positive real.

Here both arguments of the field are on the physical exterior ends. The exterior single layer continues there with kernel a constant times the outgoing Hankel function of order zero at $k\sqrt{(X-\zeta)(Y-\bar\zeta)}$ for a bounded source coordinate $\zeta$ relative to $f(1)$. Use the incoming kernel for the conjugate. The number of extra half-turns of the square root is $O(1+|l|)$ by (1). Indeed one can first choose $\Im z$ bounded and then reach the second argument with $O(1+|\Im l|)$ turns in the exterior. The two-variable kernel formula agrees on the physical slice and continues along these paths, since neither factor vanishes. The logarithmic term in the order-zero Hankel function adds a multiple of $J_0$ linear in the number of turns. Thus the scattered part costs at most
$$
                C(1+|l|)\exp(C\sqrt{|XY|})
$$
in modulus. If the first fact failed, one plane would grow at least as $\exp(c|Y|)$ for $A_1$ large, impossible on increasing the two constants. In the second region the ratio of sizes is bounded above and below by fixed constants. At positive $XY$ the square root on the initial determination is $\sqrt{XY}+O_{A_1,L}(1)$ up to sign. The large positive argument estimates therefore bound the scattered parts by $C_{A_1,L}(1+|l|)|XY|^{-1/4}<1$ on increasing $C_0$. The planes have reciprocal moduli, which proves the second fact.

Apply the subharmonic calculation in [Section 3 of the fixed lift estimate](fixed-lifts-with-shared-poles.md). For clarity, on a circle let $B$ extend $C_0 E$ harmonically from the circle to its interior. Set $M=\max(h_0,B)$, $s=y-A_1-M$, using $s^+=0$ outside the $u=\infty$ chart. The angle $\theta$ in that calculation is the deviation in the first fact. Where its second angular term is active take
$$
                      \varphi=\arg(XY)-\pi-\theta,\qquad 0<\arg(XY)<2\pi .
$$
Its gradient is the conjugate gradient of $h_0$ and $|\varphi|\le\pi+1/8$. This choice works also if the angle of $Y$ changes determination between components. In the cited calculation $10^6+\theta^2+r\varphi^2$ is still at most $10^6+12$, the gradient bound $10N$ persists and the mixed term is bounded by $16(\pi+1/8)\sqrt r\,|\nabla h_0||\nabla B|/L$. Thus the same subharmonic function $F+M+B^2$ works, with $|F+\delta s^+|\le C$ for a fixed $\delta>0$. By the mean inequality,
$$
             \langle s^+\rangle\le s(x)^+ + C(1+\langle E^2\rangle),
$$
since $\langle M\rangle-M(x)\le\langle B\rangle$ by harmonicity and positivity of $h_0$. At the center $s^+\le(-j-h)^++C$, and on the circle $(-j-h)^+\le s^++B+C$. This proves (2). Keeping the negative part of **the sum** in (2) will be important.

Here is a useful elementary bound on any disk centered at $x$. For a holomorphic function $g$ and $p=1/2$,
$$
      \langle |g|^p\rangle
          \le C\big(|\Im g(x)|+\langle|\Re g|\rangle\big)^p.              \tag{3}
$$
Extend the positive and negative parts of the real part from the circle harmonically, add conjugates vanishing at $x$ and take their difference. Each nonzero summand $b$ maps to the right half-plane, with $|b|^p\le\sqrt2\Re(b^p)$. Apply the mean identity inside the circle and pass to the boundary by Fatou's lemma for the sum, restoring the imaginary constant. This proves (3).

Write $T=\langle E^2\rangle$. Since $h$ is positive, $j^-\le h+(-j-h)^+$. Equations (2) and $\langle|j|\rangle=j(x)+2\langle j^-\rangle$ give
$$
 \langle|h-j|\rangle\le C(1+h(x)+|j(x)|+T).
$$
Use (3) for $l$ and Jensen's inequality for the increasing concave function $\log^2(10+s)$ at $s=|l|^p$. It follows that
$$
 T\le C\log^2(10+|l(x)|+h(x)+|j(x)|+T)
   \quad\Longrightarrow\quad
 T\le C'\log^2(10+|l(x)|+h(x)+|j(x)|).                                  \tag{4}
$$
For the implication separate the case when $T$ exceeds the sum of the other terms inside the logarithm. In that case $T$ is bounded by a fixed constant.

Thus $j$ has bounded absolute means on this disk. Denote by $P_+,P_-$ the least harmonic majorants of $j^+,j^-$ here. Their measures are the mutually singular positive and negative parts of the signed representing measure of $j$. Indeed the Poisson integrals of those parts majorize $j^\pm$, and any positive harmonic majorant of $j^+$ has measure dominating both zero and the measure of $j$, and similarly for $j^-$. Formula (3) gives bounded $p$-means for $z,v$, hence finite radial limits almost everywhere by the Hardy space boundary theorem. By Section 1 almost every radius ends at an interior boundary point of $\Omega$, where $H=A$. Consequently $H-A$ has purely singular measure on this conformal disk. Also $E$ has a harmonic majorant $B_1$ with absolutely continuous measure, by (4) and weak compactness in $L^2$ of the boundary data on expanding circles.

## 3. Comparing the singular measures with coefficient one

We claim that on this same disk
$$
                               H-A\le P_+.                              \tag{5}
$$
This is where two directions enter.

For every lifted puncture $b$ at $u=0$ or $u=\infty$, write $V_b$ for its positive harmonic height on the original disk, using the second projection. On $\Omega$ let $p_b$ be the least harmonic majorant of $(V_b-A_2)^+$ with a common large cutoff. We have $p_b\le V_b\le p_b+A_2$ there. Moreover
$$
        \sum_{b\text{ at }0}p_b\le P_++C,\qquad
        \sum_{b\text{ at }\infty}p_b\le P_-+C.                           \tag{6}
$$
In fact the corresponding sums of the truncated functions differ from $j^+$ and $j^-$ by bounded amounts, using disjoint lifted neighborhoods and the cusp coordinates. Harmonic replacement on expanding disks and monotone convergence give (6) at every center.

First we show
$$
                     H\le C\Big(1+B_1+\sum_b p_b\Big).                   \tag{7}
$$
On a component of the reverse strict inequality, $\arg(\alpha X)$ is confined to within $1/8$ of $\pi/2$ modulo $\pi$. To check this, by (1) use bounded $\Im z$ and at most $C(1+|l|)$ turns for $v$. After subtracting the incident plane, the positive logarithm of the scattered modulus is at most
$$
           C'\left((1+|l|)^N+e^{h/2}+e^{m|j|}+e^{(h+m|j|)/2}\right)       \tag{8}
$$
for fixed $N$. For detail, integrate the characteristic formula with the traces at $X=0$ and $Y=0$, as in [the trace estimates (2)](a-density-bound-for-a-higher-order-center.md). The horizontal remainder has square-root growth in positive logarithm. Along the vertical path the total trace costs at most $C((1+|l|)^N+e^{m|j|})$ there, by the estimate at zero and the exterior layer at infinity. The same bound on compact accesses with cutoff turns follows from the ordered primitives on paths of length $O(1+|l|)$ on both sides, using the direct horizontal trace on the unit interior to continue to the vertical inner side. On the outer side one uses the layer directly. The subtraction of the vertical plane costs at most the same bound. The characteristic kernel and its derivatives on these paths add at most the square root of the product of the two maximal coordinate sizes times a constant, plus logarithmic terms from the lengths. One can use the integrated formula with trace values in place of trace derivatives. This proves (8). Since $E\le B_1$ and $|j|\le C+\sum p_b$, increasing $C$ in (7) makes (8) and $|\beta Y|$ together smaller than $|\alpha X|\sin(1/8)$ in the reverse region. One signed plane would then dominate outside the claimed intervals.

On each such component, simply connected by the minimum principle, the logarithm of $\alpha X$ has bounded imaginary part by continuity. In conformal disk coordinates its real part has bounded square means by equality of the mean squares of centered harmonic conjugates. So does $H$. The positive harmonic difference in the reverse of (7) therefore has absolutely continuous measure. The radial limits used in Section 2 still hold on this component, since $h$ and $P_++P_-$ are positive harmonic bounds for $|h|,|j|$. Thus almost every radial limit is at an interior boundary point in the original disk, still in $\Omega$ since $C>A$. There the difference is zero, a contradiction. This proves (7).

We detail the transfer between disks to preserve the constant in (5). By (7) the singular measure of $H-A$ splits as a sum of positive measures, one for each $b$, bounded respectively by $C$ times the singular measures of $p_b$. Indeed distribute in proportion to their densities relative to the sum. Write $L_b$ for their Poisson integrals. We have
$$
          \sum_b L_b=H-A,\qquad L_b\le H-A,\qquad L_b\le C V_b .
$$
Extend each $L_b$ by zero off $\Omega$ in the original disk. This is subharmonic by the bound $H-A$ at its interior boundary. Its least harmonic majorant on the original disk is bounded by $H$ and by $C V_b$. The **singular part alone** of this majorant still dominates $L_b$ on $\Omega$. Indeed an absolutely continuous positive harmonic function on the original disk stays absolutely continuous under conformal restriction. Approximate its density from below by bounded truncations, whose Poisson integrals stay bounded on restriction, with the remaining mass at the new center tending to zero. Now take singular parts of the domination on the conformal disk, using that $L_b$ is purely singular.

For $b$ at infinity the two original measures of $H,V_b$ have mutually singular singular parts. Here is the comparison for this case. If there is common singular mass, apply [the all-scale comparison](affine-comparison-on-every-scale.md) with [the allowance for absolutely continuous parts in Section 2](a-density-bound-for-a-higher-order-center.md). In the two simple physical logarithms $\log X,\log Y$ the centers have real parts $qR+o(R),R+o(R)$ with $q>0$ and imaginary parts $o(R)$ for the fixed lifts. On fixed disks the displacements have slope $q$ up to $o(1)$ with both missed projections of length $o(1)$. If $q\ne1$ rotate the larger coordinate by a bounded displacement to make a signed real exponent at least half its maximal size. The same applies for $q=1$ if the modulus ratio tends to zero or infinity on a subsequence. The first layer bound of Section 2 contradicts this, since $|l|=O(R)$ on the fixed disks. At bounded ratios use the modified projection $(\log X+\log Y)/2$ with $q=1$ to hit imaginary part in $\pi\mathbb Z$, taking a disk of radius $40$. Then $XY$ is positive real and the second layer bound tends to zero for both signs. This too is impossible. Thus $L_b=0$ for every $b$ at infinity.

For $b$ at zero, the [density bound at a higher order center](a-density-bound-for-a-higher-order-center.md) says that on the common singular part the measure of $H$ has density at most one relative to that of $V_b$. It applies to every lift here because the original map has no other poles. Hence the singular part of the majorant of the extension, dominated by $H$ and $C V_b$, is in fact bounded by $V_b$ with coefficient one. On restriction $L_b\le V_b\le p_b+A_2$, so the singular measure of $L_b$ is dominated by that of $p_b$. Summing and taking singular parts in (6) proves (5).

## 4. From the signed sum to finite limits of the difference

The positive part of the representing measure of $h+j$ on $\Omega$ dominates **twice** the measure of $H-A$. Indeed $h-(H-A)$ is bounded harmonic. By (5) the measure of $P_+$ dominates the measure of $H-A$, while the measure of $P_-$ is singular to that of $P_+$. Thus neither copy is canceled by the negative part of $j$. Evaluating the least majorant of $(h+j)^+$ at $x$ now gives, by (2) and (4),
$$
 \begin{aligned}
  2(H(x)-A)
     &\le h(x)+j(x)+\lim_{\rho\uparrow1}\langle(-j-h)^+\rangle_\rho\\
     &\le (h(x)+j(x))^+ + C\log^2(10+|l(x)|+|h(x)|+|j(x)|).
 \end{aligned}                                                         \tag{9}
$$
Every sufficiently large $h$ belongs to such a component. Thus (9) holds with $2h$ on the left on the whole original disk on increasing $C$. Exchanging the physical coordinates and conjugating, the same argument gives (9) with $-2j$ on the left and $(-h-j)^+$ in the first term on the right. Equivalently, use $(z,v)\mapsto(-\bar v,-\bar z)$, which preserves the collection of fields with their conjugates and the deleted parameters. For $h+j\ge0$ use the first estimate and for $h+j<0$ use the second. We obtain
$$
              (\Re l)^+\le C\log^2(10+|l|+|h|+|j|).                       \tag{10}
$$

We remove the two separate heights from the right side. Consider a component of
$$
                          h>1,\qquad \Re l>0 .
$$
It is simply connected by the minimum principle applied to both inequalities inside each Jordan curve. Parametrize it by a disk about any $x$. Both $z,l$ have positive real parts, so by (3) they have bounded $p$-means there. The same holds for $v=z-l$. Their finite radial limits and Section 1 give interior endpoints almost everywhere in the original disk. At those points either $\Re l=0$ or $h=1$, so that (10) implies
$$
                          \Re l\le C'\log^2(10+|l|)                     \tag{11}
$$
on this boundary almost everywhere. The right side of (10) has bounded square means on the conformal disk since $\log^4(10+s)\le C(1+s^p)$. Consequently $\Re l$ is uniformly integrable on circles. Passing to the boundary in its mean identity and using (11), Jensen and (3) for $l$ give
$$
 \Re l(x)\le C''\log^2\big(10+\langle |l^*|^p\rangle\big)
              \le C'''\log^2(10+|l(x)|),
$$
where $l^*$ denotes its radial values. The final constant is uniform since $\Re l$ is positive in this component. Exactly the same argument on $-j>1,\ \Re l>0$ uses $-v,l$. Elsewhere $\Re l\le2$. This proves (11), with a uniform constant, throughout the original disk.

On circles of that disk let $M=\langle(\Re l)^+\rangle$. Since $\langle|\Re l|\rangle=2M-\Re l(0)$, (3) and (11) imply
$$
                   M\le C\log^2(10+|l(0)|+M).
$$
Thus $M$ is bounded, and (3) gives $l\in H^{1/2}(\mathbb D)$. In particular $l$ has finite radial limits almost everywhere.

## 5. The second circle

On almost every radius let $l_*$ be this finite limit. The cluster set of $t$ along the radius is a connected compact set on the sphere. If it is a singleton, both $t$ and $u=t e^l$ have limits, exceptional by Section 1. Otherwise it has infinitely many points accumulating in $\mathbb C^*$. For every such finite nonzero cluster value $t_0$ take a subsequence with $t\to t_0$, and translate both logarithms by simultaneous periods so $z$ tends to a finite logarithm of $1/t_0$. By (1) we get a zero of
$$
                             z\longmapsto G(z,z-l_*) .
$$
The logarithms can be chosen in a common small chart near an accumulation point. Hence this function vanishes identically. For one nontrivial $G$ choose $z_0$ such that $G(z_0,\cdot)$ is nontrivial. The possible $l_*$ thus lie in the discrete zero set of $G(z_0,z_0-\cdot)$. Some single value occurs on a set of positive arc length. Boundary uniqueness in $H^{1/2}$ forces $l$ constant.

On the physical arc $l=2\Re z$ is real and nonzero. Write $r=\exp(l/2)\ne1$. The continued physical total field vanishes on all of $|w|=r$ by analyticity, and already vanishes on $|w|=1$. To check the last step even for an inner circle on which $f$ folds, put
$$
       U(s,\theta)=G(s+i\theta,-s+i\theta),\qquad w=e^{s+i\theta}.
$$
By (1) this is $2\pi$-periodic in $\theta$. On the physical exterior and hence by real analyticity for all real $s$ it solves
$$
        (\partial_s^2+\partial_\theta^2)U+k^2|w f'(w)|^2 U=0.            \tag{12}
$$
This identity requires no division by $f'$. The field is bounded for $s\ge\min(0,\log r)$ by exterior boundedness and compactness of the intervening cylinder, and is nonzero by the incident asymptotics.

Shift $s$ by the smaller endpoint, equivalently replacing $f(w)$ by $f(\min(1,r)w)$. We now have exactly equation (1) of [the Fourier commutator proof](../scratchpad2/finite-level-commutator.md) for a nonzero real quadrature of (12), with two zero endpoints $0,|\log r|$. Its proof from that equation onward uses only boundedness on the half-cylinder, the two zero traces, and the Laurent coefficients of (12). The highest shift is $m+1$ with nonzero coefficient proportional to $e^{-(m-1)s}$ after rotation. The unique continuation used there follows here from real analyticity. In particular no injectivity or regularity at the smaller level needs to be inferred. Sections 1–5 of that proof contradict these data for $m\ge2$. This finishes the proof.

**What worked.** Taking the negative part of $h+j$ before averaging retains the two contributions to its positive measure. Simultaneous periodicity then permits a bound depending only on $z-v$. Finite boundary values of that difference force a second level even though neither parameter is assumed to be a global graph over the other.

**What would fail.** Bounding the two negative parts separately loses one copy of the height in (9). Extra nonzero poles would also allow histories which (1) alone cannot remove. The argument does not settle arbitrary smooth true obstacles or the sound-hard problem. [Finite checks](check_laurent_levels.py) cover the signs in the height argument, the angle constants and the rescaled Fourier coefficient. The analytic implications use the proofs above.
