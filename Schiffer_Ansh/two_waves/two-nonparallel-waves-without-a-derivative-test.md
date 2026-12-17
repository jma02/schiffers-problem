# Two nonparallel waves without a derivative test

Let $G$ be the open exterior of $m\ge2$ disjoint closed disks in the plane, with infinity included. Suppose $f$ is rational, injective and regular on the closed exterior, $f(z)=az+O(1)$ at infinity, $a\ne0$. Let $D$ be the bounded solid with exterior $f(G)$, omitting infinity. Use the double $Z$ of $G$, with infinities $p_z,p_w$, and the reflected tiles of [the rational image theorem, Section 1](rational-images-of-several-disks.md). Keep just its first bullet on the poles. The finite poles of $f$ and $f^\#(w)=\overline{f(\bar w)}$ are simple, lie in open tiles and project to pairwise distinct points different from $p_z,p_w$. Delete all these projections and the two infinities to obtain $Z^o$. Call the former punctures auxiliary and the two infinities ordinary.

At a finite pole use the value $X$ of the physical map as large coordinate. For each disk with center $z_i$ and radius $r_i$, change parameter by
$$
 z\mapsto\bar z_i+r_i^2/(z-z_i),\qquad w\mapsto z_i+r_i^2/(w-\bar z_i)
$$
as appropriate and apply the physical map in the other plane. Write the resulting neighbor as $B(X)=b_B+c_B/X+O(X^{-2})$. Different neighbors may have the same $b_B$. For $p=k^2/4$ say $B$ is exceptional if
$$
 \sum_{n\ge0}\frac{(-pc_B)^n}{n!(\nu+1)\cdots(\nu+n)}=0
                  \quad\text{for some }\nu\in\mathbb Z+1/2 .              \tag{1}
$$

**Theorem.** Fix $k>0$ and two nonparallel unit complex directions $d_1,d_2$. Suppose a bounded sound-soft $C^2$ competitor $D'$ with connected exterior has
$$
 u^\infty_{D'}(\hat x,d_j,k)=u^\infty_D(\hat x,d_j,k)
                         \qquad(\hat x\in S^1,\ j=1,2).
$$
If $D'\ne D$, then at some finite pole there are three neighbors $C,B_1,B_2$ with **three distinct values**, both $B_j$ exceptional, and
$$
                \frac{b_C-b_{B_1}}{b_C-b_{B_2}}
                     =\left(\frac{\bar d_1}{\bar d_2}\right)^2 .           \tag{2}
$$
If each of these two selected values has just one exceptional neighbor, then $c_{B_j}>0$ and $k\sqrt{c_{B_j}}\in\pi\mathbb N$ for both.

In particular any nonparallel pair suffices for two disks at **every** frequency. In general the possible relative directions are finite, and the possible frequencies locally finite in $(0,\infty)$ by [the half-integer estimate](passing-through-one-intermediate-pole.md). No ordinary first coefficient has to be nonzero, or distinct in modulus from any other. For example take two unit disks with centers $0,6$ and
$$
                        f(z)=z+\frac{1/16}{z-1/4}.
$$
On the closed exterior the added term has Lipschitz constant at most $1/9$ by subtraction. The pole maps to $4$ by the first inversion, so it and the conjugate pole project to finite points in different halves. But $f'(0)=0$, and the ordinary first derivative test fails.

We prove the theorem by estimating *all* large ordinary ends together. In the earlier argument a specified direct end had to be isolated. Here we need to isolate just a pair consisting of a reflected ordinary end and a bounded final coordinate over an auxiliary puncture.

## 1. Comparing two fixed lifts

Suppose a regular real analytic arc of common zeros off the original walls is reached on an exterior or first reflected determination, away from the deleted points and critical points. Continue both fields and their physical conjugates on the product of disk covers of $Z^o$ as in Section 2 of the rational image theorem. Take the closed irreducible common zero curve through the lifted arc, normalize, and take its universal disk. Denote the projections to $Z^o$ by $P,Q$ and their disk lifts by $\xi,\eta$. Both are nonconstant. On the initial real arc $Q=\tau P$, where $\tau$ is the antiholomorphic reflection of $Z$.

Use the access bound $M\ge2$ from [the path estimates, Section 3](one-wave-pairing-of-all-ends.md), a fixed multiple of one plus the two smoothed distances from the base lifts in metrics cylindrical at **all** punctures. It bounds compact lengths, cutoff turns and crossing counts up to fixed factors. A final radial segment can be appended in either end. For an ordinary end write $T$ for the physical coordinate on the starting half. After a nonempty reduced list of $l$ reflections from that half the actual argument is bounded. For a signed incident term let $A,B$ be the coefficients on the starting and opposite halves. Thus they are $\alpha=ik\bar d/2,\ \beta=ikd/2$ in the appropriate order, or both negatives. Put $u_1$ equal to the limiting value after the first step. At $\Re(AT)\ge c|T|$ with fixed $c>0$, the contribution of that trace, including its terminal integral against a bounded opposite argument, is
$$
           (-1)^l e^{AT+B u_1}(1+O(\mathcal P(M)/|T|))                    \tag{3}
$$
when $|T|$ exceeds a sufficiently large polynomial in $M$. Here and below $\mathcal P$ denotes a polynomial bound which may increase. This follows from [the double comparison, Section 1](comparing-the-two-projections-on-the-double.md), using (6) and the compact bounds in Section 2 of the rational image theorem. For a fixed smaller rate $\gamma>0$ the upper bound in positive logarithm is $\mathcal P_\gamma(M)+\max(\gamma|T|,\Re(AT))$ up to an additive $O(\sqrt{|T|})$. Neither assertion uses a lower bound on a derivative.

Write $h=\log|T|$. Suppose the other projection is in a puncture chart with large coordinate $X$ and $j=\log|X|$, or set $j=0$ on the compact remainder. Uniformly on the reflected ordinary end,
$$
                 h\le j+C\log(2+M).                                        \tag{4}
$$
Indeed a signed wave gives $\Re(AT)\ge c|T|$ by nonparallelism. The other trace costs at most $\mathcal P(M)+C e^j$ in positive logarithm, including its kernel since the first actual argument is bounded. This uses the variable-history bound at auxiliary ends in Section 2 of the rational image theorem. If the opposite actual argument is large, the final integral on the last half of the first ray has relative bound
$$
             C e^j |T|^{-2}\exp(C e^j |T|^{-2})
$$
by the differentiated-coordinate estimate of [Section 2 of the path estimates](one-wave-pairing-of-all-ends.md). The earlier half and compact terms incur at most a polynomial in $M$ plus $C e^j$ in additional log cost by the square-root kernel bound on bounded first coordinates. The leading coefficient in (3) is independent of that argument because the first list is nonempty. Thus $|T|>C_1(e^j+\mathcal P(M))$ is impossible with sufficiently large choices. This proves (4).

Fix the two lifts now, the first reflected ordinary, the second auxiliary with bounded final coordinate. Let $H,V$ be the positive harmonic half-plane heights of the lifts on the parameter disk, normalized to differ from $h,j$ by bounded amounts deep in the charts. We claim the following alternatives.

* The representing measures of $H,V$ have a nonzero common singular part.
* On the simultaneous deep parts $H,V>a$ with fixed large $a$,
$$
                            h\le C\log(2+M) .                              \tag{5}
$$
The constants do not depend on either lift.

Take the component of $H,V>a$ containing an arbitrary point $x$ there. It is simply connected by the minimum principle for both heights. Map a disk conformally onto it centered at $x$. In this disk put $z=\log T,\ v=\log X$ on the chosen lifts. They have positive real parts. At a point $y$ here one can continue the accesses from $x$ by cutoff turns and radial segments, or use the distance definition, giving
$$
       M(y)\le C(2+M(x)+|z(y)-z(x)|+|v(y)-v(x)|).
$$
Indeed the lifted cylindrical charts are log half-planes. Also $h(x)+j(x)\le C(1+M(x))$. The circular means of $|z-i\Im z(x)|^{1/2}$ are at most $\sqrt{2h(x)}$, by taking the real part of the square root, and similarly for $v$. Consequently $\log(2+M)$ has a positive harmonic majorant with absolutely continuous measure and central value $O(\log(2+M(x)))$. In detail use the harmonic extensions of
$$
 C+\log\big((2+M(x))^2+|z-z(x)|^2+|v-v(x)|^2\big)
$$
on expanding circles. This function is subharmonic, its means satisfy the claimed bound by Jensen, and the data are bounded in $L^2$ for fixed $x$ by the half-power estimates. Take a weak limit.

Almost every radius has finite limits of both logs by these same Hardy bounds. Hence both covering projections have interior limits. Properness of normalization over compact subsets, finiteness of its fibers and lifting through a last evenly covered neighborhood give a limit on the interior boundary of the component in the original parameter disk. This is the radius argument of [the Laurent proof, Section 1](two-prescribed-waves-for-every-finite-laurent-exterior.md). Thus either $H=a$ or $V=a$ there. By (4) the absolutely continuous part of $H-a$ has mass $O(\log(2+M(x)))$ in the conformal disk. Its singular part is dominated by that of $V-a$, again by (4).

If that singular part is nonzero, its Poisson integral, extended by zero, is subharmonic on the original disk. It tends to zero at the interior component boundary by domination by both $H-a,V-a$. Its least harmonic majorant on the original disk is bounded by both $H,V$. This majorant has nonzero singular part since an absolutely continuous positive harmonic function stays absolutely continuous on conformal restriction. For the latter fact truncate its boundary density, noting that the positive remainder has central value tending to zero. This proves the alternatives by evaluation at $x$.

## 2. What a common singular part requires

We show that the first alternative forces (1)–(2) and the stated extra sine condition. This is a variation on Sections 3–4 of [the rational image theorem](rational-images-of-several-disks.md). There the first lift was direct. Here its leading exponential is supplied by reflection, while **both final arguments are bounded**.

Use [comparison on every scale](affine-comparison-on-every-scale.md) with [the allowance for absolutely continuous parts, Section 2](a-density-bound-for-a-higher-order-center.md). The log charts agree with the half-plane coordinates up to constants and exponentially decaying errors. The projections cannot simultaneously tend to interior points of the covering disks along a radius of the original parameter disk, by the normalization argument above. At a differentiation point of common singular measure the comparison supplies centers
$$
        v_c=R+o(R),\qquad z_c=qR+o(R),\qquad
        \Re v_c=R,\quad H_0=\Re z_c,\quad t=e^{H_0},\quad q>0 .
$$
On each fixed smaller fraction of $|v-v_c|<d$ for $1\le d\le(1-\epsilon)R$, the unavailable $v$ for
$$
                       z=z_c+q(v-v_c)+o(d)
$$
have projections of length $o(d)$ on both axes, uniformly for fixed $\epsilon>0$. These are actual common zeros. The cost of earlier turns at bounded offsets is $O(1+R)$ for the fixed histories. Rotate by a bounded offset to obtain fixed positive growth on the first side. The fixed auxiliary bound in Section 2 of the rational image theorem is $C(1+R+\sqrt{|X|})$ in positive log. Hence $H_0\le R/2+C$ by (3) and $q\le1/2$.

For clarity we give the changes to the trace comparison. Let $Y(X)$ be the last coordinate over the auxiliary pole, $Y'=O(X^{-2})$, and let $g(v)$ be the **total** trace there for a given signed field. In (10) of the rational image theorem keep the left side with trace $g$ and replace the horizontal argument of its kernel by the actual reflected argument less the anchor. The right side is the negative first contribution up to an additive $\exp(o(t))$ error. On the paths there one has $\Re v\ge1.4H_0$, $|T|\le Ct$, $|z|+|v|=O(R)$, length $O(R)$ in $v$, with start at $\Re v=1.5H_0$. The vertical prefix thus costs $O(1+R+e^{0.75H_0})$ in log, and the integral is bounded by $O(R e^{-1.4H_0})$ times the path maximum since both final arguments are bounded. The first contribution has log upper bound
$$
                      \max(0,\Re(AT))+o(t)
$$
by using the crude bound of Section 1 with arbitrarily small fixed $\gamma$ and then letting $\gamma$ decrease. On any part with $\Re(AT)\ge c t$ its modulus is $(1+o(1))|\exp(AT+B u_1)|$ by (3). These are precisely the upper estimate and the single growing lower estimate needed in the polygonal paths and maximum principle of Section 3 there. In particular along a subsequence with $e^{i\Im z_c}\to\zeta$,
$$
         t^{-1}\log^+|g(v_c+w)|\le \max(0,\Re(A\zeta e^{qw}))+o(1)
$$
locally uniformly. On the final vertical segment in that proof the normalized exponent is $|A|\cos(q(y-\theta_*))$ up to $o(1)$, with $\theta_*$ chosen to maximize it. The integral is $o(1)$ times the path maximum, so the maximum has log at least $(|A|-o(1))t$ and is concentrated within $o(1)$ of that angle in the sense of (11) there. The argument uses no fixed phase of the multiplier in (3).

All subsequent turn computations involve only the auxiliary trace. Apply Section 4 there with [the grouping by values, Sections 1–3](coincident-neighbor-values-at-a-pole.md). More explicitly the changes are summed over equal $b_B$ and the exit value $b_C$ costs only $O(1+R)$ in positive log. The maximizing turn and the small-window estimate force $q=1/2$ and, after extraction, $t/e^{R/2}\to\lambda>0$. Two turns in a nongrowing disk give the polynomial and odd Laurent decomposition (4) of the grouping proof. The maximal nonzero group has
$$
                -4p(b_C-b)=A^2 a_*^2,\qquad
         a_*=\lambda\zeta/\lim e^{i\Im v_c/2}\ne0
$$
with the same $a_*$ for all fields. The resolvent identity (8) of that proof forces an exceptional member in this group. Divide the two equations, interchanging the two groups if the starting half gives the reciprocal ratio. This proves (2). The groups differ because the directions are nonparallel.

For the last assertion, put $S=e^{v/2}$. With just one exceptional member per maximal group the odd part satisfies the vanishing change at that member by the same resolvent identity. Use Sections 1–3 of [the sine test](sine-test-at-an-intermediate-pole.md). In a common growing disk the vertical leading term is $e^{A a_* S} S^n(K+o(1))$, $K\ne0$, for each signed field. The only changes to the segment estimate are that the last opposite argument is bounded, improving its kernel bound, and the first contribution is kept separately as (3). Taking logarithms at available zeros gives
$$
           A(T-a_* S)=n\log S+b+2\pi i m'+o(1)
$$
with a fixed constant $b$ and integral $m'$. The difference after division by the two coefficients lies, up to $o(1)$ and a fixed constant, in a discrete lattice. Subtracting at an initial available offset and varying the offset over the disk forces $n_1/A_1=n_2/A_2$ by continuity, so both integers vanish. Thus (1) holds at $\nu=1/2$ by the leading half-power calculation, giving the stated sine condition.

## 3. A single family of Dirichlet means

Assume henceforth the necessary conditions of the theorem fail. In particular (5) holds for every pair of lifts of the indicated kinds, in either order.

Take the component about a fixed parameter origin inside **all** cuts at log height $H$ for both projections, and a parameter circle near radius one. Use log height $\log|T|$ at either ordinary end and $\log|X|$ at every auxiliary end, each cut off smoothly to zero on the compact part. Write brackets for harmonic measure means at the origin. We let $H\to\infty$ through regular levels. As in [the branching proof, Sections 1–3](one-wave-three-or-more-disks.md), the artificial circle can have mass $o(1)$ since the sum of the lifted radial functions diverges almost everywhere on radii, their mean is $O(1+H)$ and the circle measure is dominated by normalized angle. The path bound gives
$$
                          \langle M^s\rangle\le C_s(1+H)^{3s}
                                   \qquad (s\ge1).                        \tag{6}
$$
These estimates extend to the additional punctures as in Section 2 of the rational image theorem. For either projection the means of any two puncture heights differ by $O(1)$, by subtracting a harmonic function on $Z^o$ with the two opposite logarithmic singularities, obtained by the compact Poisson equation. Thus for $L_P,L_Q$ the sums of just the two ordinary heights on the respective projections,
$$
                  \langle L_P+L_Q\rangle\ge c_0 H                         \tag{7}
$$
for some $c_0>0$. Indeed the sum of all heights for the two projections is at least $H$ except on the artificial circle.

We only require the short-list bound (5) of the branching proof, valid also for **two** disks. The integer cover is defined by counting passages through one chosen seam and returning across a different seam. The real harmonic function on this cover has bounded gradient in the punctured hyperbolic metric, since its differential is smooth on the filled surface. Use disjoint transition annuli avoiding its isolated zeros for each of the finitely many punctures. The convex function estimate there bounds the mean of the sum of the heights supported on tiles of depth at most $l$ by $C(l+1)\sqrt{1+H}$. This uses no return estimate.

Discard sets of mass $o(1)$ as follows. Take $M\le H^5$ by (6). At either projection discard any height at least $H^{3/4}$ on tiles of depth at most a fixed $l_0$ greater than every pole depth, by the preceding bound. Thus, at any remaining point with
$$
                        \max(L_P,L_Q)\ge 2H^{3/4},
$$
a large ordinary coordinate $T$ is reflected. By (4) the other projection has height at least $H^{3/4}$, so also has a long list and bounded final coordinate. An auxiliary puncture there contradicts (5). We are left with two reflected ordinary coordinates $T,S$.

We check the needed uniform conclusion
$$
                \text{same ordinary puncture},\qquad |S-T|\le C.          \tag{8}
$$
Rotate so a direction giving absolute real rate at least $c\max(|T|,|S|)$ at the larger end is 1, and choose its growing sign. The two physical charts are rotated by the corresponding phase or its conjugate, according to their halves. On these charts $A=B=\pm ik/2$. By (3) and the crude bound both signed real rates are at least $c'\max(|T|,|S|)$ and differ by $O(1)$. The zero equation gives $S=T+C_*+O(\mathcal P(H)/|T|)$, choosing the logarithm of the ratio of the two leading coefficients with the appropriate integral period. Initially only $\Re(A C_*)=O(1)$ is known.

Use the simple graph argument of [the double comparison, Section 2](comparing-the-two-projections-on-the-double.md). To include large imaginary periods, take $T$ forward in a small cone around the direction of maximal signed growth, starting at the given point. Both $T$ and $T+C_*$ have signed growth at least a fixed multiple of the initial size plus the forward distance. Their moduli are bounded above by another such multiple, since $|C_*|=O(|T_{\rm initial}|)$. On a small fixed tube around this graph only bounded extra turns occur. In (3) the divided equation is $1-e^{A(S-T-C_*)}$ up to an error bounded by $\mathcal P(H)$ divided by the new size. Rouché gives a unique simple root in each fiber, through the chosen common zero. All identities persist on the graph by analytic continuation. At infinity on it the other direction forces equal starting halves by comparing slopes on interior rays. For the two directions the resulting real equations are
$$
                   \Re(A_j C_*+B_j(u'_1-u_1))=0,\qquad j=1,2 .
$$
The coefficients $A_j$ are independent over the reals and the first targets range over a finite set. This proves (8) after undoing the rotation.

## 4. A compact equation and the real walls

Use products of meromorphic functions on $Z$ of pole order at most $N$ at the two ordinary punctures, with no other poles. Their span on $Z\times Z$ has dimension $(2N+1-g)^2$ for large $N$ by Riemann–Roch, with $g$ the genus. At each of the two ordinary diagonal pairs set $s=1/T,\ t=1/S$ and require the expansion of $(st)^N F$ for an element $F$ of this span to have zero coefficients for
$$
                 s^i(t-s)^j,\qquad i+2j<b=\lfloor 12N/5\rfloor .
$$
This costs at most $b^2/4+O(b)$ conditions per pair. The total is less than the dimension for large $N$, so choose $F\ne0$. Everywhere on our disk
$$
                      \log|F(P,Q)|\le N(L_P+L_Q)+O(1).
$$
At points of (8) the bound improves to $(2N-b)L_P+O(1)$ by the convergent expansion and $t-s=O(s^2)$. There $L_Q=L_P+O(1)$. The other points contribute at most $o(H)$ to the upper bound, by the discarded mass and the $2H^{3/4}$ cutoff. Thus (7) makes the upper bound on the mean tend to $-\infty$. The pullback vanishes identically. Indeed if it has only a finite-order zero at the parameter origin divide it out in the mean inequality. All averaging boundaries stay outside a fixed smaller disk so this costs $O(1)$.

Take the compact normalization of the irreducible curve through the germ in this zero divisor. The two projections, still denoted by $P,Q$, are finite and surjective. The field identities continue on it along all paths avoiding the puncture fibers. At **each** point over an ordinary puncture of $P$ arrange a long reduced list there and, if $Q$ also tends to a puncture, a list longer than $l_0$ there as well. The loop argument of Section 3 of the double comparison works unchanged. Take powers of paths going out through one seam and back through another, avoiding the additional finite forbidden values and branch values, so they lift to closed loops. First lengthen the second list, then the first. On the second projection the latter loop either has empty reduction or the powers of its reduced even word have unbounded length by cyclic reduction. The last crossing for $P$ can be taken through any specified seam.

On a terminal meromorphic approach along a ray, $M=O(1+\log |T|)$ by the cylindrical metric. A compact second value contradicts (4), and an auxiliary one contradicts (5). For use of (5), lift the path on the compact normalization back to the original parameter disk. Indeed along the path the pair of covering projections stays on the original analytic component by continuation, with a lift to its normalization by the nonconstant curve germ, and then to its universal cover. The disk distances used for $M$ refer only to the two covering projections. The same argument with projections exchanged gives equality of the two ordinary fibers as sets.

Section 3 of the double comparison now gives $P=Q$. To recall why, the two reflected ordinary expansions agree in pole order and leading term after rotating one wave to direction 1, by signed growth on rays. The second wave forces the same half. The difference $S-T$ has no pole, again by (3) on growing rays. Its limit $C_q$ satisfies the two real equations following (8), hence $C_q=\overline{u'_1-u_1}$. Since the two halves agree, the two sets of possible first targets agree. Allowing every first step of $P$ shows translation by $\overline{C_q}$ maps this finite set into itself. Thus $C_q=0$. A differential on $Z$ with principal parts $dT$ at both infinities, no other poles and purely imaginary periods has equal pullbacks. Their difference is holomorphic with purely imaginary periods, hence zero by compactness. A common local primitive near either infinity has a simple pole, and its difference on the two projections is constant tending to zero. Its reciprocal is a coordinate, proving equality locally and then globally.

This puts the real arc on a seam since $Q=\tau P$ there, a contradiction. Finally Section 5 of the rational image theorem gives equality of the physical obstacles. A last exit outside the true solid or a partial contact with a wall gives the forbidden analytic arc by Rellich uniqueness and local continuation. For a missed component follow a regular path in the first reflected tile towards the reflected ordinary infinity, avoiding the finite punctures and critical points. First contact before the endpoint gives the same arc. Otherwise the bounded competing field and gradient on the finite-length physical path bound the two traces by the characteristic formula and Gronwall, contradicting the first reflected growing exponential. This last argument requires no nonvanishing derivative at the limiting point.

**What worked.** Isolating a pair on the intersection of two lifted end neighborhoods makes the boundary cost logarithmic in access length. The ordinary height can then be averaged without isolating a direct lift. The two possible diagonal pairs cost fewer conditions than all four ordered pairs, even with just second order contact. [Checks](check_two_nonparallel_waves.py) cover the example, counts, phase equations and exceptional angle test.

**Limits.** This proof uses nonparallelism to force a growing sign at every angle and to fix the translation. It does not handle opposite directions or general exterior maps. Satisfying the necessary pole tests supplies no counterexample.
