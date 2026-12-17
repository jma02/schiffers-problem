# Two prescribed waves for all rational exteriors with at most a simple pole at zero

**Theorem.** Let $D$ be a planar sound-soft Jordan obstacle whose exterior map $f$ is rational, regular and injective on the closed unit exterior on the sphere, with a simple pole at infinity. Suppose $f$ has at most a simple pole at zero. There is no restriction on the orders or the number of other poles. For every fixed $k>0$ and **every** pair of distinct incident directions $d_1,d_2$ fixed in advance, including opposites,
$$
    u_D^\infty(\hat x,d_i,k)=u_{D'}^\infty(\hat x,d_i,k)
      \qquad(\hat x\in S^1,\ i=1,2)\qquad\Longrightarrow\qquad D=D'
$$
for every bounded admissible $C^2$ sound-soft competitor with connected exterior.

When $f(0)$ is finite use the [return to infinity](returning-to-infinity-for-rational-exteriors.md). When the two directions are nonparallel use the [nonparallel theorem](two-nonparallel-waves-for-every-simple-center.md). For a simple pole with residue $b_1$, write $a$ for the leading coefficient of $f$ at infinity. The [smaller](opposites-at-zero.md), [larger](opposite-waves-past-the-second-branch-point.md) and [equal](opposite-waves-for-equal-pole-moduli.md) modulus results leave just
$$
             d_1=d,\qquad d_2=-d,\qquad c=a/\bar b_1=d^2                 \tag{1}
$$
in complex notation. We prove uniqueness in this case.

The [returning graph](a-returning-analytic-graph-on-the-exceptional-line.md) has contact $u=t+O(t^2)$ at zero. Existence of such a graph on some determinations does not directly give an estimate for all the approaches on the disk of the continued curve. We will obtain the order two in a harmonic inequality there. We use the local estimates behind the graph, so the proof does not require a uniform radius of convergence for those graphs.

## 1. What must be estimated on a deep component

Suppose a distinct match exists. Use the [necessary graph proof](a-necessary-graph-on-the-exceptional-line.md) through its selection of the fixed lifts. We recall the setting and the measure assertion we need. Put
$$
        X=A(t)=f(1/t)-f(1),\qquad Y=B(u)=\overline{f(\bar u)-f(1)} .
$$
There is at least one nonzero finite pole, since otherwise the derivative vanishes on the rim in (1). Let $\xi,\eta$ be the inner projections of the disk covering the normalized common zero curve, into the two covering disks of the sphere with the poles of $A$ and $B$ deleted. The projected parameters $t,u$ downstairs are holomorphic and nonvanishing on the original disk. Center that disk on the real off-rim arc. We have $u(\bar\zeta)=1/\overline{t(\zeta)}$ by reflection, and $t-u$ is nonzero at the center.

For any fixed lift of $t=0$ write $H$ for its positive harmonic height pulled back to the disk, and for the lifts of $u=0$ use $V_b$. The heights are Poisson kernels scaled to equal log reciprocal modulus of the standard local puncture coordinate on the indicated lift. In particular $H=h_0(t)+O(1)$ on its deep horoball, where
$$
                h_0(v)=\log^+(1/|v|),\qquad h_\infty(v)=\log^+|v|.
$$
The measures of $H,V_b$ are singular by innerness. We need **absolute continuity** of the measure of $H$ relative to the sum of the measures of $V_b$. Indeed the omitted angle argument of Section 1 of the necessary graph proof supplies (7) of [the fixed lift proof](fixed-lifts-with-shared-poles.md). Its Sections 3–4 give absolute continuity relative to all second ends. The two ordinary exterior ends are separated by [the oscillatory comparison](affine-comparison-on-every-scale.md), the finite coordinates by [the repeated pole argument](repeated-poles-at-finite-coordinates.md), and the additional growing ends by Sections 2–3 of [the arbitrary order argument](rational-exteriors-with-multiple-poles.md), as in [the reduction for opposite waves](opposites-with-large-residue.md). These exclusions use the small horizontal remainder at zero, the corresponding estimate at vertical infinity and the additional end bounds, all unchanged in the simple center case. This leaves only the $V_b$.

Use
$$
 \begin{split}
   D_1&=\log\frac1{1-|\xi|^2},\qquad D_2=\log\frac1{1-|\eta|^2},\\
   E&=1+P_1(\xi)+P_2(\eta)+\log(2+D_1+D_2),\\
   \mathcal E&=1+P_1^{[2]}(\xi)+P_2^{[2]}(\eta)
                    +\log^2(3+D_1+D_2+h_0(t)+h_0(u)).
 \end{split}
$$
Here $P_i$ are the harmonic bounds for compact path lengths and $P_i^{[2]}$ the Poisson integrals of their squared boundary densities as in [Section 2 of the pole count](two-waves-and-one-double-exterior-map-pole.md). On original circles about the chosen center,
$$
 M=\langle h_\infty(t)\rangle\to\infty,\qquad
 \langle h_0(t)\rangle,\ \langle h_0(u)\rangle,\ \langle h_\infty(u)\rangle
                      = M+O(1),\qquad \langle\mathcal E\rangle=o(M).       \tag{2}
$$
These mean facts use just the omitted punctures, reflection, innerness and the Poisson comparison of Section 4 there.

Fix a component $\Omega$ of $H>A_*$, with a sufficiently large common cutoff. It is simply connected by the minimum principle. Use a conformal disk onto $\Omega$ centered at any $x\in\Omega$. In this section use brackets on that disk. Write $Q$ for the least harmonic majorant of $h_\infty(u)$ there. We first claim
$$
                 Q(x)\le h_\infty(u(x))+
                   (H(x)-h_0(u(x)))^+ +C\mathcal E(x).                   \tag{3}
$$
All constants in this section are uniform in the lift, component and center.

To verify (3), keep the central term in the subharmonic inequality of Section 3 of the fixed lift proof. Its variables are $h=\log|X|=H+O(1)$, $v=\log|Y|=h_0(u)+O(1)$ on the indicated zero chart, $B_0$ the harmonic extension of $C_0 E$ on a given circle, $M_1=\max(h,B_0)$ and $s=v-A_1-M_1$ with fixed $A_1$. Off that chart use $s^+=0$. Its function $F$ satisfies
$$
      |F+\delta s^+|\le C,\qquad F+M_1+B_0^2\ \text{subharmonic}
$$
with fixed $\delta>0$. In particular
$$
 \langle s^+\rangle\le s(x)^+ +C(1+\langle E^2\rangle)
       \le (h_0(u(x))-H(x))^++C(1+\langle E^2\rangle).
$$
Indeed $\langle M_1\rangle-M_1(x)\le\langle B_0\rangle$ by harmonicity of $h$. Adding back $M_1$ gives
$$
       \langle h_0(u)\rangle\le\max(H(x),h_0(u(x)))+C(1+\langle E^2\rangle).
$$
Exactly the estimates following (7) of the pole count yield $\sup\langle E^2\rangle\le C\mathcal E(x)$. In detail the mean of $D_1+D_2$ is bounded by $C(1+D_1(x)+D_2(x)+\langle h_0(u)\rangle)$ using any puncture other than zero on the first side. The squared harmonic terms have means bounded by their squared-density majorants at $x$. Jensen's inequality for the squared logarithm now allows the sublinear term in the distance mean to be absorbed. Subtract $h_0(u(x))$ from the last height inequality. The resulting mean increment is also the increment of $h_\infty(u)$ by harmonicity of $\log|u|$. Passing to the limit proves existence of $Q$ and (3).

On this conformal disk $H-A_*$ is purely singular by the interior boundary argument of Section 2 of the pole count. Its measure is still absolutely continuous relative to the sum of the measures of the restricted $V_b$. For this, split the original measure into countably many summands each bounded by a finite multiple of one of the second measures, using their disjoint limit sets and truncating the densities. Restrict the corresponding positive harmonic functions. Their sum is $H$ there and the individual dominations persist. Taking singular parts gives the required assertion. The boundary argument also gives interior limits in the original disk almost everywhere on this conformal disk, since the distance means are bounded.

Our key inequality on this disk will be
$$
          L:=\log 2+Q-\log|t-u|\ \ge\ 2(H-A_*).                         \tag{4}
$$
The left side is positive superharmonic since $|t|<1$ and $|t-u|\le2\max(1,|u|)$. It may be infinite at zeros. We prove (4) in the next two sections.

## 2. Selecting a comparison away from a superharmonic exceptional set

Let $\mu$ be the measure of $H-A_*$. Suppose (4) fails. Write $L=L_0+P$ with $L_0$ its greatest harmonic minorant and $P$ a nonnegative potential with zero greatest harmonic minorant. Denote the measure of $L_0$ by $\kappa$. If $\kappa\ge2\mu$ the claim follows, so on a set of positive $\mu$ measure its density is less than two. Choose a lift $b$ and a differentiation point there such that the measure $\nu$ of $V_b$ has density $q\in(0,\infty)$ and $\kappa$ has density $d<2$ relative to $\mu$. This is possible by the absolute continuity in Section 1, countability and differentiation of finite measures.

For arbitrarily small $\eta_0>0$ we can recenter the conformal disk by an automorphism so that, in the new coordinates,
$$
     \|\nu-q\mu\|+\|\kappa-d\mu\|+P(0)\le\eta_0 M_0,\qquad
                              M_0=\mu(\partial\mathbb D)>0 .              \tag{5}
$$
For detail, in the old coordinates let $J$ be the Poisson integral of the sum of the two total variation measures. Its density relative to $\mu$ at the chosen point is zero. Hence $J+P$ cannot dominate $\eta_0(H-A_*)$ everywhere. Otherwise the positive part of $\eta_0(H-A_*)-J$ is subharmonic and bounded by $P$, and must vanish. Indeed its harmonic replacements on concentric disks are bounded by $P$, giving a harmonic majorant bounded by $P$ and thus zero. This would imply the impossible measure domination by the measure of $J$. Choose an interior point where domination fails, avoiding the isolated infinities, and move it to zero. Poisson measures transform by the same positive weight and boundary change for each function, proving (5).

Use holomorphic half-plane coordinates with $\Re V=H-A_*$ and $\Re Z=V_b$, retaining the fixed imaginary constants of the lifted charts. The [all-scale comparison](affine-comparison-on-every-scale.md) applies with these roles. We describe the small addition needed, since a high value of $P$ could otherwise obscure the order of contact. We need only a fixed sufficiently large radius, say $100$. The first coordinate $V$ of the band selection has singular measure. The second measure need not be purely singular here, since the estimate uses only the small total variation difference in (5). The height shift by $A_*$ is constant. On the components used in the comparison, radial limits in the parameter disk follow as in Section 1 and in Section 3 of the all-scale proof. In particular escape to the edge of the conformal disk with both coordinates compact is impossible almost everywhere on a conformally parametrized smaller component: the original projections then have interior limits, properness gives original interior limits, and $\Re V$ stays strictly positive, so the limits lie inside $\Omega$.

Let $B$ be the sum of $P$ and the Poisson integral of $|\kappa-d\mu|$. This is nonnegative superharmonic with $B(0)\le\eta_0 M_0$ and
$$
                                  L\le d\Re V+B .                         \tag{6}
$$
For $\epsilon>0$ take the band $S<\Re V<2S,\ |\Im V|<\epsilon S$ in the all-scale proof, for $S$ large after recentering. Write $G(0,\zeta)=\log(1/|\zeta|)/(2\pi)$ for the disk Green kernel at zero. In that proof the band has integral of $G(0,\zeta)|V'|^2$ at least $c_\epsilon S M_0$. We can impose $B\le\epsilon^2 S$ at the selected center in addition to the comparison estimates. Indeed
$$
 \int_{\{S<\Re V<2S,\ B>\epsilon^2 S\}}G(0,\zeta)|V'(\zeta)|^2\,dA
                          \le C S B(0)/\epsilon^2 .                     \tag{7}
$$
To see this, the Green potential of $|V'|^2$ restricted to this set is everywhere at most $4S^2$. The concave function $g(v)=2Sv-v^2/2$ for $0\le v\le2S$, continued constantly thereafter, gives a nonnegative superharmonic majorant $g(\Re V)$ of that potential since $-\Delta g(\Re V)=|V'|^2$ below the cutoff. On the indicated set the majorant is at most $4S B/\epsilon^2$. For a compactly supported portion inside the set apply the minimum principle outside its support to bound its potential by $4S B/\epsilon^2$ everywhere. Exhaustion proves (7). Thus this extra loss is arbitrarily small for $\eta_0$ chosen sufficiently small in terms of $\epsilon$. The estimates (4)–(9) of the all-scale proof for the other losses use only $\|\nu-q\mu\|\le\eta_0 M_0$.

Let $\epsilon\downarrow0$. We obtain centers $c_*$ with
$$
 R=\Re V(c_*)\to\infty,\qquad V(c_*)=R+o(R),\qquad Z(c_*)=qR+o(R).
$$
In the component through the center in the fixed comparison disk, we use the points satisfying
$$
             |V-V(c_*)|<100,\qquad
       Z-Z(c_*)=q(V-V(c_*))+o(1),\qquad B\le o(R).                       \tag{8}
$$
Here we can restrict to the points with $B<\epsilon S$. Indeed add $B/(\epsilon S)$ to the nonnegative superharmonic barrier in Section 3 of the all-scale proof. Its value at the center increases by at most $\epsilon$ and it is at least one on the new side. The function $B$ is continuous with extended values at the isolated logarithmic infinities, since $P=L-L_0$. The extra side can introduce holes. For clarity, one can avoid any simple connectivity assumption by applying the potential comparison on the **original** simply connected component before the extra restriction. A compact set of target points missed wherever $B<\epsilon S$ has its bounded normalized Green potential at most one. Its pullback is harmonic where $B<\epsilon S$, and bounded by the enlarged barrier elsewhere. Extend the positive part of the excess by zero from $B<\epsilon S$. This gives a bounded subharmonic function with zero radial limits almost everywhere in the original comparison component, by the same side and outer circle argument. It vanishes. The same proof works for the modified coordinate in (3) of that argument by first using its smaller simply connected component. Thus the missed projections in every fixed smaller disk still have lengths $o(1)$ for points satisfying (8). Connectivity of the good points themselves is not required.

## 3. Order two at the selected points

At the fixed lifts use $\alpha=ik\bar d/2,\ \beta=ikd/2$, $\lambda=k^2/4$ and
$$
                   N=2\sqrt{-\lambda XY},\qquad s=N/(2X).
$$
The two physical logarithms differ from $V,Z$ respectively by constants and exponentially small errors. Equation (8) and the unequal-size comparison in Section 2 of [the opposite wave argument](opposite-waves-for-equal-pole-moduli.md) give $q=1$ and bounded $|\log|X/Y||$ at the centers. Indeed if one coordinate dominates by a factor tending to infinity, a bounded change in phase makes one of its signed exponents grow at a fixed positive rate relative to that larger modulus. This contradicts the unequal-size bounds. If needed for a very small fixed $q$, take a larger fixed radius in (8) to accommodate the rotation. These tests require just the projected values with the indicated logarithmic errors. The same argument at comparable sizes now uses (3) of the all-scale comparison for $\log N$, which differs in increments from $V$ by $o(1)$. We can take points satisfying (8) with $N=K$ positive real and
$$
               \log K=R+O(1),\qquad
               |\Im\log X|+|\Im\log Y|=o(R)
$$
on the fixed accesses. For instance choose an imaginary value of $\log N$ in $2\pi\mathbb Z$ near the center and a vertical line missing the small exceptional real projection. The earlier rotation for unequal sizes can equivalently use $V$ in (8).

At these points Section 1 of the necessary graph proof gives $s\to\alpha$ after choosing the incident sign and passing to a subsequence. To recall the argument, the two reciprocal moduli must both tend to one by the dominant residue test and bounded rotations. At a limiting point different from the two signed saddle positions, a fixed circle in the log ratio gives proper projection onto a sector; the single spectral projection strictly between zero and two is excluded by the other integral of the canceled field. The unwrapped angle bounds give compact access lengths $\ell=o(\log K)$ here, since the two lifts are fixed. All uses of proper projection from this point on concern the **full normalized common curve**. The extra condition on $B$ is only needed at the selected points themselves.

We claim that for each fixed $0<\rho<1/2$ at these points,
$$
                          |y|=|\log(s/\alpha)|\le K^{-1+\rho}             \tag{9}
$$
eventually. We give details because the fixed-determination estimate $O(1/N)$ alone has constants which might depend on the chosen center.

Use the sign with pole opposite the saddle to fix the outer circle as in the necessary graph proof. More precisely in the $y$ coordinate centered at zero take a circle of radius in a small fixed interval $[r_0,2r_0]$ free of common zeros above $|N|>K/2$, $|\arg N|<\theta_0$. The angular estimate near this regular saddle, the singleton lower bound on continuation and the Jensen circle selection give it as in [Section 1 of the nonparallel proof](two-nonparallel-waves-for-every-simple-center.md). The interval can be taken independent of $K$ on a subsequence, and $\theta_0>0$ sufficiently small. The selected point lies inside.

There are no common zeros on the inner side
$$
                |y|=|N|^{-1+\rho},\qquad |N|>K/2,\quad |\arg N|<\theta_0   \tag{10}
$$
for large $K$. Use the **other** sign, with pole at the saddle. Compare with fixed matching accesses on the original diagonal in the two simple charts. Keep the last angle windows bounded on the subsequence by putting the earlier turns at a fixed cutoff. The physical coordinate germs near infinity are the same for every window after this adjustment, since both poles are simple. The matching field vanishes on the exact diagonal $y_{\rm d}=O(1/N)$ and by (2) of the necessary graph proof,
$$
        \partial_y(e^{-N}U_{\rm m})
                 =\sqrt N\,(-2/\sqrt{2\pi}+o(1))
                       \qquad (|y|\le 2|N|^{-1+\rho}).
$$
This follows by convergence with derivatives in $\sqrt N y$, uniformly after shrinking the angular sector. Hence the normalized matching field has modulus at least $c_1|N|^{-1/2+\rho}$ on (10), by integration along the segment from the exact diagonal.

The difference from the actual field has two small traces with constants at most $C e^{C\ell}$ by [the simple pole estimate](equal-pole-small-traces.md), including the compact endpoint histories. In using this estimate, the references can be chosen fixed in the compact angular windows; the extra turns occur only in the change of determination. The small-trace circular integral in [Section 1 of the fixed lift proof](fixed-lifts-with-shared-poles.md) therefore bounds $e^{-N}$ times this difference by $C e^{C\ell}|N|^{-1/2}$ in (10). The power comes from the Gaussian integral on the fixed saddle arc, the tails having a strict linear gap. Here the choice of the initial determination, hence $\ell$, is fixed throughout the sector over $K/2$. Since $e^{C\ell}=K^{o(1)}$, this error is strictly smaller than the matching lower bound. This proves the assertion about the inner side.

If the selected point lay between the sides, the corresponding component would project properly onto the sector, by absence of side zeros and compactness of normalization over compact subsets of the product of covering disks. The moving inner radius is positive over every compact subset. The projection is onto, as in the outer-circle construction. For this now **fixed** determination the argument in the last paragraph of Section 1 of the necessary graph proof gives a sequence in the annulus with $N\to+\infty$, $y\to0$. More explicitly, choose a nearby ray avoiding the finite exceptional phases for the nonzero limiting $y$ values, which are among the finitely many zeros of the regular amplitude in the closed disk. A nonzero limiting $y$ is impossible by dominant residue or the isolated near-zero projection there. A smaller fixed circle enclosing just the remaining amplitude zero at $y=0$ permits passage back to the positive ray, keeping the inner side (10) throughout. Sections 2–3 of that proof give $y=O(1/N)$ on a subsequence. This violates the inner bound $|y|>|N|^{-1+\rho}$ for this fixed determination. This proves (9).

As $s^2=-\lambda Y/X$ and $\alpha^2=-\lambda/c$, we have $X/(cY)=e^{-2y}$. By the simple pole expansions and $a=c\bar b_1$,
$$
                \frac{u}{t}=e^{-2y}(1+O(1/K)),\qquad
                |u-t|\le C K^{-2+\rho}.
$$
Consequently $L\ge (2-\rho)R-O(1)$ at the selected points. On the other hand (6)–(8) give $L\le dR+o(R)$. Choose $\rho<2-d$. This contradiction proves (4).

## 4. Closing the argument by Jensen's formula

Combining (3)–(4) at the arbitrary center of the conformal disk gives
$$
      \log|t-u|\le h_\infty(u)-H-\min(H,h_0(u))+C\mathcal E .
$$
Write $h=h_0(t)$, $v=h_0(u)$ on the original disk. This gives globally
$$
       \log|t-u|\le h_\infty(u)+h_\infty(t)-h-\min(h,v)+C\mathcal E .                 \tag{11}
$$
Indeed $H=h+O(1)$ in the indicated component, and outside all deep lifts $h$ is bounded, so one uses $|t-u|\le |t|+|u|$ there. The additional $h_\infty(t)$ vanishes where $h>0$.

It follows that
$$
                               (h-v)^+\le C\mathcal E.                    \tag{12}
$$
For $h>v+\log 2$ we have $|t-u|\ge |u|/2$, and $\log |u|=h_\infty(u)-v$. Substitution in (11) even gives $h\le C\mathcal E$ there. The smaller differences are bounded. By (2) the signed difference has bounded mean, so
$$
   \langle |h_0(t)-h_0(u)|\rangle=o(M),\qquad
   \langle |h_\infty(t)-h_\infty(u)|\rangle=o(M)
$$
where the second follows from reflection. Thus $\langle|\log|u/t||\rangle=o(M)$. In particular for the holomorphic function $g=1-u/t$,
$$
                              \langle\log^+|g|\rangle=o(M).
$$
But wherever $h>0$, divide (11) by $|t|$ in the original modulus inequality to get
$$
                  \log|g|\le h_\infty(u)-h+(h-v)^++C\mathcal E .
$$
On this set $h_\infty(t)=0$, so the integral of $h_\infty(u)$ there is $o(M)$. Equations (2) and (12) now give $\langle\log^-|g|\rangle\ge M-o(M)$. This contradicts Jensen's inequality $\langle\log|g|\rangle\ge\log|g(0)|$ since $g(0)\ne0$. The theorem follows.

**What worked.** The cost (3) has an excess term with coefficient one. The contact estimate supplies a negative term of twice the height, leaving enough to force agreement of the two heights in mean. The last use of Jensen then detects the extra order of contact. [Checks](check_contact_means.py) test the height inequalities, the Green barrier and the two radius scales. These are finite checks of parts of the argument.

**Scope.** The theorem assumes a planar rational exterior for the true obstacle and at most a simple pole at zero. A pole there of higher order changes the two growth rates. There is no assumption of rationality, connectedness of the solid or analyticity on the competitor beyond the stated admissibility conditions.
