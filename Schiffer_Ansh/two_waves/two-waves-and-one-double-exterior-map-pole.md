# Two prescribed waves for one double pole and arbitrarily many simple poles

**Theorem.** Let the exterior of a planar sound-soft obstacle $D$ be parametrized on the closed unit exterior by the regular univalent rational function
$$
 f(w)=a w+b+\frac{c}{(w-p_1)^2}
                      +\sum_{j=1}^N\frac{c_j}{w-p_j},
 \qquad ac\ne0,\qquad 0<|p_j|<1,
$$
with distinct $p_j$. The coefficient $c_1$ may vanish. Then at every $k>0$, for any two distinct directions $d_1,d_2$ chosen before measurement, including opposite directions,
$$
 u_D^\infty(\hat x,d_i,k)=u_{D'}^\infty(\hat x,d_i,k)
           \quad(\hat x\in S^1,\ i=1,2)\quad\Longrightarrow\quad D=D'
$$
for every admissible bounded $C^2$ sound-soft competitor with connected exterior. No parametrization or analytic regularity is assumed for $D'$.

In fact for a rational exterior of the same kind with arbitrary finite pole orders $m_j\ge1$ and no pole at zero, any distinct match would require
$$
                                \sum_j(m_j-1)\ge2 .                 \tag{1}
$$
The simple-pole case was established for [nonparallel](any-number-of-nonzero-simple-poles.md) and [opposite](opposite-waves-for-rational-exteriors.md) directions. The additional step here is to pass from bounds on individual lifted ends to a count in which each pole of order $m_j$ contributes only $(m_j-1)/2$. Summing the original measures over all lifts without restriction could give infinity.

## 1. Which lifted ends can occur together?

Assume a distinct match and use the notation of the [finite-side proof](cost-of-a-repeated-pole-on-the-finite-side.md). We give the dependencies for the passage to multiple poles explicitly. All critical values and omitted points are still finite in number. The last-exit argument of the [paired cusp proof](paired-cusps-of-a-common-zero-curve.md#1-statement) therefore gives an off-rim regular real analytic arc on a continuation of the two fields and their conjugates. Only rationality and regular exterior univalence are used there. The disk covering the normalization of its continued common curve has maps $\xi,\eta$ to the covering disks of the punctured parameter spheres. Write $t,u$ for the projected coordinates downstairs, and use the ordinary exterior coordinates
$$
        X=A(t)=f(1/t)-f(1),\qquad Y=B(u)=\overline{f(\bar u)-f(1)}.
$$
The ordinary punctures are $0,\infty$ and the additional ones are $r_j=\bar p_j,s_j=1/p_j$. Take at least one additional pole, the case of the disk being separate. The pole orders of $A$ at $s_j$ and $B$ at $r_j$ are $m_j$. The opposite coordinate map at each of those punctures is regular with nonzero derivative.

Let $H_a$ be the positive harmonic height at a lift $a$ of a puncture of $t$, composed with $\xi$, and $V_b$ that at a lift $b$ for $u$, composed with $\eta$. These are the Poisson kernels with the normalization of the paired cusp proof. Their measures on the original parameter disk are denoted by $\mu_a,\nu_b$. We claim that for each $a$ over $t=0$,
$$
              \mu_a\le\sum_j\frac{m_j-1}{2}
                           \sum_{b\text{ over }s_j}\nu_b.           \tag{2}
$$
Here and below the right side means domination on the separate radial-limit sets of the lifts. In particular $\mu_a$ is carried on their union. Several arguments leading to (2) were originally formulated for simple poles. We record exactly where orders enter.

**Initial splitting.** The [one-wave innerness proof](one-wave-inner-projections.md) gives inner projections and mutual singularity for two lifts over $0$. Its compact-subdisk comparison uses the ordinary pole at infinity or zero, with the other projection compact. The comparison of the two lifts over $0$ uses the [original reflected end](one-wave-original-reflected-end.md), where $A$ has a simple pole and $B$ is holomorphic and nonconstant at zero. Both remain true. The length estimate for compact prefixes uses the punctured sphere and loops on a compact set, hence is unchanged. In particular all the measures are nonzero and singular with respect to arclength.

The [fixed pair proof](one-wave-paired-lifts.md) gives absolute continuity of $\mu_a$ relative to the sum of the $\nu_b$ over $\infty,r_j,s_j$. The angular estimates (2) and the cutoff argument (3)–(5) there use just the same ordinary charts. In the large-height test (7) there, replace $e^S$ by $e^{m_* S}$ and $e^{(h+S)/2}$ by $e^{(h+m_* S)/2}$ with $m_*=\max m_j$. This is valid by compact transport and the two diagonal lengths $O(e^{m_j S}),O(1)$ on an additional end, as in (4) of the finite-side proof. Increasing the constant in (7) gives that test and its proof of absolute continuity unchanged. For the pair $t=0,u=\infty$, the two ordinary exterior lifts cannot have a common part by the last comparison in [the all-scale proof](affine-comparison-on-every-scale.md). It uses only the two ordinary charts, with the two signed incident planes of one wave.

**The additional growing ends.** We explain why the exclusion of a fixed $u=r_j$ partner still works. If $\mu=\mu_a,\nu=\nu_b$ share a nonzero part, use the positive measures $\mu,m_j\nu$ and their holomorphic half-plane coordinates $Z,V$, the second multiplied by $m_j$. On these fixed lifts
$$
 \log X=Z+\gamma_1+O(e^{-\Re Z}),\qquad
 \log Y=V+\gamma_2+O(e^{-\Re V/m_j}).                             \tag{3}
$$
The errors are convergent series in the indicated exponential variables and have the same derivative bounds. The logarithms are one-to-one coordinates on sufficiently far lifted ends. Indeed at a pole of order $m_j$ take the regular coordinate $B^{-1/m_j}$ locally and then its lifted logarithm, scaling by $m_j$. Full turns in the physical logarithm need not return the parameter downstairs to its starting value. Throughout the calculation they are kept on the cover.

Here the horizontal trace has one incident exponential plus a small trace and the vertical trace is small, in the sense of [Section 1 of the trace proof](rational-exteriors-and-algebraic-arcs.md). The latter fact is important. In the direct inside access to $r_j$, the horizontal coordinate on the diagonal stays regular, and its trace is regular by the exterior representation, while $Y$ has a pole. The ordered integral bound with lengths $O(1),O(|Y|)$ gives growth at most $C\exp(C\sqrt{|Y|})$ for the other trace. Changes by fixed accesses and turns have the same bounds with the compact prefix cost as in that proof. All bounds are in the **physical sizes** $|X|,|Y|$. In particular rotation of a terminal ray on a fixed bounded interval of lifted angles, and the estimates with polynomially many turns, are valid on (3).

We give the remaining comparison in three steps.

1. On the common part the densities of $\mu$ and $m_j\nu$ are equal. A finite positive differentiation ratio $q>1$ for the first relative to the second is impossible. Apply the [all-scale comparison](affine-comparison-on-every-scale.md) to the scaled heights. Its proof uses positive Poisson integrals, so a fixed positive multiplier is allowed. In a fixed-radius disk the relation $\log X-\log X_c=q(\log Y-\log Y_c)+o(1)$ holds on the selected component with missed projections of length $o(1)$. A bounded shift secures a growing incident sign with $|\Re(\alpha X)|\ge|\alpha X|/2$ for $\alpha=ik\bar d_1/2$. Then $|Y|=o(|X|)$ and the other terms have logarithmic cost $O(1+R+\sqrt{|X|}+|Y|+\sqrt{|XY|})=o(|X|)$, where $R=\Re V_c$. For $q<1$ on a positive common part apply [Sections 1–3 of the equal-density proof](equal-densities-at-two-growing-coordinates.md) with the scaled measures and $c=(1-q)/(1+q)\in(0,1)$. Its initial positive area estimate is for the two Poisson integrals alone. In (2) of that proof the two chart errors and first derivatives are now $O(e^{-\Re Z}+e^{-\Re V/m_j})$. On the enlarged boxes $\Re Z\ge(1-a)R-O(1)$ and $\Re V\ge R-O(1)$ with its constant $a<1$. Choose its $b$ with $a<b<1$ and $1-b<1/m_j$. Thus all the contraction errors in (6)–(7) there remain $O(e^{-(1-b)R})$. The angular amplitude and its zero estimates are unchanged by (3), since the two trace estimates are in the physical coordinates. The moving-value comparison gives the same contradiction. This step uses one incident pole of one measured field.
2. With equal densities use Section 1 of the [opposite-wave proof](opposite-waves-for-rational-exteriors.md) through its equation (5). This part uses a single incident wave and its conjugate. For the scaled heights, take $h=\log(2\sqrt{-k^2 XY/4})$ and $x=h-\log(2X)$ on the fixed lifts. The errors in (3) are $o(1)$ on the fixed-radius disk and the two center heights are comparable. The lower bound for $\Re x_c$ again follows by rotating the growing incident sign if $|Y|/|X|\to0$. This supplies the two starting phases for the [proper projection argument](every-ordinary-pole-requires-a-finite-coordinate.md#2-a-circle-which-no-zero-can-cross). In that argument the product of two lifted logarithm half-planes is required. It is supplied by (3). The selection on circles and continuation in strips use the same small traces and a nonzero incident residue. One obtains two fixed consecutive integers $n,n+1$ and, separately for each $l=n,n+1$, zeros with $\Im h=\pi l$, $(-1)^l e^h\to+\infty$ and $x$ tending to a finite complex limit.
3. For nonparallel incidences, [the comparison of angular integrals](different-poles-of-the-two-angular-integrals.md) at such a limit gives the contradiction, as in the last step of the ordinary pole proof. For opposite incidences use Sections 2–3 of the opposite-wave proof. Subtracting the physical conjugate of the opposite field cancels the incident term. At both successive phases the amplitude of this nonzero difference must vanish identically by the one-pole comparison there. The two shifts then force both transforms to be periodic. This last conclusion is deduced from the two vanishing amplitudes, so no periodicity of the original $Y$ trace under one physical turn is needed. The tail estimate uses rotations of rays of bounded angular range on the logarithmic cover. The resulting zero difference is impossible by radiation and the Dirichlet condition.

This rules out $r_j$ for any $m_j$. Finally, on each surviving lift over $s_j$ the [finite-side estimate](cost-of-a-repeated-pole-on-the-finite-side.md) gives (2). The measures for distinct lifts of $\eta$ are mutually singular by their distinct radial limits. This completes the splitting.

## 2. A uniform estimate on one ordinary lift

Write $h_j(v)=\log^+(1/|v-j|)$ for a finite puncture and $h_\infty(v)=\log^+|v|$. Bounded changes to make the positive supports disjoint near the ends are allowed. Put
$$
 D_1=\log\frac1{1-|\xi|^2},\qquad D_2=\log\frac1{1-|\eta|^2},\qquad
 E=1+P_1(\xi)+P_2(\eta)+\log(2+D_1+D_2).
$$
The two functions $P_i$ of the [paired cusp estimate](paired-cusps-of-a-common-zero-curve.md#2-estimates-before-taking-boundary-values) are Poisson integrals of nonnegative densities with exponential tails, bounding the logarithm of the compact access cost as there. Write $P_i^{[2]}$ for the Poisson integrals of the squared densities. We prove on the original disk
$$
 \begin{aligned}
  h_0(t)&\le \sum_j\frac{m_j-1}{2} h_{s_j}(u)+C\mathcal E,\\
  \mathcal E&=1+P_1^{[2]}(\xi)+P_2^{[2]}(\eta)
       +\log^2(3+D_1+D_2+h_0(t)+h_0(u)).                           \tag{4}
 \end{aligned}
$$
In particular no angular lower bound for a pair of nonparallel waves will be needed.

Fix a lift $a$ of $t=0$, put $H=H_a$ and take a component $\Omega$ of $H>A$ for a sufficiently large fixed cutoff $A$. It is simply connected by the minimum principle. Use a conformal disk onto $\Omega$ centered at an arbitrary point $x$. Brackets in this section mean circular averages on this new disk, unless a boundary integral is specified. All constants are uniform in $a,\Omega,x$. In particular
$$
                    h=\log |A(t)|=H+O(1)
$$
is positive harmonic there. In this formula $A(t)$ denotes the coordinate map, distinct from the constant cutoff. To avoid confusion the cutoff will occur only in $H-A$ below. On the $u=0$ chart put $v=\log|A(u)|=h_0(u)+O(1)$.

**The cost at the opposite lift of zero.** The key estimate is
$$
          \lim_{\rho\uparrow1}\langle h_0(u)\rangle_\rho
                    \le h_0(u(x))+C\mathcal E(x).                 \tag{5}
$$
The right side deliberately has no unmultiplied $H(x)$ term. We give the details, including the role of singular measures.

On each circle let $B_0$ be the harmonic extension of $C_0 E$ into the circle, with $C_0$ as in Section 2 of the [fixed pair proof](one-wave-paired-lifts.md). Put $M=\max(h,B_0)$, $s=v-M$, with $s^+=0$ outside the $u=0$ chart. That proof constructs a function $F$ with
$$
    |F+\delta s^+|\le C,\qquad F+M+B_0^2\ \text{subharmonic},
               \qquad \delta=10^{-6}/2 .
$$
Indeed its angular cutoff is bounded and $\Phi$ has derivative $\delta$ above one. Its angular hypotheses use just the two ordinary ends as checked in Section 1. In the mean inequality retain the central value of $M$. Since $h$ is harmonic,
$$
  \langle M\rangle-M(x)\le \langle B_0\rangle,\qquad
  \langle s^+\rangle\le s(x)^++C(1+\langle E^2\rangle).            \tag{6}
$$
Here $s(x)^+\le h_0(u(x))+C$. First this gives the weaker bound
$$
 \langle h_0(u)\rangle\le h(x)+h_0(u(x))+C(1+\langle E^2\rangle).
                                                                    \tag{7}
$$

We spell out the uniform control of the error. For a projection to the covering disk with distance function $D_i$ and projected coordinate $w$, the [Poisson comparison (5)](rational-exterior-degree-three.md#1-a-pointwise-bound-independent-of-the-choice-of-lift) gives
$$
                \langle D_i\rangle\le C(1+D_i(x)+\langle h_j(w)\rangle)
$$
for any puncture $j$. Use a puncture other than zero for $t$ and zero for $u$. With $M_0=\langle D_1+D_2\rangle$ and $P_2^*=P_1^{[2]}(\xi(x))+P_2^{[2]}(\eta(x))$, Jensen's inequality gives
$$
 \begin{aligned}
  \langle E^2\rangle&\le C(1+P_2^*+\log^2(3+M_0)),\\
  M_0&\le C(1+D_1(x)+D_2(x)+h(x)+h_0(u(x))+\langle E^2\rangle).
 \end{aligned}
$$
Here $\log^2$ is concave on $[3,\infty)$. Absorbing the sublinear term and substituting back yields $\sup_\rho\langle E^2\rangle_\rho\le C\mathcal E(x)$, using $h(x)=h_0(t(x))+O(1)$.


Almost every radius of this conformal disk ends inside the original parameter disk with $H=A$. This is the boundary argument in Section 3 of the fixed pair proof. Briefly, $\xi$ stays in one horoball, and its bounded distance means give interior limits. The innerness of the original $\xi$ and Lindelöf's theorem prohibit such a limit on paths to almost every original circle point. Exceptional null sets pull back to null sets by the Poisson estimate. The interior boundary of $\Omega$ is at $H=A$. Thus $H-A$ is the Poisson integral of the singular part of the measure of $H$ on this conformal disk.

For the lifts $b$ over $u=0$ put $v_b=(V_b-A_1)^+$ with a common chart cutoff $A_1$. Then $\sum_b v_b=h_0(u)+O(1)$ uniformly. Let $p_b$ be the least harmonic majorant of $v_b$ on this disk. It exists, $0\le V_b-p_b\le A_1$, and
$$
          \sum_b p_b(x)=\lim_{\rho\uparrow1}\Big\langle\sum_b v_b\Big\rangle_\rho
                             <\infty                              \tag{8}
$$
by (7) and monotone convergence of circular means. The measure of $H-A$ on this disk is mutually singular with the measure of each $p_b$. Otherwise the harmonic function of a nonzero common submeasure is bounded by $V_b$ and $H-A$. Transfer to $\Omega$ and extend by zero. It tends to zero at every interior boundary point by the second bound. Its subharmonic extension has a nonzero least harmonic majorant on the original disk bounded by both $V_b$ and $H$, contradicting same-end separation in Section 1.

It follows that $H-A$ and $\sum_b p_b$ have mutually singular measures, by (8) and countability. For two positive Poisson integrals of mutually singular finite measures, the circular mean of their minimum tends to zero. Indeed put all but arbitrarily small masses on disjoint compact sets. On disjoint neighborhoods of these sets the opposite Poisson mass tends to zero, and the same is true for both away from these neighborhoods. Therefore
$$
       \limsup_{\rho\uparrow1}\langle\min(h_0(u),h)\rangle_\rho
                                    \le C .                       \tag{9}
$$
The constant allows the cutoff errors and the fixed $A$. Now use
$$
           h_0(u)\le s^+ +B_0+\min(h_0(u),h)+C
$$
on each circle. Equations (6) and (9) prove (5). This argument controls the overlap in the means without assuming radial convergence in $L^1$.

## 3. Combining the lifts

On the same domain $\Omega$, use $v_b,p_b$ as above for all lifts over one $s_j$. These sums are again finite at the center. Indeed the difference $h_{s_j}(u)-h_0(u)$ is a harmonic function up to a uniformly bounded error. Use $\log|u/(u-s_j)|$, since both values are omitted. It follows from (5) that
$$
          \sum_{b\text{ over }s_j} p_b(x)
                  \le h_{s_j}(u(x))+C\mathcal E(x).               \tag{10}
$$
The bounded errors do not depend on the lift, since the cutoffs have disjoint supports and the sum agrees with the downstairs height up to a single bounded error.

To use (2) here, split $\mu_a$ into measures dominated individually by $(m_j-1)\nu_b/2$ on the original disk. This is possible by the disjoint radial-limit sets. The resulting positive harmonic summands of $H$ restrict to the conformal disk with the same pointwise dominations. Their measures sum there to the measure of $H$, by positivity, uniqueness and convergence of their masses at $x$. Taking singular parts commutes with this countable sum. The singular part of each $V_b$ on this disk is that of $p_b$ because $V_b-p_b$ is bounded. Hence
$$
                H(x)-A\le\sum_j\frac{m_j-1}{2}
                                  \sum_{b\text{ over }s_j}p_b(x).
$$
Using (10) gives (4) on every deep component. The ordinary height is bounded outside these components, proving (4) everywhere.

## 4. Counting pole orders

Return to the original parameter disk with center on the real arc. Write $M=\langle h_\infty(t)\rangle_\rho$. For each finite omitted value the mean of the corresponding height of $t$ equals $M+O(1)$, by harmonicity of $\log|t-j|$. The same holds for $u$ by the involution of the real arc, which gives $u(\bar\zeta)=1/\overline{t(\zeta)}$ after choosing the disk coordinate as in [the degree-three proof](rational-exterior-degree-three.md#2-two-poles-force-equality-in-the-means). The Poisson comparison above gives $\langle D_1+D_2\rangle_\rho=O(1+M)$. Innerness and Fatou's lemma imply $M\to\infty$. The two squared-density terms in $\mathcal E$ are positive harmonic and the logarithmic term has mean $O(\log^2(3+M))$ by Jensen's inequality. In particular $\langle\mathcal E\rangle_\rho=o(M)$. Averaging (4), dividing by $M$ and taking the limit proves
$$
                                1\le\sum_j\frac{m_j-1}{2}.
$$
A double pole and any number of simple poles give only $1/2$. This proves the theorem.

**What worked.** On each lifted domain the mean of $\max(h,B_0)$ minus its center value costs only the mean of $B_0$. The part supported where both ordinary heights are large is controlled separately by the minimum of two Poisson integrals. This retains the factor $1/2$ even for opposite directions. [Checks](check_double_exterior_pole.py) cover the scaling margins, a family of univalent examples, and the pole count.

**What remains.** This proof allows total excess order two, for example one triple pole or two double poles. It also uses a rational map of a single exterior, with zero excluded as a finite pole. The competitor has no such restriction.
