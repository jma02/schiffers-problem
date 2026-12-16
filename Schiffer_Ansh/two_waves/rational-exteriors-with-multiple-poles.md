# Two prescribed waves for rational exterior maps with poles of arbitrary order away from zero

**Theorem.** Let $D$ be a planar sound-soft Jordan solid. Suppose its exterior is the regular one-to-one image of $|w|>1$ under
$$
 f(w)=a w+b+\sum_{j=1}^N\sum_{\ell=1}^{m_j}
                         \frac{c_{j,\ell}}{(w-p_j)^\ell},\qquad
 a c_{j,m_j}\ne0,\quad 0<|p_j|<1,\quad p_i\ne p_j\ (i\ne j),                \tag{1}
$$
with regularity and injectivity on the closed exterior in the sphere. There is no upper bound on the positive integers $N,m_j$. For any $k>0$ fix **any two distinct** directions $d_1,d_2\in S^1$ in advance. Let $D'$ be a bounded sound-soft solid with $C^2$ boundary and connected exterior. Then
$$
 u_D^\infty(\hat x,d_i)=u_{D'}^\infty(\hat x,d_i)
       \quad(\hat x\in S^1,\ i=1,2) \quad\Longrightarrow\quad D=D'.
$$
In particular $d_2=-d_1$ is allowed. No parametrization of $D'$ is required.

For explicit examples take $a=1$, and require
$$
                \sum_{j,\ell}\frac{\ell |c_{j,\ell}|}
                             {(1-|p_j|)^{\ell+1}}<1 .
$$
Indeed the divided difference of the polar part has modulus bounded by this sum by factoring the difference of powers, also on the diagonal. For example $f(w)=w+1/(100(w-1/2)^2)$ is included. The theorem does not require this smallness condition.

The [nonparallel](any-number-of-nonzero-simple-poles.md) and [opposite-direction](opposite-waves-for-rational-exteriors.md) proofs treated $m_j=1$. The main new input is the [finite-coordinate proposition](repeated-poles-at-finite-coordinates.md), since the small-circle estimate used for a simple pole grows exponentially for $m_j>1$. We give the reduction to that proposition and check the other steps with the new pole orders. In particular, the density comparison below is for the logarithms of the **physical** coordinates.

## 1. Reduction to two growing coordinates

Use
$$
 X=A(t)=f(1/t)-f(1),\qquad Y=B(u)=\overline{f(\bar u)-f(1)},\qquad
 r_j=\bar p_j,\quad s_j=1/p_j,\quad \lambda=k^2/4 .
$$
In each parameter delete $0,\infty,r_j,s_j$ from the sphere. The continuation, compact path bounds and splitting in the [finite-coordinate proof](repeated-poles-at-finite-coordinates.md) apply. More explicitly, use the characteristic formula (5) of the [trace calculation](rational-exteriors-and-algebraic-arcs.md) with independent histories in the two covering disks. Along an end with pole coordinate of modulus $L$, a small trace costs
$$
                           \exp(C(1+\ell+\sqrt L))                          \tag{2}
$$
after a compact prefix of length $\ell$ and terminal ray. This includes all extra turns taken at cutoff circles, at cost linear in their number in $\ell$. To check all ends at once, a pole of order $m$ has local parameter the inverse $m$-th root of its pole coordinate, with nonzero derivative. On the final ray the two lengths in the diagonal equation are $O(1+L)$ and $O(1)$ in one order or the other. The ordered primitive proof of (5) in the [degree two calculation](rational-exterior-degree-two.md) therefore gives (2). The two pole sets of $A,B$ are disjoint. At $t=0$ and $u=\infty$ subtract the respective incident traces $e^{\alpha X},e^{\beta Y}$ first, with $\alpha=ik\bar d/2$, $\beta=ikd/2$ and both signs available by physical conjugation. At the other punctures the total trace itself has (2). In particular at $u=r_j$ the vertical trace is small in $Y$ on every fixed access. Its direct determination follows by using the regular horizontal trace on the physical side there and the same diagonal integral. The continuation changes are bounded by (2).

Suppose $D'\ne D$. Use the [off-rim arc reduction, Section 1](paired-cusps-of-a-common-zero-curve.md). It uses exterior univalence, rationality and finitely many exceptional values, which still hold. The last-exit argument in the common exterior or continuation from a collar to first contact with an inner competitor supplies a regular analytic zero arc off the rim. Work on the irreducible component through its germ for one field and its physical conjugate in the product of covering disks. The other two identities continue on that component too. Normalize and cover by a parameter disk. Both projections are nonconstant and the normalized curve is proper over compact subsets of the product.

We detail why the [innerness and separation](one-wave-inner-projections.md) and [fixed lift](one-wave-paired-lifts.md) arguments still force a pair of ends. The cusp heights on a covering disk are the positive harmonic functions given, near a chosen lift, by minus the log modulus of the ordinary local puncture parameter up to bounded terms. The path-length and Poisson comparisons use only the finite puncture set. In the innerness estimate one projection stays compact and the other approaches an ordinary exterior pole, so all trace bounds there are unchanged. Consequently the two projections are inner, and every specified lifted height on the parameter disk has a nonzero singular representing measure. Separation over $t=u=0$ uses only the ordinary charts. In the [original reflected-end proof](one-wave-original-reflected-end.md) $A$ has a simple pole at zero and $B$ is holomorphic and nonconstant there, with arbitrary finite order of its first nonconstant term. Both properties follow from (1). Thus separation holds on every pair of lifts there.

Fix a lift at $t=0$. Sections 1–2 of the fixed lift proof compare the ordinary charts near $t=u=0$ and bound means of heights by the punctured sphere estimates. In Section 3 replace the sum $S$ there by
$$
             S_*=\sum_b m(b)(V_b-A_1)^+ ,
$$
where $V_b$ denotes the other projection's harmonic height for lift $b$, $A_1$ is the cutoff, $m(b)=m_j$ over $r_j,s_j$ and $m(b)=1$ otherwise. The least majorants still have summable central values since the weights are bounded. The largest opposite pole size is $\le C e^{S_*}$. Thus the scattered-field estimate used for (7) there is
$$
            C(1+\ell+e^{h/2}+e^{S_*}+e^{(h+S_*)/2}),\qquad h=\log|X|,
$$
in the positive logarithm, directly from (2) and the characteristic formula. This gives the same majorant (7) with the weighted sum of majorants. Passing to the singular parts gives absolute continuity with respect to the same countable family of lifted measures since all weights are positive and finite. Separation removes $u=0$. Some fixed lift over $\infty,r_j$ or $s_j$ must therefore share nonzero measure with our fixed lift.

The case $u=\infty$ is excluded by the two ordinary exterior poles argument in [Section 4 of the all-scale comparison](affine-comparison-on-every-scale.md). It uses the two ordinary traces in (2), their simple charts and reciprocal incident moduli on a line where $XY>0$. For $u=s_j$, $Y$ is finite regular and $A(u)$ has order $m_j$. The [finite-coordinate proposition](repeated-poles-at-finite-coordinates.md) excludes this case at every order. We are left with
$$
                          t=0,\qquad u=r_j .                               \tag{3}
$$

## 2. The logarithmic scale and two consecutive phases

Write $Z,V_0$ for the holomorphic half-plane coordinates of the two specified lifts in (3), put $m=m_j$ and **use $V=mV_0$**. Let $\mu,\nu$ represent $\Re Z,\Re V$ respectively. They are still singular and have a nonzero common part. On the fixed determinations
$$
 z=\log X=Z+c_1+O(e^{-\Re Z}),\qquad
 v=\log Y=V+c_2+O(e^{-\Re V/m}).                                          \tag{4}
$$
The errors are holomorphic functions of $e^{-Z},e^{-V/m}$ respectively, vanishing at zero, and have the same bounds for first derivatives. Both physical logarithms have inverse charts on full right half-planes by the inverse root coordinates. No identification is made after a single turn of $Y$.

We verify that the positive finite differentiation ratio $q=d\mu/d\nu$ is one almost everywhere on the common part. Apply the [all-scale comparison](affine-comparison-on-every-scale.md) to $Z,V$. Its proof uses positive harmonic real parts, singularity and the differentiation ratio. The constant rescaling and the exponentially decreasing errors in (4) meet (1)–(3) of that proof. If $q>1$ at such a point, use a fixed-radius disk and rotate the limiting phase to obtain a zero with $|\Re(\alpha X)|\ge|\alpha X|/2$ and $|Y|=o(|X|)$. The logarithm of the remainder after subtracting the growing plane costs
$$
                  C(1+R+\sqrt{|X|}+|Y|+\sqrt{|XY|})=o(|X|),
                  \qquad R=\Re V_c,
$$
since the lifted turns cost $O(R)$ and the subtracted vertical plane contributes at most linear log cost in $|Y|$. This is impossible.

If $q<1$ on a set of positive common measure, take $c=(1-q)/(1+q)\in(0,1)$ at a differentiation point. Apply the [equal-density proof](equal-densities-at-two-growing-coordinates.md), as used for a single measured field in [Section 1 of the opposite-direction proof](opposite-waves-for-rational-exteriors.md). For clarity the following are the quantitative changes.

* For $h_0=(Z+V)/2$, $x_0=(V-Z)/2$, the positive weighted area (3) there follows from the positive harmonic functions and $c$ alone. The earlier paired cusp inequality was used only to find such a $c$. The region has $R\le\Re h_0\le(1+\rho)R$ and $c_0R\le\Re(x_0+\gamma_2)\le a_*R$ with $c_0>0$, $c<a_*<b_*<1$, using the constant shift $\gamma_2$ of that proof.
* In the enlarged rectangles, (4) replaces the error and first derivative bounds in (2) there by $O(e^{-\eta R})$ for any $0<\eta<\min(1-a_*,1/m)$. Indeed $\Re Z\ge (1-a_*)R-O(1)$ and $\Re V\ge R-O(1)$. In (6) there the shift and contraction errors are now $O(e^{-\kappa R})$ for any $0<\kappa<\min(\eta,1-b_*)$. This still gives (7), including the Lipschitz bound, by the same difference estimate.
* The angular integral uses one horizontal incident pole and small traces in $X,Y$ on prescribed logarithmic rays. The terminal rays, their rotations and the polynomial bound on the previous turns are valid by (2),(4). The amplitude is a function of the physical logarithm with those same accesses. Thus the exceptional area bound $C(1+R)^j e^{-(b_*-a_*)R}$ for some fixed $j$ is unchanged. In the moving logarithmic potential estimate (9)–(11) there, any positive $\kappa$ suffices, since the losses in the number of boxes and the integrated derivative bounds are polynomial. These estimates contradict the positive weighted area as before.

Hence $q=1$. In terms of the unscaled measures the density of $\mu$ is $m$ times that of the measure of $\Re V_0$ on the common part.

Set $L=\log\lambda+i\pi$ and
$$
        h=\log 2+(z+v+L)/2,\qquad x=(v-z+L)/2 .
$$
The all-scale comparison with fixed radius $80$ now gives $\Re h_c=R+o(R)$, $\Im h_c=o(R)$, $x_c=o(R)$ and $x=x_c+o(1)$ on the restricted component. Moreover $\Re x_c$ is bounded below, since otherwise the growing-sign comparison just made would apply along a subsequence. The missed-projection conclusion for $h$ supplies points on a common vertical line near $h_c$ with $\Im h=\pi n,\pi(n+1)$ for consecutive integers. As in (5) of the [opposite-direction proof](opposite-waves-for-rational-exteriors.md), one can **fix** such a pair and obtain for each $l=n,n+1$ a sequence on the curve with
$$
     \Im h=\pi l,\qquad (-1)^l e^h\longrightarrow+\infty,\qquad
                                  x\longrightarrow x_l\in\mathbb C .       \tag{5}
$$
Indeed the exclusion of a side circle and proper projection in [Sections 2–3 of the ordinary pole proof](every-ordinary-pole-requires-a-finite-coordinate.md) work in the exact physical logarithms. The product cylinder is in the inverse charts of (4) as $\Re h$ increases, with bounded $x$ for each fixed cylinder. The angular estimates use just (2), the incident pole and the lower bound on $\Re x_c$. For odd $l$ subtract $i\pi$ from both $h,x$ for that calculation. Fixing a sufficiently far initial pair of cylinders gives (5) with the original lifted logs retained.

## 3. Using the two directions

For $d_1\ne\pm d_2$, take the even index in (5). The [two different incident poles theorem](different-poles-of-the-two-angular-integrals.md) excludes this sequence. Its inputs are the horizontal traces with signed incident poles, the small vertical traces and a fixed physical determination. The two Laplace integrals there continue on the logarithmic planes by rotating terminal rays, which is valid by (2),(4) for all $m$.

For $d_2=-d_1$ take the difference $W=U_+-\overline{U_-}$ of the normalized total fields on the real plane, then continue its germ. Both incident terms cancel. The difference is nonzero since otherwise the outgoing scattered field would also be incoming and would vanish by Rellich uniqueness, contradicting the Dirichlet data. It has two small traces. Sections 2–3 of the [opposite-direction proof](opposite-waves-for-rational-exteriors.md) applied to (5) force $W=0$. To specify the role of turns, if $\mathcal F,\mathcal G$ are the two Laplace integrals in (6) there, their arguments at index $l$ are still $x-i\pi l$ and $x+i\pi l$ by the definitions of $z,v$. They are entire in their logarithmic arguments. Their two vanishing amplitude identities force period $2\pi i$ in the **physical** logarithms by subtraction. No periodicity of the parameter $u$ after one turn of $Y$ was assumed. The tail estimates (13) there use rays with bounded angular detours on a fixed lift, available by (4). Thus the final contour argument gives the same contradiction. This proves the theorem.

**What worked.** The pole order enters the singular measure comparison through the logarithm of the actual coordinate. The angular integrals can then use their original variables. The new contour estimate at a finite coordinate removes the remaining obstruction to arbitrary multiplicity away from zero.

**Where this stops.** A pole at zero makes both characteristic coordinates singular at an ordinary end. In that situation (2) after subtraction of the incident term has not been justified by this argument. The theorem does not settle arbitrary planar smooth walls or higher dimensions.

[Checks](check_multiple_pole_charts.py) verify the scale changes, log turns, contraction margins and the divided difference bound on explicit examples.
