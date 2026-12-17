# Two prescribed waves for deep poles

Fix the geometry of [the deep pole theorem](deep-poles-at-many-projected-points.md). Thus $G$ is the exterior of $m\ge3$ disjoint closed disks with infinity included, $B$ is a fixed finite conjugation-invariant set in the two open halves of its double $Z$ away from infinity, and $N,r$ bound the number and order of the finite poles. As there, the poles of $f$ and $f^\#$ are counted together and have to lie in open reflected tiles with projections in $B$. A pole's depth is the number of steps from the projected point to its vertex. The rational map $f$ is regular and injective on the closed exterior and $f(z)=az+O(1)$, $a\ne0$, at infinity. Let $D$ have exterior $f(G)$, ignoring infinity.

**Theorem.** There exist $d_0<\infty$ and $\theta>0$ depending only on $G,B,N,r$ such that, if all finite pole depths are at least $d\ge d_0$ and
$$
                              0<k|a|\le e^{\theta d},
$$
then any two distinct prescribed incident directions determine $D$ against every bounded sound-soft competitor with $C^2$ boundary and connected exterior. There is no derivative assumption at the centers. Multiple marks, including adjacent marks, are allowed over one projected point.

In particular this works uniformly on every bounded normalized frequency interval by taking the poles sufficiently deep. The earlier deep pole theorem already gives every frequency for nonparallel waves. Here we prove the opposite case. Our argument is by contradiction and the constants are not numerical estimates.

Rotate to the opposite directions $1,-1$, translate to remove the constant at infinity, and rescale lengths by $1/|a|$. These operations on both scatterers preserve equality of the full patterns, by transforming the two solutions and removing the common incident phase. We now have $|a|=1$ and use $k$ for the rescaled frequency. In this normalization $k$ can be bounded below by a positive constant in a counterexample. Indeed the obstacles are contained in a fixed disk by [the bounded-degree estimate](at-most-one-rational-wall-can-collapse.md). Monotonicity of logarithmic capacity and [the planar small-obstacle estimate](../scratchpad/planar-nicholson-radius.md) apply.

If the theorem fails we can therefore take a sequence of matches to distinct obstacles with
$$
               d\to\infty,\qquad k\ge k_0>0,\qquad
                         \log(2+k)=o(d).                                 \tag{1}
$$
For example take successively $\theta=1/n$ and lower depth $n$. For each member of this sequence fix a reached off-wall common zero arc with **noncompact projected germ**, meaning not contained in any compact analytic curve in $Z\times Z$. Such an arc is necessary by [the clean path argument, Section 1](several-poles-over-the-same-point.md). Indeed $m(m-1)^{d-1}>N$ eventually. Work with its parameter disk and the projections $P,Q$ as there. All assertions as $H\to\infty$ below are first for one fixed member of (1). Uniform statements in $d$ will be specified separately.

## 1. Stopping at different heights in different lifts

Fix a small number $\sigma=e^{-\lambda d}$ where $\lambda>0$ is chosen below. Use the cuts of Section 1 of [the positive fraction proof](a-positive-fraction-of-bounded-shifts.md) with $R=e^H$, original tile cutoff $e^{H^{3/4}}$ and ordinary diamond cuts. Omit its seam cuts. Here all finite coordinates over ordinary ends and on compact portions away from punctures are bounded for each fixed map, by rationality and the separation of its finite poles from $\Lambda$. As before take an artificial parameter circle with mass $O(e^{-4H})$.

For each auxiliary lift use the following additional cut. If there is an access from the specified field anchor to its cutoff horocycle of cylindrical length and crossing count at most $H^{10}$ whose reverse walk avoids every mark, use the upper log height $H^{5/4}$. In all other lifts use $\sigma H$. Log heights can use standard cusp coordinates $2\pi\Im z$ in the upper half-plane of width one. We call the latter lifts bad. They are chosen **before** taking the Dirichlet mean. If necessary choose regular levels within one unit of these heights. There are only countably many lifts, locally finitely many boundaries on the disk covers, and at a critical preimage of a regular cut edge one still has exterior sectors. The cut domains contain a fixed neighborhood of the origin for sufficiently large $H$.

The ordinary cuts give the same bounds $CH+O(1)$ for all height means and both hyperbolic distance means as in [Section 2 of the opposite-wave comparison](opposite-waves-at-two-reflected-ends.md). This includes the auxiliary heights even though their upper bounds are larger. Write $L$ for the sum of the smoothed cylindrical distances plus one. By [the exponential moment estimate](a-larger-growth-class-on-the-reflected-tiles.md) with upper log height $O(H^{5/4})$, the mass of $L>H^5$ is $O(\exp(-cH^{5/4}))$. These arguments use the fixed punctured surface throughout. In particular the leading constant $C$ in the hyperbolic distance means can be taken independent of the arc and map, since changes of initial points and physical log charts cost additive constants.

For $K>1$ the upper limit of the mass of bad auxiliary cuts is bounded by
$$
                            C/K+C K N q^d/\sigma,\qquad 0<q<1,            \tag{2}
$$
with fixed constants. Discard hyperbolic distances above $KH$ and $L>H^5$. The remaining lifts in this estimate obey precisely the two distance restrictions of Section 2 of the deep pole theorem. Its bound (2) on the sum of their positive harmonic heights at the initial point applies. The individual heights on the bad cuts are at least $(\sigma H-O(1))/(2\pi)$, so the mean identity gives (2). All other auxiliary cuts cost $o(1)$ by the height mean. Take $K=e^{\lambda d}$ with $3\lambda<-\log q$. The bound in (2) is $O(\sigma)$, uniformly. These estimates of **mass** are distinct from the bounds needed for a second moment.

Put $A=ik/2$ and $V=Z_1-Z_2$ as in the positive fraction proof, where $Z_1,Z_2$ equal $AT,AS$ in the ordinary charts and vanish off slightly enlarged ordinary ends. We claim
$$
                        \langle |V|^2\rangle
                             \le \exp(C_1\sigma H+o(H))                   \tag{3}
$$
with $C_1$ independent of the sequence. On $L\le H^5$ any auxiliary endpoint can be reached either by a clean access of polynomial cost followed by turns and a ray, or, in a bad lift, by a polynomial-cost access with terminal size at most $C e^{\sigma H}$. For a clean access the adjustment along the horocycle is polynomial by the horizontal displacement estimate of the deep pole proof. The walk stays unmarked and the auxiliary positive log costs are polynomial in $H$. For a bad one Section 3 there gives at most
$$
                           C_f (1+H)^b e^{C_r\sigma H}
$$
in positive log, and the modulus of the final argument is at most $C_f e^{r\sigma H}$. Here bounds denoted by $C_f$ may depend on all fixed wave and map data. Exponents $b,C_r$ can be taken fixed for the specified bounds on orders. The variable access bounds need no uniform constants on the compact parts as $d$ varies.

For detail, on an auxiliary cut, if the other side is ordinary of size exceeding $\exp(C_2\sigma H+o(H))$ with $C_2$ large enough, it is reflected. At any fixed angular margin its growing sign cannot be balanced by the auxiliary bound. This is (4) of the deep pole proof, also using the clean access version there. Hence on these cuts for each sufficiently small fixed $\delta>0$,
$$
                   |\Re V|\le 4\delta |V|+
                                  \exp(C_2\sigma H+o(H)).
$$
The same estimate holds on original cuts by the positive fraction proof. On an ordinary main cut away from the tip region $|\Re Z_i|<R^{1-\nu}$, $\nu>0$ sufficiently small and fixed, an auxiliary partner is impossible for large $d$. Indeed the ordinary leading rate is at least $R^{1-\nu}$. The crude errors of the ordinary trace use a polynomial in $H$ and $R^\nu$ plus a rate chosen below half the triggering rate, by Section 1 of [the double comparison](comparing-the-two-projections-on-the-double.md). In the terminal integral a larger opposite argument adds at most polynomial factors in $e^{r\sigma H}$ to the thresholds. Explicitly the last half-ray relative cost is bounded by
$$
 C_f e^{r\sigma H} R^\nu R^{-2}
                       \exp(C_f e^{r\sigma H} R^\nu R^{-2}),
$$
and earlier terms have a strict loss in real rate with additional log costs polynomial in $H,R^\nu,e^{r\sigma H}$. These powers are fixed by the integral estimates. First choose $\nu$ sufficiently small, then $d$ sufficiently large. Thus the only possible partner there is ordinary, also reflected, and the two real rates agree up to a bounded error. Opposite signs of the growing rates would leave one signed equation with just one growing term. The tips cost $O(R^{-4})$ by taking the power and diamond slope as in Section 2 of the positive fraction proof. The exceptional length and artificial costs are smaller than required for (3). Applying the mean identity for the square of the difference of the two holomorphic primitives, exactly as for (5) there, proves (3).


## 2. How large a shift is necessary

Remove also the tips with $|\Re Z_i|<R/H$, at cost $o(1)$ as in the positive fraction proof. By (3), omitting another $o(1)$, we have on a set of mass at least $1-C_3\sigma-o(1)$
$$
\begin{gathered}
          |T|,|S|\asymp_f e^H,\qquad
          |S-T|\le e^{C_4\sigma H+o(H)},\\
          S-T=C_*+O_f(e^{-H+o(H)}),\qquad
          e^{A(C_*+u'-u)}=(-1)^{l+1-l'} .                               \tag{4}
\end{gathered}
$$
Indeed the main cuts are ordinary and the first inequality for the difference makes both ordinary sizes comparable. The last line and a common sector graph for this shift now follow from the last paragraph of Section 2 of the positive fraction proof. Both lists are nonempty, $l,l'$ are their lengths, and $u,u'$ the constant terms of their first steps. The growing sector argument uses comparability along the continuation, which holds since $C_4\sigma<1$ and the angular margin costs only a power of $H$. Call this set the retained part.

We claim that for every fixed integer $b\ge1$,
$$
  \lim_{d\to\infty}\limsup_{H\to\infty}
    \mu_H\{\text{retained},\quad |C_*|\le d(1+k)^b\}=0 .                  \tag{5}
$$
Here and below the outer limit is along (1). Otherwise there is a fixed $\rho>0$ with mass at least $\rho$ for arbitrarily large $H$ on a subsequence of members. The number $n$ of possible shifts in this disk for one member satisfies
$$
              1\le n\le C_m(1+kd(1+k)^b)=e^{o(d)} .
$$
In fact (4) gives a bounded number of translates of a real lattice of spacing $4\pi/k$. In particular $n\sigma\to0$.

For that member repeat Section 3 of the positive fraction proof with these $n$ shifts, pole order $M$ at each ordinary puncture, and
$$
    \eta=\frac{\rho}{4n},\qquad
    a_0=\lfloor(2-\rho\eta/2)M\rfloor,\qquad
    b_0=\lfloor(2-\rho\eta/2+\eta)M\rfloor .
$$
The dimension count there works since $(2-\rho\eta/2)^2+2n\eta^2<4$. Use $s=1/T,\ t=1/S,\ y=t-s$ and $W=\prod_c(y+cs^2)$ over these shifts. On the retained part $|y|\le\exp((-2+C_4\sigma)H+o(H))$. On the specified fraction one factor is $O_f(e^{-3H+o(H)})$ and the others are $O_f(e^{-2H})$. Hence (6) of that proof imposes vanishing to at least weight $(1-C_4\sigma)a_0$ on the retained part and $b_0$ on the specified fraction, in units of $H$ in the negative log after clearing the poles. Elsewhere the upper log bound before clearing is $2MH+O_f(1)$, since auxiliary punctures carry no poles of the test function. Thus the total mean log modulus divided by $H$ is at most
$$
                2M-a_0-\rho(b_0-a_0)+O(\sigma M)+o(1).
$$
The implied constant in $O(\sigma M)$ is independent of $n,M,d$. Since $\sigma=o(\eta)$, first take the member sufficiently far along the subsequence, then fix $M$ sufficiently large. The bound is strictly negative as $H$ tends to infinity. The mean inequality gives a compact analytic equation, a contradiction. This proves (5).

We can now select one $H$ per member on a subsequence, tending to infinity so rapidly that the retained mass tends to one and, outside mass tending to zero,
$$
                        |C_*|> d(1+k)^{b_d},\qquad b_d\to\infty .          \tag{6}
$$
For this use (5) successively with $b=1,2,\ldots$ and decreasing tolerances. At each step $H$ can be taken arbitrarily large after fixing the member. We also take all additive constants in the height and distance means to be $o(H)$ and the mass of ordinary lists of length at most $d$ on the retained part to tend to zero, using the fixed-member short-list estimate. The same convention applies to any fixed-member additive errors below.

## 3. Lists when the maps vary

By [the bounded-degree estimate](at-most-one-rational-wall-can-collapse.md) pass to convergent coefficients with fixed monic denominator degree. Each limiting finite denominator root is on $\Lambda$ by the shrinking diameters of the nested disks. Thus the maps converge off $\Lambda$, with derivatives, to a rational $F$ with a simple pole at infinity, of leading coefficient of modulus one. In particular
$$
                \sum_i\int_{\partial K_i}
                    (F\,d\overline F-\overline F\,dF)\ne0                 \tag{7}
$$
by that estimate and Green's formula, with all parameter circles oriented counterclockwise.

We give the details needed to apply [the reflected list proof](reflected-lists-at-an-ordinary-infinity.md) to the diagonal means. Read each list starting at its ordinary puncture. First, the limiting measures of Section 1 there still have positive mass on every cylinder in both halves and preserve null sets when a reduced prefix is attached or removed with the appropriate parity. Indeed the punctured surface is fixed, with the additional punctures $B$ deleted. The ordinary height on the retained part is $H+o(H)$, including the change to fixed charts, and the upper bound is $H+o(H)$ everywhere. The difference of the two separate ordinary height means for each projection is $o(H)$ by the compact Poisson comparison. Hence the same untagged density $1/(4\pi)$ results. In testing by a bump, the bounded regular part of its logarithmic potential is fixed and any initial puncture heights are taken to be $o(H)$. The tagged harmonic densities are dominated by the untagged one and extend also over $B$. Thus the Green formula and the seam comparisons there apply without any fixed choice of arc along the sequence.

For every $\delta>0$ outside mass less than $\delta$, on the retained part both lists satisfy, writing $X_j(T)=u_j+\sum_{h\ge1}v_{jh}T^{-h}$ and similarly with primes for $Y_j(S)$,
$$
          |u_j|\le C_\delta e^{\epsilon j},\qquad
          \sum_{h=1}^6 |v_{jh}|\le C_\delta e^{-\kappa j},
                 \qquad |u_l|\le C_\delta.                               \tag{8}
$$
Here $\kappa>0$ is fixed and $\epsilon>0$ can be taken arbitrarily small. All these constants are independent of the member. We justify uniformity in the block estimate and the separation from the poles.

* Use distance from the initial projection $b_*$ of the parameter origin. Distance above $KH$ costs $C/K+o(1)$ once. For a prescribed block of length $s$ at any position, the proof of (2) in the reflected list proof gives the bound $C(K+1)q_1^s$ with fixed $q_1<1$. In fact evaluate the positive lift heights directly at $b_*$, avoiding a Harnack constant depending on the arc. For $b_*$ projecting into the compact core, orbit separation is uniform. Its tile is the original or a first neighbor, so ending the reduced walk there instead of the original tile loses at most the last letter of the specified block. The union of target tiles in that proof with this shorter block gives a height sum at most $C(1+KH)q_1^{s-1}$. This includes length one by the unrestricted height sum.
* If $b_*$ is in a horoball, omit its own lift at cost at most its initial height. For the remaining selected lifts take the Poisson average on the bounding horocycle as in Section 2 of the deep pole proof. Every point $b'$ there belongs to the same tile as $b_*$, since that horoball and its boundary avoid the seams. The same block estimate for the sum therefore holds with $KH$ replaced by $KH+\operatorname{dist}(b',b_*)$. The extra term has finite Poisson average for this member, since distance grows at most logarithmically along the horocycle. Take $H$ large compared with that average. The omitted own lift, if ordinary, is excluded on the retained part by the short-list restriction. Division by the ordinary height proves the stated uniform bound, simultaneously in block length and position.
* For step $j$ compare the first $\lfloor\gamma j\rfloor$ nesting letters, in reverse order of application, with the addresses of the poles and the limiting denominator roots in the corresponding plane. Exclude agreement with that many letters for the addresses of at least that length. For $j\ge j_0$ this costs at most $C/K+o(1)+C(K+1)\sum_{j\ge j_0}q_1^{\lfloor\gamma j\rfloor}$ in all, for each fixed small $\gamma>0$. At a disagreement the distance is bounded below by $c\eta_0^{\gamma j+2}$ for some $0<\eta_0<1$ as in the reflected list proof. A shorter pole address agreeing to its end gives the same lower bound on the step-$j$ tile. Indeed at the shorter depth the projected pole is one of a fixed finite set of interior points of a tile, a positive distance from each subsequent disk. Apply the lower Lipschitz estimates through the common substitutions. For the finitely many $j<j_0$ use convergence on the fixed compact ordinary charts, which avoid $\Lambda$.
* On these tiles the monic denominator and the bounded numerator coefficients bound the values and difference quotients by a fixed power of the inverse pole distance times a constant. For differences subtract the fractions over the product of their denominators. This avoids any bound on individual partial fractions at coalescing poles. The contraction and Cauchy estimates of Section 3 of the reflected list proof now give (8), by choosing $\gamma$ sufficiently small. The reciprocal physical disks at infinity can be chosen uniformly by convergence there with a nonzero leading term. For the separate terminal bound discard a long fixed nesting prefix of each pole as seen from the original tile, costing $Cq_1^s$ for length $s$ by the return barrier, increasing $q_1$ if necessary. Here eventually $d>s$.

The same exclusions for the limiting roots show that almost every infinite list has the tail separation used in Sections 2 and 3 of [the area identity proof](the-area-identity-at-critical-centers.md). For this first take limits of finite unions of the indicated cylinders, then increase the number of positions and finally let $j_0,K$ increase in that order.

## 4. Comparing through order five

Put $v_j=v_{j1},\ w_j=v_{j2},\ v=v_1$, and use primes on the other list. Write $C=C_*$ for one shift in (4). The fixed-list comparison of Section 1 of [the opposite-wave proof](opposite-waves-at-two-reflected-ends.md) applies on the ordinary ends. In particular $v=v'$ and the common formal graph for the two signs has the form
$$
               S=T+C+L_2 T^{-2}+O(T^{-3}),\qquad
                      L_2=P_1-P_2+2vC,                                 \tag{9}
$$
with the order two coefficients $P_1,P_2$ of that proof. The term at $T^{-1}$ vanishes by equality of $v,v'$. This is a comparison for each fixed graph. No remainder bound uniform over the graphs is needed.

Use (4) of the area identity proof and take the logarithm after dividing out $(-1)^l e^{\alpha(T+u_1)}$, with $\alpha=\pm ik/2$. Form the even part by averaging the two signs on the common graph. Write this even part as
$$
                  2v x^2+E x^3+J x^4+I x^5+O(x^6),\qquad x=1/T,          \tag{10}
$$
and likewise with primes and $1/S$ on the second side. The even parts are equal. Indeed in the logarithmic zero equations the leading constants cancel by (4) and all the remaining terms from the exponential of $S-T-C$ are odd. The quadratic coefficient is the one computed in the opposite-wave proof.

We need the following bounds on (8), for some polynomial $P_\delta$ in $1+k$, denoted below by $P$. Its degree is fixed independently of the lists and of the member.
$$
\begin{gathered}
       |P_1|+|P_2|+|E|+|E'|+|J|+|J'|\le P,\qquad
                  |I|+|I'|+|L_2|\le P(1+|C|),\\
       |E-2B_1|\le P |v|,\qquad
       B_1=3w_1-\sum_{j=1}^l v_j(u_{j+1}-u_{j-1}),\quad
                           u_0=0,\quad u_{l+1}=u'_{l'}.                 \tag{11}
\end{gathered}
$$
Here $B_1$ is the expression in (2) of the area identity proof in the original coordinates, without translating by a quotient involving $v$.

For clarity, we justify the polynomial bounds without estimating the full sector solution. Use a fixed real physical anchor of sufficiently large modulus, available by the uniform enclosure, avoiding the finitely many projected points for each map by a bounded adjustment. Factor out $e^{\alpha T}$ and the first constant $e^{\alpha u_1}$ in the segment equations. The starting series $\exp(\alpha(X_1-u_1))$ has constant one. Work modulo $x^6$. At a backward displacement $h$, replace $x$ by $x/(1-hx)$ and integrate monomials $h^s$ by $s!/\alpha^{s+1}$ as in (5)–(6) of the area identity proof. These are the power series rules justified by the fixed-segment comparison for either sign.

In particular an integral term acts on a series by a strictly order-increasing linear map. For a finite opposite argument it raises order by at least two. At the first inverse, with opposite argument $T$, it raises order by at least one. To see the bounds on these maps, a kernel term of index $t\ge0$ is a numerical multiple of
$$
       (k^2/4)^{t+1}(y-b_0)^{t+1}
        (X_j(T)-X_j(T-h))^t X_j'(T-h),
$$
where $b_0$ is the anchor and $y$ the opposite argument. The last two factors start at order $2t+2$ together, so even $y=T$ leaves order at least $t+1$. Only finitely many terms and moments enter. Each matrix entry for a finite operation contains a decaying coefficient from the differentiated coordinate $X_j$, times a polynomial of bounded degree in neighboring coefficients, $k$ and $1/k$. In using this statement at the last step first freeze the opposite endpoint at an independent bounded number $y$. Derivatives with respect to this number satisfy the same bounds. By (1) and (8), choosing $\epsilon$ small, the norms of these strictly order-increasing parts are bounded by $P e^{-\kappa j/2}$. The first inverse uses only bounded first-step data. Inverses are finite geometric series here. In any product of the resulting identity plus order-increasing maps, at most five order increases can contribute. The sum of products of at most five of the bounds is controlled by a polynomial in their sum, independent of the number of factors. Logarithms after sign normalization also use just a finite polynomial since the constant is one. The same reasoning bounds the derivative of each coefficient with respect to $v_1$ on the bounded segment joining $0$ to $v_1$ with all other input data held fixed.

The frozen final argument first enters at order two, and at that order the term depending on it is $-\alpha v_l(y-b_0)$ from the final transfer, odd in the sign. Consequently its effect on the even logarithm starts at order three. On inserting
$$
           Y_{l'}(S)=u'_{l'}+v'_{l'}x+(w'_{l'}-Cv'_{l'})x^2+O(x^3)
$$
the shift thus first enters (10) at order five, at most linearly. For the second side use the inverse shift $-C$. The odd order two terms use just the bounded constant endpoints, giving the bounds for $P_1,P_2$ and hence $L_2$ by (9). Finally at $v_1=0$ the calculation (5)–(6) of the area identity proof gives $E=2B_1$ exactly. It needs only the constant value of the last opposite argument at this order. The derivative bound just proved and the formula for $B_1$ give (11) for arbitrary $v_1$.

Now re-expand the primed expression in (10) in $x$ using (9). Equality gives
$$
\begin{aligned}
 E &= E'-4vC,\\
 J &= J'-3E'C+6vC^2,\\
 I &= I'-4J'C+6E'C^2-8vC^3-4vL_2 .
\end{aligned}                                                            \tag{12}
$$
In the last line the correction $-4vL_2$ comes from $2v/S^2$. On (6) and (8), divide the second difference by $C$ and the third by $C^2$. By (11),
$$
               -3E'+6vC=o(1),\qquad 6E'-8vC=o(1).
$$
The determinant is $-12$. Thus $E'\to0,\ vC\to0$ and $E\to0$. Also $P|v|\to0$, so $B_1\to0$. These statements hold outside arbitrarily small mass, by first fixing $\delta$ and then decreasing it.

## 5. Contradiction in the limit

Every first letter in each starting half has positive limiting mass. Its first coefficient converges to the corresponding one for $F$. The conclusion $v\to0$ outside arbitrarily small mass therefore gives $F'(c_i)=0$ for every center, by the explicit formula in the opposite-wave proof. For the limiting lists use the germs of $F,F^\#$ and denote their coefficients by $u_j,v_j,w_j$ now. We have
$$
                        3w_1+\sum_{j\ge1}
                        (u_jv_{j+1}-u_{j+1}v_j)=0                        \tag{13}
$$
almost everywhere for both starting halves. Indeed the finite expression $B_1$ has the same sum up to $l-1$ with extra term $-v_l u'_{l'}$. The latter tends to zero and the tails are summably bounded on (8). Every fixed truncation converges on each cylinder by convergence of the rational maps there. Applying the truncation and mass-loss argument of Section 2 of the area identity proof gives (13).

Sections 3 and 4 of that proof now apply to $F$. They need only the tail separation, the prefix comparisons, the zero first coefficients, (13), rationality with poles on $\Lambda$ and a simple pole at infinity. In detail the sum of the differentials $F_j\,dF_{j+1}-F_{j+1}\,dF_j$ along each list has zero residue at infinity and zero constant coefficient in the reciprocal physical coordinate. Using common even prefixes gives list independence by the identity theorem inside a third disk. The two resulting differentials have difference on the seams given by $F\,d\overline F-\overline F\,dF$ with the second differential pulled back by reflection. Integrating gives zero total by the residue theorem. This contradicts (7), which is precisely where the possible loss of regularity of the limiting physical walls had to be addressed. This proves the theorem.

**What worked.** The smaller cutoff at the exceptional auxiliary lifts leaves an exponentially small loss in the count. The fifth-order comparison (12) handles small first derivatives without dividing by them. The limit of the boundary integrals stays nonzero even if one wall collapses. [Checks](check_deep_opposite_waves.py) verify the shift calculation, the count margin and the two cutoff scales.

**Limits.** The depth and frequency constants are existential. This proof does not allow the projected points to vary freely or prove the opposite-wave assertion for unrestricted frequency at one fixed large depth. It also uses a rational exterior map and at least three disks.
