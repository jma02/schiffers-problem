# A single wave with polynomial growth on reflected tiles

Use the planar hypotheses of [the double comparison](comparing-the-two-projections-on-the-double.md). Thus $G$ is the exterior of a finite collection of at least two disjoint closed disks. The limit set $\Lambda$ consists of the points given by infinite nested reflections. A tile of depth $l$ is a reflected copy of the exterior obtained by $l$ steps without adjacent retracings. Suppose $f$ is regular and one-to-one on the original closed exterior with $f(z)=az+O(1)$ at infinity, $a\ne0$, and holomorphic and single valued on $\mathbb C\setminus\Lambda$. Assume only that for some $C,N$,
$$
                |f|\le C(1+l)^N\qquad\text{on closed tiles of depth }l\ge1 .
$$
Let $D$ be the bounded solid with exterior $f(G)$, omitting infinity.

**Theorem.** For every $k>0$ and every prescribed direction $d\in S^1$, equality of the full complex sound-soft far-field patterns at $(d,k)$ for $D$ and an arbitrary admissible sound-soft solid $D'$ with connected exterior implies $D=D'$.

This removes both additional assumptions in [the one-wave proof for curved arrays](one-wave-for-curved-images-of-disk-arrays.md). The first reflected coordinates can have vanishing derivatives at infinity, and we do not require Hölder continuity across the limit set. In particular there is no exceptional pair of directions in this class.

The main step is to prove equality of two differentials **on the original disk of the zero curve**. We do not assume its image in the product of compact surfaces is a compact analytic curve.

## 1. A bounded mean and an equation for the exponential

With just two disks use the removable singularity argument in Section 2 of the double comparison and [the two-disk theorem](one-wave-two-disks.md). Take at least three disks. Rotate so $d=1$. Use the notation of Sections 1–2 of the double comparison. In particular $Z$ is the compact double, $Z^o$ the complement of its two infinities, $\tau$ its antiholomorphic reflection, and $T,S$ the unfolded physical coordinate charts at the infinities. Take the meromorphic differential $\omega$ with principal parts $d(AT)$ at both infinities in their respective coordinates, no other poles and purely imaginary periods, with $A=ik/2$. Its residues vanish. Write $F$ for a local primitive and normalize its real part $h$ by
$$
                            h(\tau z)=-h(z).
$$
Indeed the reflected conjugate differential is $-\omega$ by uniqueness, so an additive real constant gives the stated normalization. In particular $h$ is single valued and zero on all seams. In either puncture chart $F=AT+\text{constant}+O(1/T)$.

Take a common zero arc of the total field and its physical conjugate on a determination reached in the original exterior or in an open first reflected tile, with a regular physical chart on the arc. The two continued fields on the product of disk covers, the common analytic zero curve through the arc, its normalization and the universal disk of that normalization are as in the double comparison. Denote the projections of this last disk to $Z^o$ by $P,Q$. They are nonconstant. On the initial real arc $Q=\tau P$. On the disk write
$$
                 \Phi=F(P)-F(Q),\qquad d\Phi=P^*\omega-Q^*\omega ,
$$
using fixed initial determinations and then continuation. The conclusion we need is
$$
                                    d\Phi=0.                            \tag{1}
$$

We recall the measures used to prove it. Apply the successive Dirichlet means in [the branching proof, Section 3](one-wave-three-or-more-disks.md), with upper scale $R_s=e^{H_s}$, $H_s=2^{s-1}H_1$. Use the changes in Sections 1–2 of the double comparison through (8) there, with the planar first wave alone. Make one further change: **from the second step onward stop a continuation if either projection returns to its original rim**. From retained points both starting lists have lengths at least $H_{s-1}^{1/4}$. The return estimate (6) of the branching proof applies to either projection and additional cuts only decrease its bound. Hence the return mass is at most $2q^{H_{s-1}^{1/4}-1}$ at step $s$ with fixed $q<1$. All other bounds on the artificial circle, tip, short-list and path-length cuts are unchanged. As there, stopping retains the mass in all later measures. Take $H_1$ sufficiently large. We obtain measures $\mu_s$ of total mass one with
$$
                        \sup_s\int |\Phi|^2\,d\mu_s<\infty .              \tag{2}
$$
In fact, on regular main cuts after the first step the large signed rate forces both ends and **both lists are nonempty**. The logarithmic modulus comparison (4)–(5) of the double comparison consequently bounds $|\Re\Phi|$ by a constant, independently of depth. Only the empty list in that argument could cost a power of the path length bound $M$. On either return cut the corresponding projection is in a compact part, and the estimate is $|\Re\Phi|\le C\delta_0|\Phi|+P_{\delta_0}(M)$ for arbitrarily small fixed $\delta_0$, with a polynomial $P_{\delta_0}$. The integrated square of the polynomial on returns is summable by the return masses and $\int M^b\,d\mu_s\le C_b(1+H_s)^{3b}$. On tips, long paths and artificial cuts use the original exceptional mass bounds and (6) of the double comparison. First-step costs are fixed. Absorb the small multiple by the mean identity for $\Re(\Phi^2)$. This proves (2).

In particular, as in Section 4 of the branching proof, there are good parts of $\mu_s$ with mass at least $2/5$ for all sufficiently large $s$ on which
$$
     |T|,|S|\asymp R_s,\qquad
         \operatorname{dist}\big(e^{A(T-S)},\mathcal B\big)
                      \le C(1+H_s)^b/R_s                               \tag{3}
$$
for some fixed finite $\mathcal B\subset\mathbb C^*$ and fixed $b$. Indeed one keeps $M\le H_s^5$, $|\Phi|\le H_s^2$ and a fixed angular margin at the triggering end. The two coefficients in the growing comparison range over a finite set by (5) of the double comparison. These estimates require no comparison of derivatives.

Let $\chi$ be the unitary character on loops of $Z$ given by $\exp\int\omega$. It is defined on the filled surface since the residues vanish. For the two projections take the product character $\chi\boxtimes\chi^{-1}$. On the product of the two covers put $E=e^{F(P)-F(Q)}$, temporarily using $P,Q$ also for the independent projections. On the parameter disk this is $e^\Phi$.

If $\chi$ has finite order $m$, the function $E^m$ is single valued on the product $Z^o\times Z^o$. Equation (3) and the constant terms of the four charts put $E^m$ within $O((1+H_s)^b/R_s)$ of a fixed finite set on the good parts. The product of its differences from these finitely many values has log modulus at most $-H_s+O(\log H_s)$ there and at most $C(1+|\Phi|)$ elsewhere on the disk. By (2) its logarithmic means tend to $-\infty$. The subharmonic mean inequality forces the product to vanish identically, proving (1). A finite-order zero at the parameter origin can always be divided out, since all averaging boundaries stay outside a fixed neighborhood of it.

Suppose henceforth that $\chi$ has infinite order. The first polynomial construction in Section 4 of the branching proof gives on our projected curve
$$
                   \mathcal R(P,Q)=\sum_{j=0}^m b_j(P,Q) E^j=0,          \tag{4}
$$
where $b_j$ are meromorphic sections on the compact product with character $\chi^{-j}\boxtimes\chi^j$, poles only along the punctures and not all zero. More explicitly the coefficients are linear combinations of products of meromorphic sections in the single variables in flat local frames. In such frames differentiation uses ordinary holomorphic coordinates, and changes of frame are constant phases. The expression $\mathcal R$ is single valued and holomorphic on $Z^o\times Z^o$.

To recall the count, pole allowance $L$ at both punctures in each variable gives dimension at least $(m+1)(2L+1-g)^2$ with $g$ the genus of $Z$. In a puncture pair write $E=e^{A(T-S)}$ times a holomorphic unit in the two reciprocal variables. Clear both poles and impose total vanishing order $6L$ at their common origin and each value of the independent third variable $e^{A(T-S)}$ in $\mathcal B$. This costs at most $4|\mathcal B|\binom{6L+2}{3}$ linear conditions. Take $m$ sufficiently large after fixing $L>g$. The logarithmic bound on the good parts is $-4LH_s+O(\log H_s)$ by (3). Elsewhere it is $2LH_s+m|\Re\Phi|+O(1)$. As their mean tends to $-\infty$, (4) follows. The function $\mathcal R$ does not vanish on the whole product. Fix a generic second point and approach a first puncture along a growing ray. The largest nonzero exponential power dominates all smaller ones with meromorphic coefficients.

## 2. Finding points with small differential ratio

We record the area argument explicitly. For a smooth function $v$ on the parameter disk there is a nonnegative measure $G_s$ such that
$$
               \int v\,d\mu_s-v(0)=\int\Delta v\,dG_s .                  \tag{5}
$$
At each harmonic replacement use the Dirichlet Green function with the starting point as pole, times plane area, normalized for $-\Delta$. Integrate against the mass being replaced and add the measures over the first $s$ steps. The intermediate values telescope and stopped masses contribute nothing. Each fixed step takes place inside a compact subdisk. Thus (2) gives
$$
                          \int|\Phi'|^2\,dG_s=O(1).                      \tag{6}
$$
In contrast, for **every** nonempty coordinate disk $U$ compactly contained in $Z^o$, writing $x$ for its coordinate, we have
$$
              \int_{P\in U}|(x\circ P)'|^2\,dG_s\ \ge c_U H_s             \tag{7}
$$
for large $s$. Choose a smooth nonnegative bump supported there with integral $4\pi$ in $x$ area. On $Z^o$ solve $\Delta v$ equal to this bump in the sense of Laplacian times area, with $v=\log|T|+O(1)$ at each puncture. This is the compact Poisson equation after subtracting the two cutoff logarithms: each logarithm contributes a point mass $-2\pi$ on filling the puncture and the total right side is zero. The function is bounded below. Apply (5) to $v\circ P$. Its boundary mean is at least $(2/5)H_s-O(1)$ by (3), and its Laplacian is the bump composed with $P$ times the squared derivative in (7). This proves the estimate.

Consequently for **any** $x_0$ in a fixed ordinary chart there are points on the parameter disk with
$$
                x(P)\longrightarrow x_0,\qquad
                (x\circ P)'\ne0,\qquad
                      \Phi'/(x\circ P)'\longrightarrow0.                 \tag{8}
$$
Indeed shrink disks about $x_0$ and take $s$ large separately for each disk in (6)–(7). We can avoid any countable exceptional set in choosing $x_0$.

Suppose (1) fails. After passing to a subsequence the second points in (8) converge on $Z$. For generic $x_0$ they cannot converge in $Z^o$. Here and below generic in a coordinate disk means outside a countable set. In fact (4) defines a proper analytic subset of $Z^o\times Z^o$. On its reduced one-dimensional part omit the projections to the first factor of the singular points, the constant-first-coordinate components and the critical points of the nonconstant first projections. These amount to at most countably many values by local finiteness and second countability. On each remaining local graph $Q=Q(x)$ the ratio in (8) is the coefficient of $\omega(x)-Q^*\omega$. If this vanishes identically on a graph containing a point of our sequence at a regular point of the analytic set, it vanishes on an open part of our parameter disk, giving (1). Otherwise also omit the projections of its isolated zeros, again countably many by taking countably many graph charts. Continuity then rules out an interior limiting point. This leaves only the punctures.

## 3. One point stays finite and the other tends to a puncture

Let $w=1/S$ be the second local coordinate, tending to zero. Use the first local coordinate $x$ as independent variable at each point of (8). In these charts $\omega$ has a bounded coefficient on the first side and coefficient $-A/w^2+O(1)$ on the second. Thus (8) implies, at the selected points,
$$
                   \frac{dw}{dx}=O(|w|^2),\qquad
                   \frac{d\log E}{dx}=o(1).                             \tag{9}
$$
Here and in the rest of this section use the **fixed local** determinations from (4). The second primitive is single valued in this punctured neighborhood, and passage to these determinations changes the logarithm by a constant on each local graph.

After omitting identically zero coefficients write
$$
          b_j(x,w)=w^{n_j}a_j(x,w),\qquad
                     a_j(x,0)\not\equiv0,\quad n_j\in\mathbb Z .
$$
Work near a generic $x_0$ where all $a_j(x,0)$ are nonzero. Each $a_j(x,0)$ continues as a meromorphic section on the first compact surface with character $\chi^{-j}$, by taking the leading Laurent coefficient of $b_j$ in the second variable. For every subset of the indices the corresponding leading sections are linearly independent over constants in these frames. Indeed continuation of a linear relation around loops multiplies the terms by the distinct characters. The resulting polynomial in the character value has infinitely many roots since the image of $\chi$ is infinite. All its coefficients must vanish.

At a zero in (4) at least two largest terms are comparable in modulus, with a constant depending only on the number of terms. If there is only one term there can be no such sequence. Passing to a subsequence with the same largest two indices gives a rational $\lambda$ such that $|E|/|w|^\lambda$ is bounded above and below by positive constants. Set
$$
             I=\{j:n_j+j\lambda=\min_l(n_l+l\lambda)\}.
$$
The selected two indices belong to $I$. Choose $D$ a positive integer with $D\lambda$ integral and use $w=q^D$, $t=E/q^{D\lambda}$. Here $q$ denotes a local root coordinate, unrelated to the return bound. Dividing by the smallest power of $q$ gives a polynomial equation
$$
         B(x,q,t)=0,\qquad B(x,0,t)=\sum_{j\in I}a_j(x,0)t^j,             \tag{10}
$$
with coefficients holomorphic near $q=0$. No nonzero root of the limiting polynomial can be constant on an open $x$ disk by the independence just proved.

We verify carefully the derivative consequence of (10), even with multiple limiting roots. At generic $x_0$ all the distinct nonzero limiting roots are holomorphic functions $t_i(x)$ near $x_0$, distinct from one another and with $t_i'(x_0)\ne0$. To see this take the square-free part of the limiting polynomial over the field of meromorphic functions in $x$. Omit the isolated zeros or poles of the denominators, leading coefficient and discriminant, then the isolated critical points of the local nonconstant roots. There are only finitely many possible slopes $\lambda$ and two punctures, so this causes only countably many exclusions.

For the polynomial depending on $q$ take its square-free part over the field of meromorphic functions on a small bidisk. One can compute this by the Euclidean algorithm with the $t$ derivative. Outside the zeros of finitely many nonzero holomorphic functions the distinct roots are exactly those of this square-free part, with nonvanishing leading coefficient and discriminant. Indeed clear denominators in the factorization, the divisibilities in both directions between the polynomial and powers of its square-free part, and the discriminant. From each exceptional function remove its largest common power of $q$. The remaining functions are nonzero at $(x_0,0)$ for generic $x_0$, by their first nontrivial Taylor coefficients in $q$. Thus after shrinking the $x$ disk and the radial bound on $q$, every distinct root continues as a holomorphic branch over a simply connected subdomain with $q\ne0$.

Write $q_n$ for a chosen root coordinate at the selected points. Pass to a subsequence so that $t$ tends to one fixed nonzero limiting root at $x_0$. On a fixed smaller $x$ disk times $|q-q_n|<|q_n|/2$ continue the chosen branch. It converges there uniformly to the corresponding $t_i(x)$ on reducing the $x$ disk once more. In fact circles of arbitrarily small fixed radius about $t_i(x)$ separate that cluster of roots uniformly on a closed subdisk by (10) and Rouché's theorem. The chosen branch cannot leave the cluster. Cauchy estimates at the selected points now give
$$
           \partial_x t\longrightarrow t_i'(x_0),\qquad
                         q_n\partial_q t\longrightarrow0 .
$$
But $q^{-1}dq/dx=(Dw)^{-1}dw/dx=O(|w|)$ by (9). Therefore on the actual curve
$$
             \frac{d\log E}{dx}
              =D\lambda\,\frac{1}{q}\frac{dq}{dx}
                +\frac{\partial_x t+\partial_q t\,dq/dx}{t}
                     \longrightarrow \frac{t_i'(x_0)}{t_i(x_0)}\ne0 .
$$
This contradicts (9). Together with Section 2 this proves (1) in the infinite character case also.

## 4. Continuing with equal primitive increments

On the real arc (1) implies that $h(P)$ is constant, since $\Re\Phi=2h(P)$ there. We need more than this real level identity. Near any point where both differentials are regular and nonzero, the common zero graph is locally the graph of
$$
                         F(P)-F(Q)=\text{constant}.                      \tag{11}
$$
Indeed (1) puts the nonconstant curve in this smooth graph, and the field identities on the germ imply their vanishing on the graph by the identity theorem. We can continue these identities along paths with the same primitive increments on the two sides until a critical point or puncture is reached. The projections into the disk covers retain their histories.

Here are details on such paths. The zeros of $\omega$ are finite on $Z$ and lie away from the punctures. Their primitive values on all determinations form a countable set. Starting at regular points one can take a horizontal half-line of positive real increments after an arbitrarily small initial displacement avoiding the two countable sets of forbidden values. In particular one can take a small slanted segment with strictly increasing real part followed by this half-line: exclude the countably many slopes through forbidden points and the countably many terminal imaginary coordinates giving a forbidden half-line. One can equally use decreasing real parts. Local inversion continues along each finite segment, since the length measured by $|\omega|$ equals the primitive length. A path of finite such length has a limit on the compact surface, as the finite-order zeros give the same local topology for this length metric and poles are at infinite distance. A critical limit would give an avoided value by taking a local primitive there. At unbounded positive or negative real part, $h$ forces an approach to a puncture, and the inverse of its simple-pole primitive is regular in the reciprocal variable. If the real part stays nonzero, the lift cannot switch halves since the seams have value zero.

Two comparisons will be used at the ends. Suppose the common primitive path eventually has unbounded real part of a fixed sign on a horizontal line. Both large coordinates then satisfy
$$
                       AT=\sigma t+O(1),\qquad AS=\sigma t+O(1),
                           \qquad t\to+\infty,\quad \sigma=\pm1 .
$$
Use the growing sign from the field and its physical conjugate.

* For two direct lists the plane has modulus at least $c e^{2t}$ and the scattered part is $O(e^{2t}/\sqrt t)$. This is the estimate at the end of Section 1 of [the compact disk comparison](one-wave-pairing-of-all-ends.md), with its large-distance variable $2t/k$. It uses the fixed histories of the direct traces and the characteristic kernel, and allows bounded shifts. In the original physical exteriors the same bound follows directly from the layer kernel and its fixed turns.
* With one direct list and one list of length one, the two unfolded points are at the **same puncture**. Write $T$ for the direct argument and $S$ for the other one. The leading terms are $e^{\sigma A(T+u_1)}$ and $-e^{\sigma A(S+u_1)}$ up to relative $O(1/t)$ errors by Section 1 of the double comparison. The first uses $X_1(S)=u_1+O(1/S)$ in the direct plane. Thus cancellation requires $\Re(A(T-S))\to0$. The two local primitive constants have the same real part at the same puncture. It follows that $h(P)-h(Q)=0$ along the whole path, since this difference is constant.

In the original exterior take an arc point away from the finitely many critical points. If $h(P)=h(Q)=0$, continue with increasing real part into the positive region. Both projections stay in the original halves and both lists are empty, impossible. Otherwise, interchanging the names of the projections if needed, start at $h(P)=c>0,\ h(Q)=-c$. Continue with increasing real part. The first projection never leaves its half and the second can cross a seam only at the unique time when its real part reaches zero. A seam at a regular point is locally exactly the zero level, so the crossing, if present, is transverse. We get either two direct lists or one direct and one single reflection. Both alternatives contradict the comparisons above. Thus no such exterior arc exists.

## 5. The original rim and the first reflected tile

If $D'$ has an interior point outside $D$, a path in the exterior of $D$ from this point to infinity has a last exit from $D'$ at a wall patch. By Rellich and continuation the original total field vanishes on that patch. Nontrivial real Helmholtz solutions have regular analytic zero arcs off isolated singular zeros, giving the forbidden exterior arc. Hence $D'\subseteq D$.

At a contact with an original rim, the analytic continuation through the rim agrees with the competitor field on the local exterior side. Near the contact, express the competitor wall in the regular parameter chart. On each open piece leaving the rim, $h$ of the unfolded first projection is locally constant away from the isolated singular zeros, by (1). It is constant throughout such a piece by continuity, and zero on one having an endpoint on the rim. Here the zero level consists locally of the seam and possibly other curves making nonzero angles with it. Indeed at a zero of order $n-1$ of $\omega$ use a coordinate in which the primitive is a constant plus an $n$th power. A $C^2$ wall tangent to the seam cannot leave on one of those other curves. More explicitly in a small neighborhood of any contact the wall is a graph over the seam tangent, and the other zero curves through the contact have tangents separated from it. A departure interval with endpoint at any other nearby seam point is also impossible since the differential there is nonzero. Contact therefore propagates around the rim. The whole corresponding solid component is included by connectedness of the competitor exterior.

Suppose a component is missed. Its collar is free of competitor material. In the first reflected tile choose a physical path beginning on the seam and following the inverse of a primitive along a ray of strictly monotone real part into the open tile, so that it ends at the unfolded infinity of that tile. We explain the choice. At an ordinary seam point the local zero level is the seam, so exactly one of the two real directions enters the desired half. The primitive on an ordinary seam interval has a nonconstant imaginary part. Choose this starting height to avoid the countably many imaginary parts of all critical values, including also the values at the discrete critical points of the physical coordinate on that tile. The inversion argument of Section 4 then applies all the way out and the path avoids the other seams. Its conjugate physical path gives the other projection with opposite real values. Label the increasing one $P$ so that $h(P)>0$ and $h(Q)<0$ after departure. Both lists have length one and the paths are in regular charts up to every finite time.

If the physical image first contacts competitor material at finite time, the local wall there supplies a common zero arc. The fields agree on the reached exterior side by continuation from the collar. Use (1) on this arc, including by continuity at the contact, and write $h(P)=c>0,\ h(Q)=-c$ at the contact. Both projections are regular for $\omega$ there. Even if a real quadrature has a singular zero at the contact, (11) holds as a zero identity through this point by nearby regular subarcs and the identity theorem in the local graph.

Starting at the contact, continue (11) by retracing the $Q$ path to its original seam and crossing it into its original exterior. On this segment the real primitive increment rises from zero to $c$ and then slightly beyond. The other projection starts at height $c$ and stays strictly positive. To avoid critical values on the other projection one may perturb the increment path slightly with endpoints free after the crossing. In detail, start with a short slanted segment of increasing real part followed by a horizontal segment avoiding the countably many critical values of both projections. The inverse for $Q$ remains arbitrarily close to the unperturbed inverse on this compact segment by a finite chain of regular inverse charts. It therefore crosses that same seam, and no other, since it crosses the zero level only once. Continue horizontally to infinity. Now the $Q$ list is empty because the crossing retraces its sole reflection, while the $P$ list still has length one. The second comparison of Section 4 contradicts the constant height difference $2c$.

If the chosen physical image never reaches competitor material at finite time, its two coordinate paths have bounded lengths by the Taylor expansions at the first reflected endpoints. The continued field and first derivatives are bounded there by the competitor, up to a possible final boundary limit. Differentiating the characteristic formula and using Gronwall along the paired paths bounds both traces, as in Section 7 of [the reflection proof](every-finite-disk-array.md). Its kernels are bounded on these bounded paths. But a first reflected trace grows exponentially on the chosen ray for one of the signs. This last contradiction excludes a missed component and proves the theorem.

**Four-dimensional corollary.** In conclusion 2 of the double comparison one may also drop the restriction $N<1/3$, keeping symmetry and the other hypotheses. Indeed use the same two return cuts in the linear incident case. On regular main cuts with both lists nonempty the logarithmic cost in (4) there is now $C+|\log(|T|/|S|)|$. For comparable sizes this is bounded. Otherwise $|\Phi|\ge cR$ there, giving the bound $C_\epsilon+\epsilon|\Phi|$ for the real part. Absorption as in the proof of (7) there gives (2) here for every polynomial exponent. This is enough for the first polynomial construction, the only use of $3N<1$. The remainder of that proof, including the separate treatment of the axis, is unchanged.

**What worked.** Stopping either projection at a return keeps the second moment bounded on the disk of the curve. Green's formula separates this bounded cost from the unbounded variation of a projection through each finite chart. The polynomial relation for the exponential then forces equality of differentials, even if the second coordinate tends to a puncture. The final path uses just one seam crossing.

**What needed care.** Leading coefficients in (10) can have repeated roots. The convergence of roots alone would not justify differentiating them. The fixed first-coordinate disk and the shrinking second-coordinate disk give the two different derivative bounds. The conclusion assumes the stated holomorphic continuation away from the reflected limit set. General smooth walls are outside this argument. [Finite checks](check_character_comparison.py) cover the weighted orders, a splitting multiple root, periods and the two limiting comparisons.
