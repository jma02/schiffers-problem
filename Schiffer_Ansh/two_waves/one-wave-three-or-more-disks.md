# One prescribed plane wave for three or more planar disks

**Theorem.** Let $D$ be the union of $n\ge3$ pairwise disjoint closed disks in the plane. Let $D'$ be an arbitrary bounded sound-soft solid with $C^2$ boundary and connected exterior. Fix any $k>0$ and any $d\in S^1$. Then
$$
 u_D^\infty(\hat x,d)=u_{D'}^\infty(\hat x,d)
        \quad\text{for every }\hat x\in S^1
             \quad\Longrightarrow\quad D=D'.
$$
In particular this covers two prescribed opposite waves. The condition $n\ge3$ enters in a return estimate for reflections. One disk is treated [separately](../scratchpad/soft-disk-angular-fibers.md). The argument here does not include two disks.

We prove that any real analytic zero arc of the total field on a determination reached by a physical path must be an original circle arc. This includes continuation to a first reflected tile. The main difficulty with a single direction is that the growing exponential identifies a phase difference only up to arbitrary integral periods. We first obtain an analytic equation involving that exponential. On each growing sector it permits comparison of both signs on the same continued germ. A further coefficient then bounds the number of possible periods. A second analytic equation, this time on a compact product, finishes the proof.

## 1. Setup and estimates used below

Suppose an arc off the circles exists. Rotate so $d=1$ in complex notation, and put $A=ik/2$. Use the common zero curve of the complexified total field and its physical conjugate. The incident terms in independent coordinates $z,w$ are $\exp(\pm A(z+w))$. We recall the setting and the estimates from [the construction on the doubled exterior](every-finite-disk-array.md), Sections 1–3, and [the single-wave estimates](one-wave-pairing-of-all-ends.md), Sections 1–4.

* The compact surface $Y$ of genus $g=n-1$ consists of the exterior joined to its conjugate across the $n$ circles, with infinities $p_z,p_w$ filled. Write $Y^o$ for the twice punctured surface. The reflected domains $X_z,X_w$ cover $Y^o$. Their tiles make a tree, a tile for each reduced reflection list, with the original tile at depth zero. At an end the coordinate on $Y$ is $1/T$ in its own exterior plane. The actual planar coordinate is $T$ on the original tile and $X_l(T)$ for a list of length $l>0$, using successive circle maps starting from $T$. All nonoriginal tiles have bounded actual coordinates. On a nonempty list,
$$
 X_i(T)=u_i+v_i/T+O(T^{-2}),\qquad
 |u_i|\le C,\quad |v_i|\le C\rho^{i-1},\quad 0<\rho<1.
 \tag{1}
$$
Here $v_1$ is the first squared radius. The uniform bounds follow by contraction on distinct disks.
* On the parameter disk of the normalized common zero curve let $x_1,x_2$ denote the projections to $Y^o$ and also their specified lifts. Write $T,S$ for the two unfolded coordinates in end charts. Let $Z_1=A T$, $Z_2=A S$ there, smoothly cut off to zero off the ends. Set $r=\max(1,|Z_1|,|Z_2|)$. Let $\lambda_i$ be the pulled-back hyperbolic length densities and $D_i=\log(1/(1-|\xi_i|^2))$, where $\xi_i$ are the disk-cover coordinates. Thus $\Delta D_i=\lambda_i^2$. Along almost every radius $D_1+D_2\to\infty$ by Fatou's theorem and properness of the normalization locally in the product of the two disk covers.
* $M$ is a continuous upper bound for two plus the lengths of the compact prefixes and the number of seams of access paths, with radial segments appended at the ends. We take the majorant constructed in Section 3 of the single-wave estimates. If $|Z_i|\le R$ throughout a relatively compact domain of averaging and $H=\log R\ge1$, then the means at a fixed parameter origin satisfy
$$
       \langle D_1+D_2\rangle\le C(1+H),\qquad
       \langle M^b\rangle\le C_b(1+H)^{3b}\quad(b\ge1).
 \tag{2}
$$
The first follows by the bounded-height Poisson formula (12) of the single-wave estimates. The second uses the positive superharmonic majorant for an exponential of the smoothed distance in cylindrical metrics. Both estimates hold also for successive Dirichlet means, keeping part of a measure fixed at intermediate steps, as long as all intervening domains have the indicated height bound. Indeed harmonic functions retain their initial mean and superharmonic functions have nonincreasing means at every replacement.
* For fixed constants $C,B$, all $0<\delta<1/10$, and at least one bounded actual coordinate, we have
$$
 r>C(M/\delta)^B,\quad
 \max_i|\Re Z_i|\ge\delta r
         \quad\Longrightarrow\quad |\Re(Z_1-Z_2)|\le C .
 \tag{3}
$$
Here the bounded coordinate ranges over any fixed bounded set. The proof in Section 2 of the single-wave estimates uses just this boundedness, to control the kernel when the other actual coordinate is large. If one coordinate is compact and the other has an empty list the growing term is the full incident term and the compact trace has only the history bound, also ruling out that case under the two inequalities.
* By Theorem 1 of the single-wave estimates the projected germ cannot be contained in a compact analytic curve in $Y\times Y$ unless the given arc is on an original circle.

Take a meromorphic differential $\omega$ on $Y$ with principal parts $d(A T)$ at both punctures and purely imaginary periods. The prescribed double poles with zero residues are available by Riemann–Roch, as in Section 3 of the single-wave estimates. To arrange the periods, subtract a holomorphic differential. The map from holomorphic differentials to real periods on a homology basis is a real linear isomorphism. Indeed both dimensions are $2g$, and zero real periods would make the real part of a primitive harmonic and single-valued on $Y$, hence constant. For primitives on the two disk covers put
$$
       \Phi=\int^{x_1}\omega-\int^{x_2}\omega,\qquad V=Z_1-Z_2 .
$$
The two estimates we will use are
$$
        |\Re\Phi-\Re V|\le C,\qquad |\Phi-V|\le C M .
 \tag{4}
$$
The first follows from the period normalization, since the real part after subtraction of the principal part is bounded on the compactification. For the second integrate along the chosen paths. On each compact prefix this costs at most a constant times its length, and on an end the remaining differential extends through the puncture.

## 2. Two estimates on the reflection tree

We use harmonic measure only to apply deterministic mean inequalities on the parameter disk. No exceptional set of directions, frequencies or disk configurations occurs.

**Short lists in a high end.** For either projection, with means as in (2), the mass in any tile of depth at most $L$, summed over all such tiles, at $\log|Z_i|\ge H/2$ is
$$
                       O((L+1)/\sqrt H).
 \tag{5}
$$
To prove this consider the integer cover advancing one index from the first half to the conjugate half across circle 1 and advancing zero across all others. Choose a real harmonic function $J$ on this cover of the filled surface advancing by one under the generating translation. Indeed a smooth closed one-form with the required integral periods is obtained using a transverse bump of integral one in a collar of circle 1. Subtract the differential of a smooth function solving the compact Poisson equation to make the form co-closed. Its primitive has the desired property. The lift to the reflected domain differs from the tile index by $O(1)$ by compactness of a filled half. Its hyperbolic gradient is bounded. With $J$ pulled back by the selected projection this gives $\langle J^2\rangle\le C(1+H)$ by $\Delta J^2=2|\nabla J|^2\le C\lambda_i^2$ and (2).

On each tile of depth at most $L$ use the nonnegative end height $\log|T|$ cut off to zero in a fixed small annulus about its puncture, and sum these functions, calling the result $h$. Take the transition annuli free of zeros of the differential of $J$. This is possible since the real harmonic form is the real part of a nonzero holomorphic differential, whose zeros are isolated even at the filled punctures. Thus on the parameter disk
$$
     |\Delta h|\le C\mathbf 1_{\{|J|\le L+C\}}|\nabla J|^2 .
$$
Here $h$ equals the logarithm deep in the selected ends and vanishes outside those end charts. Choose a smooth nonnegative convex function $\psi$ of a real variable, with second derivative at least one on $[-L-C,L+C]$, zero outside a slightly larger interval, $\psi(0)=\psi'(0)=0$, and $|\psi'|\le C'(1+L)$. Then $C\psi(J)-h$ is subharmonic for large fixed $C$. The mean inequality gives $\langle h\rangle\le C(1+L)\sqrt{1+H}$, proving (5).

**Return to the original tile.** There is $0<q<1$ such that, from a point in a tile of depth $l\ge1$, harmonic measure for a parameter-domain cut at the first projection's return to the original rim gives at most
$$
                               q^{l-1}
 \tag{6}
$$
to that return. Additional cuts can only decrease this bound.

Here is a barrier argument. After undoing the preceding reflections, the region behind any seam is a round disk containing $n-1\ge2$ disjoint strictly interior next disks. The compact set of infinite reduced lists behind the seam has a probability measure with bounded logarithmic potential. To see this without any choice of random paths, distribute mass equally among two fixed successor choices at each step and pass to the measure on the nested limit set. The masses at depth $b$ are $2^{-b}$. The first generation has positive separation. All subsequent separations at depth $b$ are at least $c\eta^b$ for fixed $\eta>0$, by lower Lipschitz bounds for the finitely many circle inversions on the other disks. Indeed inversion multiplies the distance of two points by the squared radius divided by the product of their distances to the center, with those distances uniformly bounded above. Thus the measure of any ball of radius $s$ is $O(s^\alpha)$ for some $\alpha>0$. Summing over dyadic annuli gives the bounded logarithmic potential.

The Green potential in the round disk of this measure is positive, bounded, zero at the rim and harmonic away from the limiting set. Its minimum on the successor rims is strictly positive. Subtract a small fixed multiple from one. This gives a nonnegative harmonic barrier on the accessible reflected region, equal to one on the outer seam and at most $q<1$ on the successor seams. All constants are uniform by the finitely many normalized configurations. Pull the barrier back by the projection to the parameter disk. To reach the original rim one must cross the successive ancestor seams in order. The maximum principle applied between these successive cuts multiplies the bounds by $q$ for each complete passage. More explicitly bound the harmonic function giving the return mass first by one, then on the child rims by $q$ using the barrier inside the parent rim, then by $q^2$ on the next rims, and so on. The rest of the cut boundary has zero return data. This proves (6).

## 3. Dirichlet means with a bounded phase difference

We construct measures $\mu_s$ on the parameter disk, each given by finitely many successive harmonic averages at an initial origin. Thus the mean inequality holds for every subharmonic function defined on the disk. Put $H_s=2^{s-1}H_1$, $R_s=e^{H_s}$. At level $s$ part of $\mu_s$ is kept on this boundary to be continued at the next level. Denote this part by $\nu_s$. We will obtain
$$
 \begin{gathered}
    \|\nu_s\|\ge 1/2,\qquad
    \sup_s\int|\Phi|^2\,d\mu_s<\infty,\\
    c R_s^{1-\tau}\le |Z_i|\le R_s,\qquad
    |\Re Z_i|\ge c R_s^{1-\tau}\quad\text{on }\nu_s ,
 \tag{7}
 \end{gathered}
$$
where $\tau>0$ is fixed and small. Both lists there have lengths at least $H_s^{1/4}$ and $M\le R_s^\tau$. We choose $\tau$ sufficiently small for (3) with $2\tau B<1$, and decrease it further below if necessary. All constants may depend on the fixed array, direction and frequency.

Use as main cuts in each end
$$
              |\Im Z_i|+K|\Re Z_i|=R_s,
 \tag{8}
$$
where an integer $J_0$ satisfies $\tau J_0>5$ and $K>4J_0$. Start at the origin and at step one take harmonic measure on the component inside these cuts and a large parameter circle. For this first step only there is no return cut. At step $s\ge2$ continue only the points of $\nu_{s-1}$, keeping all other mass fixed. Replace each continued point by harmonic measure on the component about it inside the new cuts, a larger parameter circle, and **before the first projection reaches the original rim**. Equivalently restrict that projection to the open region behind the original seam containing the starting tile. The first actual coordinate is then bounded up to and including the return cut. The measure after replacement is $\mu_s$.

All these domains can be taken relatively compact and regular. Choose $H_1$ large avoiding critical preimages of the cut edges at the countably many levels. At a preimage of a seam a critical point gives finitely many sectors by the local power map, still with exterior cones. At intersections any one exterior cone suffices. The components at each step are countable and the harmonic averages on each component are measurable in the starting point. Thus the replacements are just integrations against Dirichlet measures. For bounded harmonic functions on the cut domains they preserve the mean, including for functions harmonic on the parameter disk but possibly unbounded at its outer limit. The interiors all satisfy the height bound of (2) at the current level, including all earlier domains.

Choose the artificial parameter circle at step $s$ so the mass there is at most $R_s^{-4}$. For fixed $s$ the mean of $D_1+D_2$ is bounded by (2). The continued starting points are in a fixed compact subdisk from the preceding step, so the new harmonic measure on the circle is dominated by a fixed multiple of normalized angle by the disk Poisson kernel. Radial divergence of $D_1+D_2$ gives the choice exactly as in Section 4 of [the single-wave estimates](one-wave-pairing-of-all-ends.md). The circles can be taken to increase to one. Give priority to this artificial cut at ties.

At each step define $\nu_s$ from the newly reached main cuts by retaining points as follows.

1. Discard from further averaging the tip parts $|\Re Z_i|\le R_s^{1-\tau}$ on a main edge of coordinate $i$, and all points with $M>R_s^\tau$. Together their mass is $O(R_s^{-4})$. For the tips use the nonnegative real part of $(2R_s/(R_s+R_s^{-1}\pm iZ_i))^{J_0}$ cut off in each end. It is at least $c R_s^{\tau J_0}$ at the tip in question, by the bound $1/K$ on the absolute argument of the denominator. Its mean is $O(1+H_s)$ by the compact transition and (2), since its Laplacian there is bounded by $C\lambda_i^2$. For $M$ use a sufficiently high moment of (2).
2. At step one only, discard main edges where the triggering coordinate has an empty list. The discarded mass is $O(H_1^{-1/2})$ by (5) with $L=0$. At all later steps the return cut ensures that at least one actual coordinate is bounded. Thus (3) applies with $\delta=R_s^{-\tau}$ at all remaining main points, since $r$ is comparable to $R_s$. Both real parts have the same sign and absolute values at least $c R_s^{1-\tau}$, and $|\Re\Phi|\le C$ by (4).
3. Discard points where either list has length less than $H_s^{1/4}$. These now have mass $O(H_s^{-1/4})$ by (5), since both coordinates have height at least $H_s/2$.

Discarding a point means keeping its mass there permanently in all future $\mu_s$, not removing it from the mean. Points at return cuts are also kept permanently. At step $s\ge2$ they have mass at most $q^{H_{s-1}^{1/4}-1}$ by (6). The total loss from continuation over all steps is less than $1/2$ for sufficiently large $H_1$, by geometric growth of $H_s$. This proves the mass, size and growth assertions of (7).

We verify the second moment in (7). All first-step contributions cost at most a fixed constant depending on $H_1$. The contributions to $\int(\Re\Phi)^2\,d\mu_s$ from artificial circles and exceptional tips and lengths $M>R_s^\tau$ are summable by their mass bounds, (4) and $|V|\le 2R_s$ at step $s$. On the regular main boundaries, including those stopped for short lists after the growth comparison, $|\Re\Phi|\le C$. These masses together are at most one.

On a return cut the first projection is compact. For arbitrarily small fixed $\delta_0>0$, by (3),
$$
       |\Re\Phi|\le 4\delta_0|\Phi|+C_{\delta_0}(1+M^B+M).
 \tag{9}
$$
Indeed either the threshold fails, or (3) bounds the real difference, or both real parts are at most $\delta_0 r$ in modulus. In the last case $r\le C+|V|$ and (4) applies. The integrated square of the last term of (9) on returns is summable over steps. Use Cauchy–Schwarz with the square root of the return mass and (2) at the full level at which the return occurred. Any power of $H_s$ is dominated by $q^{-{H_{s-1}^{1/4}}/4}$ for large $s$. Finally $\Phi$ is holomorphic, so
$$
 \int|\Phi|^2\,d\mu_s=2\int(\Re\Phi)^2\,d\mu_s-\Re(\Phi(0)^2).
$$
Choose $\delta_0$ small enough to absorb the contribution of the first term in (9) into the left side. This proves (7).

## 4. An analytic equation including the exponential

Call the part of $\nu_s$ with $M\le H_s^5$, $|\Phi|\le H_s$ and with $|\Re Z_i|\ge\epsilon R_s$ on the triggering edge good for a fixed small $\epsilon>0$. Its omitted mass is at most $C\epsilon^{J_0}+o(1)$. Indeed the first two exceptions are $o(1)$ by (2) and (7). For the last, use the same tip function as before, now with the smoothly extended $Z_i$ everywhere **without cutting the function itself off**. Its Laplacian in the compact transition is at most $C\lambda_i^2/R_s$, so its mean is $O(1+H_s/R_s)$. At the specified edge with $|\Re Z_i|<\epsilon R_s$ the function of the appropriate sign is at least $c\epsilon^{-J_0}$ for large $s$. On the good part
$$
 c R_s\le |T|,|S|\le C R_s,\qquad
 |T-S|\le C H_s^5,\qquad
 |\Re Z_i|\ge \epsilon R_s/2
 \tag{10}
$$
by (4), (7) and the edge geometry, for large $s$ at fixed $\epsilon$. The first $c$ can be chosen independently of $\epsilon$.

The normalized phase exponential has a special property there. A fixed finite set $\mathcal B\subset\mathbb C\setminus\{0\}$ satisfies
$$
                  \mathrm{dist}(e^{A(T-S)},\mathcal B)
                                 \le C_\epsilon/R_s .
 \tag{11}
$$
In fact both actual coordinates are bounded and both lists are nonempty. By [Section 2 of the disk-array proof](every-finite-disk-array.md) the signed field with positive growth has two leading terms
$$
   (-1)^l e^{\sigma A(T+u_1)}(1+O_\epsilon(1/R_s)),\qquad
   (-1)^{l'} e^{\sigma A(S+u'_1)}(1+O_\epsilon(1/R_s)),
 \tag{12}
$$
where $\sigma=\pm1$. The remaining history terms are exponentially small relative to these terms because $M\le H_s^5$. The uniformity in the lengths follows from the summable contractions (1) after exact cancellation of retraced transfers. The first centers range over a fixed finite set. Cancellation gives (11) by taking the two parities and both signs.

Write $E=e^\Phi$. On the product of disk covers this has a unitary character in each variable, that is, continuation around a loop multiplies it by a constant of modulus one depending only on the loop. This follows from the periods of $\omega$. The characters extend over the filled surfaces since the residues are zero. In each pair of end charts with local variables $a=1/T$, $b=1/S$, on fixed reference determinations,
$$
                   E=e^{A(T-S)}\,b_*(a,b)
 \tag{13}
$$
for a holomorphic unit $b_*$, by the prescribed principal parts.

Fix a large integer $L$. We construct a polynomial expression
$$
                     \mathcal Q=\sum_{j=0}^{m} Q_j E^j
 \tag{14}
$$
on the product of the two punctured surfaces. In each variable take coefficients transforming with the inverse $j$th power of the corresponding character and having poles of order at most $L$ at either puncture, with no other poles. Equivalently these are meromorphic sections of the flat line bundle for that character with these pole allowances. The flat bundles have degree zero since the characters are unitary. Riemann–Roch gives dimension at least $2L+1-g$ in each variable. Use linear combinations of products of basis elements in separate variables, independently for each $j$. Thus there are at least $(m+1)(2L+1-g)^2$ independent coefficients before substitution of $E$.

The characters cancel term by term in (14). At each of the four puncture pairs make a local polynomial in an independent variable $u$ by replacing $E$ by $u\,b_*(a,b)$ in (14) and clearing poles by $(ab)^L$. Require vanishing of all Taylor coefficients of total degree less than $h=6L$ at every $(0,0,B_*)$, $B_*\in\mathcal B$. These conditions cost at most $4|\mathcal B|\binom{h+2}{3}$, independent of $m$. Choose $m$ sufficiently large to get a nonzero coefficient vector. The local polynomial is nonzero as a germ at every pair since a coefficient vanishing on an open set vanishes identically.

The pullback of (14) to the parameter disk is holomorphic. On all of $\mu_s$ it satisfies
$$
             \log|\mathcal Q|\le 2LH_s+m|\Re\Phi|+O(1).
$$
Indeed the coefficient norms are single-valued and bounded after clearing poles. On the good part (10)–(13) and the imposed vanishing improve the right side to $(2L-h)H_s+O_\epsilon(1)$. This estimate is independent of the determinations at the ends because one evaluates the invariant expression in the fixed reference charts. Choose $\epsilon$ so the good mass is at least $2/5$ for all sufficiently large $s$. After averaging, the bounded second moment in (7) gives
$$
    \limsup_{s\to\infty} H_s^{-1}\int\log|\mathcal Q|\,d\mu_s
                \le 2L-(2/5)h<0 .
$$
By the subharmonic mean inequality the pullback vanishes identically. Here and in Section 6 one can divide by a possible finite-order zero at the parameter origin before taking means. All averaging boundaries avoid a fixed neighborhood of that point, by taking the initial origin away from the first projection's original rim, which is available on the assumed arc off the original circles.

The equation just obtained involves the exponential and need not define a compact curve. Its use is local at one growing end at a time.

## 5. The constant shift has only finitely many possibilities

Fix any sufficiently small $\epsilon>0$. At each good point for large $s$, the common zero germ continues onto a graph at infinity
$$
                             S=T+C_*+O(1/T).
 \tag{15}
$$
The constant is chosen so the two leading terms in (12) cancel exactly for $S=T+C_*$. At the given point
$$
                   |S-T-C_*|\le C_\epsilon/R_s .
 \tag{16}
$$
To recall the argument, (12) gives such a choice of the logarithm and $|\Re(\sigma A C_*)|\le C$. In a fixed small tube about $S=T+C_*$, extend $\sigma A T$ in a narrow sector going rightward from just behind the point. The two real growth rates stay a fixed fraction of the increasing size by (10). The terminal rays may rotate by bounded angles with bounded additions to the prefixes. Divide the field by its first leading factor and compare with $1-e^{\sigma A(S-T-C_*)}$ on the boundary of the tube. Rouché gives a unique simple root and the stated error, uniformly starting at the given point. The other field identity and (14) follow along this graph by the identity theorem.

Now in the cleared local polynomial of Section 4 substitute
$$
          b=\frac{a}{1+a v},\qquad u=e^{-A v}.
$$
The resulting analytic function near $(a,v)=(0,C_*)$ is not identically zero. Otherwise on an open product of punctured charts a nonzero polynomial with meromorphic coefficients in $a,b$ would vanish at $e^{A(1/a-1/b)}$. Fixing an ordinary nonzero $b$ where some coefficient is nonzero and taking $a\to0$ along a growing ray is impossible by domination of the highest nonzero exponential power over all finite pole orders. The identity on the punctured product would follow from the open set by holomorphy there.

Consequently (15), with $v=S-T$, lies on an analytic curve at $(0,C_*)$. After removing any common factor $a^j$ the function is nonzero on the line $a=0$ as a germ. Weierstrass preparation and normalization of the local plane curve give a parameter $t$ in which $a=t^m$ for some positive integer $m$ and $v$ is holomorphic at zero. The branch containing the sector is used. In particular (15) holds on bounded angular continuations with fixed histories, and all coefficients in the local parameter are the same on its two growing sectors for the two signs. The original zero identities persist on the punctured parameter chart by lifting the two projected paths. We use this conclusion separately for each good point. No uniform size of the parameter charts is required.

We detail why this bounds $C_*$. Denote the two first maps by $u_1+a_1/(T-c)$ and $u'_1+a_2/(S-c')$, where $a_i$ are squared radii. Use the variables $t_1=T-c$, $t_2=S-c'$. Write
$$
                 t_2=t_1+L_*+O(1/t_1),
                  \qquad L_*=C_*+c-c'.
$$
For either sign put $\alpha=\pm A$. On its growing sector the logarithm of each contribution after removing its signed leading exponential has the expansion
$$
 \frac{2\alpha a_i}{t_i}
 +\frac{\alpha P_i+2a_i}{t_i^2}
 +\frac{\alpha B_i+2P_i+a_i(6-pa_i)/\alpha}{t_i^3}
 +O(t_i^{-4}).
 \tag{17}
$$
This is the [calculation of the first three coefficients](multiple-zeros-of-the-schwarzian.md), equations (5)–(9), specialized to equal incident coefficients. To clarify its applicability, all intermediate circle maps on each list are fractional linear. The two final bounded arguments have ordinary integer expansions through degree two in either reciprocal variable by (15), with error $O(|t_i|^{-3})$. This suffices for the last integral in (17), which starts at order two. No unramified assumption on the zero graph is needed. The constants $P_i,B_i$ are unchanged under the sign change. We need a **uniform** bound only on $P_i$. Its first-step value is minus the squared radius times the translated anchor. At a bounded-to-bounded step the additional terms are signed products of a coefficient $v_j$ of (1) and a bounded opposite limiting value minus an anchor, by equation (8) of that calculation. The final integral adds one further such product. Thus
$$
                 |P_1|+|P_2|\le C(1+\textstyle\sum_{j\ge1}\rho^{j-1}) .
 \tag{18}
$$
In particular this bound does not involve $C_*$ or the histories.

Subtract the leading constant relation and take the logarithm near one. Comparing the coefficients of the same branch for the two signs gives the following identities. If
$t_2-t_1-L_*=D/t_1+F/t_1^2+G/t_1^3+O(t_1^{-4})$,
the first two orders yield
$$
             D=2(a_1-a_2),\qquad
             F=P_1-P_2+2a_2 L_*+2(a_1-a_2)/\alpha .
$$
These integer orders follow by successive substitution in (17), which also removes any intervening fractional powers in the local parameter. Therefore $a_1=a_2$ and $D=0$. With this equality the third order is
$$
      G=B_1-B_2+2 L_* P_2-2a_1 L_*^2
                      +2(P_1-P_2+2a_1 L_*)/\alpha .
$$
Comparing signs again gives $P_1-P_2+2a_1 L_*=0$. By (18) and the positive minimum of the finitely many squared radii, $|C_*|$ is bounded independently of the good point and $\epsilon$. As $e^{-A C_*}\in\mathcal B$ and $A\ne0$, the constants belong to a fixed finite set $\mathcal C$.

Thus for any fixed sufficiently small $\epsilon$ we now have, on its entire good part for large $s$,
$$
    |b-a+C_* a^2|\le C_\epsilon R_s^{-3}
                 \quad\text{for some } C_*\in\mathcal C .
 \tag{19}
$$
This follows from (16) and $b=1/S$, $a=1/T$. It uses the uniform estimate at the starting point, not a uniform convergence radius for the separate local branches.

## 6. A compact equation and the physical obstacles

If $\mathcal C$ were empty, (19) would already contradict the positive good mass. Set $N=|\mathcal C|\ge1$, $y=b-a$ and
$$
                      P(a,y)=\prod_{C_*\in\mathcal C}(y+C_* a^2).
$$
By (19) and (10), on the good part,
$$
     |a|\le C/R_s,\quad |y|\le C_\epsilon/R_s^2,\qquad
                         |P(a,y)|\le C_\epsilon/R_s^{2N+1}.
 \tag{20}
$$

Allow meromorphic functions on $Y$ with poles of order at most $L$ at each puncture. Products in the two variables span a space of dimension at least $(2L+1-g)^2$. At each of the four puncture pairs clear poles by $(ab)^L$. Expand the cleared germ in
$$
                      a^i y^j P(a,y)^l,\qquad 0\le j<N,
                       \quad i,l\ge0.
$$
Specifically truncate the ordinary Taylor series in $a,y$ before total degree $h$. Divide the polynomial successively by the monic polynomial $P$ in $y$. This gives the indicated basis with unique coefficients, leaving the unexpanded analytic remainder $O((|a|+|y|)^h)$. Require zero coefficients for
$$
                    i+2j+(2N+1)l<h .
$$
By (20) this bounds the cleared germ by $C_{\epsilon,h}R_s^{-h}$. The cost at each pair is at most
$$
        \sum_{j=0}^{N-1}\sum_{l\ge0}\max(0,h-2j-(2N+1)l)
                 =\frac{N h^2}{2(2N+1)}+O_N(h+1).
$$
Take $h=\lfloor(2+\eta)L\rfloor$ with $\eta>0$ so small that $N(2+\eta)^2<2(2N+1)$. For sufficiently large $L$ the total cost at all four pairs is strictly less than the available dimension. Thus a nonzero meromorphic combination $Q$ exists with $h>2L$. The strict gain comes from the additional power in the last bound of (20).

Its pullback is holomorphic on the parameter disk. The global upper bound for $\log|Q|$ at any step $j$ is $2LH_j+O(1)$. On the good part of step $s$ it is $(2L-h)H_s+O_{\epsilon,h}(1)$. The mass of the earlier permanently stopped pieces at steps $j<s$ has summable totals $b_j$ since each is stopped just once. Consequently
$$
             \sum_{j<s} b_j(1+H_j)=o(H_s)
$$
by splitting into a finite initial segment and a tail of small mass. The newly stopped mass at step $s$ also tends to zero. The constant $h$ and the full set of possible shifts are independent of $\epsilon$. Choose $\epsilon$ so small that the omitted mass from $\nu_s$ in (10) is eventually less than $(h-2L)/(4h)$. Since $\|\nu_s\|\ge1/2$, it follows that
$$
 \limsup_{s\to\infty} H_s^{-1}\int\log|Q|\,d\mu_s
            \le -(h-2L)/2+(h-2L)/4<0 .
$$
As in Section 4 the mean inequality forces identical vanishing. The zero set after clearing the poles gives a compact analytic curve containing the projected germ. Theorem 1 of [the single-wave estimates](one-wave-pairing-of-all-ends.md) now gives the contradiction. Every such real zero arc is part of an original circle.

For completeness return to the obstacles. Rellich uniqueness gives equality of the total fields in the unbounded common exterior. If $D'$ has an interior point outside $D$, take a path from there to infinity in the exterior of $D$. Its last exit from $D'$ has a neighborhood free of $D$ with local exterior side in the unbounded common exterior. The true total field vanishes on that patch of $\partial D'$. A nontrivial real Helmholtz component has regular analytic nodal arcs away from isolated singular zeros in the plane, giving a forbidden analytic subarc. Thus $D'\subseteq D$. If $D'$ touches an original circle, continue the true field through that circle by analytic Dirichlet regularity. Local exterior agreement forces the competitor wall to be part of the circle by the same arc argument. Contact is open and closed there. The entire disk then belongs to $D'$ by connectedness of its exterior.

If $D'$ misses a circle, in the first open reflected tile just inside it take the component of the competitor exterior adjoining the rim. This component has no relative boundary in the tile. Such a point would provide a patch of the competitor wall in the tile, with the continued true field agreeing on its exterior side along a path from the rim. This would again give a forbidden zero arc. The connected tile, hence a punctured neighborhood of its center, is in the competitor exterior. The center itself is there since $D'$ is the closure of its interior. Follow a first reflection of a growing radial ray and its physical conjugate to the center. These actual paths have finite length, and the continued field and first derivatives stay bounded by agreement with the competitor. Differentiating the characteristic formula (3) of the [disk-array proof](every-finite-disk-array.md) along the two coordinates bounds the absolute trace derivatives by a constant times one plus the absolute trace values and their integrals along the paths. All actual kernel arguments are bounded. Integration and Gronwall give bounded traces, contradicting the growing first reflected trace from Section 2 of that proof. Thus no circle can be missed and $D'=D$.

## Checks and limits

The [algebra checks](check_one_wave_three_disks.py) test the sign comparison, the weights and the two dimension inequalities. The analytic proof uses the strict return bound (6). For two disks there is only one successor and the limiting set behind a seam is a point. The bounded-potential construction then fails. No uniqueness claim for the two-disk one-wave case or for arbitrary smooth true obstacles follows from this calculation.
