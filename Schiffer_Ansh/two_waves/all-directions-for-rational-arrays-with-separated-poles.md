# Any two distinct directions for rational arrays with separated poles

Let $G$ be the open exterior, including infinity, of $m\ge3$ pairwise disjoint closed disks with centers $z_i$ and radii $r_i$ in the plane. Let $f$ be rational, one-to-one and regular on the closed exterior, with $f(z)=az+O(1)$, $a\ne0$, at infinity. The bounded solid $D$ has exterior $f(G)$, omitting infinity. The two parameter planes use the physical maps $f,f^\#$, where $f^\#(w)=\overline{f(\bar w)}$. A step of label $i$ is one of
$$
      z\mapsto \bar z_i+\frac{r_i^2}{z-z_i},\qquad
      w\mapsto z_i+\frac{r_i^2}{w-\bar z_i}.
$$
Use the open tiles and compact double $Z$ of [the rational image theorem, Section 1](rational-images-of-several-disks.md). Suppose the finite poles of the two physical maps are simple, in open tiles, with pairwise distinct projections on $Z$ away from the two ordinary infinities. At each pole use the large physical value $X$ as coordinate. Each of its $m$ neighbors, obtained by applying one step and then the opposite physical map, has the form
$$
                      B(X)=b_B+c_B/X+O(X^{-2}).
$$

**Theorem.** Suppose at each pole the $m$ neighbor limits $b_B$ are pairwise distinct. Fix any $k>0$ and any two distinct incident directions $d_1,d_2\in S^1$, including $d_2=-d_1$. For every bounded sound-soft $C^2$ solid $D'$ with connected exterior,
$$
          u_D^\infty(\hat x,d_j,k)=u_{D'}^\infty(\hat x,d_j,k)
               \quad(\hat x\in S^1,\ j=1,2)\qquad\Longrightarrow\quad D=D' .
$$
There are no tests on derivatives of $f$ at the centers or at later reflections.

More precisely, even without distinct neighbor limits, a distinct match would require a pole with an exit $C$ and **two** exceptional neighbors at the same value $b\ne b_C$. Here exceptional at $k$ means
$$
      \sum_{n\ge0}\frac{(-k^2 c_B/4)^n}{n!(\nu+1)\cdots(\nu+n)}=0
                           \quad\text{for some }\nu\in\mathbb Z+1/2 .     \tag{1}
$$
The stronger necessary condition with two repeated values holds for nonparallel directions by [the fifth order test](two-repeated-values-are-necessary.md).

For example, take unit disks about $0,6,12$ and $f(z)=z+1/(16(z-1/4))$. On the closed exterior the added term has Lipschitz constant at most $1/9$ by subtraction. Its pole unfolds to $4$ in the opposite half, and the conjugate pole to $4$ in the first half. The three neighbor arguments at the first pole are $4,6-4/23,12-4/47$. Their physical values under $f^\#$ are distinct, as are the conjugates. Yet $f'(0)=0$. The first-derivative requirement of the earlier [all-pairs theorem](eliminating-the-intermediate-pole-resonances.md) fails.

It remains to prove the opposite case. Assume the necessary condition following the theorem fails and rotate the physical coordinates so the directions are $1,-1$. This leaves the first neighbor coefficients unchanged, since coordinates on the two planes rotate by conjugate phases. Put $A=ik/2$, $p=k^2/4$. We use the two outgoing fields with signs $\sigma=\pm1$ and their physical conjugates. The proof works with the two projections $P,Q$ of the parameter disk of any regular off-wall common zero arc reached in the exterior or a first reflected tile. We use [the compact projection estimate](opposite-waves-when-one-projection-stays-compact.md) and its notation. The deleted points of $Z$ are the ordinary infinities and the auxiliary projections of the poles.

## 1. Comparing an ordinary infinity with a pole

Consider a fixed pair of lifted end neighborhoods whose positive harmonic half-plane heights have nonzero common singular part on the parameter disk. Either order of the projections is allowed. The first end is ordinary with nonempty reduced list of length $l$, starting coordinate $T$, coordinates $X_i(T)$ and actual endpoint $X_l(T)$. The second is auxiliary, with a finite actual endpoint $Y(X)$ in the large variable $X$ at the pole. We show that the signed comparison used in the fifth order test is available, with one qualification about the constant shift.

**Scales and exponential terms.** Use Section 2 of [the nonparallel theorem](two-nonparallel-waves-without-a-derivative-test.md) through the determination of the maximal change for **one signed field**. We give details of which conclusions are independent of the angle pair. At a differentiation point of common singular measure the log comparison provides centers
$$
 w_c=R+o(R),\qquad z_c=qR+o(R),\qquad \Re w_c=R,\qquad q>0
$$
in $w=\log X,z=\log T$. The unavailable offsets have the projection-length bounds there. In particular on available bounded offsets $z=z_c+q(w-w_c)+o(1)$. A bounded change of offset gives strict growth of any one desired sign since $q>0$. The growing ordinary rate and the fixed-history bound on the other side give $\Re z_c\le R/2+O(1)$. The polygonal paths and trace maximum in that section now use only this sign. On the ordinary side the leading term is
$$
                           (-1)^l e^{\sigma A(T+u_1)} ,
$$
and the log upper bound is $\max(0,\Re(\sigma AT))+o(e^{\Re z_c})$ on the comparison paths. Both final coordinates are bounded. Thus the one-turn upper and lower bounds of Section 4 of the rational image theorem apply to the other trace, grouped by values as in [the grouping proof](coincident-neighbor-values-at-a-pole.md). No division of slopes for two different waves is used.

In particular $q=1/2$. Write $S=e^{w/2}$ and $U=e^{R/2}$. After extraction, at available bounded offsets,
$$
          T=a_* S+o(U),\quad a_*\ne0,\qquad
          \gamma=Aa_*,\quad \gamma^2=-4p\Delta,\quad
                        \Delta=b_C-b\ne0 .                                \tag{2}
$$
Here $C$ is the exit from the pole toward the actual endpoint and $b$ the value giving the maximal change. Repeat the same argument for the opposite sign on the same subsequence. The scale ratio and phases are already fixed by the two lifts, and the squared equation gives the same value $b$. Each sign has a nonzero odd Laurent part at that value. By (8) of the grouping proof at least one member is exceptional, hence by hypothesis exactly one. Each normalized odd part satisfies the vanishing-change equation at that same member. By Sections 1–2 of [the sine test](sine-test-at-an-intermediate-pole.md), on the respective growing disks the two pole contributions are
$$
             K_\sigma e^{\sigma\gamma S}S^{n_\sigma}
                         (1+O(1/U)),\quad K_\sigma\ne0,\qquad
                         n_\sigma\in\mathbb Z .                           \tag{3}
$$
The two orders $1/2+n_\sigma$ satisfy (1) for that member. In the ordinary term and in (3) the positive exponential segment constructions extend to scaled annuli, with exponentially small errors relative to the respective exponentials on their own growing disks. For the ordinary side use the first segment of [the two reflected ends comparison, Section 1](opposite-waves-at-two-reflected-ends.md), with final argument $Y(S^2)$. For the pole side use the sine test with terminal argument $X_l(T)$, which improves the last kernel estimate. These are the same two constructions as in Section 1 of [the fourth order comparison](fourth-order-comparison-at-two-different-ends.md), before the overlapping-sector argument.

**Moving to the other sign.** Take one available zero in the positive growing disk. The positive approximating equation gives the annular graph
$$
       T=g_U(S)=a_* S+(n_+/A)\log S+D_U+O(U^{-1}),\qquad
                       D_U=o(U),\quad \Re(A D_U)=O(1).                    \tag{4}
$$
Indeed the leading terms have a simple cancellation in $T$ and the logarithm uses the period selected at that zero. Solve for the small remaining displacement by Rouché on a fixed disk. The graph of actual zeros on a smaller starting disk is exponentially close by the segment errors. Simplicity puts the common germ on that graph. The logarithms of the two coordinates on the annular graph are taken with their original lifts, whose angles may drift by $o(R)$.

We justify using this **same** graph for the negative sign on the opposite ray. As in Sections 3–4 of the sine test, use the nonzero analytic continuation $W$ of the positive field minus the physical conjugate of the negative field. The incident terms cancel. Identical vanishing is impossible by the incoming and outgoing radiation conditions and the wall condition. In these variables
$$
 W_{TS}=-p X_l'(T)\frac{d}{dS}Y(S^2)\,W .
$$
The coefficient is $O(U^{-5})$ on the product of scaled annuli. The bound $\log^+|W|\le C U^{3/4}$ needed there still holds, including inward to fixed large cutoffs for lifted angles of size $O(R)$.

Here are the checks on that bound. The reflected ordinary trace with canceled incident input costs $O(1+R+\sqrt U)$ in positive log by the fixed-history estimate for two reflected ends. On the auxiliary comparison paths of Section 2 of the nonparallel theorem, up to log height $1.5\Re z_c$ the fixed-history cost is $O(1+R+U^{3/4})$. On the remaining path the small multiple $O(R e^{-1.4\Re z_c})$ of the maximum can be absorbed, now with the ordinary cost just given and bounded actual arguments. The maximum principle on the offset rectangles therefore gives the initial $O(U^{3/4})$ bound for the final auxiliary trace. The same paths transfer it back through the finite suffix to the trace at $C$ by (5) of [the intermediate pole calculation](passing-through-one-intermediate-pole.md). Apply the one-turn estimate for canceled incidence as in Section 4 of the sine test. The additional change at $b_C$ allowed in Section 3 of the grouping proof costs only $\exp(C(1+|\arg X|+\log|X|))$ in modulus. Thus Gronwall over consecutive turns gives positive log at most $C(U^{3/4}+|\Im w|)$ on the outer line. The quadratic harmonic barrier on the vertical strip in the sine test gives the inward bound. The finite suffix and the last bounded-coordinate formula preserve it.

Consequently (10) of the sine test applies to $W$ by the same three-circle argument in logarithmic rectangles from the cutoff to $\log U+O(1)$. It gives $\sup\log|W|\ge-o(U)$ on fixed small scaled product disks near (4), even for drifting angles. On the graph, $W$ is exponentially small at first and hence on the required lifted half-annulus by the three-circle inequality and the sublinear upper bound. Its transverse derivative has supremum at least $\exp(-o(U))$ on each fixed smaller graph disk. Otherwise integrating the mixed equation from both small graph data would contradict the product lower bound. The double integral has norm $O(U^{-3})$ here, and $g_U'=a_*+o(1)$. The Jensen and Blaschke argument at the end of Section 4 of the sine test supplies one radius on which the derivative stays above $\exp(-o(U))$ throughout the half-turn. Rouché gives the exponentially close simple zero graph of $W$, starting on the common graph. All fields vanish by continuation. Thus on the opposite growing ray one can compare the positive approximating equation and the true negative equation at the same $T$ to every inverse-power order.

In particular (3)–(4) give $n_-=-n_+$ by taking real parts of the two logarithms. Section 5 of the sine test rules out simultaneous zeros in (1) at orders $1/2+n,1/2-n$ for $n>0$. Thus both powers vanish. The normalized odd germs agree by Section 1 of the all-pairs theorem. With fixed opposite argument the two pole logarithms are interchanged by $S\mapsto-S$.

**Controlling the period.** Use $v=v_1$ and $B$ of (1) in the compact projection estimate. Let $H_3,J,K_5$ denote the frozen ordinary coefficients $H,J,K$ of (2) in the fifth order test, with $\alpha=\beta=A$ and $\mu=1$. There is no two-direction lattice here. At the continued point the two constant shifts in the logarithm equations still belong to fixed translates of $(2\pi i/A)\mathbb Z$ and differ by $O(U^{-1})$. They agree exactly at all sufficiently large scales. Denote the common one again by $D_U$, allowing it at first to be unbounded.

Averaging the two sign equations cancels the entire linear term. For the fixed lifts the result through degree three is
$$
          2v/T^2+\widetilde H_3/T^3+O(U^{-4})
                            =c_2/S^2+O(U^{-4}).                           \tag{5}
$$
Here $\widetilde H_3$ uses the actual opposite limit $Y(\infty)$, so $\widetilde H_3-H_3=O(\rho^l)$. Indeed a bounded last argument first affects the ordinary even part at degree three. On the pole side the last integral starts at degree three and the nonconstant part of $X_l(T)$ changes it only at degree four or higher. The resulting frozen pole average is even. Equation (5) is in separate variables, so its remainder does not involve a bound on $D_U$.

It follows first that $c_2=2v/a_*^2$. If $v=0$ we get $\widetilde H_3=0$ directly, and $\widetilde H_3=2\widetilde B$ by (5)–(6) of the area calculation in the compact projection estimate. If $v\ne0$, then
$$
       |T^{-2}-(a_* S)^{-2}|\le C U^{-3},\qquad |T+a_*S|\asymp U .
$$
Hence $T-a_*S$ is bounded. The shift $D_U$ is bounded and can be held fixed along a subsequence by discreteness. Thus the signed equations yield a common expansion to every fixed order by recursive substitution at these points, with the same constant in both. Only this case needs the higher terms.

We have proved that as the ordinary length tends to infinity any limiting list from such pairs satisfies either $v=B=0$ or
$$
 v\ne0,\qquad
 K_5-4D_0J+16vD_0^3-4v a_*^2 L=0,\qquad
 D_0=\frac{H_3}{4v},\quad L=\frac{2vD_0-B}{4\Delta}.                    \tag{6}
$$
For the second case this is exactly the calculation of (3) in the fifth order test, now with (2) and the common expansion just proved. In detail the constant shift tends to $D_0$ by the degree three equation, the degree two displacement tends to $L$ by subtracting the signs, and the degree five average gives (6). The two actual endpoints can be frozen at cost $o(1)$ in these coefficients because the ordinary length tends to infinity. The uniform finite-coordinate bounds used in the fifth order test and Section 1 of [the reflection list proof](varying-the-end-of-a-reflection-list.md) apply. The choices of $a_*,\Delta$ are finite. No uniformity in the error on the annuli as the histories vary was needed.

## 2. Which lists can carry positive weight?

For ordinary ends use the cuts $|AT|=e^h$ on either projection, with $h\to\infty$. For auxiliary ends cut the log heights at $h^{5/4}$. Use the component about a fixed parameter origin and an artificial parameter circle with mass $o(1)$, as in Section 2 of the two reflected ends comparison. Write brackets for the harmonic measure means. The means of all puncture heights and both hyperbolic distances are $O(h)$ by the ordinary cutoff and the compact Poisson comparison. In particular the auxiliary cuts have mass $o(1)$. The cylindrical moment bound with upper height $O(h^{5/4})$ gives $M\le h^5$ outside mass $o(1)$. At heights above $h^{3/4}$ we can discard lists of length at most $\lfloor h^{1/8}\rfloor$ at cost $o(1)$ by the short-list estimate in Section 3 of the nonparallel theorem. On the triggering ordinary cuts we may also assume
$$
                            |\Re(AT)|\ge e^h/h                             \tag{7}
$$
outside mass $o(1)$, by the circular Poisson extension of the angular cutoff in Section 2 of the compact projection estimate. One can first omit a fixed angular width $\delta$, then let $\delta$ decrease, since the arcs in question are eventually inside that width.

For either projection and either starting half weight the means by the corresponding ordinary height divided by $h$ and take subsequential cylinder limits $\nu$ on infinite lists. Section 3 of the reflection list proof applies unchanged. In fact the estimates used there are the $O(h)$ hyperbolic distance mean, the short-list estimate, the bounded ratio of ordinary height to $h$, and the limiting harmonic densities on compact charts. None uses an equal upper cutoff on auxiliary heights. Thus in particular for any nonempty initial string $u$ and compatible $w$ of fixed length $s$ we have
$$
                         \nu([uw])\ge c_s\nu([u]),\qquad c_s>0 .
$$
We show that each limiting measure gives zero mass to $v=B=0$ and to (6) whenever the mixed pairs exist.

**An extension of the differential argument.** For an infinite tail $\mathbf t$ let $f_i$ be its successive coordinate maps starting in either plane, with $f_0=f$ or $f^\#$. Write $\xi_{\mathbf t}$ for its nested limit point and use the differential
$$
 \Omega_{\mathbf t}(z)\,dz=
        \sum_{i\ge0}\big(f_i\,df_{i+1}-f_{i+1}\,df_i\big).
$$
This differential is meromorphic on the **whole sphere minus $\xi_{\mathbf t}$**. To see this take a compact subset avoiding that point. The closed disk with nesting address equal to the first $s$ letters excludes the compact set for some $s$. Apply the first $s-1$ steps. The resulting compact set avoids the closed disk of the next letter, by inversion of the nested disks. The tail from there converges normally after finitely many rational terms by the contraction argument of Section 2 of the reflection list proof. Pull it back and restore the omitted finite terms. This proves the asserted continuation.

Fix a first letter and starting half. For a polynomial $I$ in $B,H_3,J,K_5,\theta$, where $\theta$ is the coordinate of the limit point in Section 2 of the reflection list proof, use
$$
 {\cal D}=\partial_B+2\partial_{H_3}+6\theta\partial_J+
             (12\theta^2+8\kappa+24/A^2+16v)\partial_{K_5}.               \tag{8}
$$
Here $\kappa$ is given there by the inverse starting map. At a cylinder density point of $I=0$ the variation in Section 2 of the fifth order test gives
$$
 ({\cal D}I)(\Omega_{\mathbf t}(q)-\Omega_{\mathbf t'}(q))
   +(\partial_\theta I)
       \left(\frac1{\xi_{\mathbf t}-q}-\frac1{\xi_{\mathbf t'}-q}\right)=0 .\tag{9}
$$
This uses only a single signed pair. To clarify the domain, choose any two tails starting in the same plane and any disk label different from both first letters. Such a label exists since $m\ge3$. For every limit point $q$ in that disk, append a connector and a reversed nesting prefix for $q$ after a sufficiently long beginning of the density point. Append either prescribed tail to increasing finite lengths. The conditional estimate above and the density point property supply two lists in the zero set with these prescribed strings. Subtracting and dividing by the common nonzero Möbius derivative factor gives (9), exactly as in (11) of the reflection list proof. This works in either terminal plane by choosing the connector parity. The continuation just proved extends (9) meromorphically away from the two limiting points.

If mixed pairs exist, some pole has two different neighbor values by (2). Choose tails whose first steps give these two values, in the plane of that pole. The pole can now lie in **either** first disk or in any other disk. All noninitial coordinates are regular at the pole by the distinct projection hypothesis and the reduced paths. The difference of differentials in (9) has double pole coefficient equal to the nonzero residue of the starting map times the difference of the two values. The other term is regular. Consequently $\mathcal D I=0$ at such density points. The coefficients in (8) are fixed by this differentiation. For the polynomial on the left of (6), three differentiations give $12/v^2\ne0$. Applying the density conclusion successively as in the fifth order test proves that (6) has zero mass for each of the finite choices of data.

**Critical letters.** To handle $v=B=0$ we do not need to assume that any mixed pair exists. If this condition holds with positive weight, fix such a first letter and apply (9) to $I=B$. Since $\mathcal D B=1$, all the differentials are then independent of the tail in each plane. Write them as $\Omega_z\,dz,\Omega_w\,dw$. They are holomorphic throughout the finite original exteriors. Indeed at an auxiliary projection choose a list beginning away from the unique marked branch so that no coordinate on that list has a pole there. Elsewhere in the finite open exteriors no list meets a pole. The differentials extend across each seam by a list beginning with a different label. At infinity the Laurent expansion in $x=1/T$ starts with
$$
                (u_1/x^2+2v/x+O(1))\,dx .
$$
Use the critical letter in both planes, since the coefficients in the two planes are conjugate. Both residues are zero.

On the circle of label $i$ put $R_i(z)=\bar z_i+r_i^2/(z-z_i)$. Splitting off the first edge of a list starting there gives
$$
     \Omega_z\,dz-R_i^*(\Omega_w\,dw)
           = f\,d(f^\#\circ R_i)-(f^\#\circ R_i)\,df .
$$
As in Section 4 of [the area calculation](the-area-identity-at-critical-centers.md), the left integrals sum to zero over the counterclockwise parameter circles by the zero residues and the reversed orientations under $R_i$. The right integrals sum to $-4i|D|$ by Green's formula. This contradiction excludes a positive weight of critical lists with $B=0$.

## 3. Only ordinary pairs contribute to the limiting means

Use (7) and discard the exceptional sets of Section 2. The ordinary projection triggering the cut is reflected. The other projection cannot be compact, and if it is auxiliary its height is at least $c h$ for large $h$. This follows from the ordinary dominance estimate (7) in the compact projection proof. With the margin $1/h$ one uses its polynomial ordinary threshold in $hM$ instead of $M$, which contributes only $O(\log h)$ after the logarithm. More explicitly the auxiliary contribution costs at most a polynomial in $M$ and the exponential of the auxiliary height in positive log, while the ordinary signed rate is at least $e^h/h$. The auxiliary list is thus long and the actual argument finite.

We claim that the part with auxiliary partner has mass $o(1)$. Otherwise fix a subsequence with positive limiting mass, a triggering projection and a starting half. Extract the weighted infinite-list measure from Section 2 and also the submeasure from these mixed cuts. The submeasure is nonzero because the triggering ordinary height is $h+O(1)$. It is dominated by the full measure on cylinders and hence on Borel sets. Any limiting list on this part with $v\ne0$ or $B\ne0$ satisfies (2) of the compact projection proof on its sufficiently long approximants for some **fixed** $\eta>0$. This uses continuity and exponential tail control of (1) there. By (8) of that proof the two lifts on those approximants must have common singular part, since $h$ exceeds every fixed multiple of $\log(2+M)$ on these cuts. Taking further subsequences with fixed data, Section 1 then gives $v=B=0$ or (6). This support assertion may be seen by taking longer cylinders about any point in the support and selecting contributing finite lists with lengths tending to infinity. Both alternatives have zero weight by Section 2, a contradiction.

We are left, outside mass $o(1)$, with two reflected ordinary ends. The signed rate comparison with margin $1/h$ makes the other ordinary size at least $c e^h/h$, so its list is indeed long by the short-list exclusion. The leading terms and growing cone in Section 1 of the compact projection proof give
$$
                  S=T+C_*+O(\mathcal P(h)e^{-h}),\qquad
                        e^{A C_*}\in\mathcal B,                            \tag{10}
$$
where $\mathcal P$ is a fixed polynomial and $\mathcal B$ is finite from the first targets and the reflection signs. Each shift is realized by a common sector graph. Here $S$ denotes the second ordinary coordinate. Designate the triggering side as $T$ for this comparison, reversing the shift if the projections are later interchanged.

The shifts are bounded in measure. Indeed a subsequential positive mass with $|C_*|\to\infty$ would, by (5) of the compact projection proof for every fixed $\eta$, give a nonzero limiting submeasure supported on $v=B=0$ on the triggering side. This is impossible. Therefore we may retain $|C_*|\le e^{\sqrt h}$ outside mass $o(1)$, and $|C_*|\le C$ on a fixed positive fraction for some fixed $C$. The latter shifts form a finite set by (10). In particular on the retained part both ordinary sizes are comparable to $e^h$.

For completeness we recall how this finishes the proof. In the local coordinates $s=1/T,\ t=1/S$ at each of the four ordered ordinary pairs, $y=t-s$ is at most $e^{-2h+o(h)}$ in modulus. On a fraction of mass at least $\delta>0$ there is a shift $c$ from a fixed finite set $\mathcal C$ with $|y+c s^2|\le e^{-3h+o(h)}$. Include both signs in this set for the fixed projection order. Put $n=|\mathcal C|$ and $W=\prod_{c\in\mathcal C}(y+c s^2)$. Use the products of meromorphic functions with pole orders at most $N$ at the two ordinary punctures on each factor of $Z\times Z$. For small fixed $\tau>0$ take
$$
         a_1=\lfloor(2-\delta\tau/2)N\rfloor,\qquad
         b_1=\lfloor(2-\delta\tau/2+\tau)N\rfloor .
$$
As in [the positive fraction proof, Section 3](a-positive-fraction-of-bounded-shifts.md), clear the denominators by $(st)^N$ and impose zero coefficients of $s^i y^j W^r$, $0\le j<n$, when
$$
                 i+2j+2nr<a_1
             \quad\text{or}\quad i+2j+(2n+1)r<b_1 .
$$
At all four pairs together this costs at most $a_1^2+2n(b_1-a_1)(b_1-a_1+1)+O(N)$ conditions, by division by the monic polynomial $W$. The leading coefficient is strictly below four for small enough $\tau$. The dimension $(2N+1-g)^2$ for genus $g$ therefore gives a nonzero product combination. Its log modulus on the retained part is at most $(2N-a_1)h+o(h)$, improved to $(2N-b_1)h+o(h)$ on the fixed fraction. The other points cost at most $2Nh+O(1)$, since there are no poles at the auxiliary points. The upper mean tends to minus infinity for fixed large $N$. Pullback to the parameter disk thus vanishes identically by the submean inequality, dividing out a possible finite order zero at the origin.

Every required off-wall germ consequently lies on a compact analytic curve. The unique mark in each auxiliary tree permits an infinite path avoiding that mark. Section 1 of [the shared projection proof](several-poles-over-the-same-point.md) gives equality of the physical obstacles. This completes the proof.

**What worked.** The separate cutoffs permit the selection of a fixed pair of lifts even for opposite directions. The half-turn then compares the two signs on the same graph, and the third coefficient controls the integer period. The fifth coefficient excludes positive weight of the remaining mixed lists. [Checks](check_all_directions_rational_arrays.py) verify the example, the period comparison, the area residue and the dimension margins.

**Limits.** The theorem requires at least three parameter disks and the stated rational continuation. If two exceptional neighbors share a value different from the exit, the signed symmetry at that value has not been established here. This is a necessary obstruction only.
