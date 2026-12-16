# Which singular points can occur together on a common zero curve?

We consider any planar sound-soft Jordan obstacle with regular univalent exterior map
$$
 f(z)=az+b+\sum_{j=1}^N\frac{c_j}{z-p_j},
 \qquad ac_j\ne0,\quad 0<|p_j|<1 ,
$$
with distinct poles and $N\ge1$. Fix $k>0$ and any two directions $d_1\ne\pm d_2$. Suppose another bounded sound-soft solid with $C^2$ boundary and connected exterior gives exactly the same two full complex patterns. There is **no continuation or finiteness assumption on the competitor**.

The result is a necessary condition on every common zero arc off the original rim. We retain the separate determinations at each end. Averaging growth over all determinations would lose the conclusion that a *fixed* pair of ends has to occur.

## 1. Statement

Use independent coordinates $X=x_1+i x_2$, $Y=x_1-i x_2$ and write
$$
      X=A(t)=f(1/t),\qquad Y=B(u)=\overline{f(\bar u)},\qquad
      J_*=\{\bar p_j,1/p_j:1\le j\le N\}.
$$
Let $E$ be the sphere punctured at $0,\infty$ and $J_*$. The two fields and their physical conjugates continue to the product of the universal disks of $E$. The original wall has $t=u$, and physical points satisfy $u=1/\bar t$. Consider a reached regular real analytic arc of common zeros away from the rim. Lift it to the two disks. Take the irreducible component of the four common complex zeros through the arc, normalize it, and take a universal disk cover. Write
$$
                  \xi,\eta:\mathbb D\longrightarrow\mathbb D
$$
for its two projected maps to the covering disks of $E$. Both are nonconstant. A disk uniformizes the normalized component since it has a nonconstant bounded holomorphic map. We use $t,u$ for the projected values in $E$.

These are the same constructions as in [the degree two proof, Sections 1–2](rational-exterior-degree-two.md). That proof's global end count is specific to two extra punctures. Here we use the local estimates only. A distinct competitor would supply such an arc. The last-exit and interior-contact arguments of Section 5 there use only rationality, exterior univalence and finiteness of the deleted and critical values, and apply verbatim for any $N$. In particular an interior point of a strictly contained competitor, chosen off the exceptional values, has a preimage on the inner side of the original parameter rim. Continue from a rim collar to first contact in that parameter region, avoiding the finitely many exceptional points. A regular analytic subarc follows from the local nodal structure of a nonzero real part.

For a nonempty subset $J$ of the punctures, write $\mathcal C(J)$ for the lifts of small disjoint punctured end disks at those points to the universal disk of $E$. We choose standard cusp coordinates, so the lifts are horoballs, Euclidean disks internally tangent to the unit circle. Write $\mathcal C(j)$ for a singleton. For each lift $a$ let $H_a$ be the positive harmonic function on the whole covering disk equal to $\log(1/|q|)$ on that lifted end, where $q$ is its standard cusp coordinate. Explicitly in an upper half-plane coordinate with that cusp at infinity the covering translation is $\tau\mapsto\tau+1$, $q=e^{2\pi i\tau}$ and $H_a=2\pi\Im\tau$. Thus $H_a$ is a positive multiple of the Poisson kernel at the tangency point. It agrees up to a bounded additive error on its horoball with the logarithmic height in the ordinary reciprocal pole chart. Different lifts have different tangency points. There are countably many lifts.

Denote by $\mu_{\xi,a}$ the finite positive boundary measure on the parameter circle with Poisson integral $H_a(\xi)$. Define $\mu_{\eta,b}$ similarly. We use the disk kernel $(1-|z|^2)/|\zeta-z|^2$ at $\zeta\in\partial\mathbb D$.

**Theorem.** Both $\xi$ and $\eta$ are inner functions. In other words their radial limits have modulus one almost everywhere. The measures just defined are nonzero and singular with respect to arc length. For each indicated lift separately,
$$
\begin{aligned}
       \mu_{\xi,a}&\le \tfrac12\sum_{b\in\mathcal C(J_*)}\mu_{\eta,b}
                                  &&(a\in\mathcal C(\infty)),\\
       \mu_{\eta,b}&\le \tfrac12\sum_{a\in\mathcal C(J_*)}\mu_{\xi,a}
                                  &&(b\in\mathcal C(0)),                     \tag{1}\\
       \mu_{\xi,a}&\le \sum_{b\in\mathcal C(J_*\cup\{\infty\})}\mu_{\eta,b}
                                  &&(a\in\mathcal C(0)),\\
       \mu_{\eta,b}&\le \sum_{a\in\mathcal C(J_*\cup\{0\})}\mu_{\xi,a}
                                  &&(b\in\mathcal C(\infty)).
\end{aligned}
$$
The sums are inequalities on Borel sets. More precisely, each measure on the left splits into a countable sum of measures carried on the indicated separate tangency limits of the other coordinate. Each piece is bounded by the corresponding term with its coefficient on the right. In particular every specified lift on the left must share a **nonzero measure** with at least one fixed lift on the right. For an overlap of an original $t=0$ end and an original $u=\infty$ end the two restricted measures are equal.

No averaging over the illumination, frequency or obstacles occurs. All the measures here describe one analytic curve for the two fixed measurements.

## 2. Estimates before taking boundary values

Use $h_j(t)$ equal to $\log^+(1/|t-j|)$ for a finite puncture and $h_\infty(t)=\log^+|t|$. We may use cutoffs restricting them to the chosen end disks at the cost of bounded terms. Write $h_*=\sum_{j\in J_*}h_j$, and
$$
              D(v)=\log\frac1{1-|v|^2},\qquad
              D_1=D(\xi),\qquad D_2=D(\eta).
$$
In this proof an absolutely continuous harmonic majorant means a positive harmonic upper bound whose representing measure is absolutely continuous with respect to arc length.

From [Sections 1–3 of the degree two proof](rational-exterior-degree-two.md) we have
$$
\begin{aligned}
 h_\infty(t)&\le h_*(u)/2+C E_0,&
 h_0(u)&\le h_*(t)/2+C E_0,\\
 h_0(t)&\le h_\infty(u)+h_0(u)+h_*(u)+C E_0,&
 h_\infty(u)&\le h_0(t)+h_\infty(t)+h_*(t)+C E_0,                           \tag{2}\\
 E_0&=1+P_1(\xi)+P_2(\eta)+\log(2+D_1+D_2).
\end{aligned}
$$
Here $P_i$ are positive harmonic functions on the two covering disks with **integrable boundary densities**. We specify the features of that calculation needed for arbitrary $N$.

* The compact loop estimates hold for any finite number of punctures since at each pole just one coordinate has a simple pole. For a path with compact prefix length $L$, including turns moved to the cutoff circle, any change of determination at pole size $R$ costs at most $\exp(C(1+L+\sqrt R))$ in a trace. The horoball estimate (8)–(9) there gives $\log(2+L)\le C E_0$. Its $P_i$ are Poisson extensions of the integrable positive excess of the maximum horoball penetration on a ray over $3\log(2+m)$ for horoballs at distance in $[m,m+1)$ from the base. In each such band there are $O(e^m)$ disjoint horoballs, and penetration by $s$ costs angular length $O(e^{-m-s})$ per horoball. Thus these densities have exponential tails. Only finitely many cusp charts and a compact core are needed.
* At $t\to\infty$ with $|B(t)|=R$, the original reflected trace has a term of size at least $e^{cR}$ for one of the four fields, by nonparallelism. At an additional end of $u$, with pole size $S$, the opposite trace costs only $\exp(C(1+L+\sqrt S))$. If $S=o(R^2)$ and $R$ dominates every power of $2+L$, the growing term cannot be cancelled. This uses (11) of the cited proof for the terminal integral, which is $o(1)$ relative to that term. A compact second coordinate is included. At $u\to0,\infty$ the two main terms instead force a graph between the large coordinates with bounded shift, by (12)–(13) there. At $u\to0$ its slope would have to be the ratio of the two characteristic exponents for both directions, impossible for nonparallel directions. At $u\to\infty$ the graph is the original diagonal by the two signed growth comparisons and the half-plane argument there. This would put the original arc on the rim. These arguments involve only the two original charts. They prove the first inequality in (2), since failure for every $C$ gives the excluded sequence by dividing the excess by $E_0$. Interchanging the physical coordinates gives the second.
* At $t\to0$ the incident exponential dominates when the size of every opposite end is $o(|A(t)|)$ and the compact history is negligible. This is the last estimate of (10) there. This proves the remaining two inequalities.

We also use for **any** holomorphic map $v$ of a parameter disk to either covering disk, with projected value $p$ on $E$, and any one puncture $j$,
$$
                \langle D(v)\rangle_r\le C_v+C\langle h_j(p)\rangle_r,      \tag{3}
$$
where brackets denote circular means of radius $r<1$. One way to obtain (3) is the Poisson construction in [Section 3 of the disk-array proof](every-finite-disk-array.md). A function of hyperbolic Laplacian one on $E$ has local terms $-\log\log(1/|q|)$ at each puncture, with $(\mathrm{area}(E)/2\pi)\log(1/|q|)$ added just at $j$. The smooth correction on the compactification exists because the resulting Poisson equation has integral zero by the cusp boundary flux. This function is bounded above by $C(1+h_j)$ and its lift differs from $D$ by a harmonic function. Composing and taking means proves (3). In particular the constant depending on the basepoint is harmless on any fixed new parameter disk.

We record two consequences for restrictions obtained by composing $\xi,\eta$ with any holomorphic map from another disk into the parameter disk. Use the same notation for compositions.

* If one projection stays in a compact subdisk of its covering disk, then the means of both $D_i$ are bounded uniformly in $r$.
* If the first projection stays in just one lifted horoball at $0$ or $\infty$, or the second does, the same assertion holds.

In the second case the confined projection has bounded distance means. In the half-plane chart $\tau$, $D$ is bounded above on $\Im\tau\ge c>0$ by $C+2\log|\tau+i|$, a harmonic upper bound. In both cases the confined projection has bounded $h_*$. Apply the first line of (2) to the other projection and (3) at its corresponding puncture. The Poisson terms have constant means. Jensen's inequality gives for $m(r)=\langle D_1+D_2\rangle_r$
$$
                          m(r)\le C'+C\log(2+m(r)).
$$
This proves boundedness.

On each of these new disks $E_0$ has an absolutely continuous harmonic majorant. Indeed the pullback of a Poisson integral of a positive integrable density has this property. Truncate the density first. The compositions of the truncated integrals are bounded harmonic, and the remaining positive harmonic terms have masses given by their values at the new origin, tending to zero. Also $\log(2+D_1+D_2)$ is subharmonic, since $|\nabla D_i|^2\le\Delta D_i$ by differentiation, and the squared norm for their sum is at most twice the sum of those squared norms. The circular means of its square are bounded by $C(1+m(r))$. The Poisson majorants from circles tending to one therefore have a subsequential limit with an $L^2$ density, by weak compactness. This proves the claim.

## 3. Both projections are inner

First note a properness property. A path tending to the unit circle in the parameter disk cannot have both $\xi$ and $\eta$ tending to points inside the two covering disks. Otherwise the projected pair converges in the product, hence in the closed irreducible curve. The normalization is locally proper with finite fibers. The connected tail cluster set in the normalization then consists of one point. An evenly covered neighborhood of that point for the parameter disk cover gives convergence inside the parameter disk, which is impossible.

Suppose, for example, that $\eta$ has radial limits in the interior on a set of positive angular measure. Choose $\rho<1$ and a set $F$ of positive measure of boundary points such that $\eta$ stays in $|v|<\rho$ in a fixed truncated angular approach region at each point of $F$. To verify this choose radial limits bounded away from the unit circle and a common starting radius after which the radial values remain in a smaller compact disk. The Schwarz–Pick inequality then gives the claim on regions $|\arg z-\theta|\le c(1-|z|)$, $|z|\ge r_0$, $e^{i\theta}\in F$ for sufficiently small fixed $c$. Define $p_F$ to be the Poisson integral of the indicator of $F$. There is $\epsilon>0$ with
$$
                 p_F(z)\le1-\epsilon\qquad (|\eta(z)|=\rho).
$$
Indeed a centered interval of length comparable to $1-|z|$ must then miss $F$ near the boundary and has Poisson mass bounded below at $z$. On the compact remainder use the strict maximum principle. If $F$ has full measure the projection already stays in a compact subdisk on the whole parameter disk, and the first consequence of Section 2 contradicts properness by Fatou's theorem.

Take a point of $\{|\eta|<\rho\}$ where $p_F>1-\epsilon$, possible by radial convergence at density points. Map a disk universally onto the component of this open set containing the point. By Section 2 both distance means on this disk are bounded. Thus almost everywhere both projected maps have interior radial limits by Fatou's theorem and the definition of $D$. The covering map back to the parameter disk has radial limits too. By properness they are interior points of the parameter disk, and by local covering they lie on $|\eta|=\rho$. The bounded harmonic function $p_F$ pulled back to this disk hence has radial limits at most $1-\epsilon$ almost everywhere, contradicting its value at the chosen point. This proves innerness of $\eta$ and the proof for $\xi$ is identical.

In particular each $H_a(\xi)$ has zero radial limit almost everywhere. Indeed a nonconstant bounded holomorphic function cannot have the same prescribed boundary value on a set of positive measure. The representing measure is singular by the Poisson boundary theorem. It is positive with nonzero mass $H_a(\xi(0))$. Moreover $\xi$ tends radially to the tangency point of $a$ at $\mu_{\xi,a}$-almost every point. For a positive singular measure its Poisson integral tends to infinity there, by the differentiation theorem for measures applied to the ratio of arc length to the measure and the Poisson kernel bound from below on centered intervals of length $1-r$. Divergence of $H_a$ forces approach to its tangency point. This also shows that measures associated to different lifts for the same projection are mutually singular.

## 4. Passing from logarithmic estimates to individual lifts

Fix one lift $a$ of the first projection at $j=0$ or $\infty$, and set $h=H_a(\xi)$. Choose $A_0$ large enough that $h>A_0$ lies in this one horoball. On this open set (2) gives
$$
                       h\le c_0 h_J(u)+C E_0,                               \tag{4}
$$
where $c_0=1/2$, $J=J_*$ for $j=\infty$, and $c_0=1$, $J=J_*\cup\{0,\infty\}$ for $j=0$. Here $h_J$ is the sum of the corresponding heights, with cutoffs in disjoint standard cusp charts. On any one of their lifts $b$ the height is at most $H_b(\eta)$ plus a fixed constant.

On a component $\Omega$ of $\{h>A_0\}$ use a conformal map from the disk. This is possible since the interior of every Jordan curve in the component lies there by the minimum principle for $h$. By Section 2 we can choose a positive harmonic majorant $B$ on $\Omega$ of the error in (4), enlarged to absorb all fixed constants, whose pullback to this disk has an integrable boundary density. In particular every component $G$ of
$$
                        h>A_0+B \quad\text{in }\Omega
$$
is mapped by $\eta$ into **one** lifted horoball $b(G)$ at a member of $J$. Connectedness and the disjoint charts give the single lift. Put on the entire original parameter disk
$$
      v_G=
      \begin{cases}
           h-A_0-B &\text{on }G,\\
           0       &\text{elsewhere}.
      \end{cases}
$$
This is nonnegative subharmonic by extension at level zero. At an interior boundary of $\Omega$ the limit superior from $G$ is at most zero since $h\to A_0$ and $B\ge0$. We have
$$
                  v_G\le c_0 H_{b(G)}(\eta),\qquad
                  \sum_G v_G\le h .                                         \tag{5}
$$
The sum includes all $\Omega$ and is countable.

Let $p_G$ be the least harmonic majorant of $v_G$. It exists by (5), by taking the increasing limit of Poisson extensions from concentric circles. In particular $p_G\le c_0 H_{b(G)}(\eta)$. For any finite group of components the least majorant of their sum equals the sum of their majorants by this same limiting construction. Thus $\sum_G p_G\le h$. For a fixed $b$ the sum over **all** components with $b(G)=b$ is at most $c_0 H_b(\eta)$, because their positive sets are disjoint and the same finite-sum argument applies.

We check that no singular mass is lost by subtracting $B$ separately in each component. The residual
$$
                             S=h-\sum_G p_G
$$
is nonnegative harmonic. On the complement of $\{h>A_0\}$ it is at most $A_0$. On each $\Omega$ it is at most $A_0+B$ by construction. The conformal map $\pi$ from the disk onto $\Omega$ has radial limit on the **interior** boundary of $\Omega$ almost everywhere. Indeed $\xi\circ\pi$ stays in a lifted horoball and has bounded distance means, hence interior radial limits almost everywhere. If $\pi$ tends radially to the original unit circle, almost every such limit is an angular-limit point of $\xi$ with unimodular value. To see the null-set assertion, enclose an exceptional null set in open boundary sets of arbitrarily small length and apply their Poisson integrals at $\pi(0)$. On a radius with limit inside the open set the pulled-back integral tends to one. At an angular-limit point, a limit along the curve supplied by $\pi$ must coincide with the angular limit by Lindelöf's theorem for bounded analytic functions. This contradicts the interior limit of $\xi\circ\pi$. A radial limit of $\pi$ interior to $\Omega$ itself is also impossible by conformality.

It follows that $h\circ\pi$ tends to $A_0$ almost everywhere. The positive harmonic function $S\circ\pi$ is dominated by $A_0+B\circ\pi$, so its representing measure is absolutely continuous. Its density is at most $A_0$ by the radial limits. Hence $S\le A_0$ throughout $\Omega$. This holds for every component. Now $S$ is globally bounded and dominated by the purely singular $h$, so it vanishes. This proves that $\mu_{\xi,a}$ splits as asserted, using the representing measures of the $p_G$ grouped by $b(G)$.

For $j=0$ we included all second lifts in $J$. The already proved reflected-end assertion with variables exchanged places $\mu_{\eta,b}$ for $b$ at zero entirely over first lifts at $J_*$. It cannot share mass with $\mu_{\xi,a}$ for $a$ at zero, so that term drops. Interchanging projections gives the remaining inequalities. Finally on the set of simultaneous radial limits at fixed lifts of $t=0$ and $u=\infty$, the two inequalities of coefficient one give equality in both directions. This proves the theorem.

**What worked.** Restriction to one lifted horoball makes the error terms admit harmonic majorants with integrable boundary densities. The singular part of the height survives the restriction and splits by connected components. This forces a common part of the two measures at individual lifts even for a curve having infinitely many determinations.

**Where this stops.** The inequalities do not by themselves exclude such common parts. In particular a singular measure can have no atoms. The two nonparallel directions enter the underlying incident growth estimates. No conclusion for opposite directions follows from this argument.

[Checks](check_paired_cusps.py) test the kernel normalization, weights at an atomic approach and the logarithmic subharmonic estimate. The measure splitting is an analytic argument.
