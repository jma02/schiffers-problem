# Exceptional directions and closed paths on the complexified wall

Fix a bounded nonempty planar sound-soft obstacle $D$ with $C^2$ boundary and connected exterior, and fix $k>0$. Use closed solids. For one component $W$ write $A$ for the union of the others. Let $\mathcal A_W$ be the set of directions for which some contained competitor changes $W$ and gives the same full complex far field. We can restore all other components, by [Section 1 of the finite-limit theorem](finitely-many-limiting-directions.md). Thus the comparisons of interest are
$$
           D=A\cup W,\qquad B=A\cup K,\qquad K\subset\operatorname{int} W .
$$
Here $K$ is a finite union of disjoint solid components, possibly empty. If a match exists, $\partial W$ is real analytic. The total field of $B$ vanishes on $\partial W$ and is regular across it.

## 1. A finiteness criterion independent of the competitor

**Theorem 1.** Suppose a nonzero holomorphic function $H$ on $\mathbb C^2$ satisfies
$$
                            H(z,\bar z)=0
                    \quad\text{on an open arc of }\partial W .   \tag{1}
$$
Then $\mathcal A_W$ is finite. If every component with real analytic boundary of $D$ has this property, there are only finitely many exceptional directions for $D$ in total, allowing arbitrary admissible competitors. In particular all pairs of distinct prescribed directions which one competitor matches form a finite set.

No growth bound is needed on $H$. Examples include polynomial equations in the real coordinates and equations given by functions entire in those two coordinates, by the invertible complex linear substitution $x_1=(z+w)/2$, $x_2=(z-w)/(2i)$. More locally, the same proof works for a nonzero holomorphic equation on a connected open set containing $W\times\{\bar z:z\in\overline{\mathbb C\setminus D}\}$.

**Proof.** Suppose $\mathcal A_W$ is infinite. We use [Sections 2–3 of the finite-limit theorem](finitely-many-limiting-directions.md). They give a path on the complexified wall, with coordinates $z=Z(w)$, starting at the physical rim with $w=\bar z$. After the start $z$ lies inside $W$ and $\bar w$ lies in the true exterior. The two coordinates have finite terminal limits $(z_b,w_b)$ with $z_b$ interior to $W$ and $\bar w_b$ still exterior. The crucial conclusion of Section 3 there is that the arriving curve cannot have a finite analytic parametrization at the limit. Indeed such a parametrization continues the angular family to a compact parameter chart with some nonvanishing angular value. Infinitely many distinct matching directions would give spatial zero arcs in that chart, in contradiction to the angular trace argument.

By analyticity (1) holds on the whole rim and continues along this path. The nonzero germ of $H$ at $(z_b,w_b)$ has finitely many local curve branches. After shrinking a neighborhood, distinct branches meet only at the center. The tail follows one branch since $w$ is on a simple incoming path. Neither coordinate is constant there, so the local parametrization of that branch, of the form $z=z_b+\lambda^m$, $w=w(\lambda)$ after a change of parameter, gives exactly the excluded parametrization. This proves finiteness for $W$.

There are finitely many components. Nonanalytic ones cannot be changed by a contained match. Only finitely many directions admit a match protruding outside $D$ by [the exterior angular theorem](../scratchpad/soft-angular-exceptional-rivals.md). The final assertion follows by taking the product of the resulting finite set with itself. $\square$

## 2. A single comparison can certify angular finiteness

Assume $B$ matches $D$ for $q=1$ or $2$ distinct prescribed incident waves. For $q=2$ opposite directions are allowed. An inner component is called removable for this comparison if deleting it from $B$ preserves all $q$ patterns. A comparison is minimal here if no inner component is removable. This is minimality under deletion from $K$ alone. Repeatedly delete removable inner components if necessary, retaining $A$. This process takes finitely many steps. The total obstacle cannot become empty, since the incident plane wave alone does not vanish on $\partial W$.

Identify the physical plane with $\mathbb C$ and put $E=\mathbb C\setminus B$, $E^*=\{\bar z:z\in E\}$. Consider a continuation of the complexified rim along a closed path in $E\times E^*$ returning to its starting germ, with an access path from the physical rim and its reverse included if needed. Write $B_j$ for the individual components of $B$ and $y_j\in\operatorname{int}B_j$. Set
$$
             l_j=\operatorname{wind}(z,y_j)
                       +\operatorname{wind}(w,\bar y_j) .         \tag{2}
$$
The independent variables $z,w$ need not be conjugates along the path.

**Theorem 2.** If $\mathcal A_W$ is infinite, then all inner components for which $l_j\ne0$ can be deleted simultaneously without changing any of the $q$ patterns. Each such component supports at least $2q$ linearly independent real Dirichlet eigenfunctions at $k^2$. In a minimal comparison every closed path as above must satisfy
$$
                           l_j=0\qquad(B_j\subset K).             \tag{3}
$$
Thus **one** path violating (3) for **one** minimal comparison proves that $\mathcal A_W$ is finite. The direction or directions used to find that path need not be limit points of $\mathcal A_W$.

**Proof.** Let $u_\alpha$, $1\le\alpha\le 2q$, be the real and imaginary parts of the total fields of $B$. Take the measures $d\nu_{j,\alpha}=\partial_{\nu_j}u_\alpha\,ds$ on $\partial B_j$ with normal pointing into the fluid, and write
$$
      T_{j,\alpha}(x)=\int_{\partial B_j}
                 J_0(k|x-y|)\,d\nu_{j,\alpha}(y).
$$
Each function extends to an entire function in $z,w$, by the power series in $(z-y)(w-\bar y)$. By [Sections 2–3 of the closed-path calculation](fixed-components-and-reflection-of-the-wall.md) we have
$$
                 \sum_j l_jT_{j,\alpha}=0
                          \quad\text{on }\partial W.             \tag{4}
$$
Indeed the two logarithms of the fundamental solution gain $2\pi i$ times the two winding numbers. Both determinations of each continued field vanish on the same germ. Their difference is a nonzero constant times the left side of (4), and the identity propagates back to the rim.

By Theorem 1, infinity of $\mathcal A_W$ forces each sum in (4) to vanish **identically**. We recall why this implies $T_{j,\alpha}=0$ for each index with $l_j\ne0$. The sum is an integral of plane waves over the unit circle with angular density
$$
                \sum_j l_j\int_{\partial B_j}
                        e^{-ik\theta\cdot y}\,d\nu_{j,\alpha}(y).
$$
The density vanishes by uniqueness of Fourier transforms of finite measures. The weighted sum of the outgoing single layers of these measures therefore has zero far field. By Rellich uniqueness it vanishes in $E$. Near any one component with nonzero coefficient the negative sum of the other weighted layers extends its weighted layer regularly through that component. Gluing to the original layer outside that component gives an entire outgoing solution, necessarily zero. Thus the individual outgoing layers vanish outside their respective components.

Recombine the two real source measures for each complex total field. The exterior representation by the incident wave and outgoing layers now gives the same field after all the indicated inner layers are omitted. The resulting solution is regular through the removed components and has zero trace on the remaining walls. At least one component must remain, as observed above. The continued fields still vanish on each former boundary by continuity. The resulting $2q$ real and imaginary parts are independent on every removed interior by continuation and the [real independence argument](two-prescribed-eigenspaces.md), including opposite directions. This proves the multiplicity assertion and the simultaneous deletion claim. $\square$

In particular a component having no Dirichlet eigenvalue there cannot be detected by (2) under the infinity hypothesis, even before making the comparison minimal. The sum in (4) runs over the common exterior components too. Nothing in the proof requires their windings to be zero.

## 3. Repeated turns without assuming a return

Here is a consequence that does not presume the reflected coordinate is single-valued. Start in a minimal comparison with $\mathcal A_W$ infinite. Use a closed physical loop $\gamma\subset\operatorname{int}W\setminus K$ accessible on the complexified wall from the physical rim. More explicitly, continue a holomorphic germ $w=S(z)$ with $S(z)=\bar z$ initially on the rim, along an access path to the loop and then along successive turns of $\gamma$. The access must lie in $E\times E^*$ in the two coordinates. On the turns require
$$
                        \bar w\in\mathbb C\setminus D .            \tag{5}
$$
Use ordinary continuation as holomorphic graphs on the turns. Suppose at least one of the following holds.

* The values of $w$ at the beginning of the successive turns stay in a fixed compact subset of $E^*$.
* All components of $B$ are real analytic.
* The comparison uses two nonparallel prescribed directions.
* $A$ is empty, so the true obstacle is connected.

**Corollary.** If the continuation can be made for arbitrarily many consecutive turns, then
$$
            \operatorname{wind}(\gamma,y_j)
                  \quad\text{is the same for all }B_j\subset K.   \tag{6}
$$
If in addition the $w$ paths on these turns stay in a simply connected subdomain of $E^*$, then each of those physical windings is zero. Thus a loop separating two inner components cannot be followed indefinitely under (5). In particular this applies to two nonparallel prescribed waves without any uniform clearance condition on the reflected path.

**Proof.** The repeated graphs are germs on which the continued total fields and their physical conjugates vanish. Let $z_*$ be the base point of $\gamma$. In the first alternative only finitely many such graph germs can occur over $z_*$ in the indicated compact set. Indeed by [Theorem 1 of the elimination argument](eliminating-all-component-windings.md) they lie on one nonzero holomorphic equation in $E\times E^*$. Near any possible accumulation point remove the largest common power of $z-z_*$ in this equation. The remaining equation has a nontrivial restriction to $z=z_*$, so only finitely many roots occur locally on that fiber and only finitely many local branches through each. A graph is never contained in the removed vertical fiber.

In the second alternative [Theorem 2 of the same argument](eliminating-all-component-windings.md) gives finitely many values over $z_*$ directly. In the third, use [the bound for rough walls, equation (2)](two-waves-up-to-rough-walls.md) with the coordinates interchanged, since $z_*$ is fixed in $E$. In both cases local finiteness again gives finitely many graph germs. Finally if $A$ is empty the values over $z_*$ are bounded by the compact-coordinate estimate of Theorem 2 of the elimination argument. By (5) and strict containment of $K$ in $W$, they stay a positive distance from the conjugated material. This gives the first alternative.

Two occurrences therefore have the same germ. Take the intervening $n\ge1$ turns and append the common access to the first occurrence and its reverse. The intervening $w$ path is a closed curve $\sigma$. By (3),
$$
         n\operatorname{wind}(\gamma,y_j)
                        +\operatorname{wind}(\sigma,\bar y_j)=0
                          \qquad(B_j\subset K).                  \tag{7}
$$
The second integer is constant for all these indices since $\sigma$ avoids the connected conjugate of $W$ by (5). It is zero in the simply connected case. This proves the corollary. $\square$

For instance, a positive simple loop enclosing exactly one of two inner components has physical windings $1,0$. Regardless of the common winding of the reflected loop, (7) would imply $n=0$. In contrast a physical circuit of the original rim with its conjugate has opposite windings, so it supplies no restriction.

## 4. Application to limits with arbitrarily many components

Suppose $\mathcal A_W$ is infinite and choose distinct exceptional directions changing $W$. Restore the other components, minimize each comparison by deletion, and pass to a subsequence with inner material $K_j$ converging in Hausdorff distance to $L$. We can discard empty inner material, since the fixed obstacle $A$ can match $D$ for only finitely many directions by independence of distinct incident fields in the gap. The [uniform collar estimate](../scratchpad2/rough-angular-limit-chart.md) keeps $L$ strictly inside $W$ after finitely many directions are discarded.

Take a loop $\gamma$ in $\operatorname{int}W\setminus L$ with different winding numbers at two points of $L$. Suppose its physical access from the rim lies in $W\setminus L$, and its reflected access after the start and all reflected turns stay in the conjugate of the true exterior. In the connected true-obstacle case, or for a sequence of matches at two nonparallel waves minimized for both, the turns cannot continue indefinitely as graphs. The same holds in general if their reflected base values lie in a compact subset of the conjugate of the true exterior.

Indeed the physical access and loop are compact and miss $K_j$ for every sufficiently late $j$. Points of $K_j$ near the respective points of $L$ have the two different windings by Hausdorff convergence, and belong to different components by connectedness of each. All reflected accesses and turns are free for each such comparison. Apply the corollary to just one late comparison. For the two-wave version take distinct pairs with one direction varying through infinitely many values and with the same changed component. Deletions preserving both patterns still leave a one-wave match of the varying directions, as required for the collar estimate and the infinity hypothesis.

The obstruction is to **repeated continuation** around a separating loop. It does not show that the reflection can be continued along such a loop. A singularity, a failure of the graph coordinate, or a departure from the true exterior can stop this argument. It also leaves individual isolated exceptional pairs undecided.
