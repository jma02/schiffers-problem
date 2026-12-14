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
Use ordinary continuation as holomorphic graphs on the turns.

**Corollary.** If the continuation can be made for arbitrarily many consecutive turns, then
$$
            \operatorname{wind}(\gamma,y_j)
                  \quad\text{is the same for all }B_j\subset K.   \tag{6}
$$
If in addition the $w$ paths on these turns stay in a simply connected subdomain of $E^*$, then each of those physical windings is zero. Thus a loop separating two inner components cannot be followed indefinitely under (5). No clearance hypothesis on the reflected path or nonparallel assumption is necessary.

We first give the analytic statement used in the proof. This statement applies to a **single fixed comparison** and needs neither minimality nor infinitely many exceptional directions.

**Lemma.** Suppose a match at the $q$ waves admits arbitrarily many turns as above. There are integers $n>0,c$ and a vector $l$ indexed by the components of $B$ such that (4) holds for all $2q$ rows and
$$
          l_j=n\operatorname{wind}(\gamma,y_j)+c
                               \quad (B_j\subset K).             \tag{7}
$$
One can take $c=0$ if the reflected turns lie in a simply connected subdomain of $E^*$.

**Proof.** First suppose a graph germ repeats at the same parameter on two different turns. The intervening $n$ turns return to the same germ. Add the access path and its reverse. Formula (4) holds with (2). The reflected part of the intervening turns gives a closed curve which avoids the connected conjugate of $W$, so its winding is one integer $c$ on all the inner components. If this part stays in a simply connected subdomain of $E^*$ the integer is zero.

Suppose no such repetition occurs. The reflected path is bounded by [the compact-coordinate estimate](eliminating-all-component-windings.md), since the physical loop is compact in $E$. We claim the reflected path approaches $\partial E^*$ uniformly on late turns. Otherwise take turns tending to infinity with parameters $s_j\to s_*$ in one period and reflected positions converging to $w_*\in E^*$. Write $z_*=\gamma(s_*)$. In a product neighborhood of $(z_*,w_*)$ all the graph germs lie on a nonzero holomorphic equation by [Theorem 1 of the elimination argument](eliminating-all-component-windings.md). Remove the largest common power of $z-z_*$ from the equation. A graph still solves the resulting equation by continuity. Its restriction at $z=z_*$ is nontrivial, so there is a small circle about $w_*$ on which the equation is nonzero for every $z$ sufficiently close to $z_*$. From each $s_j$ move to $s_*$ within that turn. The physical path stays in this neighborhood and the reflected one cannot leave the circle. At $s_*$ only finitely many roots and finitely many graph germs through them are possible, which forces repetition after all.

By (5) and the positive distance of $K$ from the exterior of $D$, this tail must approach a common component in $A$. If there are none, we are finished. Otherwise choose disjoint small collars about their conjugated boundaries. By continuity the tail stays in a single such collar. It has a simply connected enlargement disjoint from the conjugate of $W$, obtained by filling the corresponding Jordan domain and slightly enlarging it.

At a fixed parameter on successive turns pass to a subsequence of reflected values tending to one point on that boundary, in one reference patch. We now use the compact-region result of [Section 1 of the one-wave bound](one-wave-up-to-rough-walls.md). For each wave separately the projected logarithm shifts take only finitely many values locally on the branches here. This conclusion holds with the **physical** coordinate in a compact subset of $E$ even when the **reflected** coordinate tends to its wall. To see precisely the application, the lifted analytic graph stays in the same connected normalized component for that wave, through each local continuation. Thus the projection off the space of jumps vanishing on that component is fixed. Use the same reference logarithms for all waves and omit inactive layers separately. Among the subsequence choose two turns with the same tuple of projected shifts for all the waves.

Subtract the two actual integer shift vectors before projection, retaining all components. Call the difference $l$. For each wave its jump with coefficients $l$ vanishes on the entire connected normalized component by the definition of the projection. Inactive layers for that wave give no jump. Following the original graph back to the rim and taking the two real rows gives (4). For the inner components the shifts are exactly $n$ times the physical windings. Indeed closing the reflected path by a short path inside the reference patch measures the change of the reflected logarithms relative to that patch. This closed curve is in the enlargement of the collar disjoint from the conjugate of $W$. Its winding at every inner point is zero. Hence (7) holds with $c=0$ in the case of no repetition. $\square$

**Proof of the corollary.** Apply the lemma. The argument of Theorem 2 used only (4) from the closed path. Thus $l_j=0$ on all inner components by minimality and the infinity hypothesis. Formula (7) proves (6) and the assertion about zero windings. $\square$

For example, a simple loop enclosing just one of two inner components has windings $1,0$ with positive orientation. Regardless of the common integer $c$, (7) would imply $n=0$. A physical circuit of the original rim with its conjugate instead has cancelling windings.

**Correction to the first version.** A bound counting partners separated from the wall does not by itself give a finite number of reflected values approaching the wall at a fixed physical point. The earlier argument for nonparallel waves used that bound with the clearance on the wrong coordinate. The proof above uses finiteness of the projected shifts in the absence of a repeated germ.

## 4. A multiplicity bound for one fixed pair of obstacles

This consequence of the lemma does not require an infinite set of directions. Among the inner components take the indices $J$ for which $k^2$ is not a Dirichlet eigenvalue. For each loop admitting the repeated continuation (5), form its physical winding vector restricted to $J$, modulo the subspace of constant vectors. Let $r$ be the dimension of the real span of these classes, taking $r=0$ for $J$ empty. Then the real Dirichlet multiplicity of $k^2$ on $W$ satisfies
$$
                              d(W)\ge 2q r .                      \tag{8}
$$
For instance, repeated continuations around $m$ separate nonresonant inner components, each loop enclosing just its own component, require $d(W)\ge4(m-1)$ for two prescribed waves, including opposite waves.

Indeed choose $r$ loops with independent classes. The vectors $l$ from (7) restricted to $J$ are independent since they are independent even modulo constants. For each of them the $2q$ sums in (4) give real entire solutions with zero trace on $\partial W$. They are independent on $W$. To verify this, take a linear relation there and extend by analyticity to the full plane. As in Theorem 2, independence of layer contributions from disjoint components implies that on each component the corresponding combined outgoing layer vanishes outside that component. For an index in $J$ the layer also vanishes inside by continuity and the Dirichlet assumption. Its distributional source is zero. The resulting real combination of the original total fields has zero normal derivative as well as zero trace on that component, so it vanishes in $E$ by Cauchy uniqueness. Independence of the $2q$ fields forces its coefficients to vanish. Doing this for all indices in $J$ and using the rank $r$ of the restricted vectors proves independence of all $2qr$ sums and hence (8).

This extends the [fixed-component estimate](fixed-components-and-reflection-of-the-wall.md) to loops which need never return as graphs. It loses the common winding when only (5) is assumed. If the reflected turns for each chosen loop lie in a simply connected subdomain of $E^*$ one may instead use the rank before quotienting by constants, since $c=0$.

## 5. Application to limits with arbitrarily many components

Suppose $\mathcal A_W$ is infinite and choose distinct exceptional directions changing $W$. Restore the other components, minimize each comparison by deletion, and pass to a subsequence with inner material $K_j$ converging in Hausdorff distance to $L$. We can discard empty inner material, since the fixed obstacle $A$ can match $D$ for only finitely many directions by independence of distinct incident fields in the gap. The [uniform collar estimate](../scratchpad2/rough-angular-limit-chart.md) keeps $L$ strictly inside $W$ after finitely many directions are discarded.

Take a loop $\gamma$ in $\operatorname{int}W\setminus L$ with different winding numbers at two points of $L$. Suppose its physical access from the rim lies in $W\setminus L$, and its reflected access after the start and all reflected turns stay in the conjugate of the true exterior. The turns cannot continue indefinitely as graphs, even with only a single prescribed wave for each comparison.

Indeed the physical access and loop are compact and miss $K_j$ for every sufficiently late $j$. Points of $K_j$ near the respective points of $L$ have the two different windings by Hausdorff convergence, and belong to different components by connectedness of each. All reflected accesses and turns are free for each such comparison. Apply the corollary to just one late comparison. For the two-wave version take distinct pairs with one direction varying through infinitely many values and with the same changed component. Deletions preserving both patterns still leave a one-wave match of the varying directions, as required for the collar estimate and the infinity hypothesis.

The obstruction is to **repeated continuation** around a separating loop. It does not show that the reflection can be continued along such a loop. A singularity, a failure of the graph coordinate, or a departure from the true exterior can stop this argument. It also leaves individual isolated exceptional pairs undecided.
