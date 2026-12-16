# Rational exteriors and totally disconnected sets of singularities

Work in the plane at any $k>0$ with sound-soft solids having $C^2$ boundaries and connected exteriors. Suppose the exterior of the Jordan solid $D$ has a regular univalent parametrization on the closed exterior of the unit disk of the form
$$
           f(v)=a v+b+\sum_{j=1}^{N}\frac{c_j}{v-p_j},
                \qquad a c_j\ne0,\qquad 0<|p_j|<1,                          \tag{1}
$$
with distinct $p_j$ and $a\ne0$. There is no bound on $N$.

**Theorem 1.** Fix one incident direction. Let $D'$ give the same full complex far field as $D$. Consider any regular analytic Jordan component of $\partial D'$ with interior conformal map $P$ on the unit disk. Suppose $P$ continues as a single-valued meromorphic function on the sphere off a compact totally disconnected set in the open unit exterior, possibly including infinity. Then this component is $\partial D$. In particular $D'=D$ if every component has the stated property.

Totally disconnected means all connected subsets are points or empty. The hypothesis allows essential singularities, poles accumulating at them, and uncountable sets with no size bound. For instance one may use $P(z)=z+\epsilon e^z$ or $P(z)=z+\epsilon\exp(1/(z-2))$ with sufficiently small nonzero $\epsilon$. They are injective and regular on a slightly enlarged disk since the derivative of the perturbation has modulus less than one there. Neither map has to be rational for the test.

We prove the following local result. Write $X=x_1+i x_2$, $Y=x_1-i x_2$, treated as independent complex variables.

**Theorem 2.** Suppose a regular real analytic arc is parametrized in these coordinates by nonconstant functions $Z(q),W(q)$ on a compact connected Riemann surface. More precisely $Z,W$ are single-valued and meromorphic outside respective disjoint compact totally disconnected subsets $E_Z,E_W$ of the surface. Near the arc they are holomorphic and $W=\overline Z$ on the real portion. If the total field of $D$ vanishes there on a continuation from its exterior, then $Z,W$ extend meromorphically to the whole surface, and the arc lies on $\partial D$.

Here we require a continuation from the physical side along the inverse charts described in Section 1. This is automatic for a regular subarc of a competing boundary after deleting finitely many exceptional physical values. For Theorem 1 take the sphere and
$$
                  Z(q)=P(q),\qquad W(q)=\overline{P(1/\bar q)}.
$$
Their deleted sets are disjoint. It suffices in Theorem 2 to prove meromorphic extension. Indeed two meromorphic functions on a compact surface are algebraically dependent, for example by counting the monomials $Z^iW^j$, $0\le i,j\le n$, in the space with poles bounded by $n$ times the sum of the two pole divisors. Its dimension grows at most linearly, by counting principal parts and a constant. On the real arc this yields a nonzero real polynomial equation by taking a real or imaginary part. The [one-wave algebraic arc theorem](one-wave-rational-exteriors-and-algebraic-arcs.md) applies to this very determination. The boundary access and the final equality for a full wall are as in [Section 4 of the algebraic proof](rational-exteriors-and-algebraic-arcs.md).

## 1. The continued traces and the inverse values

Put $f^\#(u)=\overline{f(\bar u)}$, and set
$$
                 A(t)=f(1/t),\qquad B(u)=f^\#(u).
$$
In $t,u$ remove the finite set $J$ of poles of either $A$ or $B$ on the sphere. Starting near $t=u=1$, the field $U(A(t),B(u))$ has a zero on the diagonal and continues along independent paths in both punctured spheres. Its equation in $X,Y$ is $U_{XY}=-k^2U/4$. On physical access paths $u=1/\bar t$. Rellich uniqueness and continuation along the exterior of $D'$ give the required zero germ for each proposed wall, avoiding finitely many critical and omitted values of the two rational maps on the approach. The physical conjugate field gives a second zero germ on the same arc.

We recall a quantitative implication of the [trace estimates, Section 1](rational-exterior-degree-two.md) and [the rational continuation argument](rational-exteriors-and-algebraic-arcs.md). Suppose the first parameter goes to $t=0$ so $X=A(t)$ is on the exterior inverse branch. Suppose the two paths are represented by compact prefixes of total length at most $L$ on a fixed core of the punctured spheres, followed by paths in end charts with bounded turns and following radial segments. Write $S\ge1$ for an upper bound on the size of **both** $A(u)$ and $B(u)$ at the second endpoint, using a fixed sufficiently large constant on the core. For either sign put
$$
         (\alpha,\beta)=\pm(ik\bar d/2,ikd/2),
$$
identifying $d$ with a complex unit number. Then
$$
 |U(X,Y)-e^{\alpha X+\beta Y}|
 \le C\exp\left(C(1+L+S+\sqrt{(1+|X|)(1+S)})\right) .                       \tag{2}
$$
For the negative sign $U$ means the continued physical conjugate. In particular no such zeros are possible if $|\Re(\alpha X)|$ dominates the parenthesis by a factor tending to infinity.

For clarity, compact loops change the two diagonal traces by sums coming from solutions with one entire trace bounded by a constant times $\exp(C\sqrt{1+|X|})$ or its counterpart in $Y$. The loop estimate in Section 1 of the degree two proof multiplies the constant by at most $e^{C(1+L)}$. Its proof uses a finite generating family of loops on the two sides of the rim. The same proof applies to the finite set $J$ here. At each end only one of $A,B$ has a pole, which is simple. The ordered integral bound in that proof therefore costs $e^{C\sqrt{1+|X|}}$ for the changes at $t=0$, and the direct scattered trace there satisfies the same bound by the physical Green formula. On the second path even $e^{C(1+S)}$ suffices for its direct trace and the changes. At the reflected end one can use the diagonal integral with the direct incident trace of exponential growth. The independent-coordinate formula (5) of the algebraic proof for the scattered field now gives (2). Indeed the compact paths have bounded coordinate images, and the terminal radial segments have lengths $O(1+|X|)$ and $O(1+S)$ in the corresponding physical coordinates. The Bessel kernels cost at most a polynomial times $\exp(C\sqrt{(1+|X|)(1+S)})$ and the prefix lengths can be absorbed in the bound. This reasoning also gives (2) with the second endpoint anywhere in one fixed regular disk and an arbitrary path there following its fixed access. The last part in that disk can be replaced by a chord.

Outside $E_Z\cup E_W$ continue the identities along the two equations
$$
                          f(v)=Z(q),\qquad B(u)=W(q),\qquad v=1/t .          \tag{3}
$$
Avoid the preimages of the finite critical and omitted values, including infinity, in the corresponding coordinates. The remaining parameter domain is path connected. Locally one can detour around a closed totally disconnected planar set in any open connected region, and the further points deleted are locally discrete off those sets. We use the small polygonal enclosures and detours of [the disk-array argument, Section 3](disk-arrays-and-totally-disconnected-singularities.md). All identities persist along these lifts. In a connected subregion reached this way, keep all inverse values $v_1,\dots,v_l$ obtainable from one starting lift by continuation in that subregion. Their order is immaterial. These are distinct at ordinary points. Each can occur together with some second lift. The elementary symmetric functions of this finite list are single-valued holomorphic there.

We record two facts about the inverse list. Near a pole of $Z$ there is one possible root
$$
                       v=Z/a+O(1),                                         \tag{4}
$$
and all other roots tend to the distinct nonzero $p_j$, with error $O(1/Z)$. At bounded $Z$ all roots stay bounded. Define
$$
                        P_0=\prod_{i=1}^l v_i .
$$
Every elementary symmetric function $e_j$ on the list satisfies
$$
                        |e_j|\le C(1+|P_0|).                                \tag{5}
$$
Indeed if the list contains a large root, every other factor stays bounded above and away from zero. Otherwise all roots on the list are bounded. At a pole of $Z$ where the second coordinate is ordinary, the root (4) cannot be on the list. A local lift there to a ray with $\Re(\alpha Z)\ge c|Z|$ would contradict (2) on a fixed access. Consequently $P_0$ and all $e_j$ extend holomorphically through such points, and also through the discrete omitted points where $Z$ is finite by boundedness.

## 2. Removing the deleted set where the second coordinate is ordinary

Fill every point of $E_Z$ where $Z$ extends meromorphically and denote the remaining closed set by $K$. Local extensions agree by uniqueness. Continuations as in (3) can be taken on the enlarged domain, starting at the original germ and avoiding the discrete exceptional points. A point $s\in K$ will be called ordinary for $W$ if $W(s)$ avoids the finite exceptional values for the second equation of (3). We show that there are no such points.

Enclose a proposed one by a small Jordan domain $V$ with piecewise smooth boundary missing $K$, lying with its closure in a disk where $W$ is ordinary and a single regular inverse $u$ has been chosen. The boundary can avoid the further discrete exceptional points as well. For this construction enclose a small relatively open and closed compact piece of $K$ around the point by a sufficiently fine finite union of grid squares, thickening slightly to avoid corner contacts and taking the outer boundary surrounding the point. The piece is separated from the rest of $K$. This also supplies loops of winding one in arbitrarily small punctured neighborhoods. On $V\setminus K$ take one inverse list as in Section 1.

We detail a useful consequence of Weierstrass preparation. Suppose $q_n$ approaches a point $s_1$ of $K\cap V$ and $v_n$ on these lifts approaches a finite ordinary value $v_*$, with the identities holding on one fixed pair of local determinations. Here we also exclude critical points of $f$. This situation is impossible. Indeed near the limit we have a nontrivial holomorphic equation
$$
                          U(z,W(q))=0
$$
at $z=Z(q_n)$ on those determinations. The equation is nontrivial in the two variables by continuation and the open mapping theorem. Divide out a possible common power of $q-s_1$. The function of $z$ at $q=s_1$ is then nonzero as a germ and has a root at $f(v_*)$. On a small circle isolating the root the function remains nonzero for $q$ in a small disk $B_1$ about $s_1$. By connectedness the graph cannot leave this circle on $B_1\setminus K$. Up to a first exit the local identity continues by the identity theorem, also along paths avoiding the poles of $Z$. A pole there would force such an exit.

Preparation and removal of repeated polynomial factors over the field of meromorphic germs now give simple local root branches off $s_1$ after shrinking the disk. A loop of winding one in $B_1\setminus K$ returns the selected branch to itself by single-valuedness of $Z$. It generates the fundamental group of the disk punctured at $s_1$. Hence that branch is single-valued and bounded throughout the punctured disk and extends at the center. This contradicts $s_1\in K$.

**The list is uniformly bounded on $V\setminus K$.** Otherwise choose a large root $v$ beyond the size of every root over $\partial V$ and beyond the finite exceptional points in its plane. From its value draw a path staying that far out to a ray tending to infinity where $\Re(\alpha f(v))\ge c|v|$. We may avoid all values where the local inverse in $q$ could be critical, or the equation could encounter one of the discrete exclusions. There are only countably many of these values. Choose the ray avoiding their angles and join it by small polygonal detours. Start at an ordinary value, as permitted by openness.

Lift this target path to $V\setminus K$ via $Z(q)=f(v)$. It cannot reach $\partial V$. At any proposed stop before infinity a compactly convergent subsequence in $V\setminus K$ permits further lifting by local inversion. A subsequence approaching $K$ contradicts the previous paragraph, since the first variable has followed a single path to an ordinary value and the second stays on a fixed determination in a disk. Thus the ray lifts to the end. The continued zero is impossible by (2), independently of the length of the lifted path in $V$. This proves uniform boundedness.

To remove $K\cap V$ take a universal disk cover $\pi$ of $V\setminus K$. The cover is a disk by uniformization and boundedness of the nonconstant coordinate. The bounded holomorphic functions $\pi$ and $e_j\circ\pi$ have radial limits almost everywhere by Fatou's theorem. A limit of $\pi$ cannot be interior to $V\setminus K$ by an evenly covered neighborhood. If the limit belongs to $K$, the limiting monic polynomial of the list must have all its roots in the finite exceptional set in the $v$ plane. To see this, discard the countably many radii passing through preimages of discrete exceptional points, choosing an ordinary base. All roots can be followed along the remaining radii and each tends to a root of the limiting polynomial, by disjoint small disks around its distinct roots. An ordinary limit would give a fixed determination on the tail and the contradiction above.

There are only finitely many such exceptional monic polynomials. If the radii landing in $K$ had positive angular measure, all coefficients would be constant on a common boundary set of positive measure. Boundary uniqueness for bounded holomorphic functions, equivalently Jensen's inequality applied after subtraction of the constant, would make them constant inside. This is impossible for the inverse values of a nonconstant $Z$. Hence almost every radial limit lands on $\partial V$.

It follows by the Poisson bound that every bounded holomorphic function on $V\setminus K$ continuous up to $\partial V$ has supremum bounded by its maximum on $\partial V$. This suffices to extend each $e_j$ through $K\cap V$. Indeed split its values on the boundary by the Cauchy integral, with interior and exterior values $C_{\rm in},C_{\rm out}$. Then $e_j-C_{\rm in}$ inside and $-C_{\rm out}$ outside glue to a bounded holomorphic function on the sphere off $K\cap V$ vanishing at infinity. The bound just proved and the exterior maximum principle put its supremum on $\partial V$, where it is holomorphic. It is thus zero. The coefficients extend, and so does $Z$ as a meromorphic function. For example $Z=l^{-1}\sum_i f(v_i)$ is a symmetric rational expression of the roots, with denominator not identically zero. This contradiction proves the assertion.

The only possible remaining points of $K$ are now finitely many, since $W$ is nonconstant meromorphic on a neighborhood of the compact set $E_Z$ and has only finitely many exceptional target values there.

## 3. An isolated singularity with the other coordinate meromorphic

Use a parameter $w$ tending to infinity at one of the remaining points, on a full exterior $|w|>r_0$. Now $Z$ is meromorphic there and $W$ is meromorphic through infinity. Increase $r_0$ so that $W$ avoids its exceptional values at all finite points of this exterior. Choose one inverse list of (3) there. By Section 1 all $e_j$, including $P_0$, are holomorphic throughout this exterior, even at poles of $Z$.

Suppose $Z$ has an essential singularity at infinity. Then $P_0$ must have an essential singularity there. Otherwise (5) gives polynomial growth for all $e_j$, hence meromorphic extension of all of them and of $Z$. Set
$$
                  M(r)=\max_{|w|=r}|P_0(w)|,\qquad H(r)=\log M(r).
$$
By the Laurent series and three-circles theorem $H(r)/\log r\to\infty$, and $H$ is eventually increasing and convex in $\log r$. At arbitrarily large radii $r$, writing $H=H(r)$, we have
$$
                  H(r e^{1/H^2})\le H+1.                                    \tag{6}
$$
Otherwise iterating this increase would make $H$ infinite at a finite limiting radius, since $\sum_{n\ge1}n^{-2}<\infty$.

**Finding a ray with a growing incident term.** At a maximum point $w_*$ on $|w|=r$, $|P_0|=e^H$ and the list contains a unique large root. On an angular interval of radius $H^{-6}$ about this point one has
$$
                Z=c_*P_0+O(1),\qquad c_*\ne0,                               \tag{7}
$$
where $c_*$ belongs to a fixed finite list. Indeed the first and second angular derivatives of $P_0$ are bounded by $C e^H H^2$ and $C e^H H^4$ by (6) and Cauchy's estimate. Thus $|P_0|\ge e^H/2$ there. The other roots tend to a fixed subset of the nonzero $p_j$ on this interval, so (4) gives (7). We may assume $H$ differentiable as a function of $\log r$ at the chosen radii by a sufficiently small perturbation, allowing $H+2$ in (6) and halving the increment. At the maximum the angular derivative of $P_0$ equals $i P_0$ times the logarithmic radial derivative of $M$, which is at least one for large radii by convexity and superpolynomial growth. This follows by differentiating at a maximizing angle with the angle held fixed, using the two one-sided inequalities against the maximum.

If $|\Re(\alpha c_*P_0)|$ at the maximum is small compared to $e^H$, its angular derivative has modulus at least $c e^H$ there. Using the second derivative bound and varying the angle by $H^{-6}$ in one of the two senses, or using the maximum point itself when its real part is large, gives a point $r e^{i\theta}$ with
$$
                  |Z|\asymp e^H,\qquad
                  |\Re(\alpha Z)|\ge c e^H H^{-6}.                          \tag{8}
$$
The estimate persists with a smaller constant under sufficiently small angular perturbations. Choose the radius segment of angle $\theta$ avoiding the countable set of discrete exceptional points in the parameter plane. Taking a subsequence we may assume the angles tend to $\theta_\infty$.

We must control the determinations in (2) at (8). A bound on the modulus of an inverse value alone would not do this.

**Counting intersections on the radial segment.** Fix an inner radius $r_1>r_0$ so its whole circle is ordinary. Join the chosen base to the starting point on that circle on the sheet leading to the large root in (8). This costs only a bounded number of fixed paths and bounded angular arcs. Indeed the finite list was defined by reachability, so choose fixed accesses to all its members at one point of the circle. The simultaneous choice of $u$ can be whichever determination results. On the radial segment every determination of $u$ has a convergent fractional-power expansion at infinity, since $W$ is meromorphic there and $B$ rational. Thus it requires only bounded compact access and bounded terminal turns, with $S\le C r^C$ in (2).

For the variable $v$ let $b_1,\ldots,b_h$ be the finite deleted points, obtained from $J$ under $v=1/t$. Draw parallel half-lines from them to infinity of direction $e^{i\psi}$ with distinct perpendicular projections. We use the following additional condition on $\psi$. At $w=r_1 e^{i\theta_\infty}$ require for all $i,j,b_\nu$ that
$$
             v_i-b_\nu\ne e^{2i\psi}\overline{(v_j-b_\nu)} .
$$
There are only finitely many forbidden directions. For each $b_\nu$ form in the annulus of the variable $\xi$ the holomorphic product
$$
 Q_\nu(\xi)=\prod_{i,j=1}^l
   \left(v_i(e^{i\theta}\xi)-b_\nu
      -e^{2i\psi}\overline{(v_j(e^{i\theta}\bar\xi)-b_\nu)}\right).          \tag{9}
$$
It is separately symmetric in the two root lists. Thus it is a polynomial in the holomorphic coefficients and their reflected coefficients. Every meeting of any sheet with the indicated half-line for $r_1\le\xi\le r$, $\xi$ real, is a zero. At $\xi=r_1$ the product stays away from zero as $\theta\to\theta_\infty$. Its log modulus is bounded above by $C(1+H)$ throughout the closed annulus out to $r e^{1/(2H^2)}$, by (5)–(6).

For detail on the zero count, the circular mean of $\log|Q_\nu|$ is convex in $\log|\xi|$ and each zero adds its multiplicity to the slope by Jensen's formula on an annulus. The mean at $r_1$ is uniformly bounded below. The products converge locally uniformly to the corresponding nonzero holomorphic product for $\theta_\infty$. Equivalently, factor out the finitely many nearby zeros on a slightly larger compact annulus using circles free of limiting zeros on its two boundaries. The remaining factors are uniformly bounded away from zero there, and the removed linear factors have uniformly bounded logarithmic means. A fixed smaller radius with bounded upper mean therefore gives a uniform lower bound on the slope at $r_1$. By (6) the number of zeros from $r_1$ through $r$ is at most
$$
                         C H^2(1+H+\log r)=O(H^3).                          \tag{10}
$$
Indeed each contributes at least $1/(2H^2)$ to the outer mean beyond the initial supporting line.

In the punctured sphere the path can now be represented with compact length $L=O(1+H^3)$ followed by a terminal ray in the large branch. The complement of the parallel cuts is simply connected since their union with infinity is a tree on the sphere. In that cut domain each portion between consecutive cuts can be replaced up to homotopy by paths via a basepoint. Cross each cut on a fixed short connector, sliding the crossing to it along the cut. Tangencies can be removed by perturbation or counted twice. This gives a word of length bounded by a constant times the count in (10) plus one. The endpoint access in the slit domain uses a bounded core path and one exterior radial path with bounded angular adjustment, choosing between the finitely many sectors between the cuts at the outer circle. For example travel in the relevant component outside a large circle along a direction between the parallel cuts and then along the endpoint circle within that component. On replacing this access by a ray in $X=f(v)$, only bounded turns are needed because $f(v)=av+O(1)$. The compact representatives and terminal choices can be taken independently of $r$.

Finally substitute (8)–(10) into (2). We have $S\le C r^C=e^{o(H)}$ and the exponent on the right of (2) is at most $e^{H/2+o(H)}$. The logarithm of the incident modulus for one of the two signs is at least $c e^H H^{-6}-C S$. This contradicts the zero. Hence $Z$ extends meromorphically through the isolated point.

Interchange the coordinates for $E_W$, using the distinguished root of $f^\#$ and conjugating the parameter conventions. This proves Theorem 2 and therefore Theorem 1.

**What worked.** Keeping every reachable inverse value gives holomorphic coefficients even when the individual inverse branches permute. A single product controls all coefficients and detects precisely the large exterior root. Its growth controls the number of cuts crossed by the path as well as the size of the incident exponential.

**Where this stops.** The two continued coordinates are required to have disjoint totally disconnected deleted sets on a compact parameter surface. A common curve on an arbitrary covering surface need not have this property. The true exterior still satisfies (1).

[Checks](check_disconnected_singularities.py) test the inverse product, reflection in the counting formula, the choice of angle and the radius estimate.
