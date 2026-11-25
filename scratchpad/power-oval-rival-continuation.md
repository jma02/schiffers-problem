# A nonalgebraic rival arc omits a compact set of positive capacity

Fix the sound-soft planar obstacle \(D=f(\mathbb D)\), where
\[
 f(t)=c+a[(b+t)^m-b^m],\qquad a\ne0,\quad b>m,\quad m\ge3 .
\]
Fix any \(k>0\) and any incident direction. There is a compact Cantor set \(K\) in the interior of the true obstacle, on the physical circle
\[
              |z-(c-a b^m)|=|a|(b^2-1)^{m/2},
\]
with the following property. Take any regular analytic boundary arc on any admissible equal-far-field \(C^2\) rival. Suppose its two characteristic coordinates \(z=x+iy,\ w=x-iy\) extend as nonconstant meromorphic functions on a connected Riemann surface \(X\) containing the arc germ. **If \(z(X)\) meets \(K\), or \(w(X)\) meets \(\overline K=\{\bar v:v\in K\}\), the entire rival component is the true oval.** Otherwise the two projections omit those respective compact sets. Here the bar on \(K\) denotes reflection in the real axis.

In particular one prescribed wave identifies the true component from one arc parametrized meromorphically on a compact Riemann surface minus a closed polar set. This includes any meromorphic pair on the parameter plane or punctured plane, with no bound on order and with essential singularities allowed in both coordinates at the same parameter. The parametrization may be specified only on an open real subarc. An obstacle each of whose boundary components contains one such arc is uniquely identified. This conclusion holds for every translation, rotation and dilation of the competing arcs.

## The local calculation at one attained limit value

The true parameter disks have centers \(u_i=-b+b\omega_i\), where \(\omega_i^m=1\). Inversions in the unit circles about them generate a tree of disjoint shrinking disks. Its finite marks \(p_g=g(\infty)\) are indexed by nonempty reduced words of inversions. Their perfect accumulation set \(L_0\) is on \(|t+b|=\sqrt{b^2-1}\). The physical set is \(K=f(L_0)\). Every parameter limit belongs to a compact subdisk of its first-letter disk by the strict disjointness of the next-letter disks, so \(K\subset D\). The deck rotations about \(-b\) preserve \(L_0\). The only finite physical branch value is \(c-a b^m\), disjoint from \(K\). The measured upper growth types at the isolated marks and their local transformation law are proved in the [power oval proof](polynomial-power-ovals.md).

Suppose \(z(\xi_0)\in K\). In a neighborhood of \(\xi_0\), \(z\) is an open map of finite local degree, and the inverse image of \(K\) in this neighborhood has uncountably many points. Choose one \(\xi_1\) where both \(z,w\) are finite, avoid their respective physical branch values and have nonzero derivative. The excluded points form discrete sets. In a small disk about \(\xi_1\) choose local inverse roots \(t=f^{-1}(z)\), \(u=(f^\#)^{-1}(w)\), where \(f^\#(v)=\overline{f(\bar v)}\). The graph \(u=S(t)\) is holomorphic and unramified in both directions.

The finite-pair comparison applies to this graph on the reached sheets. We give the access detail since \(X\) need not be compact and the exceptional set is uncountable. Pull back in each physical coordinate the closed union of the compact limit set, the isolated marks, the branch value and infinity. These closed sets are locally zero-dimensional in \(X\): on a disk a nonconstant meromorphic map is biholomorphic off discrete ramification, and at a ramification point it is locally a power map, which also has totally disconnected preimages of totally disconnected compact sets. One direct check is that every connected compact subset of such a preimage must project to one point and a local fiber is finite. The finite union is again closed and zero-dimensional by the closed sum theorem for dimension in a metric space. Its complement in a connected surface is path connected, also locally in each disk, by planar nonseparation. This permits an access from any ordinary physical seed to each local comparison, avoiding both exceptional sets. A seed exists within the given regular real arc by total disconnectedness. Root sheets may be chosen by continuation from the seed or by a deck rotation.

An isolated mark in one coordinate cannot face a regular value outside the closed exceptional set in the other. The terminal Volterra estimate on a turn at such a point would bound the growing trace by its regular companion. Near \(\xi_1\), the isolated marks are dense in the full parameter exceptional set, and the reverse implication applies in the same unramified graph. Hence \(S\) maps the local exceptional set onto the other local exceptional set, including isolated points onto isolated points and limits onto limits. At each isolated pair the growth law gives
\[
         |S'(t)|\,\rho(t)=\rho(S(t)),\qquad
         \rho(t)=|t+b|^2-(b^2-1).
\]
The conjugate parameter configuration has the same disks and metric. The obstruction on exceptional regular companions can equally be proved on \(X\) in the physical coordinates, with ordinary finite anchor transports. Compactness or a bound on the global valence of either coordinate never enters this comparison.

The real-analytic function \(|S'|^2\rho^2-(\rho\circ S)^2\) therefore vanishes identically near \(t(\xi_1)\). Indeed, it vanishes first on a whole interval of the circle \(\rho=0\) by accumulation of marked points at a perfect set in that interval. Divide by the regular local defining function \(\rho\). The quotient vanishes on the same isolated marks off that circle. Iteration kills every coefficient in the convergent normal Taylor expansion. Complexifying the resulting identity and fixing the independent conjugate variable gives \(S'(t)\) as a constant times the square of the ratio of an affine function of \(S(t)\) to an affine function of \(t\). Integration of these reciprocal squared affine functions shows that \(S\) is fractional linear. [Local metric calculation and integration](power-ovals-single-algebraic-arc.md)

The physical pair near \(\xi_1\) now satisfies the algebraic relation obtained by eliminating \(t\) from \(z=f(t)\) and \(w=f^\#(S(t))\). This polynomial identity extends to all of connected \(X\), including the physical seed. Thus the original rival arc is algebraic, and the [single-arc theorem](power-ovals-single-algebraic-arc.md) identifies the whole true component. Exchanging the physical coordinates proves the assertion for \(\overline K\).

## Positive capacity and the parameter domain

The set \(K\) supports a probability measure with a uniform disk mass bound \(C r^\alpha\), \(\alpha>0\). To see this, fix one first-letter disk. At each later step select two of the \(m-1\) possible children and give them equal conditional mass. Distinct first-generation child disks have uniformly positive separation by disjointness. Every inversion \(I_i\) on the union of the other disks satisfies
\[
       |I_i(v)-I_i(w)|=\frac{|v-w|}{|v-u_i|\,|w-u_i|}
                   \ \ge\ \delta |v-w|
\]
for some fixed \(0<\delta<1\), even for points in different other disks. Thus different cylinders at level \(n\) are separated by at least \(c_0\delta^n\). A disk of radius \(c_0\delta^n/3\) meets at most one and has mass at most \(2^{1-n}\). Comparing consecutive levels gives the power bound. The projection \(f\) is bi-Lipschitz on the chosen closed first-letter disk by ordinary univalence on a neighborhood and compactness. Pushing the measure forward preserves the bound up to a constant. In particular the physical \(K\) has positive logarithmic capacity.

A nonconstant meromorphic function \(h\) on a compact connected Riemann surface minus a closed polar set cannot omit \(K\). Here is a proof using the preceding measure \(\mu\). Choose a finite ordinary value \(v_0\) in the open image disjoint from \(K\). On the sphere outside \(K\) put
\[
       H(v)=\log|v-v_0|-\int_K\log|v-y|\,d\mu(y).
\]
The power mass bound gives a bounded continuous logarithmic potential on finite compact sets, by summing on dyadic disks. The two logarithmic terms at infinity cancel and give a harmonic extension there. Thus \(H\) is bounded above and subharmonic on the complement of \(K\), finite except for its logarithmic pole at \(v_0\). Taking \(\max(H,-N)\) for sufficiently large \(N\) gives a bounded subharmonic function nonconstant on the image of \(h\), since the image contains an open neighborhood of \(v_0\). If \(h\) omitted \(K\), its pullback would be bounded and subharmonic, extend across the polar exceptional set by subharmonic removability, and be constant on the compact parameter surface by the maximum principle. This contradiction proves the asserted intersection. The same proof applies on any connected parameter surface on which bounded-above subharmonic functions are constant.

## A singularity constraint on the interior Riemann map of an arbitrary rival

Suppose \(B\) is a connected matching rival different from \(D\). Every \(x\in K\) belongs to the closed solid \(B\) by the interior-mark theorem and closure. At any \(x\in K\cap\partial B\) the wall must fail to be real analytic: an analytic wall germ at that very point supplies a local pair with \(z=x\), forcing \(B=D\). In particular a real-analytic false rival would contain all of \(K\) in its interior.

Let \(G:\mathbb D\to\operatorname{int}B\) be any interior Riemann map. At any regular real-analytic boundary arc the map extends conformally across the corresponding circular arc by local Schwarz reflection. For every \(s\in G^{-1}(K\cap\operatorname{int}B)\), the reflected companion \(G^\#(1/t)\) has **no meromorphic continuation to a germ at \(s\)** along any path starting on that arc and proceeding inside the parameter disk. Otherwise the fixed \(G(t)\) and the continuing companion on the surface of analytic elements jointly reach \(z=G(s)\in K\). The preceding theorem would identify \(B\). Equivalently, the exterior continuation of \(G\) from that arc meets an obstruction on every path to \(1/\bar s\) in the exterior of the unit disk. This includes \(s=0\) in spherical coordinates.

For a real-analytic false rival this also gives an upper bound for the radius of a disk of single-valued meromorphic continuation of \(G\), uniform over all such rivals and their disk normalizations at the fixed data. Fix an enclosing disk of radius \(R_0\) for all matching rivals by the [one-column farthest-point bound](first-pattern.md), translating its center to zero for the following estimate. If \(G\) is meromorphic for \(|t|<R\), \(R>1\), the full Cantor set must lie in \(G(\{|t|\le1/R\})\). Indeed \(G^\#(1/t)\) is meromorphic for \(|t|>1/R\), and every point of \(K\) is in the rival interior. The Schwarz–Pick estimate for \(G/R_0\) gives \(|G'(t)|\le R_0/(1-|t|^2)\); integrating on a chord in the smaller disk bounds the image diameter by \(2R_0 r/(1-r^2)\), \(r=1/R\). Writing \(d_K=\operatorname{diam}K>0\) therefore yields
\[
                 R\le R_0/d_K+\sqrt{1+(R_0/d_K)^2}.
\]
For the quadratic case there is also a point obstruction at the single acnode, but its diameter vanishes and the displayed uniform estimate does not follow from it.

The positive-capacity argument applies as well to an array of at least three disjoint sound-soft disks, with arbitrary radii and centers. Its physical limit set directly has the power mass bound above: the inversion formula has the additional fixed disk-radius-squared numerator, still uniformly bounded below since the array is finite. At an attained limit point the local four-mark Schwarzian calculation puts the arc on a generalized circle. Thus one meromorphic arc on a compact surface punctured along a polar set on each rival component suffices to identify the entire disk array. [Disk-array local Schwarzian theorem](../Schiffer_Ansh/scratchpad/disk-array-entire-parametrized-rivals.md) · [Component comparison](../Schiffer_Ansh/scratchpad/disk-array-one-algebraic-patch-per-wall.md)
