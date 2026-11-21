# A prescribed plane wave at a pair of transverse planar crossings

Let two sound-soft Jordan obstacles with smooth boundaries meet at exactly two points, both transverse. Suppose their far fields agree at one prescribed plane wave and one positive wavenumber $k$. Write $A=D_1\setminus\overline{D_2}$ and $B=D_2\setminus\overline{D_1}$. Each is a topological disk with two corners. At each crossing the two discrepancy sectors are opposite and have the same interior angle $\alpha\in(0,\pi)$. The local calculations below also apply at one exposed transverse crossing, independently of the rest of the geometry.

## 1. A curvature test at angles of 60 and 120 degrees

Orient the two rays bounding $A$ at a crossing to point away from that crossing. Rotate the lower ray to angle zero, orient the plane so the sector runs counterclockwise to the upper ray at angle $\alpha$, and use signed Euclidean curvatures $\kappa_0,\kappa_\alpha$ along these oriented rays. For $\alpha=p\pi/3$, $p=1,2$, equality of the far fields implies

$$\kappa_\alpha=(-1)^p\kappa_0.$$

In particular, unequal curvature magnitudes distinguish the obstacles at every positive frequency. At a 60-degree **discrepancy** angle, positive curvature of both convex bodies already distinguishes them. Indeed both centers of curvature lie on the same handed side of the two outward tangent rays. Along one ray $A$ lies inside its obstacle, and along the other it lies outside its obstacle, while the sector lies to the left of its lower ray and to the right of its upper ray.

Here are the field and regularity details. The common exterior is connected by the Jordan crossing geometry. The fields agree there by Rellich and unique continuation. On $A$ use the field exterior to $D_2$, and on $B$ the field exterior to $D_1$. Each vanishes on both boundary arcs of its lens. The two fields have identical one-sided Taylor jets at the crossing because their derivatives agree in the open common exterior sector. Local boundary regularity gives smoothness up to each physical boundary. No analyticity assumption on those boundaries is needed. Every nonzero real projection $v=\Re(cU)$ has finite boundary vanishing order by boundary strong unique continuation. For this application the physical boundary is smooth and the potential is constant. A real relation on any open set would propagate to the exterior, contradicting the oscillating incident plane wave and the decay of its scattered field. [Banerjee and Garofalo, boundary vanishing order](https://arxiv.org/abs/1605.02363)

At the crossing the first nonzero homogeneous Taylor polynomial of $v$ is harmonic, and it vanishes on both tangent rays. Its angular part is a multiple of $\sin(n\theta)$ with $n\alpha\in\pi\mathbb Z$. This in particular rules out irrational $\alpha/\pi$. For reduced $\alpha=p\pi/q$, the orders are positive multiples of $q$. Two real projections can be selected with distinct orders. If their orders initially coincide, cancel the leading coefficient, using the one-dimensionality of this harmonic space.

For $q=3$, choose a physical holomorphic coordinate

$$z=F(w)=w+bw^2+cw^3$$

after translating and rotating the crossing. Its inverse sends the two actual walls to polar curves

$$\theta_\gamma(r)=\gamma+d_\gamma r^3+O(r^4),\qquad \gamma\in\{0,\alpha\}.$$

To construct it, match the successive wall jets. At step $j=1,2$, changing the coefficient of $w^{j+1}$ by $a$ changes the angular coefficient at order $r^j$ in the two physical images by $\Im(a)$ and $\Im(a e^{\mathrm i j\alpha})$. This two-by-two real system is invertible since $\sin(j\alpha)\ne0$. In particular the physical signed curvatures on the two rays satisfy $\kappa_\theta=2\Im(b e^{\mathrm i\theta})$.

In these coordinates $\Delta v+k^2|F'|^2v=0$, with $|F'|^2=1+4r\Re(b e^{\mathrm i\theta})+O(r^2)$. Normalize the leading angular term to $\sin(n\theta)$, and write $P_l(\theta)$ for the degree-$l$ Taylor term divided by $r^l$. The degree $n+1$ term is harmonic and vanishes on both rays, so is zero. At degree $n+3$ the inhomogeneous part comes only from $4k^2\Re(bw)P_n$. A particular angular solution is

$$
-2k^2\left[
 \frac{\Im(b e^{\mathrm i(n+1)\theta})}{4(n+2)}
 +\frac{\Im(\bar b e^{\mathrm i(n-1)\theta})}{8(n+1)}
\right].
$$

This follows by applying the polar Laplacian, which multiplies an angular mode $h$ in degree $l$ by $l^2-h^2$. On either ray $\theta=0,\alpha$ this particular solution is

$$-\frac{k^2n}{4(n+1)(n+2)}\cos(n\theta)\Im(b e^{\mathrm i\theta}).$$

The homogeneous freedom at this degree contributes a cosine multiple times $\cos((n+3)\theta)$. The sine vanishes on both rays. The moving boundary additionally contributes $n d_\theta\cos(n\theta)$ from the leading term. On eliminating the free cosine multiple between the two rays, one obtains, with $\sigma=\cos(3\alpha)=(-1)^p$,

$$
d_\alpha-\sigma d_0
=\frac{k^2}{4(n+1)(n+2)}
 \{\Im(b e^{\mathrm i\alpha})-\sigma\Im b\}.
$$

The same coefficients and angular errors apply to both real projections. Their distinct orders force both sides to vanish, giving the signed curvature identity and the additional fourth-order wall compatibility $d_\alpha=\sigma d_0$.

**What worked.** The first resonance sees the quadratic chart coefficient through the transformed Helmholtz potential. The two independent real fields separate this curvature term from higher wall jets. **Where it stops.** A pair satisfying the curvature identity can also satisfy the fourth-order condition. Straight crossing lines satisfy both.

## 2. A third-order wall test at 45 and 135 degrees

For $\alpha=p\pi/4$, $p=1,3$, add a quartic term to $F$ to match both angular jets through order three. Then $\theta_\gamma(r)=\gamma+d_\gamma r^4+O(r^5)$. In the chart $F(w)=w+bw^2+cw^3+O(w^4)$, equality of the data requires

$$
\Im(c e^{2\mathrm i\alpha})=\sigma\Im c,\qquad
d_\alpha=\sigma d_0,\qquad \sigma=(-1)^p .
$$

Indeed $P_{n+1}=0$. The degree $n+2$ term is a scalar multiple of $\sin(n\theta)$ because its radial forcing has that angular mode, its particular solution vanishes on both rays, and $n+2$ is nonresonant. At degree $n+4$ the orientation-sensitive forcing comes only from $6\Re(cw^2)P_n$. The other degree-two term of $|F'|^2$ is $4|b|^2r^2$ and the constant potential times $P_{n+2}$ contributes only a $\sin(n\theta)$ mode. Particular solutions for both vanish on the two rays. The remaining particular solution restricted to a ray is

$$
-3k^2\cos(n\theta)\Im(c e^{2\mathrm i\theta})
\left[\frac{1}{4(n+3)}-\frac{1}{12(n+1)}\right]
=-\frac{k^2 n\cos(n\theta)\Im(c e^{2\mathrm i\theta})}{2(n+1)(n+3)}.
$$

Eliminating the homogeneous degree-$n+4$ cosine gives the same two-order argument with coefficient $k^2/[2(n+1)(n+3)]$. The coefficient $c$ is determined by the two physical third-order wall jets. In arclength variables the equivalent identity at a ray is $6\Im(c e^{2\mathrm i\theta})=\partial_s\kappa_\theta+6\Re(b e^{\mathrm i\theta})\kappa_\theta$. This follows by differentiating the signed curvature of $F(t e^{\mathrm i\theta})$ at $t=0$. The lower coefficient $b$ is obtained directly from $\kappa_\theta=2\Im(b e^{\mathrm i\theta})$ on the two rays.

**What worked.** This gives a test on the two curvatures and their arclength derivatives, valid for oblique crossings and arbitrary wall geometry elsewhere. **Where it stops.** At larger denominators several distinct angular forcing modes can reach the same resonance.

### Extension to every rational denominator at two sufficiently flat arcs

Take $\alpha=p\pi/q$ reduced, $q\ge3$. Suppose each wall agrees with its tangent line through degree $q-2$ in its normal graph. This condition is automatic for $q=3$. Write the signed normal displacement from the oriented tangent at tangential coordinate $s>0$ as $\eta_\gamma s^{q-1}+O(s^q)$ for $\gamma=0,\alpha$. Then a collision forces

$$\eta_\alpha=(-1)^p\eta_0.$$

In particular an unmatched first bending term distinguishes the walls at every $k>0$, for every rational denominator $q\ge3$. The condition concerns only the displayed finite jets and leaves the wall curvature elsewhere unrestricted.

Indeed the same coordinate construction now gives $F(w)=w+a w^{q-1}+O(w^q)$, straightening the two walls through angular order $q-1$. All lower chart coefficients vanish by the flatness and invertibility of the successive two-ray systems. The straight angular errors begin with $d_\gamma r^q$, and $\eta_\gamma=\Im(a e^{\mathrm i(q-2)\gamma})$. Prior to degree $n+q$ every forced angular correction is a scalar multiple of $\sin(n\theta)$ by induction, since the potential is radial through order $q-3$ and there is no intermediate harmonic resonance. The first orientation-dependent forcing is $2(q-1)k^2\Re(a w^{q-2})P_n$. The difference of the two Laplacian denominators at degree $n+q$ is

$$
\frac{1}{(n+q)^2-(n+q-2)^2}-
\frac{1}{(n+q)^2-(n-q+2)^2}
=\frac{(q-2)n}{4(q-1)(n+1)(n+q-1)}.
$$

The degree-$n+q$ boundary relation is consequently

$$
d_\alpha-(-1)^pd_0
=\frac{k^2(q-2)}{4(n+1)(n+q-1)}
 [\eta_\alpha-(-1)^p\eta_0].
$$

Subtract the relation for the two different available orders to establish the claim. For $q=4$ the preceding calculation permits arbitrary quadratic wall jets as well, because the additional term entering the potential at this order is radial.

### Finite list for arbitrary lower jets at every rational angle

There is also a test for **any** two smooth arcs, allowing arbitrary curvature, at **every** reduced rational crossing angle $\alpha=p\pi/q$, $q\ge2$. Fix $k$ and the physical wall jets through degree $q$. Specify the degree-$q+1$ signed normal displacement of the first wall. Then only **finitely many** values of the degree-$q+1$ signed normal displacement of the other wall are compatible with equal data. The finite list is given by a rational-function calculation from the fixed jets.

Choose the normalized polynomial chart $F(w)=w+\sum_{m=2}^{q}a_mw^m$ as in the preceding sections. The maps at steps $1\le j<q$ are invertible since $\sin(j\alpha)\ne0$. This uses only the degree-$q$ jets. The transformed walls have polar angles $\gamma+d_\gamma r^q+O(r^{q+1})$ on rays $\gamma=0,\alpha$. With the fixed jets held constant, changing the upper physical wall's signed normal graph coefficient at degree $q+1$ changes $d_\alpha$ by that same amount. Write $\delta=d_\alpha-\sigma d_0$, $\sigma=(-1)^p$.

For a trial leading order $n\in q\mathbb N$, normalize $P_n=\sin(n\theta)$. Compute homogeneous Taylor coefficients successively through relative degree $q$ using the homogeneous Taylor terms $V_h=r^h V_h(\theta)$ of $k^2|F'|^2$. Represent every real angular term as

$$P_{n+j}(\theta)=\Re\left[e^{\mathrm i n\theta}L_j(e^{\mathrm i\theta};n)\right],\qquad L_0=-\mathrm i,$$

where $L_j$ is Laurent polynomial of degrees from $-j$ through $j$. For $j\ge1$ form the Laurent polynomial

$$A_j=-\sum_{h=0}^{j-2} V_h L_{j-2-h}.$$

Here $V_h$ on the right denotes its real trigonometric polynomial on the unit circle. For the term $A_{j,l}e^{\mathrm i l\theta}$ the corresponding particular Laurent coefficient is

$$
B_{j,l}=\frac{A_{j,l}}{(j-l)(2n+j+l)},\qquad |l|\le j-2,
$$

and the particular Laurent polynomial is denoted by $B_j$. Empty sums give zero. At steps $1\le j<q$ complete $L_j(\zeta)=B_j(\zeta)+b_j\zeta^j$ by choosing the unique complex scalar $b_j$ such that

$$\Re[B_j(1)+b_j]=0,\qquad
\Re[B_j(e^{\mathrm i\alpha})+b_j e^{\mathrm i j\alpha}]=0.$$

Indeed the leading carrier $e^{\mathrm i n\alpha}$ is real and nonzero for every trial order. These are the normalized two-ray boundary conditions. The determinant is nonzero. Since the Laurent forcing has $|l|\le j-2$, there is no division by zero within the differential equation itself. By induction every real and imaginary Laurent coefficient is a rational function of the real trial variable $n$, with no poles for $n\ge q$. Moreover $B_j$ and $L_j$ for $1\le j<q$ have coefficients $O(1/n)$, since the fixed potential is bounded in this finite calculation, each particular coefficient acquires an $O(1/n)$ factor, and the real boundary solve has constant coefficients. The same estimate holds for $B_q$.

At $j=q$ the moving rays add $n d_\gamma$ to their boundary equations after dividing by $e^{\mathrm i n\gamma}=\cos(n\gamma)$. Eliminate the remaining homogeneous cosine coefficient, using $e^{\mathrm i q\alpha}=\sigma$. A necessary condition is

$$
\delta=R(n),\qquad
R(n)=-\frac1n\Re\left[B_q(e^{\mathrm i\alpha};n)-\sigma B_q(1;n)\right].
$$

The real rational function $R$ depends only on $\alpha,k$ and the fixed lower jets, and $R(n)=O(n^{-2})$ as $n\to+\infty$. A collision requires $\delta=R(n_1)=R(n_2)$ for distinct $n_1,n_2\in q\mathbb N$. If $R$ is constant, it is zero, yielding the singleton list $\{0\}$. Otherwise $R'$ is rational and has finitely many real zeros. Beyond the largest zero in $[q,\infty)$, $R$ is strictly monotone, so every repeated value already occurs at one of the finitely many trial orders up to that zero. Including the first order handles an empty critical set; one can then discard all values that fail to occur twice. Thus there is an explicit finite list from lower geometric jets alone. In particular varying one higher wall derivative through all real values at fixed lower geometry leaves at most finitely many possible collisions.

As a check, the accompanying [Python experiment](lens_resonance_test.py) compares the Laurent recurrence with an independent initial-value quadrature of the forced angular ordinary differential equations. Across 36 combinations of wall coefficients, crossing angles and vanishing orders, the maximal absolute discrepancy was $2.5\times10^{-10}$. The program also checks the explicit flat-arc formula at all six tested angles.

**What worked.** Rational dependence on the unknown leading order converts the two independent plane-wave projections into a finite deterministic test for general oblique arcs. **Where it stops.** A repeated value passes only this first resonant equation. Straight line germs give $R=0$ and $\delta=0$.

## 3. Simultaneous eigenvalue and area bounds on the two lenses

At crossing $j$, write the discrepancy angle as $\alpha_j=p_j\pi/q_j$ in lowest terms. Let $p_*=\max(p_1,p_2)$ and $p^*=\min(p_1,p_2)$. Set

$$s=\max\{2,\ \lceil(2p_*+p^*)/2\rceil\}.$$

For **each** lens $L=A,B$ one must have

$$
 k^2\in\operatorname{spec}_D(L)\ \text{with multiplicity at least two},
 \qquad \lambda_{s+1}^D(L)\le k^2,\qquad
 |L|\ge s\,\pi j_{0,1}^2/k^2.
$$

Choose a real projection whose order at the corner with numerator $p_*$ is at least $2q_j$. This is possible by the leading-order cancellation above. Its order at the other crossing is at least $q_{3-j}$. The one-sided jets for both lens fields agree, so precisely the same projection works on the two lenses. A projection of order $n$ has $n\alpha_j/\pi-1$ nodal half-branches entering the lens at corner $j$. Indeed its leading term is $\sin(n\theta)$ and the differentiated Taylor expansion is uniform on the sector. Near each simple angular zero the radial circles have exactly one zero on the corresponding short angular interval. At an edge zero the wall itself supplies that unique radial zero. Thus at least $b=2p_*+p^*-2$ interior branches end on the two corners of each lens.

Collapse the single lens boundary to one vertex on a sphere. The nodal graph is finite. Interior vertices have even degree $2m$, and smooth wall arcs admit the same one-sided harmonic expansion, with finite vanishing order and isolated boundary critical points. Insert degree-two vertices on closed loops. Euler's formula gives the number of nodal domains as $c+b_{\rm total}/2+\sum_{\rm int}(m-1)$, where $c\ge1$ is the number of graph components, including the collapsed vertex. Hence it is at least $\lceil 1+b/2\rceil$. Independently it is at least two since each projection belongs to a repeated eigenvalue strictly above the simple positive ground state. Faber–Krahn applies on each nodal domain. For the spectral index bound, restrict the projection to each nodal domain and extend by zero. These nodal pieces have Rayleigh quotient $k^2$, disjoint supports and zero quadratic-form cross terms. Adjoin an independent real projection of the physical field. Its weak equation makes all new cross terms zero. Unique continuation on any open sign patch makes it independent of the nodal pieces. Min–max gives the index asserted above.

If the two complex leading coefficients have the same phase modulo $\pi$, a single real projection cancels the leading term at both ends. The bound improves to $s=\max(2,p_1+p_2)$. Here the leading coefficients use oriented angular sine bases, whose real changes of sign do not affect the claim.

**What worked.** Two different bounded domains must simultaneously carry the eigenvalue, each with enough nodal domains dictated by the angular numerators. The area test is independent of wall curvature. **Where it stops.** For $p_1=p_2=1$ the count gives two nodal domains per lens, compatible with repeated higher resonances.

## 4. Why a lone rational corner or a local flux identity cannot finish the argument

For every reduced rational $\alpha=p\pi/q$, the entire Helmholtz field

$$J_q(kr)\sin(q\theta)+\mathrm i J_{2q}(kr)\sin(2q\theta)$$

has independent real components and vanishes on both straight rays. Its current $\Im(\overline U\nabla U)$ is divergence-free and vanishes on each ray. For any actual lens the same current vanishes on the whole wall, giving zero total boundary flux for every lens eigenpair. The sign of the current in the interior is unconstrained by that identity. The Bessel example tests local crossing compatibility only. It supplies neither closed obstacle boundaries nor the incident-plus-outgoing condition.

**What worked.** The physical plane-wave condition supplies two independent projections, which improve both the resonant jet equations and the simultaneous lens bounds. **Where it stops.** These arguments leave rational-angle pairs satisfying the local compatibility equations and both global spectral constraints unresolved.
