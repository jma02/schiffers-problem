# At most one frequency for rank three

Let $D$ be a fixed admissible bounded sound-soft obstacle in $\mathbb R^n$, $n\ge2$. Denote its complex far field for incident direction $a$ at wavenumber $k$ by $F_a(k)$. Set $Jf(\theta)=\overline{f(-\theta)}$ and
$$
 R_k(a,b)=\dim_{\mathbb C}\operatorname{span}
      \{F_a(k),F_b(k),JF_a(k),JF_b(k)\},\qquad a\ne b .
$$

**Theorem 1.** There is at most one $k>0$ at which $R_k(a,b)=3$ for **any** pair of distinct directions. If such a $k$ exists, at every other positive wavenumber and for every finite list of $m$ distinct directions the $m$ patterns and their $m$ reflected conjugates are all linearly independent. The same exceptional wavenumber works for all obstacles sharing even a curved open boundary patch with $D$, in the sense that none of them can give rank three at another wavenumber.

Here [the rank calculation](four-measured-patterns-and-entire-fields.md) gives $R_k(a,b)\in\{3,4\}$. For a fixed wavenumber the [one-field theorem](one-mixed-field-for-all-directions.md) shows that the pairs giving three are either absent, a single pair, or precisely the pairs containing one fixed direction. The new assertion compares **different wavenumbers**, including experiments with completely different directions.

We prove a statement about solutions of the Helmholtz equation without assuming any scattering configuration. For $k>0$ write
$$
 P(x)=\sum_{a\in A}c_a e^{ik a\cdot x},\qquad
 H_f(x)=\int_{S^{n-1}}e^{ik\theta\cdot x}f(\theta)\,dS(\theta),
$$
where $A$ is a finite set of unit vectors and $f$ is real analytic on the sphere. We call $P+H_f$ mixed if both parts are nonzero.

**Theorem 2.** Let $F=P+H_f$ be mixed at wavenumber $k$. Suppose $G=Q+H_g$ is a nonzero field of this form at wavenumber $l>0$, allowing either part of $G$ to be zero. If both fields vanish on a connected nonplanar $C^2$ hypersurface patch, then $l=k$ and $G$ is proportional to $F$. The same holds on the boundary of any nonempty bounded open set.

**Consequences.** The case $l=k$ is the one-field theorem. For Theorem 1, a pair giving rank three supplies a mixed field vanishing on the whole boundary, by [Section 6 of that theorem](one-mixed-field-for-all-directions.md). At a different wavenumber a dependence of the columns alone would give a nonzero pure plane sum vanishing on the wall by Rellich's lemma. If the columns are independent but the enlarged list is dependent, their complex span meets its image under $J$ in a nonzero $J$-invariant space. A nonzero $J$-fixed vector there gives a mixed field vanishing on the boundary by the same argument, which works for every finite list. Both possibilities contradict Theorem 2.

Two further consequences concern the geometry of a proposed two-wave match at rank three.

* No curved open patch on either wall can be a copy of a patch on either wall under a Euclidean similarity of ratio different from one. Pull back the common mixed field by the similarity to get a different wavenumber on the first patch.
* Any isometry carrying such a patch into either wall preserves the real mixed field up to sign. Indeed proportionality follows at equal wavenumbers, and the norm of the angular density is preserved by isometries. All these isometries have a common fixed point, the center of the smallest enclosing ball of the maximum-modulus set of $H_f$. The set is nonempty and compact by decay, and is invariant by uniqueness of the decomposition. In particular translated copies with a nonzero translation are excluded.

These assertions apply even to small patches on different components. They give rank restrictions and do not by themselves exclude a match at rank four.

## 1. Two graphs and the first displacement

Suppose $k\ne l$. We may take $F,G$ real on real space, retaining a mixed field for $F$ by taking an appropriate real part after a constant phase, and retaining a nonzero field for $G$. The opposite coefficients are conjugates. Use the construction in [Sections 1–3 of the one-field proof](one-mixed-field-for-all-directions.md). We specify exactly what we use, including the changes for two radii in frequency space.

Start with the common complex hypersurface components through a curved patch, discarding hyperplanes. Take a transverse two-plane with a curved section and one coordinate direction close to an atom of $P$. In the complexified section that atom and its opposite bound the imaginary part of that coordinate when the other coordinate is real, on the component of the resulting strip containing the real section. Indeed there is strict dominance on both edges of a sufficiently wide fixed strip. Openness of projection on the remaining nonlinear curve gives zeros with bounded imaginary part and escaping real parts. For any large fixed $B$, minimizing the real part of the sum of the two squared coordinates in balls of radius $3B$ about the real parts gives zeros with imaginary norm between $B$ and $4B$ and real parts still escaping. The coordinates for this minimum are relative to the ball center. These arguments only need the atoms of $P$.

Take the projections of the frequencies of $P$ onto the section nonzero and distinct with no three collinear. At the new zeros the top two exponentials of $P$ have comparable magnitude since $H_f$ tends to zero for fixed $B$ along the escape. On taking $B$ large along a subsequence they give a fixed chord parallel to a real unit vector $b$. Write $e$ for the unit direction in the section perpendicular to this chord, with the sign chosen so the escaping point can be moved farther out along a positive real ray in direction $e$. Use orthogonal coordinates
$$
                         x=s e+t b+z,
$$
where $z$ denotes the other $n-2$ coordinates, and complexify all coordinates. The imaginary parts of $t,z$ at these points are bounded independently of $B$, while $|\Im s|$ becomes large. If necessary conjugate the points and graphs so that $\Im s$ is negative, using reality.

For $n\ge3$ choose the original plane so that for every possible chord the following hold.

1. Each nonzero density has its generic order at $\pm e$ on $\theta\cdot b=0$. This means it factors there as $(\theta\cdot b)^m h_0(\theta)$ with $h_0(\pm e)\ne0$, allowing $m=0$.
2. The four numbers $k,-k,l,-l$ are in distinct cosets modulo the additive group generated by all longitudinal atom frequencies $\alpha\cdot e$, with $\alpha$ ranging over the actual frequency vectors of $P,Q$ including the radii.

These are simultaneous choices. As the plane varies, $e$ for each given chord ranges over open parts of the unit sphere in $b^\perp$. The excluded linear equations have nonzero constant right sides and hence empty interior. The density conditions exclude proper analytic sets by taking the first nonvanishing transverse coefficient on the connected great sphere. Use the Baire theorem. In the plane no coset assumption is made and the density order follows from one-variable analyticity.

The top two frequency vectors of $P$ are $\lambda e+\eta\pm\beta b$ with $\eta\perp e,b$ and $\beta>0$. Dividing by $e^{i\lambda s+i\eta\cdot z}$ leaves a binomial in $t$ plus terms exponentially small as $\Im s\to-\infty$ on bounded imaginary $t,z$. The selected zeros are close to roots of this binomial. As in the linked proof, fix one sufficiently distant point after fixing $B$ large. Near one root $t_0$ we have the following two simple graphs.

* $P=0$ has a graph $t=T(s,z)$ throughout a lower half-plane in $s$ and a ball in $z$. It tends to $t_0$ with exponentially small error as $\Im s\to-\infty$.
* $F=0$ has a graph $t=T+\delta$ on a fixed horizontal strip to the right of the selected point and a ball in $z$. It belongs to the common hypersurface union and is not a hyperplane. Indeed all imaginary parts are now bounded, and the real spatial norm stays large along the strip. The simple root contour persists from $P$ to $F$. Since $G$ vanishes locally on this graph at the selected point, it vanishes throughout by continuation.

Translations to the right returning all the finitely many atom phases to one give $Q(s,T,z)=0$ by local convergence of the graphs, since both integrals decay there. This extends to the half-plane. The use of a different frequency for $Q$ causes no change in the recurrence. In particular we do not require that its support be contained in that of $P$.

We recall some details of the expansion on the horizontal strip. For a nonzero $H_f$ it starts with
$$
 s^{-a}u(s,t),\qquad
 u=e^{iks}U(t)+e^{-iks}\overline U(t),\qquad
 a=(n-1)/2+\lceil m/2\rceil ,                                      \tag{1}
$$
with $U$ a nonzero polynomial of degree at most one. Bars on polynomials conjugate the coefficients. Subsequent terms have powers $s^{-a-j}$ for positive integers $j$, each with frequencies $\pm k$ and polynomial coefficients in $t,z$. For $H_g$ use $l$ instead of $k$. This is the sphere expansion of [Section 3 of the one-field proof](one-mixed-field-for-all-directions.md), rescaling by the wavenumber. At a pole use tangent coordinates $y$ with $\theta=(1-|y|^2/2)e+\sqrt{1-|y|^2/4}\,y$. The first nonzero iterated Laplacian of the amplitude at zero gives a constant when $m$ is even and an affine function of $t$ with nonzero slope when $m$ is odd. The dependence on $z$ drops out at this order by transverse oddness.

On a constant graph $t=t_0$ use the first nonzero term of each **restriction**. It may be later, or the restriction may vanish identically. Every nonzero restriction has such a term by slicing the sphere by $\theta\cdot e$ after absorbing the translation $t_0 b+z$ in the density. The slice average is analytic up to both endpoints after removing the geometric weight, so cannot vanish to infinite order there unless the whole average vanishes. See [Section 5 of the one-field proof](one-mixed-field-for-all-directions.md). The restriction of $H_f$ cannot vanish identically in this case since the simple graph of $F$ would then be the discarded hyperplane.

We can settle one special case now. If $T=t_0$, $Q=0$ and $H_g$ vanishes identically on this hyperplane, its unrestricted leading affine coefficients must vanish at $t_0$ by (1) and recurrence. Thus they are linear with nonzero slopes. Take a returning sequence of strips on which the leading coefficient has a simple root at $t_0$ on an open subdisk of $s$ (the derivative is a nonzero exponential sum). After scaling, the simple root theorem gives only the exact root $t_0$ nearby for $H_g$. The graph of $F$ tends to $t_0$ there and would be that hyperplane on an open set, impossible.

Let $\gamma$ be the earlier leading exponent of the two expansions, using restrictions in the constant case. Denote the coefficients at this exponent by $u,v$ respectively, setting a missing one to zero. On the original graph write $R=Q_t/P_t$. Then
$$
                    v=Ru \qquad (t=T).                             \tag{2}
$$
Indeed the first displacement is $\delta=-s^{-\gamma}u/P_t+o(|s|^{-\gamma})$. Substitute in $G=0$, multiply by $s^\gamma$ and return the phases of all atoms and both $k,l$ by arbitrarily large positive real shifts. The simple pure graph and its derivatives return as well. This turns the leading limiting equality into (2). If $Q\ne0$, then $Q_t$ cannot vanish identically on the original graph. Near the imaginary end this graph is noncharacteristic because its derivatives tend to zero. Vanishing of both Cauchy data would force $Q=0$.

**Separation in dimensions $n\ge3$.** Multiply (2) by $P_t$ and separate the four frequencies $\pm k,\pm l$ modulo the atom group. For precision, at fixed $s,z$ on the strip, the pure graph at $s+x$ for real $x$ is a continuous function of the atom phases on their compact closure, by the simple root contour, uniformly separated from its boundary. The products multiplying each of the four exponentials are likewise continuous functions of those phases. They are uniformly approximated by finite sums of characters of those phases by Stone–Weierstrass. Multiply the identity by the conjugate of any one such shifted character and average over the real translations. All other cosets have zero average, so the selected coefficient has zero inner product with every character of the phase closure. It is zero there by density, since every nonempty relatively open set is visited with positive lower time density. For the last fact, compactness gives finitely many translates of a smaller return neighborhood covering the closure, so the returns have bounded gaps and uniform continuity gives intervals of fixed positive length. Equivalently one can average against Haar measure on the phase closure.

Thus if $v$ occurs its separate coefficients vanish on the graph, impossible by the choice of restriction for constant $T$ or by (1) for nonconstant $T$. If only $u$ occurs and $Q\ne0$, the same argument using $Q_t$ is a contradiction. If $Q=0$ and $T$ is nonconstant, use $G=H_g=0$ on $T+\delta$ at its own leading exponent and separate $\pm l$ in exactly the same way. The case $Q=0$ with constant $T$ is included in Section 3 below in all dimensions. This finishes the higher dimensional case when $Q\ne0$ or $T$ is nonconstant.

## 2. A nonconstant limiting curve in dimension two

Here $s,t$ are the only coordinates. A nonzero leading expression (1) cannot vanish identically on a nonconstant graph $t=T(s)$ of $P$. Otherwise $T$ is a nonconstant fractional linear function of $e^{2iks}$, or of $e^{2ils}$ for the other field. Both linear coefficients in the denominator are nonzero by conjugacy, so it has a pole at finite $s$. Continue $P(s,T(s))=0$ to this pole and approach on a path with $\Im T$ growing like the reciprocal distance. Grouping the atoms by transverse frequency, the coefficient of the extreme growing group must vanish to infinite order. That coefficient is a nonzero exponential polynomial in $s$ by distinction of the longitudinal frequencies within the group. This is impossible. Therefore by (2) both $u,v$ occur, and neither vanishes identically on the graph. Indeed if $Q=0$ then $v$ must occur at some order, and $G=H_g=0$ on $T+\delta$ gives the same contradiction at its own first order. If $Q\ne0$ use $Q_t\not\equiv0$.

In dimension two $\gamma$ is half-integral, so $2\gamma$ is absent from the expansions linear in the angular integrals. The second displacement gives
$$
           (u v_t-v u_t)(s,T)=T'(s)(u v_s-v u_s)(s,T).            \tag{3}
$$
Here are the details for different wavenumbers. Put $W=Q_{tt}-RP_{tt}$ on the graph. Subtract $R F$ from $G$ at $T+\delta$, with $R$ held at the original value. Linear terms from the two integrals at powers below $2\gamma$ vanish successively by phase recurrence as in (2). At order $2\gamma$ we get
$$
        0=-\frac{u}{P_t}(v_t-Ru_t)+\frac{W u^2}{2P_t^2}.
$$
Differentiating the two zero traces twice and using $P_{ss}=-P_{tt}$ and $Q_{ss}=-Q_{tt}$ on the graph gives $(1+(T')^2)W=2P_t T'R'$. The wavenumbers disappear **at the zero traces**. Substitute the derivative of (2) and cancel the terms with $(T')^2$ to obtain (3), first off the zeros of $u$ and then everywhere by holomorphy.

Write
$$
                 A(s)=uv_t-vu_t,\qquad B(s,t)=uv_s-vu_s .
$$
The first is independent of $t$. It is not identically zero. Otherwise $v/u$ depends only on $s$, and (3) on the nonconstant graph makes that ratio constant, contrary to the distinct wavenumbers. In particular at least one of $u,v$ has degree one in $t$. The second expression is polynomial in $t$ of degree at most two. On the irreducible complex curve $Y$ of $P=0$ containing our graph we have the identity of differentials
$$
                         A(s)\,ds=B(s,t)\,dt .                     \tag{4}
$$
This follows by continuation on the normalization, or along the regular part and then on each arriving local branch.

### The imaginary part of $t$ is unbounded on $Y$

We give the argument since bounded imaginary displacement only on the starting graph would not suffice. Suppose $|\Im t|$ were bounded on the whole curve. Reality gives a conjugate curve if needed, so suppose $M=\sup_Y\Im t>0$, possible since $t$ is nonconstant.

This supremum can be approached with $|\Im s|$ bounded. In fact on $\Im s\ge1$ use the function
$$
                    \Im t-\epsilon\log|s(t+iC)|,
$$
where $C>1+\sup_Y|\Im t|$. It tends to minus infinity at spatial infinity there and is harmonic on the local branches. A maximum must occur at $\Im s=1$. An interior maximum would make the function constant on a branch and hence throughout that connected part by continuation, so that either the same value occurs at the edge or there is a compact positive-dimensional complex curve in $\mathbb C^2$, impossible by the maximum principle for the coordinates. Let $\epsilon\downarrow0$. The same argument on $\Im s\le-1$ proves the assertion.

Translate by the real parts of such a maximizing sequence. Pass to a subsequence so the translated $P$ converge on compact sets to a real plane sum $P_*$ with the same support, and the chosen points in these coordinates converge to $p_*$ with $\Im t=M$. The limiting zero set contains a curve germ through $p_*$ with $\Im t\le M$ on that germ. To justify this for the particular components $Y$, choose local linear coordinates at $p_*$ so that the last coordinate fiber has an isolated zero of $P_*$. On a small closed bidisk there are no zeros on the side where the last coordinate has boundary modulus. For all late translates, projection of the translated $Y$ in the bidisk to the first disk is finite and proper, of degree bounded by the zero count for the translated $P$ on a fiber. The monic polynomials whose roots are the last coordinates of these projected branches, counted with their local degrees, have holomorphic bounded coefficients by the symmetric functions of the roots and removability at branch values. Pass to a constant degree subsequence and take a locally uniform limit of the coefficients. The limit is still monic, has a root at $p_*$, and every root is approximated by roots of the translated sets. This proves the germ assertion.

The maximum principle now forces $t$ constant on that germ. Hence $P_*$ vanishes on a whole horizontal line with imaginary offset $M$ and, by reality, also on its conjugate. Grouping by longitudinal frequency gives at most two terms per group since the frequencies lie on a circle. No nonzero singleton vanishes, and all roots of a two-term sum with distinct real transverse frequencies have the same imaginary part. The offsets $M,-M$ are impossible. This proves the unboundedness.

### Using the two dominant atoms again

Take points on $Y$ with $|\Im t|\to\infty$. As in Section 1, the two largest atom exponents must be within a bounded difference, so after subselection the imaginary vector is within bounded distance of a fixed line perpendicular to their chord. There are exactly two top atoms in its limiting direction and a strict gap to the others. The $t$ component of this line is nonzero, or $\Im t$ would stay bounded. Thus the binomial roots give graphs
$$
               s=m t+s_0+O(e^{-c|\Im t|}),\qquad
               \frac{ds}{dt}=m+O(e^{-c|\Im t|})                    \tag{5}
$$
with $m$ real and $c>0$. More precisely put $s=m t+\sigma$ to make the two leading frequencies in $t$ equal. They have distinct $\sigma$ frequencies. After division their sum has simple periodically spaced zeros in $\sigma$, with bounded imaginary part. The other terms and their derivatives are exponentially small for bounded $\Im\sigma$. Use the simple root contour near the selected zero $s_0$. We may fix one sufficiently late point and use the resulting graph throughout the corresponding imaginary half-plane in $t$. This graph belongs to $Y$ by continuation.

If $m\ne0$, (4) and (5) are incompatible. Along a vertical ray in this half-plane $A(s)=O(e^{(k+l)|\Im s|})$. But the extreme exponential in $B$ has a polynomial coefficient equal up to conjugation and sign to
$$
                        i(l-k)\,U(t)V(t),
$$
where $V$ is the plus polynomial of $v$. Its degree is at least one, since $A\not\equiv0$. The other exponential terms are exponentially smaller along the ray. Thus $B/e^{(k+l)|\Im s|}$ is unbounded in modulus, whereas $ds/dt$ stays bounded.

It remains to consider $m=0$. Put $h=s-s_0$. The graph cannot be identically vertical, since the original graph of the same irreducible curve is nonconstant in $s$. Along a vertical ray
$$
             h=C_0 e^{i\delta_0 t}(1+o(1)),\qquad
             \frac{h'}h=i\delta_0+o(1),\quad C_0\ne0,\quad
             \delta_0\in\mathbb R\setminus\{0\}.                  \tag{6}
$$
Indeed take the smallest positive exponent gap, in the direction of escape, whose grouped coefficient at $s_0$ is nonzero. There is one or the graph would be vertical. Dividing its term by the negative derivative of the leading binomial gives (6), with exponentially small relative errors also for the derivative by the root equation or Cauchy estimates.

Equation (4) first gives $B(s_0,t)=0$ as a polynomial, since it tends to zero along the ray by (6). Also
$$
                     B_s=(k^2-l^2)uv .
$$
Divide (4) in the graph coordinate $t$ by $h$ and use (6). Comparison of polynomials gives
$$
             (k^2-l^2)u(s_0,t)v(s_0,t)=i\delta_0 A(s_0).          \tag{7}
$$
The discarded terms tend to zero since any fixed power of $|t|$ times $|h|$ tends to zero. If the right side were nonzero both affine factors would be nonzero constants and $A(s_0)=0$, a contradiction. Thus one factor vanishes identically. The identity $B(s_0,t)=0$ implies the other vanishes too, since a nonzero solution of the one-dimensional equation in $s$ cannot have zero value and zero derivative identically in $t$.

Write $u=h u_1(t)+O(h^3)$ and $v=h v_1(t)+O(h^3)$ with nonzero affine polynomials (allowing constants). Here and below the error coefficients grow at most polynomially in $t$. Now $A$ has leading candidate $h^2(u_1 v_1'-v_1 u_1')$, where the primes are $t$ derivatives. Integrate the identity for $B_s$ to get the cubic coefficient of $B$. Division of (4) by $h^3$ gives
$$
       \frac{k^2-l^2}{3}u_1 v_1=i\delta_0 (u_1 v_1'-v_1 u_1').
$$
Again the product cannot equal a constant, since then both factors are constant and the right side vanishes. This proves the contradiction for a nonconstant limiting curve.

## 3. A straight limiting line

We treat $T=t_0$ in the plane, and also the remaining case $T=t_0$, $Q=0$ in higher dimensions. In fact $t_0$ is real. The real plane sum $P$ vanishes on $t=t_0$ and hence also at the conjugate offset. Group by the frequency vector in $b^\perp$. Every group must have exactly two terms because of cancellation and the sphere constraint. As above the roots in each group have one fixed imaginary part, proving reality. Write $y=t-t_0$. Each grouped contribution is a constant times its tangential exponential times a sine in $y$.

In higher dimensions fix $z$ in the transverse ball so that the leading positive-frequency coefficient of the restriction of $H_f$ is nonzero. This is possible since the restriction is nonzero, $t_0$ is real, and the two coefficient polynomials are conjugate before evaluation. Suppress $z$ from the notation. In every dimension the leading pair of $P$ now gives
$$
 e^{-i\lambda s}P(s,t_0+y)=c\sin(\beta y)+o(1)
                     \quad(\Im s\to-\infty),\quad c\ne0.          \tag{8}
$$
The lower exponential groups are uniformly small on bounded $y$ sets. Here $0\le\lambda<k$ by reality and distinction of the top atoms. The leading positive-frequency coefficient of $H_f$ before restriction is denoted by $U_0(y)=U(t_0+y)$, with exponent $a$ in (1). On $y=0$ let the first exponent be $a_0\ge a$ and the positive-frequency coefficient be $C\ne0$. In particular $a_0>a$ precisely when $U_0(0)=0$.

Put $D=k-\lambda>0$ and $\rho=a/D$. Take real $L\to+\infty$ with $e^{iDL}=1$, and for a bounded complex parameter $w$ set
$$
                  s=L-i\rho\log L+w .
$$
The rescaled equation has the locally uniform limit
$$
 \begin{aligned}
 M_L(w,y)&=e^{-i\lambda s}F(s,t_0+y),\\
 M_L(w,y)&\longrightarrow M(w,y)
                 =c\sin(\beta y)+e^{iDw}U_0(y),\\
 L^{a_0-a}M_L(w,0)&\longrightarrow C e^{iDw}.                     \tag{9}
 \end{aligned}
$$

We justify the use of (1) at logarithmic imaginary heights. The stationary phase expansion there still has the same coefficients in powers of $s^{-1}$ after factoring the two exponentials. To see the needed error directly, write $s=R-iY$ with $R$ positive real and $0\le Y\le C_1\log R$. Factor out $e^{kY}$ and put $e^{-kY(1-\theta\cdot e)}$ into the amplitude for the real parameter $R$. Every fixed derivative of this amplitude is bounded by a polynomial in $1+Y$, uniformly on bounded transverse sets. Thus expansion to any fixed extra number of orders, using the Gaussian calculation in [Section 2 here](incompatible-entire-fields-on-a-curved-wall.md), costs at most powers of $\log R$ in its remainder. At the positive and negative poles, the coefficients after extracting the respective exponentials are polynomials in $Y$ at each order. They are precisely the re-expansions from $s^{-1}$ and $s^{-(n-1)/2}$, since they agree for every fixed bounded $Y$ by holomorphic continuation of the bounded-shift calculation (or by the Gaussian Taylor formula). Taylor remainders in $Y/R$ have the same extra logarithmic bounds. This gives errors $o(e^{kY}R^{-N})$ for any desired precision $N$ on retaining sufficiently many terms. In (9) the negative-frequency contribution is smaller after normalization and the same calculation applies at the first nonzero restricted order, since both signs have vanishing lower coefficients there. Convergence holds also in derivatives on smaller disks.

**The displaced graph reaches the second zero branch.** First take $\Im w$ a sufficiently large fixed positive number, say $B_0$, with $\Re w$ bounded. The simple graph of $F$ from Section 1 continues up to these points from the fixed horizontal strip along vertical segments at these large real parts. Indeed, for $Y=-\Im s$ between the original large fixed height and $\rho\log L-B_0$, the lower atomic groups are uniformly small and the integral after division in (8) is bounded by a constant times
$$
                         L^{-a}e^{DY}\le e^{-DB_0}.
$$
The initial height and $B_0$ can be taken sufficiently large to have a unique simple root in the same small disk about $y=0$ throughout. This is the simple root contour of Section 1, and the identity for $G$ follows throughout by continuation.

If $U_0(0)\ne0$, on a small open disk of such $w$ the limiting simple root near zero of $M=0$ is a nonconstant function of $w$, and the common roots converge to it. In particular any locally uniform limit of rescalings of $G$ by nonzero factors must vanish on this nonconstant branch.

If $U_0(0)=0$, write $U_0(y)=c_1 y$, $c_1\ne0$. The root $y=0$ of $M$ persists at all $w$, so we need an additional argument. Choose $w_*$ with
$$
                        c\beta+c_1e^{iDw_*}=0.
$$
The other local branch has equation
$$
                 e^{iDw}=-\frac{c\sin(\beta y)}{c_1 y},             \tag{10}
$$
with the quotient continued through zero. This is a simple graph in $w$ as a function of $y$, and is nonconstant.

Let $N_L$ be a rescaling of $G$ by a nonvanishing holomorphic factor with locally uniform limit $N$. We claim $N$ vanishes along (10). If it does not, take a small closed bidisk about $(w_*,0)$ where its zeros on (10) are confined to the center, if present at all. Take the $w$ radius sufficiently small after fixing the $y$ radius so that $M$ has no zeros on the side of fixed $y$ modulus. At $w_*$ its root has order three in $y$. On a neighborhood of the boundary of the $w$ disk, the small root near zero is simple and separate from the other roots. For $M_L$ this small root is a common root with $N_L$: follow $y=0$ of the limit from the region $\Im w=B_0$ along a compact path avoiding the isolated points $c\beta+c_1e^{iDw}=0$, then around the boundary. Uniform convergence and the simple root contour give the continuation at every step.

All common roots in the closed bidisk must now satisfy $y=o(1)$ uniformly. Otherwise a limit would be a nonzero common root on (10). In the open bidisk the common **curve** components project properly and finitely onto the $w$ disk, since there are no side zeros and no vertical components. Their total degree is one: along a collar of the boundary all their points must be on the unique simple small graph just obtained, and that graph is present. For clarity, over interior disks this degree counts the local orders of the projection on the normalized branches, constant by properness and the argument principle. Thus the small graph extends holomorphically across the disk, with value denoted by $y_L(w)$. Isolated intersections do not enter this argument.

But by (9) and the simple derivative on the boundary,
$$
          L^{a_0-a} y_L(w)\longrightarrow
             -\frac{C e^{iDw}}{c\beta+c_1e^{iDw}}
$$
uniformly there. The boundary integrals of the left side vanish. The right side has a single simple pole of nonzero residue inside. This contradiction proves the claim about (10). In both cases we therefore have a nonconstant common limiting curve, and off isolated points it satisfies
$$
                 e^{iDw}=-c\sin(\beta y)/U_0(y).                  \tag{11}
$$

**Comparing the two equations.** If $Q=0$, normalize $G=H_g$ by multiplying by $s^{a'}e^{-ils}$, where $a'$ is its first unrestricted exponent. On the same scale the limit is its nonzero affine positive-frequency coefficient. It cannot vanish on the nonconstant curve (11). This also finishes the postponed higher dimensional case.

We are now in dimension two with $Q\ne0$. It vanishes on the same line, so its leading pair has longitudinal frequency $0\le\lambda'<l$ and transverse frequency $\beta'>0$, and its normalized form has leading term $c'\sin(\beta' y)$ with $c'\ne0$. If $g=0$, this already contradicts the nonconstant common limiting curve. Otherwise write $D'=l-\lambda'$ and use $V_0,a'$ for the positive-frequency affine coefficient and exponent of $H_g$. On dividing by $e^{i\lambda' s}$, the positive-frequency contribution is of order $L^{\rho D'-a'}$. Pass to a subsequence where $e^{iD'L}$ converges. If the exponent is negative the limit is the sine alone. If positive divide also by $L^{\rho D'-a'}$ and the limit is a nonzero exponential times $V_0$. Neither can vanish on (11). At equality the second limiting equation is
$$
               e^{iD'w}=C'\sin(\beta' y)/V_0(y),\qquad C'\ne0 .
$$
Take logarithmic derivatives with respect to $y$ on a regular open piece of (11). The identity extends meromorphically to the entire plane:
$$
 \frac{1}{D}\left(\beta\cot(\beta y)-\frac{U_0'(y)}{U_0(y)}\right)
  =\frac{1}{D'}\left(\beta'\cot(\beta' y)-\frac{V_0'(y)}{V_0(y)}\right).
$$
All sufficiently large positive poles on the two sides must agree, and have residues $1/D$ and $1/D'$. Thus $D=D'$ and the spacings give $\beta=\beta'$. In the plane
$$
               k=\frac{\beta^2+D^2}{2D},\qquad
               l=\frac{(\beta')^2+(D')^2}{2D'},
$$
so $k=l$, a contradiction.

This proves the patch assertion. The boundary assertion follows exactly as in [Section 5 of the one-field proof](one-mixed-field-for-all-directions.md). At regular zeros of the real $F$, the common zeros off the identically shared graph patches have a countable covering by smooth pieces of codimension at least two, as do the critical zeros of $F$. Any shared open graph must be planar by the patch assertion. On its whole hyperplane the finite sum tends to zero because the integral does, so each part vanishes there by mean square averaging. All such hyperplanes pass through the center of the maximum-modulus set of $H_f$ by odd reflection. Radial projection from that point cannot cover an open set of directions, whereas the boundary of a bounded nonempty open set must. This completes Theorem 2.

**What worked.** The two different wave equations give the same trace identity at their zeros. In the plane a nonconstant limiting curve forces a differential relation at large imaginary displacement. For a straight limiting line the first displacement alone can have coincident frequencies. Moving to a logarithmic imaginary height exhibits the two transverse sine periods, including when one branch of the limiting equation is the original line.

**Limit.** The argument needs a mixed field and analytic angular densities. It does not force the measured patterns to have rank three and does not prove identification with two prescribed directions.

[Checks](check_one_frequency.py) test the local identities, a resonant first displacement, and the logarithmic scaling including the branch with a vanishing leading coefficient.
