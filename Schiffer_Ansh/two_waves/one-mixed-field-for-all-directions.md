# One mixed field for all directions

Fix $k>0$ in $\mathbb R^n$, $n\ge2$. Consider entire solutions
$$
 F=P+H_f,\qquad P(x)=\sum_{a\in A}p_a e^{ik a\cdot x},\qquad
 H_f(x)=\int_{S^{n-1}} e^{ik\theta\cdot x}f(\theta)\,dS(\theta).       \tag{1}
$$
The set $A$ of directions is finite and $f$ is real analytic on the sphere, possibly complex valued. Either part may be zero. We call (1) mixed if **both** parts are nonzero. The decomposition is unique by Fourier uniqueness for finite measures.

**Theorem 1.** Suppose a mixed field vanishes on a connected nonplanar $C^2$ hypersurface patch, or on the boundary of a nonempty bounded open set. Then the complex vector space of all fields (1) vanishing there has dimension one. The directions, their number and the density may vary. A generator can be chosen real on real space.

The hypothesis on the two parts matters. For instance two independent pure plane sums can vanish on the same rectangle. Two independent pure angular integrals can vanish on the same circle. In the mixed case, this extends the [independent directions argument](cancellation-on-independent-lines.md) and the [comparison with an angular integral](incompatible-entire-fields-on-a-curved-wall.md).

Here is a consequence for the original scattering experiment. For one fixed admissible sound-soft obstacle $D$, write $F_a$ for its far field for the incident direction $a$, and $JF(\theta)=\overline{F(-\theta)}$. For distinct $a,b$, including $b=-a$, put
$$
 R(a,b)=\dim_{\mathbb C}\operatorname{span}\{F_a,F_b,JF_a,JF_b\}.
$$
As proved [here](four-measured-patterns-and-entire-fields.md), this number is three or four. At three, a nonzero real combination of the two total fields and their conjugates extends through the whole obstacle.

**Theorem 2.** For a fixed $D,k$ the unordered pairs giving $R(a,b)=3$ have exactly one of the following descriptions.

1. There are no such pairs.
2. There is just one such pair.
3. There is a single direction $a_*$ and the pairs are exactly $\{a_*,b\}$ for all $b\ne a_*$.

If there is even one such pair, **every finite collection of distinct incident directions gives linearly independent far fields** at $D$. Also every rank-three experiment at $D$ recovers the same real entire solution up to scale. These statements give necessary conditions. No assertion that all three cases occur is needed.

We first prove Theorem 1. The main point is to compare two small displacements of a zero surface. The second comparison uses the Helmholtz equation in the full space even though we locate the surface by a plane section.

## 1. Finding zeros with large imaginary part

Scale to $k=1$. Suppose the space of fields vanishing on the given patch has dimension at least two. It is stable under real and imaginary parts on real space. Choose two independent real fields
$$
                    F=P+H_f,\qquad G=Q+H_g
$$
so that $f\ne0$ and the support of $P$ contains every direction in $Q$. To do this, take real and imaginary parts of a mixed field and an independent field and choose a real linear combination outside the finitely many proper linear subspaces where some active coefficient or the whole density is lost. Use it as $F$ and choose $G$ independent in the same span. The coefficients at opposite directions are conjugate, as are the density values there. We allow $Q=0$ or $g=0$.

Take the common complex hypersurface components of $F=G=0$, omitting all affine hyperplane components, and call their union $Z$. We recall the local justification. The common irreducible factors of the two holomorphic germs give the hypersurface germs by Weierstrass preparation and factorization. A hyperplane germ gives a whole hyperplane by the identity theorem. Removing those factors and retaining intersections on the other factors gives a closed analytic union, since locally there are just finitely many components. There is a real curved patch lying in $Z$. Indeed the zeros of order at least two of the real Helmholtz solution $F$ are covered by countably many submanifolds of codimension at least two, as explained in [Section 5 here](incompatible-entire-fields-on-a-curved-wall.md). Thus on the open part of the patch with nonzero curvature one can take a regular zero of $F$. Locally its real zero graph agrees with the patch and $G$ vanishes on the complexified graph.

Choose an affine real two-plane through such a point with a curved transverse section. Denote its linear plane by $L$. As in [Section 1 of the same proof](incompatible-entire-fields-on-a-curved-wall.md), we can use orthonormal coordinates $(r,w)$ on this plane, choosing the $w$ direction close enough to one atom of $P$ that
$$
              F\ne0\quad\text{for real }r,\quad |\Im w|=M          \tag{2}
$$
for some fixed $M$. At the atom the corresponding exponential dominates on the negative side and its opposite on the positive side for $M$ large, since the integral divided by $e^M$ tends uniformly to zero there by dominated convergence. Strict dominance persists for a small change of frame.

We specify a few generic choices within this open set of frames. Require the projections of the atoms to $L$ to be distinct with no three collinear. For each chord between two atoms write $b$ for a unit vector parallel to it and $e$ for either unit vector in $L\cap b^\perp$. If $n\ge3$, impose the following conditions for each chord.

* No rational linear combination of the numbers $\lambda_a=a\cdot e$ equals $1$.
* For each nonzero density $h=f,g$, take its order $m$ of vanishing along the great sphere $\theta\cdot b=0$, allowing $m=0$. Thus near this sphere $h(\theta)=(\theta\cdot b)^m h_0(\theta)$ with $h_0$ analytic and not identically zero on it. Require $h_0(\pm e)\ne0$.

The projection conditions exclude proper algebraic sets since no three distinct sphere points are collinear. The order $m$ exists by analyticity and connectedness of the great sphere. For fixed $b$, with nonzero projection to $L$, the possible $e$ vary over open pieces of the unit sphere in $b^\perp$, by small rotations fixing $b$. Each forbidden rational relation cuts out a closed set of empty interior there, as do the density zeros. This proves simultaneous availability by Baire's theorem. In dimension two the order at $e$ is simply the order in the local coordinate $\theta\cdot b$ and is the same at $-e$ by reality. We need no arithmetic condition in that dimension.

In the complexified section take the curve components of $Z$ intersected with the plane and discard all straight lines. Denote the remainder, retaining crossings on surviving curves, by $X$. This is again a closed analytic curve union by local factorization. The plane is not contained in $Z$ by (2), and the curved section supplies real points of $X$. There are points $x_j$ of $X$ with bounded imaginary part and $|\Re x_j|\to\infty$. Otherwise the portion with real $r$ and $|\Im w|<M$ is compact by (2). Its projection to real $r$ is nonempty and open by the open mapping theorem on local branches, since no such branch has $r$ constant. This contradicts compactness.

We need more freedom in the imaginary part. For **each arbitrarily large fixed** $B$ we can find a sequence of points of $X$ with real parts escaping to infinity and imaginary parts between $B$ and $4B$ in norm. In fact center a complex ball of radius $3B$ at the real part of each $x_j$, using the plane coordinates $(z_1,z_2)$ relative to this center. Suppose $B>M$ and choose the original sequence in the strip (2). The minimum of
$$
                  \Re(z_1^2+z_2^2)=|\Re z|^2-|\Im z|^2
$$
on the closed ball intersected with $X$ is nonpositive. It must be attained on the sphere. At an interior minimum the holomorphic polynomial is constant on a curve branch by the minimum principle. Such a branch belongs to a complex conic or a line on which the identity extends, reaching the sphere. More explicitly the nonzero level is parametrized by $z_1+iz_2\in\mathbb C^*$ and the zero level consists of lines. On the relevant component the closed analytic set $X$ contains an open piece and hence the full component. At a minimizing point on the sphere $|\Im z|\ge3B/\sqrt2$. Its real part differs from the original center by at most $3B$. This proves the assertion.

## 2. A common graph at infinity

Take such sequences for $B\to\infty$. At each fixed $B$ the two integrals tend to zero along the sequence, with all derivatives, since the imaginary parts are bounded and the real parts escape. This follows by stationary phase on the sphere, uniformly for bounded imaginary translations. We choose the points sufficiently far out for each $B$.

Here are details of the dominant terms. Order the atoms by decreasing $-a\cdot\Im x$. The gap between the top two is bounded independently of $B$ at zeros of $F$ sufficiently far out. Otherwise one term dominates, since the largest exponent is nonnegative by opposite pairing and the integral is small. Pass to a subsequence of $B$ and, at each $B$, to an escaping subsequence with the same two top atoms. As $B$ grows the direction of $-\Im x$ approaches one of the two unit directions $e$ in $L$ perpendicular to their difference. Indeed the component along the projected chord stays bounded before normalization. Take the same choice of sign throughout. The top two atoms are exactly the maximizers of $a\cdot e$ by the absence of three collinear projections. The gap to every remaining atom is bounded below by a positive constant times $B$ for $B$ large. If there are no remaining atoms this last condition is vacuous.

Use the **full space coordinates**
$$
                 x=s e+t b+z,\qquad z\in\{e,b\}^\perp_{\mathbb C},
$$
where $b$ is parallel to the actual chord in $\mathbb R^n$. The two top atoms are $\lambda e+\eta\pm\beta b$ with $\beta>0$ and the same transverse vector $\eta\perp e,b$. At the selected points $|\Im t|+|\Im z|$ stays bounded independently of $B$. Indeed in $L$ the imaginary vector is parallel to $e$ up to a bounded error because the projected chord is nonzero. Also $-\Im s$ tends to infinity with $B$. Reverse $e$ if necessary so the intended real ray $s\mapsto s+l$, $l\ge0$, starts with $\Re s\ge0$, passing to a subsequence. After reversal the two terms would minimize $a\cdot e$ and $\Im s$ would be positive. All estimates below use the chosen sign of $\Im s$.

Divide $P$ by $\exp(i\lambda s+i\eta\cdot z)$. Its first two terms give
$$
                   p_+ e^{i\beta t}+p_- e^{-i\beta t}.             \tag{3}
$$
All remaining terms and their derivatives on bounded imaginary $t,z$ are exponentially small as $|\Im s|\to\infty$ on the chosen side, uniformly in real parts. At the selected zeros $t$ must consequently be near a root $t_0$ of (3), with error tending to zero as $B\to\infty$ and the real parts go far enough out. This uses the simplicity and periodic spacing of the roots, and the fixed nonzero lower bound on the modulus of the dividing exponential for bounded $\Im z$ on this side.

Fix one sufficiently large $B$ and one sufficiently distant point, and fix that root $t_0$. On a small fixed disk about $t_0$ there is a unique simple zero
$$
                           t=T(s,z)
$$
of $P$ throughout a half-plane in $s$ on the chosen side with $|\Im s|$ sufficiently large, and a ball in $z$ about the selected transverse point. This follows by Rouché's theorem from (3). It is a holomorphic graph, with $T\to t_0$ and all first derivatives tending to zero as $|\Im s|\to\infty$ on this side, by the same estimates on a slightly larger set. The thresholds and disk sizes are uniform in real translations of the selected point and of the root.

In a fixed narrow strip about the horizontal ray starting at the chosen $s$, and on a smaller ball in $z$, $F$ also has a unique simple root in that disk. Indeed all imaginary parts are bounded now that $B$ is fixed, while the real spatial norm stays uniformly large along this ray because $\Re s\ge0$ and the displacements in $t,z$ are bounded. This is why we chose the original point sufficiently far out **after** fixing $B$. At that point the graph of $F$ belongs locally to $Z$, since it is simple and contains a point of the common hypersurface union. Hence $G$ vanishes on the entire graph over the strip and ball by analytic continuation. This graph cannot be an affine hyperplane on an open set, by the definition of $Z$.

The graph of $P$ is also a zero graph of $Q$. To see this, take arbitrarily large positive real translations $l$ returning every phase $e^{i\lambda_a l}$ to within a quantity tending to zero of one. On translating the strip by $l$, the integrals tend to zero locally, the plane sums return, and the displaced graph of $F$ converges locally to $T$ by simplicity. Thus $Q(s,T(s,z),z)=0$ on the strip and then on the whole half-plane by analyticity. We justify the phase recurrence in the next section.

## 3. Expansion and recurrence

We record the details of the two tools needed to compare the graphs.

First, in the strip as $\Re s\to+\infty$, on bounded complex sets of $t,z$ the angular integrals have expansions to every finite order
$$
 H_h(s,t,z)=s^{-(n-1)/2}\sum_{j=0}^N s^{-j}
       \big(e^{is}A_{h,j}(t,z)+e^{-is}B_{h,j}(t,z)\big)
                   +O(|s|^{-(n-1)/2-N-1}).                         \tag{4}
$$
Choose the power using the right half-plane. The coefficients are polynomials and the estimate holds with any fixed number of $t,z$ derivatives. For a real field the minus coefficient is the conjugate polynomial of the plus coefficient (conjugate its coefficients). For nonzero $h$ of order $m$ at the poles as in Section 1 the first nonzero index is $j=\lceil m/2\rceil$. At this index the polynomials are independent of $z$ and are nonzero constants for even $m$, affine in $t$ with nonzero slope for odd $m$.

Indeed apply the expansion in [Section 2 of the angular integral proof](incompatible-entire-fields-on-a-curved-wall.md) with the phase axis fixed at $e$ and the factor $\exp(i\theta\cdot(tb+z))$ in the amplitude. In tangent coordinates $y$ at the positive pole write
$$
          \theta=(1-|y|^2/2)e+\sqrt{1-|y|^2/4}\,y .
$$
The coefficient at index $j$ is a nonzero constant times the $j$-fold Laplacian of the amplitude including the Jacobian at zero. The amplitude starts with $c(y\cdot b)^m$, $c\ne0$. For even $m$ this gives the first claim directly. For odd $m$, at degree $m+1$ the linear factor from the translation gives $ic(y\cdot b)^m(y\cdot(tb+z))$. The transverse terms containing $z$ give zero on applying the Laplacian repeatedly at zero, and the coefficient of $t$ is nonzero. All other contributions at this degree are independent of $t,z$. Reality supplies the other pole.

Second, take all the finitely many real frequencies $\lambda_a$ and $1$. There are $l\to+\infty$ returning all phases to one, including $e^{il}$. For $n\ge3$ one can also return the $\lambda_a$ phases to one while $e^{il}\to-1$. To check this, choose a rational basis of the span of the $\lambda_a$ and adjoin $1$ in the second case, using Section 1. In the first case take a rational basis of the whole span. Divide the basis elements by a common positive integer clearing all denominators. The resulting frequencies have dense simultaneous phases at arbitrarily large positive real times. Indeed each nonconstant Fourier monomial has mean zero on long time intervals by rational independence. Approximation by trigonometric polynomials gives the torus average for any continuous function, in particular one nonnegative and supported near the desired phases. In the second case set the basis phases other than the last to one and take the appropriate root of $-1$ for the last phase.

On any smaller strip and transverse ball, $T$ and the derivatives of $P,Q$ evaluated on it return under the same $\lambda_a$ recurrences. This follows directly by the simple root contour for (3). The derivative $P_t$ on this graph is bounded away from zero there. Thus if an expression in these quantities, their ratios with powers of $P_t$ in the denominator, and $e^{\pm is}$ tends to zero to the right, recurrence returning all phases makes it identically zero. We will use this observation repeatedly, translating a fixed point to the right.

## 4. Comparing the two displacements

First suppose $T$ is nonconstant. Write $y=(s,z)$ and in this section evaluate all fields and their partial derivatives on $t=T(y)$ unless indicated otherwise. Put
$$
       R=\frac{Q_t}{P_t},\qquad W=Q_{tt}-R P_{tt}.
$$
Let $\gamma=(n-1)/2+j_0$ be the first exponent in (4) occurring for either integral, and write $u,v$ for their respective coefficients including the two exponentials at this order. Before evaluation on the graph they have the form
$$
   u(s,t)=e^{is}U(t)+e^{-is}\overline U(t),\qquad
   v(s,t)=e^{is}V(t)+e^{-is}\overline V(t),                         \tag{5}
$$
where the bars conjugate polynomial coefficients and $U,V$ have degree at most one. At least one is nonzero. We will show that a nonzero member of (5) cannot vanish identically on the graph of nonconstant $T$. In fact if its coefficient polynomials are proportional, vanishing would force $T$ constant or the exponential coefficient identically zero. Otherwise the identity would give $T$ as a nonconstant fractional linear function of $e^{2is}$. We address this last possibility explicitly below.

Let the graph of $F$ have coordinate $t=T+\delta$. The leading displacement from $F=0$ by simplicity is
$$
                    \delta=-s^{-\gamma}u/P_t+o(|s|^{-\gamma}).
$$
All estimates here hold on smaller strips as $\Re s\to+\infty$. Subtract $R F$ from $G$ at the displaced point, keeping the value of $R$ from the original point. Taylor's formula gives
$$
  0=H_g-RH_f+\delta\,((H_g)_t-R(H_f)_t)
                              +\tfrac12 W\delta^2+o(|s|^{-2\gamma}).
                                                                    \tag{6}
$$
The order $\gamma$ and recurrence give the exact identity
$$
                              v=Ru.                                \tag{7}
$$
Likewise, each linear coefficient of $H_g-RH_f$ at powers strictly below $2\gamma$ vanishes, by induction after subtracting the earlier exact identities. At $2\gamma$ the coefficient equation reads
$$
                  L-\frac{u}{P_t}(v_t-Ru_t)
                               +\frac{W u^2}{2P_t^2}=0.             \tag{8}
$$
Here $L$ is the linear coefficient at $2\gamma$ if present, zero otherwise. In even dimension $\gamma$ is half-integral so $L=0$. In odd dimension $n\ge3$, apply the recurrence returning the $\lambda_a$ phases but reversing $e^{is}$. The term $L$ changes sign and the other two terms in (8) do not. Thus $L=0$ in every dimension. The identities hold on the whole half-plane by continuation.

We give a short reason why the possible fractional linear graph mentioned after (5) cannot occur. If $T$ is a nonconstant fractional linear function of $e^{2is}$, its convergence to a finite limit at the chosen imaginary end gives
$$
                         T-t_0=O(e^{-2|\Im s|})
$$
there. The zero identity for $P$ and the bounded derivative of its normalized form from (3) would then give
$$
        e^{-i\lambda s-i\eta\cdot z}P(s,t_0,z)=O(e^{-2|\Im s|}).
$$
But every exponent gap in this normalized sum is strictly less than two. Indeed the extreme $\lambda$ is strictly between $-1$ and $1$ since two distinct unit vectors have this projection, and all other projections lie in $[-1,1]$. Taking the least gap with nonzero coefficient at fixed $z$ rules out the estimate unless every group vanishes. This makes $T=t_0$ by uniqueness of the simple root. Consequently (7) implies $u$ is not identically zero on the graph.

We now use the Helmholtz equation. Gradients of $T,R$ below are derivatives on the graph with respect to $y$, and all dot products are bilinear. Differentiating the two trace identities twice, subtracting and using the equation gives
$$
              (1+\nabla T\cdot\nabla T)W=2P_t\nabla T\cdot\nabla R. \tag{9}
$$
For clarity, the trace of $P$ gives
$$
  0=(\nabla T\cdot\nabla T-1)P_{tt}
                +2\nabla T\cdot \nabla_y P_t+P_t\Delta T
$$
because $\Delta_y P=-P_{tt}$ at a zero. Subtract $R$ times this relation from the corresponding one for $Q$ and use
$\nabla_y Q_t-R\nabla_y P_t=P_t\nabla R-W\nabla T$, where $\nabla_y$ takes partial derivatives before restriction.

By (8) with $L=0$, $2P_t(v_t-Ru_t)=Wu$ wherever $u\ne0$. Multiply by $1+\nabla T\cdot\nabla T$ and use (9). Differentiating (7) gives
$$
          u\nabla R=\nabla_y v-R\nabla_y u+(v_t-Ru_t)\nabla T .
$$
The quadratic terms in $\nabla T$ cancel. Since $u,v$ depend only on $s,t$, we obtain
$$
        u v_t-v u_t=T_s(u v_s-v u_s).                             \tag{10}
$$
This extends across the zeros of $u$ by holomorphy.

In (10) the left side is independent of $t$ since both polynomials in (5) are affine. It has the form $c e^{2is}+c_0+\bar c e^{-2is}$ with $c_0$ real. The factor $u v_s-v u_s$ on the right is a polynomial in $t$ independent of $s$. Since $T$ stays bounded and $T_s\to0$ at the chosen imaginary end, the left side must tend to zero there. The growing term and then the constant must vanish, and conjugacy kills the remaining term. Thus both sides vanish identically. Also $T_s$ cannot vanish identically since $T$ tends to a limit independent of $z$ and is nonconstant. The polynomial $u v_s-v u_s$ therefore vanishes identically by the open mapping theorem. We have proved that both partial derivatives of $v/u$ vanish wherever it is defined in the two independent variables $s,t$. Hence $v=c' u$ for a constant $c'$.

Now (7) gives $Q_t=c'P_t$ on the graph, while $Q=c'P=0$ there. Near the imaginary end the graph is noncharacteristic since $\nabla T$ is small. The analytic Cauchy uniqueness theorem gives $Q=c'P$ everywhere. Equivalently one can solve the equation successively for the normal Taylor coefficients of $Q-c'P$ in the coordinate $t-T(y)$, since the coefficient of the second normal derivative is $1+\nabla T\cdot\nabla T\ne0$. The remaining field $G-c'F$ is an angular integral alone. If nonzero it contradicts [Theorem 1 of the angular integral comparison](incompatible-entire-fields-on-a-curved-wall.md) on the original curved patch. If zero it contradicts independence.

## 5. A flat limiting graph and a rough boundary

Suppose $T=t_0$ is constant. At least one of the integrals restricted to $t=t_0$ is nonzero as a function of $(s,z)$. Otherwise $F$ itself has that hyperplane as its unique nearby zero graph, contrary to the choice of $Z$.

On restriction, a nonzero integral has a first nonzero coefficient at some finite order in (4), with polynomial dependence on $z$. Here is why no term invisible to all orders is missed. For each fixed $z$ absorb the transverse phase into the analytic density and integrate first on the slices $\theta\cdot e=\tau$. The resulting weight is
$$
                        (1-\tau^2)^{(n-3)/2}a(\tau)
$$
with $a$ analytic through the closed interval. The angular average at each end removes odd powers of $\sqrt{1-\tau^2}$ even in dimension two. If the function of $s$ is nonzero then $a$ is nonzero, and its finite order at the positive endpoint gives a nonzero coefficient in (4). Indeed that order $j$ gives a nonzero radial term of degree $2j$ in the averaged tangent amplitude, with nonzero $j$-fold Laplacian. Choose a $z$ in the transverse ball with a nonzero restriction, by analyticity.

Take the first exponent occurring in either restriction, and denote the two leading coefficients at that exponent by $u_0(s,z),v_0(s,z)$ respectively. They are sums of $e^{\pm is}$ times polynomials in $z$. The same first displacement as in (6), with the restricted leading exponent, gives
$$
                         P_t v_0=Q_t u_0                           \tag{11}
$$
at $t=t_0$ by recurrence. Indeed the displacement is bounded by a constant times the size of the restriction of $H_f$, and the transverse derivatives of both integrals tend to zero, whether or not they have the extra orders of decay of the restrictions.

Group the atoms in $P$ according to their projection onto $b^\perp$. The zero identity on $t=t_0$ forces cancellation within each group by independence of exponentials. Each group must consist of two atoms with different $b$ components, since a line meets the unit sphere at most twice. Their contribution to $P_t$ is nonzero. At the same projection the corresponding contribution to $Q_t$ is a constant multiple of this one, allowing zero. All projections onto $e$ are strictly between $-1$ and $1$. Thus the shifted frequencies $\lambda_a+1$ and $\lambda_a-1$ in (11) have opposite signs. For each sign and each projected group the polynomial coefficient of its exponential must vanish individually. Indeed finite exponential sums with distinct real vector frequencies remain independent over polynomials, by restriction to generic lines and the one-variable constant coefficient differential operators annihilating all but one term.

In particular $u_0$ cannot be identically zero, and a single nonzero polynomial coefficient of $u_0$ forces the ratios between the contributions to $Q_t$ and $P_t$ to agree for every group. Since both undifferentiated contributions vanish, their two atomic coefficients have the same common ratio. Thus $Q=c'P$ again and the final argument of Section 4 applies. This proves the patch assertion.

For a bounded nonempty open set $C$, suppose two independent fields vanish on $\partial C$, choosing real $F,G$ as in Section 1. Away from a countable union of sets of dimension at most $n-2$, their common real zeros must lie in countably many hyperplanes where $F$ vanishes identically. Indeed the critical zeros of $F$ have the stated covering, and on each regular analytic graph either $G$ vanishes identically or its zeros there have such a covering by the implicit function theorem applied to suitable derivatives. The patch assertion handles the identically vanishing case.

On each of these hyperplanes $P$ tends to zero along real points at infinity since $H_f$ does. A finite exponential sum tending to zero on a Euclidean space is identically zero there by mean square averaging. Consequently $H_f$ also vanishes identically on each such hyperplane. As in [Section 5 of the comparison proof](incompatible-entire-fields-on-a-curved-wall.md), odd reflection of the nonzero decaying field $H_f$ implies all these hyperplanes pass through one point, the center of the smallest ball enclosing its compact maximum-modulus set. Radial projection about this point now covers only a set of empty interior on the sphere, by the countable lower dimensional coverings on compact coordinate pieces and Baire's theorem. But every ray through an open ball inside $C$ must exit $C$ at positive radius, a contradiction. This proves Theorem 1.

## 6. Which pairs can give rank three?

For a finitely supported complex measure $q$ on incident directions set
$$
   V(q)=c_k\sum_a q(\{a\})F_a,\qquad
   c_k=(k/(2\pi))^{(n-1)/2}e^{i\pi(n-1)/4}.
$$
Use $J$ also for conjugation and reversal of measures. The following facts are proved in [Section 1 of the measured-pattern argument](four-measured-patterns-and-entire-fields.md). That proof uses only linearity for the first fact and normality of the far-field operator for the second, and works with any finite support.

* If $JV(q)=V(q)$, the entire real field with atomic measure $q+Jq$ and density $V(q)$ vanishes on $\partial D$. Indeed the scattered combination plus its conjugate has the same outgoing and incoming leading coefficients as $H_{V(q)}$ and hence agrees with it in the exterior.
* If also $q+Jq=0$, then $V(q)=0$. In fact $H_{V(q)}$ has zero boundary trace so its density belongs to the kernel of the far-field operator. By normality it is orthogonal to the range, hence to every column by continuity and approximation of a point mass. It is itself a combination of those columns.

Suppose $R(a,b)=3$ for some pair. The columns $F_a,F_b$ are independent and their span intersects its image under $J$ in a complex line. That line has a nonzero fixed vector since $J$ is an antilinear involution. Thus some $q_*$ supported in $\{a,b\}$ has $JV(q_*)=V(q_*)\ne0$. The two facts above give a mixed field on the boundary. Theorem 1 therefore applies to **all** directions at once.

If a finite incident combination has zero far field, its pure plane sum vanishes on $\partial D$ by Rellich's lemma. Such a field cannot be proportional to the mixed field unless zero. Fourier uniqueness proves that $V$ is injective on all finitely supported measures. Moreover for any $q$ with $JV(q)=V(q)$ the corresponding entire field is a real multiple of the one from $q_*$. Comparing the densities and using injectivity gives
$$
                      \{q:JV(q)=V(q)\}=\mathbb R q_*              \tag{12}
$$
on this space. For any pair, rank three is equivalent to the existence of a nonzero member of (12) supported on the pair, by the same fixed-vector argument and the rank bound. The minimal support therefore either has two points, determining the pair, or one point, determining the distinguished direction. This proves Theorem 2.

More generally, for $m$ distinct incident directions at this same obstacle the dimension of the complex span of their columns and all their reflected conjugates is $2m-1$ if the set contains the support of $q_*$, and $2m$ otherwise. Indeed the intersection is $J$-invariant and its complex dimension is the real dimension of its fixed subspace.

For a fixed bounded open region $C$ occurring between matching obstacles, even at different experiments, **all** rank-three entire fields vanishing on $\partial C$ are proportional by Theorem 1. The earlier [finite list at $h-t=3$](incompatible-entire-fields-on-a-curved-wall.md) needed a separate normalization per choice of lines. Here one normalization suffices, even when the directions and the obstacles both vary.

**What worked.** The real zeros lead to a complex graph where two atoms dominate. Recurrence removes the angular integrals to give an exact limiting graph. Matching the second displacement on this graph forces the normal derivative identity (10). The two extreme frequencies in that identity cannot both survive.

**Limit.** Rank four is still possible. Rank three supplies a common entire field but does not show that only one obstacle can have the measured data. The theorem does not settle uniqueness for two waves chosen in advance.

[Checks](check_one_mixed_field.py) verify the second displacement identities, the angular coefficient calculation, and examples of the frequency comparisons.
