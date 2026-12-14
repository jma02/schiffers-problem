# Disk arrays against natural boundaries of analytic walls

Let $D$ be any finite nonempty array of disjoint closed disks of positive radii with positive gaps in the plane. Use the interiors as sound-soft obstacles. Fix $k>0$ and one incident plane wave. We prove a restriction on **any** real analytic arc of zeros of the total field in the fluid. The condition below involves no size bound, no bound on derivatives at the edge of continuation and no assumption that the parametrization stays one-to-one beyond the original wall.

## 1. A class of rivals distinguished at every frequency

Let $W$ be a Jordan domain with regular analytic boundary. Take a conformal map $F$ of the unit disk onto $W$, continued analytically to a neighborhood of the closed disk. Suppose $F$ is holomorphic on $|t|<R$ for some finite $R>1$ and $|t|=R$ is a **natural boundary**, meaning that $F$ does not extend holomorphically across any point of the circle.

**Theorem.** The total field for $D$ cannot vanish on any open arc of $\partial W$ lying in the fluid. Thus if $D=A\cup K$, with $\overline K\subset W$ and $\overline A$ outside $\overline W$, one prescribed wave distinguishes $A\cup K$ and $A\cup W$. More generally, the same exclusion holds whenever the comparison exposes such an arc to the unbounded common exterior, by Rellich uniqueness and the boundary condition.

Only one component of a rival needs to supply the exposed arc. In the nested case $A$ may include any of the disks and $K$ may have any number of components. The conclusion applies in particular to either wave of a pair chosen in advance.

Here is the more general local statement. Write $z=x_1+ix_2$, $w=x_1-ix_2$. Suppose a real zero arc has a holomorphic parametrization in these coordinates, continued as two nonconstant holomorphic functions
$$
                            z=Z(t),\quad w=Y(t)
$$
on a connected parameter domain. On the real arc $Y=\overline Z$. Suppose the domain includes a one-sided neighborhood of an open analytic edge interval, and $Y$ is regular holomorphic across that interval. Then $Z$ continues holomorphically across a dense open subset of the interval. The roles can also be exchanged. Here only the **parametrization** is given across the intervening region. Paths of its two coordinates can go through the physical disks.

For the theorem take
$$
           Z(t)=F(t),\qquad Y(t)=\overline{F(1/\bar t)},
                           \qquad 1/R<|t|<R .
$$
On the outer edge $Y$ is regular because the reflected point lies in the unit disk. The local assertion contradicts the natural boundary. It suffices even that an open analytic interval of an attempted continuation be a barrier in every neighborhood there, with the opposite coordinate regular. We prove the local assertion by supposing some open edge interval admits no continuation at any point.

## 2. Points that cannot be reached with one coordinate ordinary

We recall two continuation facts and specify the estimates needed here. The marked set $\Sigma$ in the $z$ sphere consists of infinity, all its finite images by reduced words of inversions in the disk circles, and their limits. Use $\overline\Sigma$ for the conjugate set in the $w$ sphere. Both are compact and zero dimensional. Finite word points are isolated. The limit points are approached by such points. In particular there is a finite isolated point, for example any disk center.

* By [the continuation and loop argument](../scratchpad/disk-array-schottky.md), the two scattered-field traces $H(z),G(w)$ at fixed opposite anchors $w_0,z_0$ continue along every path outside the respective marked sets. With $p_0=k^2/4$ and $J(u,v)=\sum_{j\ge0}(-p_0uv)^j/(j!)^2$, the total field is
$$
 \begin{aligned}
 U(z,w)={}&e^{ik(\bar d z+d w)/2}+H(z)+G(w)-H(z_0)J(z-z_0,w-w_0)\\
     &+\int_{z_0}^z J_u(z-s,w-w_0)H(s)\,ds
       +\int_{w_0}^w J_v(z-z_0,w-s)G(s)\,ds .
 \end{aligned}                                                     \tag{1}
$$
The paths specify the determinations, and $d$ is the incident direction in complex notation.
* At any finite isolated mark $a$ in the first coordinate there is a fractional linear map $X$ with $X(\infty)=a$ and $X'(T)=O(|T|^{-2})$. By [the growing-sector calculation (3)](two-directions-at-a-disk-center.md), on every fixed lift along any ray $T=e^{i\theta}l$ with $\Re(\alpha e^{i\theta})=\lambda>0$ we have
$$
           H(X(T))=c e^{\alpha T}(1+O(l^{-1})),\qquad c\ne0.      \tag{2}
$$
Here $\alpha$ is one of $ik\bar d/2,ikd/2$ according to the initial coordinate of the word. The single-trace expansion in that proof needs just one incident direction.

The zero identity continues along paths in the parameter domain avoiding both inverse marked sets. These paths reach every point off the two sets. For clarity, in any compact coordinate disk each inverse set is compact and totally disconnected. Indeed a connected subset maps to a point and the fiber is discrete. Their union is zero dimensional and does not separate an open chart. Equivalently one first detours past one closed set and then past the other while preserving a positive distance from the first on the compact path. See the [parameter-surface argument](../scratchpad/disk-array-entire-parametrized-rivals.md), Section 1. No invertibility of $Z$ along such a path is required.

Choose a small patch at the proposed edge on which the $Y$ image lies in a fixed ordinary disk disjoint from $\overline\Sigma$, also for the closure of the patch. This is possible after shrinking the interval since $Y$ is regular and the marked set totally disconnected. Continue from the original arc to one ordinary start in the patch. On paths staying in the patch the determination of $G$ is now fixed.

**Ray exclusion.** It is impossible to continue the zero identity in this patch while $z$ goes to $a$ along a terminal ray as in (2). Indeed the incident term and all fixed history terms in (1) are bounded. The terminal part of the $w$ integral is also bounded even when the $w$ path has infinite length in the limit. For each fixed current $z$ it is an integral of a regular function in the ordinary disk, so the path there may be replaced by a straight chord. The tail of the $z$ integral from a fixed large $l_0$ costs at most
$$
               C\int_{l_0}^l e^{\lambda s}s^{-2}\,ds
                                  =O(e^{\lambda l}/l^2).
$$
The derivative of $X$ gives the inverse square. This cannot cancel (2).

In particular $Z$ omits $\Sigma$ throughout the patch. If $Z(t_*)=a$ is an isolated mark, the ray has a local lift ending at $t_*$ by the ordinary power factorization of $Z-a$, even at a critical point. One can reach the start of the lift and then apply the ray exclusion. A value at a limit point would give isolated marks in the image by openness. The function $Z$ is holomorphic inside, so infinity is omitted too.

We will also need the following observation about the edge. A sequence $t_j$ from the patch approaching an interior edge point cannot have $Z(t_j)\to z_*$ ordinary **on a fixed local determination**. By this we mean that the continued $H$ paths reach the same local lift on a disk about $z_*$, with the same continued integral in (1). In particular this holds on the tail of a path whose $z$ projection converges to an ordinary point and eventually stays in a small ordinary disk, or for sequences reached by lifting initial portions of one fixed path in the $z$ plane with ordinary endpoint.

Indeed write the resulting nontrivial holomorphic equation as $U(z,Y(t))=0$ near the limiting pair. If necessary remove a common power of $t-t_*$ from this equation so that the function of $z$ at $t=t_*$ is not identically zero. This is possible because continuation preserves the nonzero two-variable germ and $Y$ is regular. The reduced equation has $z_*$ as a root. Choose a small circle around that root on whose boundary the equation is nonzero throughout a neighborhood of $t_*$. The graph of $Z$ lies inside this circle near $t_j$ for large $j$. It cannot exit on the connected inner half-neighborhood of $t_*$. Up to a first exit the fixed local identity propagates by holomorphy, contradicting nonvanishing on the circle at the exit. The circle can be shrunk to avoid marked points. Weierstrass preparation now confines $Z$ to the roots of a polynomial with holomorphic coefficients. Remove repeated factors over the field of meromorphic germs. Away from isolated poles and discriminant zeros the roots are simple branches. This continues $Z$ across a nearby edge point, contrary to the choice of the edge.

## 3. A short inverse path to an isolated mark

The single-disk case is already covered by [the angular-fiber proof](../scratchpad/soft-disk-angular-fibers.md), Experiments 2–3. In that case any physical zero arc has constant radius about the center. Its continuation around that radius and the high angular modes exclude a radius other than the disk radius, so there is no such arc in the fluid. Assume from now on that there are at least two disks.

Choose the patch to be a Jordan region with one open side on the proposed barrier, and with the other sides inside the parameter domain. Map it conformally from the unit disk, using the homeomorphic extension to the boundary. Denote the resulting parameter by $\zeta$ and keep the letters $Z,Y$ for the compositions. We use this change only to study approach paths. The local extension argument of Section 2 is in the original parameter and applies to all sequences reaching the open side. Denote the corresponding arc of $|\zeta|=1$ by $I$.

The holomorphic map $Z$ omits the two centers and infinity, so it is normal in the sense that its compositions with all disk automorphisms form a normal family, by Montel's theorem. We use [Bagemihl and Seidel, *Koebe Arcs and Fatou Points of Normal Functions*, Theorem 1](https://doi.org/10.5169/seals-515613). A nonconstant normal meromorphic function on the disk cannot converge uniformly to one fixed value on a sequence of Jordan arcs approaching a nondegenerate boundary arc and crossing its angular interval. In particular it cannot do so if the minimum modulus of the **parameters** on the arcs tends to one and each joins the two sides of the same sector within that sector.

Fix a finite isolated mark $a$. We claim that for any closed subarc $I_0$ strictly inside $I$ there is a positive lower bound for $|Z-a|$ near $I_0$.

Suppose to the contrary that $\zeta_j$ approach $I_0$ with $Z(\zeta_j)\to a$. Let $I_1$ be a slightly longer closed interval still strictly inside $I$. For $\epsilon_j=2|Z(\zeta_j)-a|$ let $O_j$ be the connected component of
$$
                   \{\,\zeta: |Z(\zeta)-a|<\epsilon_j\,\}
$$
containing $\zeta_j$. These sets leave every compact subset of the disk, since $Z$ omits $a$. For all large $j$ they lie in the angular sector of $I_1$. Otherwise, along a subsequence connect $\zeta_j$ inside $O_j$ by a simple path to the first exit from the sector. On one side or the other these paths cross a fixed smaller angular interval between $I_0$ and the end of $I_1$. Extract subarcs between the last hit of one side and the first hit of the other. They give the forbidden arcs of Bagemihl and Seidel since $|Z-a|<\epsilon_j\to0$. In particular for large $j$ the closure of $O_j$ meets the unit circle only in $I$. No uniform bound on the length of these paths was used.

Take one such $j$ with the small target disk about $a$ containing no other mark or limit point. In $O_j$ choose a start whose image is not a critical value of $Z$. This is possible by openness and countability of the critical values. In the punctured target disk take a path from that value with a terminal part $X(e^{i\theta}l)$, $l\to\infty$, as in (2). The path can avoid all critical values. Indeed the forbidden angles for the final ray are countable, and a polygonal joining path inside the punctured disk can be perturbed to miss the countable set. For the latter assertion one can choose intermediate vertices avoiding the countable collection of lines from previously fixed endpoints through excluded points.

Lift this path by the local inverse of $Z$ from the chosen start. Every partial lift stays in $O_j$. At any putative stop before the terminal point $a$ the image has a limit different from $a$, ordinary and not a critical value. If a subsequence stays in a compact subset of the parameter disk, local inversion at an accumulation point gives continuation. If a subsequence approaches the boundary, its limit is on $I$. The $z$ projection has followed initial portions of one path ending at an ordinary point, with a fixed local determination on its last part. This contradicts the edge observation in Section 2. Thus the whole path up to $a$ lifts. But the final ray is impossible by (2) and the bounded ordinary $w$ patch. This proves the claimed lower bound.

## 4. The remaining boundary values

Write $h=1/(Z-a)$. By the lower bound it is bounded on a small one-sided neighborhood of a shorter open subarc of $I$. Restrict to a smaller Jordan patch with an open side there and again parametrize by the disk. By Fatou's theorem the bounded holomorphic $h$ has finite radial limits almost everywhere. On the open side these limits must lie almost everywhere in
$$
           E=\{1/(b-a): b\in\Sigma,\ b\ne a\},
                        \qquad 1/(\infty-a)=0 .
$$
Indeed a limit outside $E$ gives a radial path on which $Z$ tends to an ordinary point, impossible by the edge observation in Section 2. The set $E$ is compact since $a$ is isolated. It is totally disconnected with connected planar complement. For this last property one may also use directly the disjoint shrinking disk covers of the original marked set, detouring between ordinary points around those disks and around isolated points, then applying the fractional linear transformation.

For any polynomial $P$, the Poisson bound for the bounded holomorphic function $P(h)$ gives at each interior point of this open side
$$
                 \limsup_{\zeta\to\zeta_*}|P(h(\zeta))|
                                          \le \max_E|P|.
$$
Indeed the harmonic measure of the rest of the circle tends to zero for arbitrary approaches. Every cluster value there is consequently in $E$. To see the separation explicitly, for $b\notin E$ approximate $1/(x-b)$ on $E$ by polynomials using Runge's theorem for a compact set with connected complement. If $Q$ is a sufficiently good approximation, $1-(x-b)Q(x)$ has modulus less than one on $E$ and equals one at $b$.

The cluster set at a boundary point is connected by nested connected neighborhoods and boundedness. Hence the cluster value is unique at each point of the open side. These limits give a continuous extension there, since along a convergent sequence of boundary points one may approximate the extended values from within the disk. Its image lies in the totally disconnected $E$ and is therefore constant. Boundary uniqueness on an open arc makes $h$ constant inside as well. This contradiction proves that every proposed open barrier interval contains a point of holomorphic continuation. Continuation is an open condition along the interval, proving the local assertion and the theorem.

## 5. Explicit outer walls

Take any real numbers $0\le b_j\le1$ with $\limsup_{j\to\infty} b_j^{1/2^j}=1$, and put
$$
            F(t)=t+\epsilon\sum_{j=1}^\infty b_j(t/2)^{2^j},
                      \qquad 0<|\epsilon|\le1/4 .
$$
On the closed unit disk $|F'-1|\le|\epsilon|\sum_{n\ge1}n/2^n\le1/2$. The same bound with a slightly larger constant below 1 holds on a slightly larger disk, so integration on straight segments gives injectivity and regularity there.

Here is a direct proof that the circle of radius two is a natural boundary. Let $\omega^{2^m}=1$. In $F(2s\omega)$ discard the polynomial of degrees below $2^m$ and the linear term, and divide by $\epsilon$. The remainder has the form $g(s)=\sum_n a_ns^n$ with nonnegative coefficients and radius exactly one. If it extended across 1, each $g^{(r)}(1)/r!$ would equal $\sum_{n\ge r}\binom nr a_n$ by monotone convergence along the real radius. For small $\delta>0$ the Taylor series at 1 would give
$$
        \infty>g(1+\delta)
          =\sum_{r\ge0}\delta^r\sum_{n\ge r}\binom nr a_n
          =\sum_{n\ge0}a_n(1+\delta)^n ,
$$
contradicting the radius. The points $2\omega$ are dense on the circle.

For $b_j=1$ the map itself is unbounded on approach to that circle. At the other extreme $b_j=2^{-j^2}$ gives continuous extensions of every derivative to the closed disk of radius two, by the summable majorant $2^{jr-j^2}$ for each fixed derivative order $r$. Both cases fall under the same theorem. [The accompanying checks](check_disk_natural_boundary.py) illustrate the two boundary behaviors and the injectivity estimate.

Arbitrary translations, rotations and positive dilations of this wall are allowed. Any finite array of disks differs in its one-wave pattern from a rival exposing such a wall arc in the array's fluid.

**What worked.** A ray to a center is incompatible with the field growth if the second coordinate stays ordinary. The normal-function theorem prevents the inverse lift from escaping through the sides of the parameter patch. A bounded reciprocal and polynomial separation exclude the remaining possibility of boundary values trapped in the marked set.

**Limit.** An ordinary branch point may still stop a single-valued parametrization at an individual point. The result excludes a full open edge of failure where the opposite coordinate continues regularly. It does not establish that every zero arc has a globally single-valued continuation or classify arbitrary smooth rivals.
