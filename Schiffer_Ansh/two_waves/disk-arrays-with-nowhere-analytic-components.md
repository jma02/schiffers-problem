# Any number of disks together with components without analytic arcs

**Theorem.** In $\mathbb R^2$ fix any wavenumber $k>0$ and any one incident traveling plane wave. Let the true sound-soft obstacle consist of finitely many disjoint closed disks and a **nonempty** union $K$ of other components, each having no real analytic open boundary arc. As usual assume disjoint closures, $C^2$ boundaries and connected exterior. Equality of the complex far fields in all observation directions forces equality with any admissible sound-soft competitor, with no restrictions on the competitor beyond those of the problem.

In particular either of two prescribed waves suffices. The case without disks is [known within this project](../scratchpad2/green-heights-and-arbitrary-planar-walls.md). The following argument allows any positive number of disks. It gives another proof for [one disk with such components](one-disk-and-rough-components.md), avoiding the operator on series coefficients used there.

The main difficulty with several disks is that reflection produces infinitely many images of infinity. A path can visit a large number of copies, circle a puncture many times, and return to its original copy on a different branch of the solution. We bound all these effects by measuring the path on a fixed surface made of just two copies of the exterior. We give details of the estimates because a bound depending on an unspecified continuation path would not suffice.

## 1. The reflected domain and a distance estimate

Write $E$ for the exterior, in the coordinate $z=x_1+i x_2$. Its conjugate copy has coordinate $w=x_1-i x_2$. Reflection in disk $i$ of center $c_i$ and radius $r_i$ is $I_i(z)=c_i+r_i^2/(\bar z-\bar c_i)$. Between the two coordinate planes the same formula uses $w$ instead of $\bar z$, and is holomorphic. Reverse the roles and conjugate the constants in the other direction.

Start with the closed circular edges of $E$ included, leaving out infinity and $K$. Adjoin the images of this region under all reduced words in the reflections, joining along the common circles. Write $X$ for this open planar domain and $X^*$ for its conjugate. We call the original and reflected regions tiles, with their joining circles called seams. A nonempty reduced word places the tile inside the disk of its first letter. The next possible disks lie strictly within this disk, disjoint from each other. Each reflection on a different original disk contracts distances by a factor at most some fixed $\rho<1$. Thus the nested disks at depth $n$ have diameters $O(\rho^{n-1})$, and the seams are locally finite in $X$. Each tile has one puncture, the image of infinity. This is the [disk array construction](../scratchpad/disk-array-schottky.md) with the images of $K$ also omitted.

Let $Y$ be the surface obtained by gluing the original and conjugate copies along corresponding disk circles, using the indicated holomorphic circle maps. Keep both infinities punctured and the two copies of $K$ omitted. Unfolding each tile to its original coordinate gives a holomorphic covering $X\to Y$, since neighboring unfoldings fit by the circle charts and each seam has two sides. In particular $X$ and $Y$ have a common universal cover. The conjugate version works for $X^*$. A path in $X$ crossing a seam continues on $Y$ into the opposite copy. In a tile let $\xi$ be its unfolded coordinate and write $R=\max(1,|\xi|)$. Values of $R$ chosen from adjacent tiles along a seam are bounded and immaterial to estimates at large $R$.

Filling the two punctures gives a compact bordered surface with the walls of $K$ and their conjugates as boundary (including those boundaries in the compactification). Use on $Y$ the sum $g$ of the Dirichlet Green functions with poles at the two punctures, of logarithmic coefficient one each. Use the same symbol for its pullbacks, with conjugation in the other coordinate. It satisfies

$$
 g>0,\qquad g=\log R+O(1),\qquad
 g=0\ \text{on the copies of }\partial K,\qquad
 \partial_\nu g=0\ \text{on every seam}.
 \tag{1}
$$

The last assertion follows by the symmetry exchanging the two halves. The bound is uniform over all tiles.

### Distance on a slightly larger surface

Enlarge $Y$ to $Y'$ by moving the walls of $K$ and their conjugates inward a little, leaving their topology unchanged. One may use smaller smooth solid cores. Inclusion induces an isomorphism on fundamental groups by the collars. Put the hyperbolic metric of curvature $-1$ on $Y'$ and use distance $d$ from a fixed base lift in its universal disk. The disk uniformization follows also by taking a bounded nonconstant holomorphic function on the corresponding enlarged planar cover, for instance the function $1/(z-b)$ for an interior point $b$ of a retained solid.

Here are the metric facts we need. In a local puncture coordinate $\zeta=1/\xi$, the metric on the end is comparable to

$$
                     \frac{|d\zeta|}{|\zeta|\log(1/|\zeta|)}.
 \tag{2}
$$

For the upper bound use Schwarz–Pick on an included punctured coordinate disk. For the lower bound take a smooth conformal metric on the filled bordered surface, modify it on the two ends to equal (2) near the punctures, and call the result $\lambda_0$. It has curvature $-1$ on these ends and bounded curvature on the remaining compact part. Multiply its length element by $e^f$, where $f$ is bounded smooth on the filled surface and has sufficiently large positive Laplacian in the original smooth metric. Such $f$ is obtained by the zero boundary Poisson problem with a large positive constant right side. The curvature becomes $e^{-2f}(K_0-\Delta_{\lambda_0} f)$, uniformly negative. After a constant rescaling it is at most $-1$. Pull back to the disk and compare with its Poincaré metric by the maximum principle on concentric subdisks with their complete metrics, followed by passage to the limit. This gives the lower bound. On the compact part of the closure of $Y$ in $Y'$ the hyperbolic metric is comparable to any fixed smooth metric.

**Distance lemma.** On every holomorphic parameter disk in the universal cover of $Y$, the function $1+d$ is bounded above by a positive harmonic function with $L^2$ boundary density.

To prove this, write $\lambda$ for the metric of $Y'$ and $D=\log(1/(1-|v|^2))$ on its disk cover with base lift at $v=0$. Then $d=D+O(1)$, $\Delta_\lambda D=1$ and $|\nabla_\lambda D|\le1$. On $Y$ there is a function $\phi\ge1$ such that

$$
 \Delta_\lambda\phi\le-c\phi,\qquad |\nabla_\lambda\phi|\le C\phi .
$$

Indeed add to $(1+g)^{1/2}$ a positive multiple of a nonnegative smooth solution of $-\Delta\psi=1$ on the filled enlarged surface with zero boundary values in a smooth background metric. On compact parts this gives the strict bound by positivity of the metric ratio and superharmonicity of the first term. Near a puncture use (2) and $g=\log(1/|\zeta|)$ plus a smooth harmonic function. In particular $|\nabla_\lambda g|$ is comparable to $1+g$ there, and $\Delta_\lambda(1+g)^{1/2}=-|\nabla_\lambda g|^2/(4(1+g)^{3/2})$.

For small $\eta>0$, $e^{\eta D}\phi$ is positive superharmonic on the lifted domain, by the product rule. Pulling back by the parameter disk gives uniformly bounded circle means of $e^{\eta D}$. Thus $1+D$ is subharmonic there with bounded square means. Weak limits of the boundary values on increasing circles give the required harmonic majorant by the submean inequality.

Two useful consequences follow.

* Almost every radius of such a disk ends inside the enlarged cover. Indeed the bounded holomorphic coordinate $v$ has radial limits almost everywhere and the exponential bound excludes $|v|=1$ on a set of positive measure. Thus a limiting point is free or belongs to an actual copy of a wall of $K$. The preimage of $Y$ in the enlarged universal disk is connected and simply connected by the fundamental group isomorphism. There is no loss of information about sheets in this argument.
* A path to an endpoint at distance $d$ may be chosen to have a compact-part prefix of unfolded length at most $\exp(C(1+d))$ and at most $C(1+d)$ seam crossings, followed, if necessary, by one radial ray in the last unfolded coordinate. The prefix stays in $|\xi|\le t_0$ for a fixed large $t_0$, up to any of the walls of $K$ from their free side.

For details of the second assertion, project a geodesic in the enlarged disk and move paths in the added collars back to the original side. This costs $O(1+d)$ in metric length, by a Lipschitz collar retraction followed by a small inward displacement into the free side with short endpoint corrections. It preserves the lifted endpoint. In disjoint compact collars of the seams a full passage costs a fixed positive length. Excursions that return to the same side can be pushed to that side. For example within each closed annular collar replace each traversal between its outer edges by a path of comparable length with the same lifted angular endpoints, crossing the middle at most once, and use the corresponding edge for returns. This can first be done on a piecewise transverse approximation. Partial initial and final traversals cost at most two extra crossings. Near a puncture, (2) shows that along this path $\log|\xi|\le C\exp(C d)$, since $\log\log|\xi|$ has bounded hyperbolic gradient. Radial projection of each end excursion onto $|\xi|=t_0$ costs at most $C\exp(C d)$ in length per unit of hyperbolic length, including all turns. Restore the final radial segment if necessary. This change preserves the homotopy relative to the endpoints, even for a final path winding around a puncture. This proves the assertion. Increasing the fixed $t_0$ only changes constants.

## 2. Continuing the field and estimating its traces

Use $U=(U_1,U_2)$ for the complexifications of the real and imaginary parts of the physical total field. Let $a=k/2$, $p=a^2$. In independent coordinates $U_{zw}=-pU$. Fix a physical base $(b,\bar b)$ in the exterior and write $F(z)=U(z,\bar b)$, $G(w)=U(b,w)$. With

$$
 J(u,v)=\sum_{j\ge0}\frac{(-p u v)^j}{(j!)^2},
$$

the characteristic formula, checked by differentiation and the two traces, is

$$
 \begin{aligned}
 U(z,w)={}&F(z)+G(w)-U(b,\bar b)J(z-b,w-\bar b)\\
 &+\int_b^z J_u(z-s,w-\bar b)F(s)\,ds
 +\int_{\bar b}^w J_v(z-b,w-s)G(s)\,ds .
 \end{aligned}
 \tag{3}
$$

We have $|J|\le e^{2a\sqrt{|uv|}}$ and the same bound times $p|v|,p|u|$ for $|J_u|,|J_v|$, respectively.

On the original tile use the exterior Green formula with the circular contours displaced slightly into the disks, possible by analytic Dirichlet regularity. On $K$ use the single layer with the total conormal. The regular terms and the coefficients of the two logarithms in the [Hankel kernel](https://dlmf.nist.gov/10.8) are entire in the product of coordinate differences, of growth at most $C e^{C\sqrt t}$ with one coordinate fixed and the other of modulus $t$. Thus on a bounded prefix of length $l$ the original traces are bounded by $C(1+l)$, including limits from the free side. Indeed the winding of the logarithm about an interior material point is bounded by $C(1+l)$, and replacing this point by a boundary source changes its continuous argument by a bounded amount. Join them by uniformly bounded paths in a fixed inner core followed by a short straight normal segment, on which the change of argument is at most $\pi$. The real logarithmic singularity is uniformly integrable. On an outgoing ray $t\ge t_0$ the scattered traces have bound $C(1+l)e^{C\sqrt t}$. First derivatives on fixed continuations extend continuously to the edges, by the Cauchy integral with Hölder density as in [the physical edge argument](../scratchpad2/finite-wall-free-characteristic.md).

Take a path to $z$ crossing $N$ seams, with prefix as in Section 1. At the first seam use the conjugate physical path up to the crossing for the opposite coordinate. For its remaining path apply the holomorphic circle map to the remaining first path. The new path has one fewer crossing. The two coordinates satisfy the continued zero identity on that circle, initially by the Dirichlet condition. Thus in (3) the left side is zero and knowledge of the opposite trace determines the first trace along the rest of the path by a Volterra equation of the second kind. On any compact segment the ordered iterates have the factorial bound, giving local holomorphic germs by solving on a short final disk after the known history. Repeating this construction gives continuation in $X$ and $X^*$, hence on their universal covers, with (3) defining the full pair. The construction works in a neighborhood of each path by the same circle charts, including segments on a seam. Arbitrary paths are covered by finitely many such charts on compact intervals and may be replaced locally by piecewise transverse paths. This is also the continuation procedure in [the disk array proof](../scratchpad/disk-array-schottky.md).

At each reduction the two unfolded paths have the same lengths, allowing conjugation on the initial part. Earlier seam contacts that turn back on the same side need no further continuation. On the prefixes, the actual coordinates at all levels stay bounded and all their lengths are at most $C l$, with $l=\exp(C(1+d))$. Indeed a reduced word of positive length first carries a point from the original tile into a disk, and the subsequent derivatives are bounded by the contraction estimate. For the empty word the prefix is bounded by $t_0$. In a single Volterra step bounded kernels and Gronwall cost at most $C(1+l)e^{Cl}$ times one plus the preceding trace bound. Since $N\le C(1+d)$, every prefix trace is therefore bounded by

$$
                    \exp\{\exp(C(1+d))\}.
 \tag{4}
$$

This includes the comparison paths with many turns. Fixed paths approaching a finite wall in any tile admit continuous first derivatives by the same equations, differentiating the kernels and including the endpoint terms. The mixed derivative in (3) extends by the equation.

### The final ray and cancellation of returns

We detail the ray estimate. It is important to preserve the entire incident exponential when the final tile is the original one. Fix one of the combinations $U_1\pm iU_2$ and use the same sign throughout. Write $x_j(t)$ for the successive endpoint coordinates in the path reduction, $0\le j\le N$, with $x_0$ the requested one and $x_N(t)=e^{i\theta}t$ in an original tile. Let $b_j$ be the base coordinate of that parity, $b$ or $\bar b$, and $f_j(t)$ its trace with the opposite variable at its base. Thus $b_{j+2}=b_j$. Use $t_0\le t\le R$.

Each $x_j$ is the reduced composition of the remaining circle maps on $x_N$. In particular either $x_j=x_N$ (a large coordinate) or

$$
             |x_j|\le C,\quad |x_j'|\le C/t^2,\quad
             |x_j(t)-x_j(\infty)|\le C/t
 \tag{5}
$$

(a bounded coordinate), uniformly over the words. For (5) the innermost inversion has derivative $O(t^{-2})$ and all the others contract on the intervening disks. Consecutive coordinates cannot both be large.

Define for neighboring indices

$$
 (L_{jh} f)(t)=f(t)+\int_{t_0}^t
 J_u(x_j(t)-x_j(s),x_h(t)-b_h)x_j'(s) f(s)\,ds .
$$

The symmetry of $J$ allows the same notation in both orders. The circle identity (3) gives

$$
 L_{j,j+1} f_j+L_{j+1,j} f_{j+1}=H_j,\qquad
 |H_j(t)|\le\exp\{\exp(C(1+d))+C\sqrt t\}.
 \tag{6}
$$

Indeed the histories before the ray obey (4) and at most one endpoint is large. All constants below are uniform over the words. Fix $c=a/2$ and $\rho_0=c/4$.

We use the norms

$$
             \|f\|_{\lambda,m}=\sup_{t_0\le t\le R}
                  t^m e^{-\lambda t}|f(t)|,\qquad
             \rho_0\le\lambda\le a,\quad m=0,1 .
 \tag{7}
$$

Each $L_{jh}$ and its inverse have bounded norms here for $t_0$ sufficiently large, independent of $R$. More precisely the following estimates hold.

* If $x_j$ is bounded, $L_{jh}$ differs from the identity by an operator of norm $O(1/t_0)$ in (7), also bounded from $m=0$ to $m=1$ at the same $\lambda$. The kernel is bounded by $C t s^{-2}\exp(C\sqrt{(t-s)/s})$ by (5). Integrating with $e^{-\lambda(t-s)}(t/s)^m$ costs $O(1/t)$ by splitting at $t/2$.
* If $x_j$ is large, put $h_0=x_h(\infty)-b_h$. Replace the second argument of $J_u$ by $h_0$. The resulting operator $S_{h_0}$ is the identity plus convolution from $t_0$ with $e^{i\theta}J_u(e^{i\theta}v,h_0)$ for $v\ge0$. The error kernel is bounded by $C t^{-1}(1+v)^C e^{C\sqrt v}$, $v=t-s$, by (5) and the series or a Cauchy estimate. Thus the error has the same two mapping bounds as above. The convolution operator is $\exp(-p h_0 e^{i\theta}\mathcal I)$ with $\mathcal I f(t)=\int_{t_0}^t f(s)\,ds$, by its power series. Its inverse is $S_{-h_0}$, and both have uniformly bounded norms in (7), since the weighted kernels are integrable.

The inverse assertion follows by perturbation. The threshold for $t_0$ here depends only on the fixed geometry, base and $k$. The bound for the compact histories can then use this $t_0$.

At the last stage,

$$
 f_N(t)=A_* e^{\mu t}+r_N(t),\qquad
 \|r_N\|_{\rho_0,0}\le\exp\{\exp(C(1+d))\}.
 \tag{8}
$$

Here $A_* e^{\mu t}$ is the incident wave at the trace point with one coordinate at its base. For direction $\delta$ of unit modulus the two exponents in $z,w$ are $\alpha=\pm ia\bar\delta$, $\beta=\pm ia\delta$ with the same sign. Thus $\mu$ is $\alpha e^{i\theta}$ or $\beta e^{i\theta}$, $|\mu|=a$, and $|A_*|$ is bounded above and below by positive constants. The remainder bound follows from the original scattered trace. For arbitrary sign (6)–(8) give

$$
                       |f_0(t)|\le\exp\{\exp(C(1+d))+a t\}.
 \tag{9}
$$

Consider now the homogeneous transfers $-L_{j,j+1}^{-1} L_{j+1,j}$ acting on the incident term alone. The difference from the full answer, including all the $H_j$ and the remainder in (8), has norm at most $\exp\{\exp(C(1+d))\}$ in $\|\cdot\|_{\rho_0,0}$. This follows by summing $N+1$ terms each with at most $N$ bounded operator factors. If two consecutive circle maps are inverse, the coordinates two steps apart and their bases agree identically. The two homogeneous transfers are then exact inverses. Delete such pairs successively. This is an identity of operators on the same ray interval, even though the compact histories of the two visits may differ. In particular if $x_0$ is large the homogeneous term is **exactly** $A_* e^{\mu t}$, with precisely its original base and incident phase.

If $x_0$ is bounded, the reduced list, read from $N$ towards 0, starts with one large-to-bounded transfer. Every subsequent transfer is between bounded coordinates. For $\lambda=\Re\mu\ge c$ the first transfer has leading coefficient $-A_* e^{-p h_0 e^{i\theta}/\mu}$, where $h_0$ is taken on its bounded side. Indeed on $e^{\mu t}$ the convolution $S_{h_0}$ has multiplier

$$
 1+\int_0^\infty e^{i\theta}J_u(e^{i\theta}v,h_0)e^{-\mu v}\,dv
                  =e^{-p h_0 e^{i\theta}/\mu}
$$

by termwise integration. The missing tail from $t-t_0$ to infinity after multiplication by $e^{\mu t}$ is bounded in $\|\cdot\|_{\lambda,1}$, since $\lambda\ge c$ and $t_0$ is fixed. All operator errors in this step are also bounded in that norm by the $m=0$ to $m=1$ bounds, including for the inverse of an identity plus such an error, by $L^{-1}-1=-L^{-1}(L-1)$. Each later step reverses the sign of the leading coefficient and adds an error bounded in the same norm by a constant times one plus the preceding error. In conclusion for a bounded $x_0$ and $\lambda\ge c$,

$$
 f_0(t)=A_0 e^{\mu t}+O\left(
     e^{C(1+d)}e^{\lambda t}/t+
     \exp\{\exp(C(1+d))+\rho_0 t\}\right),
 \qquad C^{-1}\le |A_0|\le C .
 \tag{10}
$$

The uniform lower bound uses just one nontrivial multiplier, with $h_0$ bounded. In particular exponentially many turns near one puncture do not give exponentially many factors in the leading coefficient.

## 3. Comparing the two coordinates on a joint zero curve

Let a holomorphic disk take values in the product of the two universal covers, with $U_1=U_2=0$. Put $H=g(z)$ and $L=g(\bar w)$ using (1) and write $R,S$ for the two unfolded sizes. Write $d_z,d_w$ for the distances from the respective base lifts in Section 1. By the distance lemma we may choose a positive harmonic $P$ with $L^2$ boundary density majorizing $C_*(1+d_z+d_w)$, with any fixed large $C_*$. On

$$
                           H-L-P-A>0
 \tag{11}
$$

we may make $S/R$ and $\exp(C(1+d_z+d_w))/R$ as small as required for any of the finitely many constants $C$ below, by first choosing $C_*$ and then $A$ sufficiently large. In particular $z$ lies at the end of a single tile on each connected component of (11). Take its unfolded coordinate to be $\xi=R e^{i\theta}$, the original variable at the last step of Section 2. The possible choice of a seam for an intermediate crossing does not change this coordinate.

We show $|\Re\mu|<c$ there, with $\mu$ from (8). If this fails choose the sign with $\lambda=\Re\mu\ge c$. Apply (3) along the two chosen paths, using (4), (9) and (10). All terms from the $w$ trace and its integral, both compact histories, the base term, and the terms with the $\rho_0$ error in the $z$ trace and its integral cost together at most

$$
             \exp\{\exp(C(1+d_z+d_w))+C\sqrt{R S}+C S+\rho_0 R\}.
 \tag{12}
$$

Indeed the actual coordinate differences in each variable are at most $C R,C S$, and the two lengths are bounded by $C(R+S)+\exp(C(1+d_z+d_w))$. Polynomial factors can be included by increasing $C$.

If $x_0$ is large, subtract the full incident solution in (3). The exact cancellation in Section 2 leaves only the $\rho_0$ error in its horizontal ray trace. The other incident traces subtracted on the bounded prefixes and the opposite ray satisfy (12) as well. The full incident modulus at the endpoint is at least $e^{\lambda R-C S}$, which exceeds (12) on (11).

If $x_0$ is bounded, (10) gives a leading term of modulus at least $C^{-1}e^{\lambda R}$. The first error in (10) at $R$ is negligible by (11). The ray integral of both this leading term and the first error, divided by $e^{\lambda R}$, is bounded by

$$
 C\int_{t_0}^R \left(1+\frac{e^{C(1+d_z)}}s\right)
       \frac{S}{s^2}
       \exp\{C\sqrt{S(1/s-1/R)}-\lambda(R-s)\}\,ds.
 \tag{13}
$$

This follows from (5) and the kernel derivative in (3). On $s\le R/2$ the exponent is at most $C\sqrt R-cR/2$ and the prefactors cost at most a polynomial in $R$ by (11). On the other half the first parenthesis stays bounded, and the exponent is at most $C\sqrt{S(R-s)}/R-c(R-s)$. This part costs $O(S/R^2)$. Thus (12) and (13) cannot cancel the leading term. This proves the angular restriction. Exchanging coordinates proves its counterpart.

For fixed first coordinate up to a finite edge on any fixed sheet, $U_1$ is nontrivial in the other variable, and conversely. Indeed take the other variable to the original infinity along a fixed continuation followed by a ray where one sign grows with $\Re\mu\ge c$. In that coordinate the homogeneous transfer cancels exactly down to the original incident term. The fixed opposite history is bounded, and (12) with the roles exchanged bounds the scattered part by a strictly smaller exponential. Here the prefix, crossings and all bounds before the ray may be held fixed. The other sign has decaying incident modulus and the same scattered bound. This argument applies to the cosine combination $U_1$ also at the fixed edge by the continuity in Section 2.

## 4. Reaching a reflected copy of a nonanalytic wall

We prove that no path of joint zeros can have one limiting coordinate on any copy of $\partial K$ and the other free, on fixed local charts of the enlarged covers. We give the changes to the [single-circle endpoint argument, Section 4](one-disk-and-rough-components.md). In particular we must allow arbitrarily many intervening circle maps and arbitrary choices of lifts.

Denote the original wall coordinate by $q$, allowing an interchange of the characteristic planes. Along a fixed path to the reflected wall apply the reductions of Section 2, now **numbered from the original side**. The successive coordinates have the form

$$
 x_0(q)=q,\quad x_1(q),\ldots,x_n(q)=m(q)
$$

with each step a circle map. They are holomorphic with nonzero derivatives through a small interval of the $q$ wall and all values are finite there. Use $b_j$ for the base of the corresponding parity, so $b_{j+2}=b_j$, and set $y_j=x_j-b_j$. The trace $F_j(q)$ is the value at $x_j(q)$ with the other coordinate at its base, on the determination in that reduction. Each consecutive pair obeys the exact circle identity (3). Use $V(q,v)$ for the native physical field pair near the original wall, and $W(q,w)$ for the remote pair with first argument $m(q)$ on the requested lift. Then

$$
             V_{qv}=-pV,\qquad W_{qw}=-p m'(q)W .
$$

At the initial end $F_0=V(q,b_1)+E(q)$ with $E$ holomorphic across the wall by the ordinary original-tile layer periods. At the final end $F_n=W(q,b_{n+1})$. The path in the second variable of $W$ starts at that base and can take any required history to the free lift. Formula (3) ensures its value at the base is precisely the continued first trace. This choice avoids any assertion about global single-valuedness at a reflected wall.

Here are the local data used below. The graph construction in [Section 4 of the one-disk proof](one-disk-and-rough-components.md) applies verbatim by the nontrivial slices of Section 3 and the first derivative bounds of Section 2. More explicitly, on a small free circle isolating a zero of the first entry of $W$, use contour power sums for its roots. The product of the second entry over the roots vanishes identically by the incoming path. On a smaller edge interval the maximal distinct-root count is attained by the power-sum determinant and one-sided uniqueness. Isolating the roots gives one common graph $w=T(q)$, holomorphic from the free side and $C^1$ up to that interval. It is nonconstant by the slice test. Its derivative vector $W_w(q,T)$ is nonzero on a shorter interval by noncharacteristic Cauchy uniqueness. The physical derivative $V_v(q,\bar q)$ is likewise nonzero on a shorter interval, has real projective ratio and that ratio is nonconstant on every open interval. Otherwise a nontrivial real combination of the physical fields has zero Cauchy data, contradicting its incident asymptotics.

As in the one-disk proof, let $h(\tau)$ map an upper half-disk to the conjugate physical free side and $q(\tau)=\overline{h(\bar\tau)}$ on the lower half, with nonzero derivatives and $C^1$ boundary values. Write $T=T(q(\tau))$. Use dots for derivatives along the diameter and primes for derivatives in $q$ of the circle maps. With $A_1=V_v(h)$, $A_2=W_w(T)$ and first arguments suppressed, we have

$$
 \dot V(v)=-A_1\dot h-p\dot q\int_h^v V,\qquad
 \dot W(w)=-A_2\dot T-pm'\dot q\int_T^w W .
 \tag{14}
$$

Cut each identity between $F_j,F_{j+1}$ at an interior point $q_*$ close to the wall. It has the form

$$
 F_j+F_{j+1}+D_j(q)+M_j(q,q)=0,\qquad 0\le j<n,
 \tag{15}
$$

where $D_j$ is holomorphic across the wall and

$$
 \begin{aligned}
 M_j(x,q)=\int_{q_*}^q\big[&
 J_u(x_j(x)-x_j(s),y_{j+1}(x))x_j'(s)F_j(s)\\
 &+J_u(x_{j+1}(x)-x_{j+1}(s),y_j(x))x_{j+1}'(s)F_{j+1}(s)\big]\,ds .
 \end{aligned}
$$

The fixed histories give $D_j$. The functions $M_j(\cdot,q)$ on a slightly larger disk are extra unknowns, whose evolution is the endpoint integrand times $\dot q$. Successively (15) expresses every intermediate trace by $F_0$ and these unknowns. Put

$$
 B_j=D_j'(q)+\partial_x M_j(q,q)
      -p(y_{j+1}x_j'F_j+y_j x_{j+1}' F_{j+1}).
$$

Then $\dot F_{j+1}=-\dot F_j-B_j\dot q$. With $\sigma=(-1)^n$, substitution of (14) yields

$$
 \begin{aligned}
 A_2\dot T&=\sigma A_1\dot h+D\dot q,\\
 D&=\sigma p\int_h^{b_1} V-\sigma E'
       +\sum_{j=0}^{n-1}(-1)^{n-1-j} B_j
       -p m'\int_T^{b_{n+1}} W .
 \end{aligned}
 \tag{16}
$$

If $A_2,D$ are independent, solve for $\dot T,\dot q$. If they are dependent throughout, the ratios of $A_2$ and $A_1$ agree. Take the common ratio $e$ of first to second entry, relabeling as necessary. It extends across by reflection since it is real on the edge and holomorphic from below. Where $\dot e\ne0$ the mixed equation at the second zero gives

$$
 \dot T=\frac{\dot e\,(A_2)_2}{W_{1,ww}(T)-eW_{2,ww}(T)}.
$$

The entries of $W$ here are indexed by 1 and 2. If $D$ is nonzero somewhere this also solves for $\dot q$ on a subinterval.

Finally let $D=0$ throughout. We record the coefficient of $A_1\dot h$ in its derivative, keeping the remaining terms as $\dot q$ times an analytic expression. We have $\dot F_j=(-1)^{j+1}A_1\dot h$ modulo those terms. Consequently $\dot B_j$ has coefficient $p(-1)^j(y_{j+1}x_j'-y_j x_{j+1}')$. The two integral derivatives in (16) use $A_2\dot T=\sigma A_1\dot h$. Thus

$$
 0=\sigma p\left[
 h-b_1+m'(b_{n+1}-T)
   -\sum_{j=0}^{n-1}(y_{j+1}x_j'-y_j x_{j+1}')
 \right]A_1\dot h+\dot q\,D_* .
 \tag{17}
$$

If the bracket vanishes on the interval, it expresses $h$ as a holomorphic function from the lower side, since every other term uses only $q,T$ and fixed holomorphic functions. Gluing proves analyticity of the wall. Otherwise a nonzero component in (17) determines $\dot q$. For $n=0$ the bracket is $h-T$, and for $n=1$ it is $h-m+m'(q-T)$, in agreement with the previous single-circle calculation after multiplying by $\sigma$.

For clarity, in the remaining cases the resulting analytic ODE is for $q,T,V,W$ and finitely many $M_j$. Use the supremum norms of the functions and first derivatives on fixed bounded second-coordinate continuation patches for $V,W$, including the physical arc on the first patch and the free evaluation strictly inside the second. Use uniform norms on slightly larger closed disks for $M_j$. The endpoint rules for those unknowns, including their $x$ derivatives by interior evaluation, introduce no derivatives of unknown functions in the evolution parameter. Primitives on the fixed patches are bounded and interior evaluations are analytic by Cauchy estimates. The only edge evaluations in (14) use the given upper-side $h,\dot h$. The right sides are uniformly locally Lipschitz after restricting to a patch where the solved denominators are nonzero, continuous up to the diameter and holomorphic inside the upper half-disk. Picard iteration from a real point as in the cited proof continues $q$ to the upper half-disk with the original trace. Gluing gives an analytic arc of the physical wall, a contradiction in all cases.

## 5. From zero arcs to equality of the obstacles

Consider a regular real analytic zero arc reached on a physical path in $X$, allowing continuation through seams. Continue both quadratures. Complexify the arc on the product of the covers, take the irreducible component of the joint zero curve through an ordinary point, and normalize. Its universal cover is a disk by the bounded nonconstant projection $1/(z-b_*)$ for any interior $b_*$ of $K$, using the slice result in Section 3 to exclude constant projections. Use the functions $H,L,P$ of Section 3 on this parameter disk.

By the distance lemma almost every radius has limits on both enlarged covers. They cannot both be free. Otherwise the lifts converge in the product of the original covers, and the tail converges in the normalization by local properness, finite fibers and connectedness of the tail cluster set. A covering chart then forces convergence inside the parameter disk. By Section 4 just one free limit is also impossible. Thus $H,L$ have radial values zero almost everywhere by (1).

On each component of (11) take a branch of $\log\xi$ with $|\Im\log\xi-\theta_*|\le\pi$ for some constant $\theta_*$. This is possible since $|\Re\mu|<a/2$ restricts the argument to disjoint short intervals and the tile is fixed there. Put $f=H-L-P-A$. For $\epsilon>0$ use the function

$$
 \left[f-\epsilon\{\Re((\log\xi-i\theta_*)^2)+\pi^2\}\right]_+
$$

on that component and zero outside. It is subharmonic by pasting and bounded since the penalty is at least $\epsilon(\log R)^2$ and $f\le\log R+C$. The radial upper limit is zero almost everywhere. The submean inequality makes it identically zero. Letting $\epsilon$ decrease to zero and using the reversed argument gives $|H-L|\le P+A$. Thus $H-L$ is harmonic with bounded square means and zero radial values almost everywhere, so $H=L$.

Locally write $g=\Re\Phi$ with $\Phi$ holomorphic. On the complex curve $\Phi(z)$ and $\overline{\Phi(\bar w)}$ differ by a constant because their real parts agree. On the physical arc $w=\bar z$, so $\Im\Phi(z)$ is constant. The Cauchy–Riemann equations give

$$
                         \partial_\nu g=0
 \tag{18}
$$

on the arc. This also applies to smooth arcs of physical zeros. The regular nodal lines of any nontrivial real quadrature are analytic, and isolated critical zeros are covered by continuity, by the leading homogeneous harmonic polynomial.

Let $D$ be the true solid, $D'$ the competitor, $E'$ its exterior and $G_0$ the unbounded common exterior. Agreement of the far fields gives agreement of the total fields on $G_0$ by Rellich's lemma and unique continuation. If $D'$ has a point outside $D$, then $E\setminus\overline{G_0}$ is a nonempty bounded open set. Its boundary lies on the true walls and on $\partial G_0\cap E$. On the latter the true field is zero, since the local exterior side of $D'$ is connected and touches $G_0$. Equations (1) and (18) make the flux of $g\nabla g$ zero on the whole boundary. Integrating gives $\int_{E\setminus\overline{G_0}}|\nabla g|^2=0$, impossible for the nonconstant harmonic function $g$. As in [Section 6 of the one-disk proof](one-disk-and-rough-components.md), finite length of the containing curves gives finite perimeter, the reduced boundary normals agree up to sign with containing curve normals almost everywhere, and Gauss–Green applies by smoothing local $W^{2,r}$ extensions for $r>2$.

Thus $D'\subseteq D$ and $G_0=E$. A point of $\partial K$ missing from $D'$ would expose an open patch to the analytic field of $D'$, giving an analytic nodal arc. Hence $\partial K\subseteq D'$ and $K\subseteq D'$ by connectedness of $E'$. If $D'$ touches an original disk circle it contains that disk. In fact the true field extends through the circle and agrees on the local exterior side of the touching competitor wall. This wall is a zero arc tangent to the circle from inside. There is only one nodal branch with that tangent, even at a critical zero, by the distinct tangent lines of the leading harmonic polynomial. Hence contact is open and closed on the circle, and connectedness of $E'$ again gives inclusion of the disk.

Suppose a circle is missed. Inside it take **just the first reflected tile**, with the puncture and all its seams removed. Let $O$ be the component of that open tile minus $D'$ adjoining the original circle. There is an annulus in $O$. Continuation of the true field along physical paths into $O$ agrees with the field of $D'$ by analytic uniqueness.

The tile puncture cannot be in $\overline O$. Otherwise a small cone of straight rays to it lies in $O$, since $D'$ is either absent locally or has a $C^2$ boundary there and the tile has no other excluded points nearby. On a ray the unfolded coordinate is a constant plus a nonzero constant times reciprocal distance. Equivalently choose the image of a straight radial ray $\xi=e^{i\theta}t$ at large $t$ within that cone, with $\Re\mu>0$ for one incident sign. We can use any fixed positive lower bound smaller than this value in Section 2 instead of $a/2$, decreasing $\rho_0$ and increasing $t_0$ if needed. Use a fixed prefix from the exterior into $O$ followed by this ray image and its physical conjugate. With the prefix fixed, (10) forces exponential growth of the horizontal trace.

On the other hand the field of $D'$ and its first derivatives remain bounded up to the puncture. Thus both complex partials of the continuation on the physical path are bounded. Differentiating (3), where all the coordinates on the two paths remain bounded, bounds the two first trace derivatives by a constant times one plus the sum of the two trace moduli and their integrals in arc length. All kernel derivatives are bounded and the endpoint terms are multiples of current traces. The terminal paths have the same finite length, so integration and Gronwall give bounded traces. This contradicts (10).

We may now integrate on $O$. The original circle and **all** its adjacent reflected circles have zero normal derivative for $g$ by (1). The copies of $\partial K$ have zero value. On any remaining boundary arc the continued true field vanishes on the wall of $D'$ by local agreement from $O$, and (18) holds. The finite-perimeter argument again gives $\int_O|\nabla g|^2=0$, impossible. This rules out a missed circle and proves the theorem.

## Checks and limits of the method

The [finite algebra tests](check_many_disks_and_rough.py) check the convolution inverse, cancellation of retraced reflections and the coefficient in (17). The proof uses the analytic estimates above independently of these tests.

The useful change from the one-circle argument is to measure continuation on the enlarged surface with two punctures. A raw count of turns can be arbitrarily large compared with this distance. The last-ray estimates separate the small growth of the history terms from the exact homogeneous transfers, where returning circles cancel. The last energy argument needs only the neighboring tile. It therefore does not require an integration theorem at a limit set of infinitely many circles.

The nonempty $K$ is essential to this proof. With only disks the filled two-copy surface has no boundary, so it has no harmonic function with the two positive logarithmic poles in (1) and no other singularity. The argument does not prove uniqueness against arbitrary competitors in that case. An additional analytic component of noncircular shape also lies outside the theorem.
