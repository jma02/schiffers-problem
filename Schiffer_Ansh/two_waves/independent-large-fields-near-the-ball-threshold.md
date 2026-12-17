# Independent large fields near the fifth ball eigenvalue

Consider **strictly nested** bounded sound-soft obstacles $\overline D\subset H$ in the unit ball $B\subset\mathbb R^n$, $n\ge3$, with $C^2$ boundaries and connected exteriors. Write $C=H\setminus\overline D$. For simplicity assume $C$ connected. For a general common enclosing radius $R$ use coordinates scaled by $R$, so $\kappa=kR$. Let $L=\lambda_5(B)$ and $s=\kappa^2-L$. The two prescribed directions $d_1,d_2$ are arbitrary and distinct, possibly opposite.

At frequency $\kappa$ write $U_1,U_2$ for the complex total fields of the smaller obstacle for these incidences. Consider the real linear map from $\mathbb C^2$ with its ordinary Euclidean norm, regarded as a four-dimensional real space, into $L^2(C;\mathbb R)$ given by
$$
    T(a,b)=\Re\left(a\frac{U_1+U_2}{2}
                       +b\frac{U_2-U_1}{i|d_2-d_1|}\right).
$$
Let $\sigma_1\ge\sigma_2\ge\sigma_3\ge\sigma_4$ be its singular values. The divided difference matters if the directions nearly coincide.

**Theorem.** Suppose both full complex far fields match. For all sufficiently small $s>0$ the following estimates hold.

* For $n\ge4$,
$$
                \sigma_3\ \ge\ \exp(c s^{-1/(n-1)}) .              \tag{1}
$$
* For $n=3$, if $\lambda_p(C)\le L-\epsilon$ with $2\le p\le4$ and $\epsilon>0$, then
$$
               \sigma_{p-1}\ \ge\ \exp(c s^{-1/2}) .                \tag{2}
$$

Here $c>0$ and the allowed range of $s$ depend only on $n$ and, in (2), $\epsilon$. In dimension three, (1) thus holds when the fourth level stays a fixed distance below $L$. The [interior concentration theorem](interior-concentration-at-the-fifth-ball-level.md) explains the possibilities for $p$ along sequences. We make no amplification claim here when only the first level stays below $L$ in dimension three.

In particular (1) forces **each** unit plane-wave field to have $L^2(C)$ norm at least $\exp(c s^{-1/(n-1)})$. In fact for any complex unit pair $(a,b)$ the real plane of its complex multiples has operator norm at least $\sigma_3$ by min–max. That norm cannot exceed the complex $L^2(C)$ norm of the corresponding field. For the two original waves take $(1,\pm i|d_2-d_1|/2)$ before unit normalization. This consequence is uniform in the angle. No regularity or thickness estimate for the layer near the sphere is used.

The proof develops the sign argument of [pressure amplification at a Dirichlet threshold](../scratchpad2/general-threshold-pressure-amplification.md). The main new point is that **two** independent limiting fields cannot both satisfy the sign condition for all their real combinations. This avoids requiring a sign mismatch for each individual illumination.

## 1. A fact about the exterior ball

Fix any positive frequency $k_0$ for this section and let $G(t)$ be the complex outer normal derivative on the unit sphere of its exterior total field for one plane wave, where $t=d\cdot\theta$ at $\theta\in S^{n-1}$. Use the convention of the normal pointing from the solid into the exterior. Let $\mathcal P$ be the four-real-dimensional space of ball normal derivatives obtained using the incident combinations in $T$, or their limits for converging incident frames. At coincidence the divided difference is the corresponding tangential direction derivative divided by $i$.

**Lemma.** If $g_1,g_2$ are independent real functions in $\mathcal P$ and $P_1,P_2$ are independent real spherical harmonics, both of degree one or both of degree two, the identity
$$
                            P_1 g_2=P_2 g_1                         \tag{3}
$$
is impossible. The map from the four incident coefficients to $\mathcal P$ is injective also for all limiting frames.

Here is a coefficient verification. Put $\nu=n/2-1>0$. Up to a nonzero real constant,
$$
   G(t)=\sum_{m\ge0}(m+\nu)i^m
             \frac{-i}{J_{m+\nu}(k_0)+i Y_{m+\nu}(k_0)}
                                      C_m^\nu(t),                   \tag{4}
$$
with the Gegenbauer polynomials $C_m^\nu$. Indeed expand the plane wave by [the plane-wave identity](https://dlmf.nist.gov/10.23.E9), subtract the outgoing mode matching each trace on the sphere and differentiate there. The radial prefactors are common and the Bessel Wronskian gives $-2i/\pi$ divided by the Hankel value.

Writing $[t^m]$ for a Taylor coefficient, (4) gives for all sufficiently large $m$
$$
          [t^m]G=i^m(A_m-i B_m),\qquad A_m,B_m>0 ,
$$
where a positive constant in the normalization is immaterial. The estimates we need are
$$
 \begin{aligned}
 A_m&\sim c_0(m+\nu) k_0^m/m!,\\
 B_m/A_m&\sim
    \frac{\pi(k_0/2)^{2m+2\nu}}{\Gamma(m+\nu)\Gamma(m+\nu+1)} .
 \end{aligned}                                                       \tag{5}
$$
In particular $A_{m+1}/A_m=O(1/m)$ and $B_{m+1}/B_m=O(1/m^3)$.

To check this use the [fixed-argument large-order Bessel equivalents](https://dlmf.nist.gov/10.19#i)
$$
 J_u(k_0)\sim (k_0/2)^u/\Gamma(u+1),\qquad
 -Y_u(k_0)\sim \Gamma(u)(2/k_0)^u/\pi.
$$
The coefficient of $t^m$ in $C_{m+2j}^\nu$ is
$(-1)^j2^m(\nu)_{m+j}/(j!m!)$ by the generating function $(1-2tz+z^2)^{-\nu}$. Its sign cancels $i^{2j}$. Thus the two positive contributions to $A_m,B_m$ from $j=0$ have ratio $J_{m+\nu}/(-Y_{m+\nu})$, and the first equivalent follows by substitution. With $u=m+\nu$, each $j\ge1$ contribution to $A_m$ divided by its $j=0$ term is bounded by
$$
      C(1+2j/u)\frac{(k_0/2)^{2j}}{j!}
                \frac{\Gamma(u+j)}{\Gamma(u+2j)} .
$$
The extra ratio $J/(-Y)$ for $B_m$ only decreases at increasing orders for all large $u$, by the same equivalents. Both relative tails are $O(1/m)$ since the gamma quotient is at most $u^{-j}$. The factorial bounds also give local uniform convergence for complex $t$.

It follows that the four real functions $\Re G(t),\Im G(t),\Re G(-t),\Im G(-t)$ are independent even over real polynomials, modulo polynomials. To see this use the even and odd parts of the first two functions as a basis. In each parity one Taylor sequence is $\pm A_m$ and the other is $\pm B_m$, with signs alternating at step two, by (5). Among polynomial multipliers of the $A$ sequences choose a highest nonzero power, say $d$, and look at the output parity reached by that term. There is only one $A$ sequence contributing at that power in that parity. All lower powers contribute $o(A_{m-d})$, as do all fixed shifts of the $B$ sequences. This rules out any $A$ term. Repeat with $B$ alone. Also, if $f,h$ are real parts of constant complex multiples of $G$ with $h\ne0$, neither of
$$
                  f=t h',\qquad t f=(t^2-1/n)h'                    \tag{6}
$$
is possible. In a parity where $[t^m]h$ has nonzero $A_m$ contribution the leading term on the right is $m[t^m]h$, compared at degree $m$ and $m+1$ respectively. The extra term involving $[t^{m+2}]h$ in the second comparison is $o(A_m)$ after differentiation.

For distinct nonopposite directions take coordinates $t=d_1\cdot\theta$, $y=d_2\cdot\theta$. Each $g_i$ has form $f_i(t)+h_i(y)$ where $f_i,h_i$ are real parts of constant multiples of $G$. At opposition use $t$ along the incident axis and an arbitrary perpendicular second coordinate $y$. The functions then depend only on $t$ with the four real basis functions just treated. At coincidence take $t$ along the common direction and $y$ in the limiting direction of the normalized chord. Each $g_i$ then has the form
$$
                         g_i=f_i(t)+y h_i'(t) .                     \tag{7}
$$
These expressions and (5) prove coefficient injectivity in all cases. In the nonopposite case the two coordinates vary independently in an open ellipse, and no nonzero zonal combination of one argument is constant.

To examine (3), expand the spherical polynomials in the remaining perpendicular directions. For clarity, write $\theta=u+z$ where $u$ is in the coordinate two-plane, $z$ perpendicular and $|z|^2=1-|u|^2$. For linear polynomials, compare the terms independent of $z$ and the terms linear in its unit direction. For quadratics compare the constant, linear and traceless quadratic terms in the unit direction of $z$, cancelling common powers of $|z|$. When the perpendicular space is one-dimensional there is no traceless quadratic term. In every comparison we obtain
$$
                            q_1 g_2=q_2 g_1
$$
with $q_i$ ordinary polynomials of $t,y$ of degree at most two. Choose a comparison in which at least one polynomial is nonzero. The pair must be independent since the $g_i$ are independent analytic functions.

For nonopposite distinct directions, fix $y$ and apply the polynomial independence just proved to the terms in $t$ modulo polynomials. If the $f_i$ do not both vanish, this forces a constant real linear relation between $q_1,q_2$, by comparing the two coefficients of $\Re G(t),\Im G(t)$ for every $y$. If both vanish, use the $y$ terms instead. Opposition follows directly by polynomial independence for the four functions of $t$.

At coincidence the possible independent pairs $q_1,q_2$ are homogeneous linear forms, or two members of
$$
                      \operatorname{span}\{t^2-1/n,\ ty,\ y^2-1/n\}.
$$
This follows by taking the trace in the perpendicular coordinates and using the zero total trace. Scalar comparisons cannot give independent pairs. We can change the basis of the two pairs $(q_i,g_i)$ simultaneously. For linear forms take $q_1=t,q_2=y$. Comparing constant and quadratic powers of $y$ in (7) gives $f_2=h_1'=0$, and the remaining relation is the first forbidden identity (6).

For quadratics, if a $y^2$ coefficient occurs, take it equal to one in $q_1$ and zero in $q_2$. Write $q_2=A(t^2-1/n)+Bty$. The cubic term gives $h_2'=0$ and the quadratic one gives $f_2=B t h_1'$, impossible since $g_2=f_2\ne0$. Otherwise take $q_1=t^2-1/n,q_2=ty$. The constant and quadratic terms give $f_2=h_1'=0$ and the linear term gives the second forbidden identity in (6). This proves the lemma. $\square$

## 2. Interior modes and exterior boundary values

Argue by contradiction along a sequence of matches with $s\downarrow0$ for which the claimed exponential bound fails with constants tending to zero. Set $r=4$ for $n\ge4$, $r=p$ for $n=3$. Then
$$
                      s^{1/(n-1)}\log_+\sigma_{r-1}\to0 .             \tag{8}
$$
Here $\log_+ x=\max(0,\log x)$. Pass to limiting incident frames as in [Section 3 of the opening theorem](one-opening-at-the-fifth-ball-eigenvalue.md). On $C$ the image of $T$ is a four-dimensional real space of Dirichlet eigenfunctions at $\kappa^2$, all extended by zero to $B$.

We claim that on an $r$-dimensional real subspace of the image every unit member is within $O(\sqrt s)$ in $H^1_0(B)$ of its $L^2$ projection onto the ball eigenspace at $L$. For $n=3$ add the first $p$ modes of $C$ and impose orthogonality to the four lower ball modes. For $n\ge4$ add just the first mode of $C$ and impose orthogonality to the one lower ball mode. In this case [interior concentration, Theorem 2](interior-concentration-at-the-fifth-ball-level.md) ensures that the first level tends to the first ball level, so stays separated from $L$. In both cases at least $r$ dimensions remain. For any unit member the energy is between $L$ and $L+s$. Its squared projection on the added lower modes of $C$ is $O(s)$ by their fixed gap. The spectral gap above $L$ on the ball bounds the squared $H^1$ norm of its higher ball modes by $O(s)$. Dropping the added lower modes of $C$ thus costs $O(\sqrt s)$ in $H^1$ and is injective on this subspace. This proves the claim, including the stated estimate for orthogonal projection since projection on the fixed ball level is bounded in $H^1$.

In coefficient space take the inverse image of that subspace under $T$ and intersect with the right singular subspace for indices $r-1,\ldots,4$. The intersection has dimension at least two. Choose an orthonormal pair of coefficient vectors $a_1,a_2$ in it that diagonalizes the restricted Gram matrix of $T$. With $M_i=\|Ta_i\|_2$, order them so that
$$
         0<M_2\le M_1\le\sigma_{r-1},\qquad
                        v_i=Ta_i/M_i .
$$
The $v_i$ are orthonormal and converge after extraction in $H^1$ to orthonormal ball modes at $L$. Write $P_i$ for their limiting **outward normal derivatives** on $\partial B$. These are independent real spherical harmonics of degree one in $n\ge4$, degree two in $n=3$. The radial derivative at the first zero is nonzero by the radial ODE.

The $a_i$ converge after extraction to orthonormal vectors, giving independent real exterior ball pressures $g_i$ by Section 1 with $k_0=\sqrt L$. In precise terms, for every smooth compactly supported ambient test $\psi$, the outer boundary integrals converge:
$$
            \int_{\partial H}\psi\,\partial_{\nu_H}(Ta_i)
                          \ \longrightarrow\
                       \int_{\partial B}\psi\,g_i .                  \tag{9}
$$
Here $Ta_i$ is taken on the inside of $\partial H$, and $\nu_H$ points out of $H$. Indeed strict nesting makes the total field of $D$ smooth across that wall, and the derivatives agree with the exterior ones by Rellich and continuation. The exterior solution of $H$ extended by zero has distributional $(\Delta+\kappa^2)$ equal to its outward-from-material normal derivative times wall measure. The strong convergence of these extensions to the exterior ball fields is proved in [Section 3 of the opening theorem](one-opening-at-the-fifth-ball-eigenvalue.md). In the present situation $G$ is precisely the exterior of $H$ and $|B\setminus C|\to0$ by Section 1 there. Testing the distributions proves (9), regardless of the areas of the moving walls.

Take $M_2/M_1\to\lambda\in[0,1]$. There is a fixed real pair $(b_1,b_2)$ with $b_1\ne0$ and a point of the unit sphere at which
$$
             (b_1g_1+b_2g_2)(b_1P_1+\lambda b_2P_2)<0 .            \tag{10}
$$
Otherwise the product is nonnegative for every pair by continuity. At each point the two linear forms must be proportional or one must vanish. For $\lambda>0$ this contradicts the lemma applied to $P_1,\lambda P_2$. For $\lambda=0$ it would imply $g_2P_1=0$ identically, impossible by analyticity. Choose the common sign of the pair so the first factor is positive and the second negative in a fixed neighborhood.

## 3. Decay of the opposite sign

Put $F=T(b_1a_1+b_2a_2)$, extended by zero from $C$, and $w=(-F)_+$. These sign parts satisfy $(\Delta+\kappa^2)w\ge0$ on the whole space, and the same holds for $F_+$. Indeed in the weak equation on $C$ test the corresponding signed eigenfunction $f$ against a smooth nonnegative function times $\min(1,f_+/\delta)$, discard the nonnegative gradient square and pass to the limit. Since $w=F_+-F$, on a neighborhood of $\partial H$ disjoint from $\overline D$ we have
$$
        (\Delta+\kappa^2)w\ge
                       (\partial_{\nu_H}F)\,dS_{\partial H}
$$
as distributions, by integrating the interior field by parts. For any fixed nonnegative test bump $\psi$ we can first restrict it by a cutoff between zero and one supported in that neighborhood and equal to one on $\partial H$. Positivity of $(\Delta+\kappa^2)w$ allows removal of the cutoff on the left. Thus a fixed bump positive on part of the patch in (10) and supported sufficiently close to that point gives, by (9),
$$
              0<c_0\le \int w(\Delta+\kappa^2)\psi
                      \le C_\psi\|w\|_{L^2(\operatorname{supp}\psi)}. \tag{11}
$$
No lower bound on the separation of the two walls is needed.

The projection of $F/M_1=b_1v_1+(M_2/M_1)b_2v_2$ on the ball level is a smooth mode whose outward derivative stays strictly negative on a fixed patch by (10). Thus it is at least $c(1-|x|)$ in an inward collar there. Its $H^1$ difference from $F/M_1$ is $O(\sqrt s)$ by Section 2. Hardy's inequality along the inward radial segments (the difference has zero trace) shows
$$
                |\{w>0\}\cap\text{collar}|\le C s .                \tag{12}
$$
Indeed on this set the difference divided by $1-|x|$ has modulus at least $c$. We can choose the support in (11) inside a smaller patch, with its part inside $B$ in this collar.

Here are details for turning (12) into exponential decay. Use concentric balls $B_t(x_0)$ about the point of (10), with fixed radii $0<t_0<t_1$ so the smaller contains the bump support and the larger meets $B$ only within the collar. Set $d=A s^{1/(n-1)}$ with a large fixed $A$. Take consecutive disjoint rings of width $d$ between these radii. Call a ring good if the volume where $w>0$ in it is at most $\delta d^n$, for a small fixed $\delta$. By (12) at most $Cs/(\delta d^n)$ rings are bad. Choosing $A$ sufficiently large leaves at least $c/d$ good rings.

On each good ring $R_t=B_{t+d}(x_0)\setminus B_t(x_0)$, Hölder and the Sobolev inequality give
$$
             \int_{R_t} w^2\le C\delta^{2/n}
                   \int_{R_t}(w^2+d^2|\nabla w|^2).                 \tag{13}
$$
For uniformity, cover the unit angular sphere by caps centered on a maximal $d$-separated set, of angular radius $2d$. These caps have bounded overlap by comparison of cap volumes. Their products with the radial interval, rescaled by $d$, have uniformly bi-Lipschitz charts to a fixed cylinder since $t_0\le t\le t_1$ with $t_0>0$. Apply the rescaled $H^1$ to $L^{2n/(n-2)}$ inequality in each and use the volume bound in Hölder before summing.

Testing the eigenfunction equation for $-F$ against $w$ times the square of a cutoff one up to $t$ and zero from $t+d$, of slope at most $2/d$, gives
$$
          d^2\int_{B_t(x_0)}|\nabla w|^2
                  \le C d^2\int_{B_t(x_0)}w^2+C\int_{R_t}w^2 .
$$
Also $\int_{B_t(x_0)}w^2\le C s^{2/n}\int_{B_t(x_0)}(w^2+|\nabla w|^2)$ by (12) and the same Sobolev inequality on the ball. For the iteration use the gradient energy. Indeed (13) absorbs its own $w^2$ term for small fixed $\delta$, and the estimate on the ball absorbs $\kappa^2\int_{B_t}w^2$ in the gradient inequality. Hence
$$
      \int_{B_t(x_0)}|\nabla w|^2\le C\delta^{2/n}
                                  \int_{R_t}|\nabla w|^2 .
$$
Choose $\delta$ so the coefficient is at most one. Each good ring then reduces the gradient integral by at least a factor two when moving inward. Bad rings can only decrease it. The full gradient norm of $w$ is at most $\kappa\|F\|_2\le C M_1$. The ball estimate above now gives
$$
        \|w\|_{L^2(B_{t_0}(x_0))}\le C M_1 \exp(-c/d) .
$$
This contradicts (8) and (11), proving the theorem. $\square$

**What worked.** Comparing two independent signed boundary data avoids a separate sign test for every phase. A ratio tending to zero between two interior norms does not escape the argument. The degree-one and degree-two calculations cover both the ordinary incidence frames and their divided-difference limits.

**Limits.** These are lower bounds on interior amplification for a hypothetical match, not a universal upper bound. The strict inclusion is important for (11). Material common to the exterior of the two obstacles could absorb part of the measured normal derivative. The method has not excluded the unrestricted two-wave match.

[Checks](check_large_fields_ball.py) test the series coefficients, the pressure comparison and the scaling in the decay estimate. The limiting and sign arguments are analytic.
