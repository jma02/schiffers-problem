# Exact agreement forces unbounded fields near the nearest common component

Consider sound-soft scattering in the plane with $k=1$ after scaling. Use the radii $a<b$ of the [crossing of orders 1 and 20](two-prescribed-annulus.md). The comparisons are
$$
                        K_n\cup C_n,\qquad W_n\cup C_n ,
$$
where $K_n,W_n$ have $C^2$ radial graphs converging in $C^2$ to the circles of radii $a,b$ respectively. The nonempty common material $C_n$ is outside $W_n$. Use closed solids with $C^2$ boundary and connected exterior for each full obstacle. Take a nearest point $x_n$ of $C_n$ to the origin, and assume
$$
                         x_n\longrightarrow x_*,\qquad
                        b<r=|x_*|<\infty .                         \tag{1}
$$
There is no bound on the capacity, shape, number, separation or total length of the common components. The choice among nearest points is arbitrary.

Fix two distinct plane waves and suppose both complete complex far fields agree for all $n$. For the smaller configuration let $H_n$ be the real span of the real and imaginary parts of the two total fields, with norm given by $L^2$ on the gap $\Omega_n=\operatorname{int}W_n\setminus K_n$. These are four independent real fields even at opposite incidence, by [the independence proof](two-prescribed-eigenspaces.md). Extend them by zero on the material. In a bounded open set $B$ write
$$
          M_n(B)=\sup_{u\in H_n,\ \|u\|_{L^2(\Omega_n)}=1}
                                             \|u\|_{L^2(B)} .
$$

**Theorem.** For every bounded open neighborhood $B$ of the segment from $((a+b)/2)x_*/r$ to $x_*$,
$$
                              M_n(B)\longrightarrow\infty .         \tag{2}
$$
If the obstacles stay in one fixed ball and the directions are nonparallel, (2) holds for **every open disk about $x_*$**, however small. In particular the two full patterns cannot agree with a uniform local field bound relative to the norm in the gap. In the first assertion even the outer extent of the common components can tend to infinity.

The earlier [first contact proof](weak-obstacles-at-every-exterior-radius.md) used a vanishing capacity assumption with a prescribed incident field near the common obstacles. Here it suffices to control the fields only in the indicated set, with no assumption on a rate of approximation. The main point is a comparison of the gradients near $x_*$ when the fields can have a nonzero limiting boundary measure.

## 1. Four normalized fields

If (2) fails, pass to a subsequence with a uniform bound. Rotate the nearest point to the positive real radius $r_n=|x_n|$, using a slightly narrower fixed neighborhood after rotation. For the assertion with fixed enclosing ball one can first apply the [uniform doubling estimate](planar-doubling-along-fluid-paths.md) before rotation. It applies to every real combination for nonparallel directions. The same constant works after rotation. On a closed subdisk of the limiting open gap we have a uniform sup bound for each normalized field by interior estimates. A finite chain of fluid disks with fourfold enlargements still in the fluid propagates the bound to compact parts of the annulus $a<|x|<r$. Thus in this case a bound in one disk about $x_*$ already gives one in a neighborhood of the segment.

By exterior uniqueness and the boundary condition, every member of $H_n$ vanishes also on $\partial W_n$. Take an orthonormal basis in the gap. The **gap restrictions** extended by zero outside the gap have uniformly bounded $H^1$ norms, by integration by parts in their Dirichlet equations. They converge on a subsequence strongly in $L^2$ to four orthonormal eigenfunctions in the limiting annulus. Indeed their weak $H^1$ limits vanish off the closed annulus, hence have zero trace on both circles, and satisfy the equation by compactly supported tests. Its eigenspace has dimension exactly four. Make a fixed invertible real basis change and group into two complex fields and their conjugates so their limits take the form
$$
   U_m^*(s,\theta)=Z_{|m|}(s)e^{im\theta},\quad
       m=1,-1,20,-20,\qquad
            Z_j=c_jJ_j+s_jY_j,\quad Z_j(a)=Z_j(b)=0               \tag{3}
$$
with the real radial combinations of the crossing proof.

Now use the actual exterior fields with the same coefficients. We have $C^1$ convergence to (3) along the positive radius on compact subintervals of $(a,r)$ and in a surrounding sector on each such interval. Indeed on the inner part this follows by interior estimates, and along the remaining segment by the assumed bounds, compactness and unique continuation. We also have this convergence up to the moving inner edge, comparing with (3) evaluated at the same points. For example the gap restrictions have uniform $H^1$ bounds, hence bounded $L^q$ norms for every finite $q$. Boundary $W^{2,q}$ estimates with the zero Dirichlet data on the uniformly $C^2$ graphs give compactness of the first derivatives up to the edge after flattening, and their limit is fixed by the interior convergence. We use no control of the coefficients expressing the normalized basis in terms of the two incident waves.

## 2. A local gradient estimate

Write $\partial=(\partial_{x_1}-i\partial_{x_2})/2$. In this section use the four real fields before grouping in (3), after the fixed basis change. Write $u,U^*$ for any one field and its reference solution. By [Section 2 of the first contact proof](weak-obstacles-at-every-exterior-radius.md), at least one real reference value at $r$ is nonzero. Call that field $u_0$ and choose its sign so $U_0^*(r)>0$. Fix
$$
         b<d<\min(r,b^2/a),\qquad \eta>0
$$
with $\eta$ sufficiently small but independent of $n$. Stop at the first $s_e\ge d$ on the positive ray with
$$
                        |\partial(u_0-U_0^*)(s_e)|=\eta .         \tag{4}
$$
Such a stop occurs before $r_n$ for all large $n$ and tends to $r$. Indeed on each compact initial part the differences tend to zero in $C^1$. A uniform derivative bound up to $r_n$ would force $u_0(r_n)\to U_0^*(r)>0$ by integration from points arbitrarily close to $r$, whereas the actual trace is zero.

We will prove, uniformly for $d\le s\le s_e$,
$$
 \begin{split}
    u(s)&=U^*(s)+o(1),\\
    \partial(u-U^*)(s)&=\frac{U^*(r)}{U_0^*(r)}
                         \partial(u_0-U_0^*)(s)+o(1).             \tag{5}
 \end{split}
$$
It suffices to consider arbitrary sequences $s\le s_e$ tending to $r$. The local $L^2$ bounds near $r$ give a uniform bound for the Dirichlet integrals there on a smaller disk, by testing with a cutoff squared times the field. This works on the moving fluid since the trace on the intervening material is zero, so the zero extensions are in $H^1$ there. There is also a uniform sup bound on a still smaller disk. Indeed $\Delta |u|\ge-|u|$ distributionally for the zero extensions, by convex approximation with derivative zero at the origin. Equivalently $e^t|u(x)|$ is subharmonic in the extra variable and the two planar variables together, so the mean inequality suffices.

**Comparison on one circle.** There is a disk centered at $r$ of radius in a fixed small interval $[\rho_-,\rho_+]$, possibly varying with $n$, on whose circle $u_0$ is bounded below by a fixed positive number. Take $\rho_+$ small so the reference is positive with a fixed margin on the left-hand portion of the radius and the disk has first Dirichlet eigenvalue above one. On a circle of radius $\rho$ the square of the oscillation of $u_0$ is at most
$$
                   2\pi\rho\int_{\partial B_\rho(r)}
                                             |\nabla u_0|^2\,dl .
$$
Integrate with $d\rho/\rho$ and choose the fixed $\rho_->0$ so the logarithmic interval is sufficiently long. Some circle has oscillation smaller than half the positive margin. The leftmost points on all these circles have uniform convergence by Section 1. This proves the assertion. In particular the selected circle is free of material. These estimates use the continuous representatives, or the ordinary restrictions on almost every circle.

In a neighborhood of $r$ put $\nu_u=(\Delta+1)u$ for the zero extension. It is a signed boundary measure with density the derivative from the wall towards the fluid, by integration by parts. The maximum principle on the chosen disk minus the material, applied to $u_0$ and $C u_0\pm u$ with fixed large $C$, gives
$$
                    \nu_0=\nu_{u_0}\ge0,\qquad
                        |d\nu_u|\le C\,d\nu_0 .                   \tag{6}
$$
The inequalities for the fields pass to derivatives at the common zero walls. The maximum principle here follows by testing negative parts and using the first eigenvalue of the disk. On a smaller fixed disk the masses are uniformly bounded by testing $\nu_0$ with a smooth nonnegative cutoff and using the bound on $u_0$. They need not tend to zero.

On another smaller fixed disk use the representation
$$
         u(x)=h_u(x)+\frac1{2\pi}\int\log|x-y|\,d\nu_u(y) .         \tag{7}
$$
Here the measures are restricted to a common fixed disk strictly inside the preceding mass bound. The functions $h_u$ have uniformly bounded and equicontinuous first derivatives on the smaller disk. Indeed their Laplacian there is $-u$, uniformly bounded, and the logarithmic integrals are bounded in every finite local $L^q$ by the mass bound. Interior Poisson estimates give the assertion.

**Growth of the measures at the stop.** For small fixed $\rho_0>0$, all sufficiently large $n$ and $0<\rho<\rho_0$,
$$
                          \nu_0(B_\rho(s))\le C\rho .              \tag{8}
$$
Evaluate the first derivative on the ray at $x=s-2\rho\ge d$. By (4) this derivative is bounded. The negative radial derivative of the logarithm has kernel
$$
         \frac{\Re y-x}{|y-x|^2}
            =\frac{|y|^2-x^2}{2x|y-x|^2}-\frac1{2x}.
$$
It is at least $-1/(2x)$ since $|y|\ge r_n$, and at least $1/(9\rho)$ on $B_\rho(s)$. Use (6)–(7) and the bounded mass to prove (8). All radii here and below can be reduced by fixed factors.

**Values and comparison at smaller scales.** For every sufficiently small $\rho>0$ there is a circle centered at $s$ of radius between $\rho$ and $2\rho$ on which
$$
                         |u(x)-u(s)|\le C\rho(1+|\log\rho|)         \tag{9}
$$
for all four fields. For sources within $4\rho$, the logarithm at $s$ costs this much by (6), (8) and dyadic summation. For the supremum of the logarithmic kernel on the circle of radius $\sigma$, average in $\rho<\sigma<2\rho$. The absolute value is at most a constant plus $\log^+(1/|\sigma-|s-y||)$ on that circle for these sources, so the average is $O(1+|\log\rho|)$. Use (8) and average the sum for all rows. Outside $4\rho$ the kernel difference is at most $C\rho/|s-y|$. Summing over dyadic annuli gives (9), including the smooth contribution.

Take $s'=r-h$ for small fixed $h>0$ and $n$ sufficiently large depending on $h$, so $|s-r|+|r_n-r|<h/4$. The same bound holds with $s'$ replacing the point on the circle and $h$ replacing $\rho$, without averaging. Indeed $s'$ is at distance at least $3h/4$ from the supports, which bounds its near contribution. First let $n$ tend to infinity with $h$ fixed and then $h$ decrease to zero. Section 1 gives $u(s')\to U^*(r-h)$, so $u(s)\to U^*(r)$, proving the value assertion in (5).

Put $\beta=u(s)/u_0(s)$ and $w=u-\beta u_0$, treating $\beta$ as constant. It is bounded and tends to $U^*(r)/U_0^*(r)$. By (9) the chosen small circles have $u_0$ bounded below there, and $|w|\le C\rho(1+|\log\rho|)u_0$ on them. By the same comparison as for (6),
$$
             |d\nu_w|\le C\rho(1+|\log\rho|)\,d\nu_0
                                       \quad\text{on }B_\rho(s).  \tag{10}
$$

**Comparison of derivatives at two points.** We must allow a nonzero limiting measure away from $s$. Compare the derivatives of (7) for $w$ at $s$ and at $s'=r-h$. For sources in $B_{4h}(s)$ the integral of the absolute derivative at $s$ is at most $C h(1+|\log h|)$ by (8), (10) and summation of the inverse distance over dyadic annuli. At $s'$ the same bound follows from its clearance and the mass of $|\nu_w|$ in $B_{4h}(s)$, which is $O(h^2(1+|\log h|))$. On the remaining annuli up to a small fixed radius, the difference of kernels is bounded by $C h/|s-y|^2$. Equations (8) and (10) bound its integral by $C h(1+|\log h|^2)$. The distant terms are $O(h)$ and the $h_u$ terms have a common modulus of continuity for the gradients. Thus
$$
       \lim_{h\downarrow0}\limsup_{n\to\infty}
                       |\partial w(s)-\partial w(r-h)|=0 .
$$
At $r-h$ use the ordinary interior convergence. Subtracting the reference derivatives and using the limit of $\beta$ proves (5).

## 3. Contradiction on the two curves

We give the application of [Sections 4–5 of the first contact proof](weak-obstacles-at-every-exterior-radius.md) to specify the continuation requirements. Use independent complex coordinates $z=x_1+ix_2,v=x_1-ix_2$. The four rows after grouping are denoted by $\Phi$. Put $V_m=Z_{|m|}(r)$ and
$$
       \Phi_m^0(z,v)=(z/\sqrt{zv})^m Z_{|m|}(\sqrt{zv}),\qquad
       e(s)=\partial(u_0-U_0^*)(s)/U_0^*(r).
$$
Take the branches near the positive axes. Equation (5) gives precisely the hypotheses on the ray of Section 4 there. In detail $e$ is uniformly small, tends to zero in $L^1([d,s_e])$ by convergence on strict initial intervals, and $|e(s_e)|=\eta/U_0^*(r)>0$. We have $C^1$ convergence up to the moving inner edge on each fixed initial sector as required. On paths from the sector out along the ray, the characteristic equation $\Phi_{zv}=-\Phi/4$ and the triangle integration formula therefore give
$$
     \Phi-\Phi^0=o(1),\qquad \Phi_v-\Phi_v^0=o(1),\qquad
          \Phi_z(s,v)-\Phi_z^0(s,v)=e(s)V+o(1)
$$
for $d\le s\le s_e$ and $\bar v$ in the fixed inner sector. In grouping the real rows here we use the same complex multiplier $e$ on every **real** row before taking the linear combinations. No formula for the radiation from $C_n$ is used in this continuation.

Write $\lambda=a/b$, $z_*=b^2/a$, and
$$
        (Q_b)_m=Z'_{|m|}(b)(r/b)^m,\qquad
        (Q_a)_m=Z'_{|m|}(a)(\lambda r/b)^m .
$$
Follow the common outer zero near $v=b^2/z$ by the simple first row from the physical outer wall. If it reaches $s_e$ before or at contact with the conjugate inner edge, the derivative of the common zero gives $V\in\operatorname{span}_{\mathbb C}\{Q_b\}$. Otherwise the first contact tends to $z_*$ and $r\ge z_*$. Follow the two zeros together with moving inner coordinate near $\lambda^2 z$ as in equations (11)–(14) of that proof. Those equations need only the product estimates just obtained, the actual inner zero trace and uniform graph convergence. In particular at a boundary start the equation is first solved with the inner coordinate as parameter. The two rows $1,-1$ give the invertible matrix, while differentiating the two zero identities for all four rows at $s_e$ forces
$$
                       V\in\operatorname{span}_{\mathbb C}\{Q_a,Q_b\}.
$$
Both conclusions contradict the corresponding radial checks in [Section 2 there](weak-obstacles-at-every-exterior-radius.md), including the transition $r=z_*$. This proves (2).

**What worked.** A bounded integral of the squared field gives a circle of small oscillation by integrating the angular energy over a logarithmic interval. This allows comparison of all four fields with one positive field at the boundary. Subtraction at a nearby interior point cancels the contribution of the distant measures without assuming their masses tend to zero.

**Where it stops.** The norm in (2) uses normalization in the gap. A small field in that gap may become large after normalization. No automatic bound for this ratio has been assumed. The argument also requires a nearest radius strictly above $b$ with finite limit and the indicated central limit geometry.

[Checks](check_local_gradient_stop.py) test the sign of the kernel, the dyadic sums, and the need to subtract the distant terms. The [interval calculations](check_exterior_radii.py) verify the radial inputs.
