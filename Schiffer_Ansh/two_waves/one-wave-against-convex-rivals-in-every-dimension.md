# One prescribed wave against every convex rival in any dimension at high frequency

**Theorem.** In $\mathbb R^n$, $n\ge2$, fix a bounded strictly convex sound-soft obstacle $D$ with $C^\infty$ boundary and positive principal curvatures. Fix $d\in S^{n-1}$. For some $k_0(D,d)$, for every $k\ge k_0(D,d)$ and every bounded convex $C^2$ sound-soft obstacle $K$,
$$
          u_D^\infty(\hat x,d)=u_K^\infty(\hat x,d)
                \quad\text{for all }\hat x\in S^{n-1}
                        \quad\Longrightarrow\quad D=K .             \tag{1}
$$
The threshold is independent of the rival, including its location, diameter, inradius and curvature. The competitor may have flat pieces. It need not lie inside $D$. In particular the conclusion applies to two prescribed directions at the same frequency by using either one.

We extend the [planar proof](one-wave-against-all-convex-planar-rivals.md). Two issues in higher dimensions are controlling tangential errors on entire balls from average bounds and fixing the sign of **every** eigenvalue in the reflected amplitude. A determinant sign by itself would not suffice.

Throughout, $m=n-1$, $U_E$ is the physical total field of a solid $E$, and $Q_E=\partial_{\nu_E}U_E$ uses the normal pointing into the fluid. We take closures when discussing convex bodies. Suppose there are distinct matching rivals $K_j$ along $k_j\to\infty$, and abbreviate $k=k_j$.

## 1. Inputs on the fixed host and bounds for the rival

We specify the earlier results used in the proof.

1. On a compact illuminated patch of $D$, after removing $e^{ikd\cdot y}$ the current is $2ik\,d\cdot\nu_D(y)+O(1)$ with bounded remainder in every fixed smooth norm. It is rapidly decreasing on compact shadow patches. Globally the derivatives of order $a$ of the demodulated current are $O_a(k^{1+a/3})$. These are the regular reflected expansion and the transition expansion of [Melrose and Taylor, Theorem 9.27](https://doi.org/10.1016/0001-8708(85)90093-3), as used in [the all-dimensional collar proof, Section 1](../scratchpad2/all-dimensional-grazing-shadow-clearance.md). [Domínguez, Graham and Smyshlyaev, page 15](https://api.newton.ac.uk/website/v0/events/preprints/NI07004#page=15) describe the dimension range of the transition expansion. For the three-dimensional current see also [Ecevit and Reitich](https://webdoc.sub.gwdg.de/ebook/serien/e/MPI_Math_Nat/preprint2006_147.pdf).
2. For every $b>0$ and all sufficiently large $k$, writing $h_E(\eta)=\max_{x\in\overline E}\eta\cdot x$, we have
$$
            h_{K_j}(\eta)<h_D(\eta)-\frac{\log k}{k},
                     \qquad d\cdot\eta\le-b,\quad |\eta|=1.         \tag{2}
$$
This is the [global incoming support estimate, Section 5](../scratchpad2/all-dimensional-grazing-shadow-clearance.md). The alternative of sharing $D$ as a component would give equality of the convex bodies. To recall how this estimate is used, the exterior reflected ray has scattered modulus strictly below one down to a compact illuminated patch. Exposed contact propagates along the connected boundary. In the absence of contact the rival field extends analytically across that patch, whose nonzero normal derivative then forces local wall analyticity. The continued reflected amplitude is strictly greater than one on the inward logarithmic collar. The exposed support halfspace in (2) excludes exterior zeros by regular reflection at bounded distance and nonforward decay at infinity. None of this uses strict convexity of the rival.
3. The [unrestricted-size convex limit result](../scratchpad2/unbounded-convex-rivals-and-the-incident-shadow.md) gives, along a subsequence, $K_j\subset B(0,C(1+k_j))$. Every escaping sequence of points of $K_j$ tends in direction to $d$. A local closed-set limit $K_*$ contains the grazing rim of $D$ and meets each backward reflected ray
$$
          p-[0,\infty)r(p),\qquad
          r(p)=d-2(d\cdot\nu_D(p))\nu_D(p),\qquad
                             -1<d\cdot\nu_D(p)<0 .                 \tag{3}
$$
This input is valid for crossing rivals. A missed ray and a missed backward incident ray would make the incident-phase test on a small patch of the known host nonstationary against every rival source. The source can be chosen polynomial in $k$ by the star-shaped estimate even before obtaining an inball. The joint exterior is connected for convex solids, so this contradicts the zero total trace on the host there.

These facts give a fixed inball for $K_j$. Indeed the orthogonal projection of the grazing rim onto $d^\perp$ is the boundary of the convex projection of $D$. Hence its affine span either is the whole space or is a hyperplane $L$ transversal to $d$. In the latter case its convex hull in $L$ projects onto the entire projection. Over each interior point of that projection the point of this hull is strictly inside $D$, by strict convexity. Choose a unit $r$ parallel to $L$. The host point with normal $(r-d)/|r-d|$ is strictly on the incident side of $L$. It has reflected direction $r$ and satisfies (3), so $K_*$ contains a point off $L$. In either case $K_*$ contains a full-dimensional simplex. Approximating its vertices gives
$$
                       B(c,r_0)\subset K_j                          \tag{4}
$$
for some fixed $c,r_0>0$ and all large $j$.

We will use, for every fixed bounded ball $B$,
$$
           \int_{\partial K_j\cap B}|Q_{K_j}|^2\,ds\le C_B k^2.     \tag{5}
$$
Here are details independent of dimension. On a fixed annulus outside $D$ the integral of $|\nabla U_D|^2+k^2|U_D|^2$ is $O(k^2)$. For this estimate subtract the plane with a cutoff zero near $D$ and one at infinity. The resulting radiating field $w$ is zero on $\partial D$, with $F=(\Delta+k^2)w$ of size $O(k)$ in $L^2$ on a fixed ball. For the radius-only bound take coordinates centered at a star center, $A$ enclosing the source, obstacle and observation annulus, and
$$
       M=x\cdot\nabla w+\left((n-1)/2-ik\max(A,|x|)\right)w .
$$
The divergence of $2\Re(\overline M\nabla w)+x(k^2|w|^2-|\nabla w|^2)$ minus $2\Re(\overline M F)$ is $|\nabla w|^2+k^2|w|^2$ inside radius $A$ and $|\partial_r w-ikw|^2+|\nabla_{\rm tan} w|^2$ outside. The wall flux is nonpositive, the interface terms cancel and the flux at infinity tends to zero by the outgoing expansion. Cauchy–Schwarz gives the asserted bound. The same computation costs only $C_n(A+1/k)$ in energy norm per unit $L^2$ forcing for a varying enclosing radius. See [the multiplier calculation](../../scratchpad/convex-silhouettes-without-curvature-bounds.md).

Now choose a sphere centered at $c$ enclosing $B$ and $\overline D$ with radius in a fixed interval and integral of the preceding energy density for $D$ bounded by $C_B k^2$. This follows by integration in radius. We may choose a radius at which the divergence identity on the truncated fluid holds, by the coarea formula or radial cutoff approximation. On its portion outside $K_j$ the field and derivatives coincide with those for $D$. In the ball outside $K_j$ use $Z=x-c$, $U=U_{K_j}$ and the vector field
$$
   2\Re((Z\cdot\nabla\bar U)\nabla U)+Z(k^2|U|^2-|\nabla U|^2)
                        +(n-2)\Re(\bar U\nabla U).
$$
Its divergence is $2k^2|U|^2$ and its inner flux is $-(Z\cdot\nu_{K_j})|Q_{K_j}|^2$. By (4), $Z\cdot\nu_{K_j}\ge r_0$. This proves (5). Taking instead a large sphere of radius $O(1+k)$ surrounding the entire rival gives a polynomial bound on the global current by the fixed-host layer formula on the sphere. The zero extension of $U_{K_j}$ across its wall also has polynomial local $H^1$ bounds on balls of radius $C(1+k)$ by the preceding star-shaped estimate with an incident cutoff at that scale.

## 2. Quadratic support and the filtered trace

Identify $d^\perp$ with $\mathbb R^m$ and write the first wall along $d$ as $x_j(z)=z+f_j(z)d$ over a small fixed disk about the projection of $c$. The functions are convex, uniformly bounded on a larger disk by (4) and the escape direction, and hence uniformly Lipschitz on the chosen disk. The normal satisfies $-d\cdot\nu_{K_j}\ge b_0>0$ there. The front graphs are $C^2$ by transversality. A fixed positive thickness behind them follows from (4). Pass to a subsequence with uniform convergence to a convex function $f$, and write $x(z)=z+f(z)d$. The normals converge wherever $f$ is differentiable by the convex difference quotients.

On a smaller disk the functions
$$
             \Delta f_j(z)+k_j^{-1}|Q_{K_j}(x_j(z))|
$$
are nonnegative and bounded in $L^1$ uniformly by convexity, the slope bound and (5). For the Laplacian integrate against a fixed cutoff equal to one there. By the weak maximal inequality for balls and Fatou's lemma, for almost every center $z$ in a further smaller disk there is a subsequence depending on $z$ on which
$$
     \int_{B(z,s)}
        \left(\Delta f_j+k_j^{-1}|Q_{K_j}(x_j(\cdot))|\right)
                                      \le C_z s^m                   \tag{6}
$$
for all small $s$. Indeed the measure where the lower limit of the maximal averages is infinite is at most $C/M$ for every level $M$. The full-measure choice concerns points on the graph, with the incident direction fixed throughout.

Subtract the tangent affine function at $z$ from $f_j$, obtaining a nonnegative convex function $g$ with $g(z)=0$. The spherical mean of $g$ about $z$ has derivative
$$
          \frac{1}{|S^{m-1}|s^{m-1}}\int_{B(z,s)}\Delta g
                         \le C_z s .
$$
It follows that the mean over each such ball is $O_z(s^2)$. By the subharmonic mean inequality on balls in a ball of twice the radius and nonnegativity,
$$
          \sup_{|u-z|\le s}g(u)\le C_z s^2,\qquad
          \sup_{|u-z|\le s}|\nabla g(u)|\le C'_z s .
$$
The second inequality follows from convex difference quotients in the doubled ball. This step turns (6) into pointwise control even for a high-dimensional front.

Center coordinates at $q=x_j(z)$, choose an orthonormal tangent frame $T:\mathbb R^m\to\mathbb R^n$ and let $N$ be its outward unit normal. Use $q+TX+NY$ as coordinates. Along a subsequence the frames converge. In a fixed smaller box at this center the graph is $Y=G_j(X)$ with
$$
    -C_z|X|^2\le G_j(X)\le0,\qquad
        \int_{\text{graph},\,|X|\le s}|Q_{K_j}|\,ds_{\partial K_j}
                                          \le C_z k s^m .           \tag{7}
$$
Indeed the tilt relative to the center tangent was just bounded on the entire disk, so projection is uniformly invertible there on shrinking the disk. More explicitly, the projected map is a nonsingular linear map with uniformly bounded inverse plus a perturbation of arbitrarily small Lipschitz constant on a fixed small disk. The interior thickness excludes another sheet locally. The entire solid lies in $Y\le0$.

Take $\gamma(\xi)=\sqrt{1-|\xi|^2}$ and a fixed smooth cutoff $\chi$ supported inside the open unit ball, one near the limiting value of $T^*d$, where $T^*$ is transpose. The support may be arbitrarily small about that value. Use
$$
 \Phi(X,Y)=\frac{k^{m-1}}{(2\pi)^m}
       \int \chi(\xi)e^{-ik\xi\cdot X}
                      \frac{\sin(k\gamma(\xi)Y)}{\gamma(\xi)}\,d\xi .
$$
It solves Helmholtz, vanishes on the plane, and for $|Y|\le\epsilon |X|$ with sufficiently small fixed $\epsilon$,
$$
     |\Phi|\le C_a k^m |Y|(1+k|X|)^{-a},\qquad
       |\nabla\Phi|\le C_a k^m(1+k|X|)^{-a}.
$$
Integrate by parts in $\xi$ using the lower bound $|X|/2$ on the two phase gradients before multiplication by $k$, then integrate the normal derivative from the plane.

As in [Section 3 of the planar argument](one-wave-against-all-convex-planar-rivals.md), Green's identity in the lower half-space with a local cutoff gives
$$
               L_j=\int_{\mathbb R^m} U_{K_j}(q+TX)
                              \partial_Y\Phi(X,0)\,dX=O_z(k^{-1}).   \tag{8}
$$
For details, the zero extension has distributional source $Q_{K_j}\,ds$ on the wall. In the local box the fluid below the plane has $|Y|\le C_z|X|^2$, within the indicated small cone. Use a cutoff equal to one near zero and supported in that box. Its derivative terms in the fluid are rapidly decreasing since $|X|$ is bounded below on their support. A wall segment in the plane has zero test value. The graph term on each dyadic shell $s/2\le|X|\le s$ is bounded by
$$
                     C_a k^{m+1}s^{m+2}(1+ks)^{-a}
$$
by (7). Summation for $a>m+2$ gives (8). The discarded part of the plane integral is rapidly decreasing by the polynomial $H^1$ bound on the zero extension and the plane trace inequality inside a ball of radius $C(1+k)$. Farther out use agreement with the physical field of $D$ and its outgoing layer estimate. These arguments avoid a pointwise bound on a singular layer kernel in higher dimensions.

The same quantity has an exact formula from the given pattern. With $\omega=T\xi+\gamma N$ we have
$$
   L_j=e^{ikd\cdot q}
    -\frac{i k^{m-1}}{2(2\pi)^m}
       \int\frac{\chi(\xi)}{\gamma(\xi)}
        \int_{\partial D}Q_D(y)e^{ik\omega\cdot(q-y)}\,ds_y\,d\xi .   \tag{9}
$$
Indeed the partial Fourier transform at $k\xi$ of the outgoing fundamental solution is $i e^{ik\gamma|Y|}/(2k\gamma)$. The zero exterior continuation inside the solid equals the incident plane minus the single layer of $Q_{K_j}$. All sources of that layer are below the support plane. Thus Fourier inversion gives (9) first with the current of $K_j$ and its own wall. Equality of far fields gives exactly the replacement by $D$, by the far-field formula for the outgoing layer. The compact frequency support avoids $|\xi|=1$, so the transform identity also follows by taking the outgoing limit from positive imaginary part.

## 3. The matrix at a limiting reflected ray

At almost every front point $x=x(z)$ with limiting normal $N$, we must have
$$
         x=p(N)+v r,\qquad r=d+2\beta N,\qquad
                  \beta=-d\cdot N>0 ,                              \tag{10}
$$
where $p(N)$ is the point of $\partial D$ with normal $N$ and $v$ is real. Indeed choose the subsequence in (6). The phase in (9) after demodulation is $d\cdot y+\omega\cdot(q-y)$. At the limiting center frequency, $\omega=r$. The illuminated stationary point in $y$ is uniquely $p(N)$, the other stationary point lying in the deep shadow. Stationarity in $\xi$ requires $q-y$ parallel to $\omega$ since the columns of $\omega'$ span $\omega^\perp$. If (10) failed, a sufficiently small fixed frequency support would leave no stationary point outside a compact shadow patch. Integration by parts and the current bounds in Section 1 then make the second term of (9) tend to zero, contradicting (8). This proves (10) on a full-measure set.

Choose a point of density of this set where $f$ has a second-order Taylor expansion and (6) holds on a subsequence. This is possible by [Alexandrov's theorem on convex functions](https://sites.math.washington.edu/~rtr/papers/rtr176-SecondOrderConvexAnalysis.pdf#page=3). Its second derivative is positive semidefinite. At such a point the gradient, restricted to differentiability points, has the corresponding first-order expansion. To see this, bound each directional derivative at a displacement $u$ by secants with steps $\pm\epsilon |u|$ and insert the second-order expansion at the center. After division by $|u|$ the gradient error is $O(\epsilon)+o_\epsilon(1)$, and then let $\epsilon$ decrease to zero. Consequently the derivative of the limiting normal on the front tangent space is a symmetric positive semidefinite operator $H$. In graph coordinates its quadratic form on displacements $w+(\nabla f\cdot w)d$ is $D^2 f[w,w]/\sqrt{1+|\nabla f|^2}$.

Work on $N^\perp$, the common tangent space at $x$ and $p(N)$. Let $S$ be the positive definite derivative of $\nu_D$ at $p(N)$ and let
$$
          u=d+\beta N,\qquad G=\beta I+\beta^{-1}u u^* .
$$
The derivative of $p$ with respect to the normal is $S^{-1}$. Differentiate (10) along the full-measure set, taking $v=(x-p)\cdot r$. This gives the full linear identity since the set has density one and every direction can be approximated by displacement directions in it. For a front tangential displacement $w$, the reflected direction has derivative
$$
                   dr=2\beta H w-2N(u\cdot H w).
$$
Taking the normal component of (10) after differentiation yields $\beta\,dv=2v\,u\cdot H w$. The tangential component then gives
$$
                         I=(S^{-1}+2vG)H .                          \tag{11}
$$
Therefore $H$ is invertible and positive definite, and
$$
                              S^{-1}+2vG>0 .                        \tag{12}
$$
No curvature lower bound on any approximating rival was used. The conclusion concerns the derivative of the limiting normal at a selected point.

## 4. The determinant and the measured modulus

At a critical point $(y,\xi)$ of the phase in (9) with $q=y+v_j\omega$ and $\omega=r(y)$, use orthonormal surface coordinates at $y$. Denote the normal there by $\nu$, its derivative by $S_y$, and write
$$
     \beta_y=-d\cdot\nu,\quad u_y=d+\beta_y\nu,\quad
     G_y=\beta_y I+\beta_y^{-1}u_yu_y^*,\quad
     A=\operatorname{proj}_{\nu^\perp}D_\xi\omega .
$$
We use these formulas first at the limiting critical point. Projection from $\omega^\perp$ onto $\nu^\perp$ has absolute determinant $|\omega\cdot\nu|=\beta_y$, and the upper hemisphere graph has area factor $1/\gamma$. Thus $|\det A|=\beta_y/\gamma$. Moreover if the projected component of a derivative of $\omega$ is $a$, its normal component is $-u_y\cdot a/\beta_y$ by orthogonality to $\omega$. Hence
$$
             (D_\xi\omega)^*D_\xi\omega=A^*(G_y/\beta_y)A .
$$
The Hessian in the $2m$ variables is
$$
      \begin{pmatrix}
       2\beta_y S_y&-A\\
       -A^*&-v_j A^*(G_y/\beta_y)A
      \end{pmatrix}.
$$
The first diagonal block follows from $d-\omega=-2\beta_y\nu$ and the signed normal second derivatives of the surface. For the second, use $\omega\cdot\partial_{ab}\omega=-\partial_a\omega\cdot\partial_b\omega$. The Schur complement of the first block is
$$
                  -\frac{1}{2\beta_y}A^*(S_y^{-1}+2v_jG_y)A .
$$
At the limiting critical point it is strictly negative by (12). Thus the Hessian is invertible with signature zero, and the implicit function theorem gives a unique nearby critical point $(y_j,\xi_j)$ with $v_j\to v$ on the selected subsequence. Shrink the cutoff in (9) to exclude other illuminated critical points, keeping $\chi=1$ near the limiting frequency. This is possible since the illuminated source at each nearby frequency is fixed by the normal $(\omega-d)/|\omega-d|$. At the moving critical point the Hessian still has signature zero and determinant
$$
           (-1)^m(\beta_y/\gamma)^2\det(I+2v_j S_yG_y).             \tag{13}
$$

Apply stationary phase to (9) using the illuminated current from Section 1. The factor $(2\pi/k)^m$ times the prefactor in (9) times $-2ik\beta_y/\gamma$ equals $-\beta_y/\gamma$. The factor from (13) cancels this ratio in modulus. We obtain
$$
          L_j=e^{ikd\cdot q}-
            \frac{e^{ik(d\cdot y_j+v_j)}}{\sqrt{\det(I+2v_j S_yG_y)}}
                          +O(k^{-1}),                              \tag{14}
$$
with $y=y_j$. The remainder is uniform since the parameters approach a fixed nondegenerate critical point. By (8) and the reverse triangle inequality,
$$
                \prod_{\ell=1}^m(1+2v_j\lambda_{\ell,j})
                                        =1+O(k^{-1}),              \tag{15}
$$
where $\lambda_{\ell,j}$ are the eigenvalues of $S_y^{1/2}G_y S_y^{1/2}$. They stay in a compact subinterval of $(0,\infty)$, and **each** factor is strictly positive by continuity from (12). If $v_j\ge0$ they are all at least one, and if $v_j\le0$ they are all at most one. Thus $|v_j|\le C/k$ in either case.

Finally $q\in\partial K_j$ and $q=y_j+v_j r(y_j)$, so
$$
    h_{K_j}(\nu_D(y_j))\ge q\cdot\nu_D(y_j)
                      =h_D(\nu_D(y_j))+\beta_{y_j}v_j
                      \ge h_D(\nu_D(y_j))-C/k .
$$
The limiting incidence at the stationary point has $\beta>0$. This contradicts (2) and proves (1). $\square$

**What worked.** The average Laplacian of the rival graph controls a whole tangent-plane test because the graph after subtracting its tangent is nonnegative and subharmonic. Equation (11) identifies the matrix that appears in the Schur complement. This excludes all focal reversals at once, including ones that would leave the determinant sign unchanged.

**Limits.** The host is fixed and the frequency threshold is not explicit. Convexity of the competitor provides the common support plane, the first graph, the pressure bound and the positive semidefinite normal derivative. These steps do not directly cover arbitrary sound-soft competitors. The [checks](check_support_hyperplane.py) concern the matrix identities, the signature issue and the dimension factors.
