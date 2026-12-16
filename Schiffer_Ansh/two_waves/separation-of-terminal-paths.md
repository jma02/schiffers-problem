# How far apart must the paths for a limiting pair be?

Fix a bounded nonempty planar $C^2$ sound-soft obstacle $D$ with connected exterior and $k>0$. Consider pairs of distinct incident directions chosen before measurement for which a single other admissible obstacle gives the same two full complex far fields. Suppose distinct such pairs converge. Allow opposite directions and even a common limiting direction. The competitors may change and may have arbitrarily many components.

The [finite-limit argument](finitely-many-limiting-directions.md) supplies a fixed changed component and a strip of paths from its rim. An open part of the strip is reached by a holomorphic graph $z=Z(w)$. Here $z$ is in the material of $D$, $\bar w$ is in the true exterior, and $Z$ is injective on the reached strip. There is a positive measure set of path labels with finite stops. We use the good finite stops of that argument, for which the contact conclusions and the [first derivative test](four-real-equations-at-a-limiting-pair.md) hold. Use the **same sequence, limit pair and strip** throughout. The points on the graph before the stops are not assumed to be contacts.

We give two restrictions. First, at a single stop a rank condition below forces a complex line in the first derivative test. Second, on a whole strip the second derivatives force quantitative separation even without that rank condition. In particular, if the stopping time is locally Lipschitz on an interval of finite stops, the two quadratic forms must be multiples of **one real square** at almost every rank-two stop there, allowing both forms zero. The [earlier dependence test](dependent-quadratics-at-limiting-pairs.md) allowed multiples of a nonsingular quadratic. The separation result also applies to much rougher stopping times.

## 1. Quantities at a stop

Use the two limiting complex fields, replacing the second by the angular derivative of the first when the directions coalesce. Take their four real parts and imaginary parts as a real column. We recall the formulas of the [quadratic test](quadratic-test-for-limiting-pairs.md). Put $p=k^2/4$ and $J(x,y)=\sum_{m\ge0}(-pxy)^m/(m!)^2$. Start with an anchored edge $A(w)$ at $z_0$ on the rim and let $P(x,y)$ denote the column of histories, functions of two independent trial variables. Along the graph
$$
 dP(x,y)=\mu J(x-z,y-w)\,dw,\qquad
 \mu=A'(w)-P_y(z_0,w).                                             \tag{1}
$$
At each endpoint put
$$
 \begin{aligned}
 C&=(P_x+\overline{P_y})(z,\bar z),&
 B&=(P_{xx}+\overline{P_{yy}})(z,\bar z),&
 H&=A''(w)-P_{yy}(z_0,w),\\
 M(\xi,\eta)&=\Re(C\xi+\mu\eta),&
 R&=\Re P(z,\bar z).
 \end{aligned}
$$
In this notation the bars in the first two expressions conjugate the evaluated columns. Regard the velocity $(\xi,\eta)$ of $(z,w)$ as a real vector of length four. At a good stop $R=0$ and $\operatorname{rank} M\le2$ by the first derivative test.

At rank two write $L=\ker M$ and $\pi$ for projection to the quotient by the image of $M$. Define
$$
 \mathcal B(v,u)=\pi\Re(B\xi\xi'+H\eta\eta'),\quad
     v=(\xi,\eta)\in\mathbb C^2,\quad u=(\xi',\eta')\in L.             \tag{2}
$$
The two quadratic forms are the components of $\mathcal B(u,u)$ in a basis of the quotient. We test the linear map $v\mapsto\mathcal B(v,\cdot)$ for injectivity on either $L$ or all of $\mathbb C^2$ over the reals. The former says the forms have no common nonzero vector in the kernels of their symmetric matrices. A common zero of the quadratic polynomials alone does not violate this condition.

Histories on neighboring paths can always use the same anchor by starting with one short rim interval and including the initial rim segments. On overlaps they agree by analytic continuation of (1). In more detail, the reached strip in path coordinates is the region below a lower semicontinuous stopping time. Two nearby paths and a cross segment strictly below all intervening stops bound a compact part of this strip together with their starts. Continuation around this part is consistent. Indeed $A$ continues there from the anchored exterior edge, and (1) is a linear holomorphic differential equation in the Banach space of columns on a fixed sufficiently large closed bidisk, using interior derivative evaluation. Cauchy estimates give bounded operators locally. One may equivalently subdivide the compact homotopy into small charts and use uniqueness. Endpoint values are limits along the two paths. These facts let us compare the actual histories by a short path connecting their tails.

## 2. A pointwise restriction from the cubic test

**Proposition.** Suppose (2) is injective on all four real coordinates at a rank-two stop. If $\Re\mu,\Im\mu$ are independent, then for some complex number $a\ne0$,
$$
                              L=\{(\xi,a\xi):\xi\in\mathbb C\}.       \tag{3}
$$
Thus the real linear map from the first coordinate to the second cannot have any conjugate-linear part.

**Proof.** By the dependence test the two forms on $L$ are dependent. Their span is one-dimensional, generated by a nonsingular quadratic by injectivity on $L$. Choose a real row $\ell$ annihilating $\operatorname{im}M$ and the values of (2) on $L\times L$, nonzero on the quotient. Put $B_0=\ell B$, $H_0=\ell H$. The scalar form
$$
             b(v,u)=\Re(B_0\xi\xi'+H_0\eta\eta')
$$
is zero on $L\times L$. The map $v\mapsto b(v,\cdot)|_L$ has rank two, because the other scalar row of (2) contributes at most two ranks. Both coefficients must be nonzero. If just one is nonzero the projection of $L$ on that coordinate is totally isotropic for a nondegenerate real form on a plane, hence has dimension at most one. This gives rank at most one. Thus $b$ is nonsingular on the ambient four-space and $L^{\perp_b}=L$. Both coordinate projections of $L$ are invertible. Indeed the first is so by the hypothesis on $\mu$ and the second must have rank two to cancel the nonsingular first form on $L$.

Use the first coordinate as two real parameters, eliminating the second coordinate by the two pivot rows of $M$. Denote the lifted velocities including (1) by $H_1,H_2$, and their coordinate parts by $q_i=(\xi_i,\eta_i)$ with $\xi_1=1,\xi_2=i$. Write $V=[H_1,H_2]$ for the commutator in this order and $v_0$ for its coordinate part. At the endpoint the [cubic test, equation (3)](cubic-test-at-a-limiting-pair.md) gives
$$
                         V(\ell M q_i)=0\qquad(i=1,2).               \tag{4}
$$
Indeed $\ell M q_i$ is exactly a constant combination of the two residual components there and nearby, since the pivot rows on $q_i$ vanish identically. The chosen row kills the common quadratic.

The history part of $V$ is the lift of $v_0$ plus
$$
               -\mu J_x(x-z,y-w)(\xi_1\eta_2-\xi_2\eta_1).
$$
This follows by differentiating (1). Contributions from $d\mu$ cancel because $d\mu=(H+p(z_0-z)\mu)\,dw$. This extra history term changes the columns of $M$ only by real combinations of $\Re\mu,\Im\mu$, killed by $\ell$. The derivative of $q_i$ in (4) also drops out. The remaining derivative is $b(v_0,q_i)$ by the matrix derivative formula (6) in the quadratic test. Thus $v_0\in L$. Its first coordinate is zero, so $v_0=0$.

Finally apply $V$ to $R$. Both first derivatives along $H_i$ are zero at the endpoint, but their commutator must be checked separately. On the two **pivot rows**, $H_i R=M q_i=0$ identically, so $V R=0$ there. Using $v_0=0$ and the extra history term gives on those rows
$$
           0=p\Re\{\mu(\bar z-w)(\xi_1\eta_2-\xi_2\eta_1)\}.
$$
The pivot rows are invertible on the real $\mu$ columns, and $\bar z\ne w$ since the two physical points are inside and outside $D$. Hence $\eta_2=i\eta_1$, proving (3).

## 3. Comparing two stops

Fix a good stop $A_0$ with rank two. Let a second good stop $A_1$ be joined to it by a path on the reached graph, allowing the endpoints by limits. Require that the histories agree with continuation along this connector. Write $l_z,l_w$ for the lengths of its two coordinate paths, $l=l_z+l_w$ and
$$
                         d=|\Delta z|+|\Delta w|
$$
for the sum of the endpoint displacements. Take $l$ sufficiently small depending on the first state.

**Theorem.** The following estimates hold, with constants depending on the first state and its edge neighborhood.
$$
 \begin{array}{ll}
 d\le C l_w l & \text{if (2) is injective on } L,\\[2mm]
 d\le C l_w^2 l & \text{if (2) is injective on all four real coordinates}.
 \end{array}                                                       \tag{5}
$$
There is no assumption on the second stop beyond the first derivative test and the common continuation. In particular its quadratic forms are not used.

**Proof.** All unmarked coefficients are at $A_0$. The exterior edge is analytic near $w(A_0)$. Equation (1) keeps $P$ uniformly bounded for small $l$ by Gronwall on the fixed bidisk, and its variation is $O(l_w)$. It gives the norm estimate
$$
 \Delta P=\mu J(x-z,y-w)\Delta w+O(l_w l).
$$
The estimate holds also for the required evaluation derivatives on a smaller bidisk. The kernel arguments on the right use the first endpoint. Taylor expansion of $R$ at the two stops gives
$$
                     M(\Delta z,\Delta w)=O(d^2+l_w l).             \tag{6}
$$
Here $J(0,\bar z-w)=1$.

There is an extra order of accuracy after applying $\pi$, extended complex linearly to columns. Thus $\pi\mu=0$. Along the path, with displacement $w'-w$ from the start, the exact differential for $\mu$ in Section 2 gives
$$
                   \pi\mu(w')=\pi H(w'-w)+O(l_w^2).
$$
Indeed $A''-P_{yy}(z_0,\cdot)$ varies by $O(l_w)$ and $\pi\mu$ stays $O(l_w)$, even when the $z$ variation is larger. In (1) freeze $J$ at the start at cost $O(l_w^2 l)$ after projection. Integrating the linear term gives
$$
                \pi\Delta P=\tfrac12\pi H J(x-z,y-w)(\Delta w)^2
                                      +O(l_w^2 l).                 \tag{7}
$$
In particular this norm is $O(d^2+l_w^2 l)$, including the interior evaluation derivatives. The same estimates apply after conjugation using the real projection. Expanding the columns of $M$ now gives for arbitrary unit $u=(\xi',\eta')$
$$
     \pi\Delta M\,u=
           \pi\Re(B\,\Delta z\,\xi'+H\,\Delta w\,\eta')
                            +O(d^2+l_w^2 l).                       \tag{8}
$$
The mixed derivative in $C$ vanishes at the first endpoint because $P_{xy}=-pP$ and $R=0$. In particular $\|\pi\Delta M\|\le C(d+l_w^2 l)$ whereas $\|\Delta M\|=O(l)$.

The second matrix has rank two for small $l$, by persistence of a minor and the first derivative test. Each unit $u\in L$ is within $O(l)$ of a vector $u_1$ in its kernel, by solving on the two pivot columns. Since $\pi M=0$, $\pi\Delta M\,u_1=0$, so (8) implies
$$
                \|\mathcal B((\Delta z,\Delta w),\cdot)\|
                                     \le C(dl+l_w^2 l).            \tag{9}
$$
Full injectivity gives the second estimate in (5) by absorption. For injectivity on $L$, combine (9) with (6), since the combined linear map with first component $M$ is injective on the ambient space. This proves the first estimate.

## 4. Consequences for the strip of paths

Use smooth regular strip coordinates $(x,t)$ in the $w$ plane, with $x$ labeling the paths and $t$ increasing along them, in a bounded coordinate rectangle about a finite stop. In this section $x,t$ are real parameters, not the trial variables of (1). Write $\tau(x)$ for the stopping time, allowing infinite times. The reached part is $t<\tau(x)$. Use the same fixed strip and initial choices as in Section 1.

For two labels $x,x'$ define
$$
 r=|x-x'|,\qquad
 h=r+\max(\tau(x),\tau(x'))-\inf_{y\ \mathrm{between}\ x,x'}\tau(y),
                                                                    \tag{10}
$$
including the endpoints in the infimum. This counts premature stops between the two paths. A small difference of the two endpoint times by itself does not control $h$.

**Corollary.** The good finite stops are covered up to a null set of labels by countably many sets $E_j$ with the following property. Fix $x\in E_j$ at a rank-two stop and let distinct $x'\to x$ belong to the same $E_j$. Then
$$
 \begin{array}{ll}
 h/r^{2/3}\longrightarrow\infty
         &\text{if (2) is injective on } L,\\[1mm]
 h/r^{2/5}\longrightarrow\infty
         &\text{if (2) is injective on all four coordinates}.
 \end{array}                                                       \tag{11}
$$
In particular, if $\tau$ is locally Hölder with exponent at least $2/3$ on an open interval of finite stops, the forms at almost every good rank-two stop there have a common nonzero vector in their matrix kernels. In a real basis starting with that vector they are both multiples of the square of the second coordinate. At exponent at least $2/5$ full injectivity is already impossible almost everywhere. These are deterministic necessary conditions for an accumulating pair, using arclength measure only on the auxiliary path labels.

**Proof.** Write $Z(x,t)$ for the physical projection in the strip and put
$$
             e=|\partial_t Z|^2+|\partial_x Z|^2
$$
on the reached part, zero elsewhere. On the rectangle $e$ is integrable by injectivity, bounded image area, conformality and the regular change of coordinates. Work with smaller rectangles covering the finite stops so the coordinate estimates are uniform and there is room below the ends.

The slice integrals $E(x)=\int e(x,t)\,dt$ are finite for almost all labels. At Lebesgue points of this integrable function,
$$
                     \int_{[x,x']} E(y)\,dy=O_x(r)                 \tag{12}
$$
using the interval irrespective of order. By absolute continuity on each such slice, its integral on any subinterval of length at most $\delta$ tends to zero uniformly over the subinterval as $\delta\downarrow0$. This convergence can be made uniform on countably many sets covering almost all labels, by Egorov's theorem applied to the suprema at $\delta=1/m$ using rational subintervals. Intersect with the good finite stops and the Lebesgue points. These are the sets in the assertion.

It suffices to treat sequences with $h\to0$. Put $b=\inf_{[x,x']}\tau$. Join the two tails by descending to a height in $(b-2h,b-h)$, crossing horizontally and going back up. The full horizontal segment lies inside the reached strip. Choose its height by averaging (12) over this interval of length $h$. Cauchy-Schwarz gives horizontal $z$ length at most $C_x r/\sqrt h$. Both vertical pieces together have $z$ length $o(\sqrt h)$ by uniform absolute continuity and Cauchy-Schwarz, since each has parameter length at most $3h$. Thus
$$
             l_w=O(h),\qquad l_z=o(\sqrt h)+O_x(r/\sqrt h),
                     \qquad d\ge c r .                            \tag{13}
$$
The last inequality uses the local smooth inverse of the strip coordinates in the $w$ plane. The histories are consistent by Section 1. Applying the first estimate of (5) gives
$$
                      c r\le o(h^{3/2})+O_x(r\sqrt h).
$$
The last term is absorbed. The second estimate gives instead $c r\le o(h^{5/2})+O_x(r h^{3/2})$. These prove (11). Isolated points of each $E_j$ are countable. On an interval with the stated Hölder bound, (10) contradicts the corresponding limit at every nonisolated point satisfying the injectivity assumption. This proves the corollary.

**What worked.** Comparing the rank constraints at two different stops gives an estimate on the actual endpoint displacements. The first change of the history disappears after projection and its next term integrates to a squared displacement, giving the stronger exponent. The single-stop calculation uses the commutator in the earlier cubic test to rule out a conjugate-linear term.

**Where this stops.** The stopping time of a general strip can have arbitrarily early intervening stops. No Hölder estimate for it is assumed in (5) or (11), and none has been proved for general scatterers. Degenerate matrices are still possible, and these arguments concern accumulation, so an isolated pair matching the two prescribed patterns is not excluded.

[Checks](check_terminal_paths.py) cover the real linear algebra, the commutator and the orders in the path estimates.
