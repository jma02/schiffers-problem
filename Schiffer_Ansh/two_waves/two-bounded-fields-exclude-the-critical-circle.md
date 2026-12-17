# Two bounded fields exclude the critical circle, including opposite incidence

In the plane take $k=1$ by scaling. Let $a<b$ be the [crossing of angular orders 1 and 20](two-prescribed-annulus.md). Compare the sound-soft configurations
$$
                 K_n\cup C_n,\qquad W_n\cup C_n
$$
in a fixed ball, using closed material with $C^2$ boundary and connected exteriors. The boundaries of $K_n,W_n$ are radial graphs tending in $C^2$ to the circles of radii $a,b$, respectively. The common material $C_n$ is disjoint from $W_n$. Allow the two distinct prescribed directions to vary with $n$.

**Theorem 1.** Suppose $C_n$ admits cutoffs equal to one on the material, tending to zero in $L^2(\mathbb R^2)$ and bounded in $H^1(\mathbb R^2)$. For all sufficiently large $n$ at least one full complex far field distinguishes the two obstacles. This includes **exactly opposite** directions, even if both observed patterns tend to zero. No uniform clearance from $W_n$ is required.

In particular this holds for arbitrary clustering in a covering by disks with
$$
     \max_j r_{nj}\to0,\qquad
                \sup_n\sum_j \frac{1}{\log(1/r_{nj})}<\infty
$$
by the [cutoff proof](bounded-energy-cutoffs-for-surrounding-obstacles.md). This removes the possible exception in (2) there. The argument also applies under the [local capacity condition](common-material-up-to-the-outer-wall.md) without any extra hypothesis about the distribution at the critical circle.

**Theorem 2.** In place of any cutoff or capacity condition, assume $C_n$ stays in $|x|\ge b+\delta_0$ for some fixed $\delta_0>0$. Suppose both patterns match. Let $H_n$ be the real span of the four real and imaginary parts of the smaller obstacle's total fields. Use the norm on the gap $\Omega_n=\operatorname{int}W_n\setminus K_n$. There cannot be real subspaces $L_n\subset H_n$ of dimension two, even on a subsequence, satisfying for every fixed disk $D$
$$
             \|u\|_{L^2(D)}\le M_D\|u\|_{L^2(\Omega_n)}
                                      \qquad (u\in L_n).             \tag{1}
$$
Use zero extensions on the material. Thus a sequence of matches under fixed clearance would require at least three of the four singular values of restriction from the gap norm to a sufficiently large fixed disk to diverge. For this last statement take the disk strictly larger than the enclosing ball. A bound there for two rows suffices in the proof below, since all the local estimates use disks strictly inside it.

The difficulty is at $p=b^2/a$. The second coordinate $v=b^2/z$ of the continued circular outer zero meets the conjugated inner boundary there. After this meeting the continuation uses a new coordinate $I$ which must stay on the fluid side of the inner boundary. Large gradients can turn $I$ back on a straight path. We construct paths using a real vector field determined by the **two bounded rows only**. Two such paths suffice.

## 1. The data before reaching the circle

Assume agreement and pass to subsequences. Put $\lambda=a/b$. We recall the precise inputs from the earlier proofs.

* The four real rows are independent on the gap, including for opposite incidence, by [real independence](two-prescribed-annulus.md), Section 2. Orthonormalize in the gap beginning with two rows satisfying (1). Under the hypotheses of Theorem 1 use the two quadratures of the first measured wave, by Section 3 of the cutoff proof or the local capacity proof. Denote the column by $U_n$, and its first two rows by $G_n$. All four vanish also on $\partial W_n$ by exterior uniqueness. In the gap they converge on a subsequence to an invertible real recombination $U^*$ of
$$
     Z_j(r)\cos(j\theta),\quad Z_j(r)\sin(j\theta),\qquad j=1,20 ,
$$
where the real radial Bessel combinations vanish simply at $a,b$. There is $C^1$ convergence up to the two edges from the gap side by [gap compactness](local-field-growth-at-the-nearest-component.md), Section 1. Write $G^*$ for the corresponding two rows, continued by these formulas.
* In a Hausdorff limit of the common material the first hit on a ray has radius $p$ except for finitely many ray angles. For Theorem 1 this is Section 4 of the cutoff proof or Section 3 of the local capacity proof linked above. For Theorem 2 use Sections 1–3 of the [two-row proof](two-bounded-rows-near-the-crossing.md). Those sections only require two independent bounded rows, except for excluding a passage from the gap to infinity. For that step use the original first complex wave. On compact parts of any such passage it is bounded by the [fluid disk estimate](planar-doubling-along-fluid-paths.md) starting in the far exterior. Its coefficients in the gap basis are bounded because on any compact subannulus of positive width the limiting Gram matrix is positive definite. Its limit therefore continues a decaying combination of circular modes to infinity, impossible for a plane wave with outgoing correction. This also excludes an empty limiting array. This argument uses no bound on the two selected rows outside the enclosing disk enlarged by an arbitrarily small fixed amount.
* On a closed interval avoiding the exceptional angles and the finite determinant exceptions of the two-row proof, there is compact clear access along the rays to each fixed radius strictly before $p$, starting in the gap. All four rows, their characteristic integrals and the outer zero converge on those compact pieces by Section 2 of that proof. The two controlled rows have uniform local $H^1$ and sup bounds near the circle by testing with a cutoff squared times the field and the mean inequality for the zero extension of its absolute value.

Select a point on this circle as follows. In the signed basis let $G^*=\sum_m T_m Z_{|m|}(r)e^{im\theta}$, $m=1,-1,20,-20$. At the ray of angle $\theta$ write
$$
 A=\sum_m T_m Z'_{|m|}(a)e^{im\theta},\quad
 B=\sum_m T_m Z'_{|m|}(b)\lambda^{-m} e^{im\theta},\quad
 V=G^*(p,\theta).
$$
By [the angular sign calculation](crossing-a-periodic-layer-at-the-critical-radius.md), Section 1, there is an open interval where
$$
 \det(A,B)\ne0,\quad \det(V,B)\ne0,\qquad
 V=\alpha A+\beta B,\qquad \Re(\alpha+\lambda\beta)>0.               \tag{2}
$$
That calculation is for any rank-two choice of real rows and involves no symmetry of the material. Choose a point in this interval outside the finite exceptions. Rotate it to the positive real point $p$, absorbing the phases into $T_m$. By a fixed real row change arrange $V_1>0$. We may shrink to a short patch with strict margins throughout.

## 2. Equations for following the zeros

Here and below $z=x+iy$, $\partial_z=(\partial_x-i\partial_y)/2$ and $v$ is an independent complex variable. We recall the characteristic integral formulas to specify which coefficients have uniform Lipschitz bounds. Suppress $n$ in local equations. With fixed anchor $c$ in the gap in the chosen sector, write the complexified column as
$$
 \Phi(z,v)=(P^z+Q^v)(z,v),\quad
 dP^z=J_{z,\bar c}\,\omega,\qquad dQ^v=J_{c,v}\,\zeta ,
 \qquad J_{u,w}(X,Y)=\sum_{l\ge0}\frac{(-(X-u)(Y-w)/4)^l}{(l!)^2}.
$$
Here $\omega=\Phi_z(z,\bar c)\,dz$ and initially $\zeta=\Phi_v(c,v)\,dv$. The integrals start with half the anchor value times $J_{c,\bar c}$ each. Use the sup norm of the trial functions of $(X,Y)$ on a fixed closed bidisk with room about all evaluations. Subscripts $X,Y$ differentiate only the trial arguments. On physical access with its conjugate path,
$$
         \omega/dz=\partial_z U-C,\qquad
         C=P_X^z(z,\bar z)+\overline{P_Y^z(z,\bar z)} .               \tag{3}
$$
The $Q^v$ used for a zero is generally on a different path. These formulas follow by integration of $\Phi_{zv}=-\Phi/4$, as in [the characteristic calculation](a-forced-circle-at-the-crossing.md), Section 2. For each configuration the anchored horizontal derivatives continue along every fluid path, for instance by continuing the logarithms of the single layer on that path. The zero identities initially hold by holomorphic uniqueness from the outer arc.

Before $\bar v$ reaches the inner graph the vertical data are known on the gap side up to that edge. Write
$$
   A_o=(P_X^z+Q_X^v)(z,v),\qquad D_o=(P_Y^z+Q_Y^v)(z,v).
$$
Differentiating the outer zero gives
$$
             \omega=-A_o\,dz-(D_o+\Phi_v(c,v))\,dv.                \tag{4}
$$
At contact start a second zero $(I,v)$ with $I=\bar v$ initially. Put
$$
 A_i=(P_X^I+Q_X^v)(I,v)+\Phi_z(I,\bar c),\qquad
 D_i=(P_Y^I+Q_Y^v)(I,v),\qquad D=D_i-D_o .
$$
The known $P^I$ here is on the gap side of the inner wall. Eliminating the vertical increment between the two differentiated zeros gives
$$
 \omega=-A_o\,dz+A_i\,dI+D\,dv,\qquad
                  \zeta=-A_i\,dI-D_i\,dv .                        \tag{5}
$$
Use a subscript $G$ to retain just the first two rows of any column. At the reference point $z=p,\ I=v=a$,
$$
   (A_i)_G=A/2,\qquad D_G=(A-B/\lambda)/2,\qquad
        H_*=\det(A/2,(A-B/\lambda)/2)\ne0 .                        \tag{6}
$$
The precontact outer vertical derivative in the two rows is $B/(2\lambda)$. The reference derivatives are $I'=\lambda^2,\ v'=-\lambda^2$. These identities follow by differentiating the circular modes in independent coordinates.

In a small fixed neighborhood of the reference positions and integrals, (3) and an invertible minor in (4) or (5) give
$$
 |dP^z|+|dQ^v|+|dv|+|dI|+|dU|\le C_0(1+|\nabla G|)\,|dz|,           \tag{7}
$$
omitting $I$ before contact. Indeed the first two rows determine the moving coordinates, after which all increments are determined. The last two rows are the actual fields by holomorphic continuation of the common zero identities. In (5) **the numerator**
$$
       \det\big(\partial_z G-C_G+(A_o)_G,D_G\big)                 \tag{8}
$$
for $I'$ is affine in $\partial_z G$. Its coefficients are uniformly Lipschitz in position and in the integral data, including $I$ on the closed fluid side. Trial derivatives are bounded linear evaluations on smaller bidisks. The earlier $P^I$ has bounded first derivative up to the inner edge by gap convergence, and points on that side can be joined there by paths of length at most a fixed multiple of their distance. The anchored derivative $\Phi_z(I,\bar c)$ enters only the **denominator** $\det((A_i)_G,D_G)$, where we use just uniform closeness to the reference. No second derivative bound up to the moving inner wall is used.

## 3. Reaching the inner edge on a full arc

We prove that in a fixed smaller patch the precontact zero can be followed to the inner edge on a whole graph
$$
              z=\psi_n(y)+iy,\qquad
              \psi_n(y)\longrightarrow\sqrt{p^2-y^2}
                                           \quad\text{in }C^1 .   \tag{9}
$$
The graph is in the fluid for each large $n$. On and to the left of it in the patch the characteristic data for all four rows converge, and the first derivatives of the two controlled physical rows converge to the circular ones. This step has to precede the choice of paths on the other side.

Use $v$ as independent variable with $\bar v$ on the gap side. In the patch write its edge as $\Re v=f_n(\Im v)$ with small slope, converging in $C^2$ to the corresponding circular graph. Start with the inverse outer root $z=Z(v)$ close to $b^2/v$ on a compact clear strip a small fixed distance inside the gap in the $v$ variable. This inverse exists there by Section 1 and the simple reference root. Advance toward the edge as long as
$$
                 |\partial_z G(z)-\partial_z G^*(z)|<\eta          \tag{10}
$$
for a small fixed $\eta$. In fact (10) keeps the inverse regular: in one fixed row the outer horizontal derivative is nonzero at the reference and the vertical derivative is nonzero as well. Equations (3)–(4) determine $Z'$ and the increments. On short lines $\Im v=\mathrm{constant}$ the data stay in the reference neighborhood by the bounded derivatives, starting sufficiently close. The derivative $Z'$ stays arbitrarily close to $-1/\lambda^2$ by choosing the patch and $\eta$ small. In particular $G_1$ stays positive with fixed margin since the physical derivatives are bounded and its initial value is positive. No material can be met there.

Here is a precise way to localize a first failure of (10). Use a narrow strip $|\Im v|\le l$, $0\le\Re v-f_n(\Im v)\le d$, with $d$ small compared to $l$. Fill it from the top down to the graphs
$$
          \Re v-f_n(\Im v)=s+\chi(\Im v),\qquad s\downarrow0 ,
$$
where $\chi$ is smooth, zero for $|\Im v|\le l/3$, equal to $d/3$ for $|\Im v|\ge 2l/3$, between these values and of slope $O(d/l)$. Start at $s=d/3$ and include everything between the graph and the top. The initial strip and the side ends have compact clear access by the choice of angles. Local inverse roots agree by uniqueness, starting with the germ on the initial strip and continuing on the horizontal segments. For each fixed configuration, at a stopping graph the values and integrals have limits by their bounded derivatives. The uniform positive first row excludes a physical boundary there. The inverse theorem and compactness therefore continue the filling unless (10) reaches equality or the target edge is attained. At the target use one-sided limits. The other zero identities persist by analytic uniqueness. The maps are injective on the filled sets: these strips admit joining paths of length at most a fixed multiple of endpoint distance, by straightening the two graphs using the thickness between $d/3$ and $d$. Integrate the bound on $Z'+1/\lambda^2$ along such paths.

Suppose there is a first equality for a subsequence. Write $q_n$ for its physical point. Its $v$ coordinate must tend to the limiting edge by convergence on compact clear pieces. The position, values and integral data there converge to the references at a limiting point $q$ of the critical arc. Indeed use compact convergence first at fixed positive distance from the limiting edge, then the uniform bounds on the remaining increments. The same conclusion holds for sequences stopping short of that edge at distances tending to zero.

**A cone estimate.** Given a sufficiently small numerical $\epsilon>0$, we can take the patch, $d/l$ and $\eta$ so small that in a fixed disk about $q_n$ all material points $w$ satisfy
$$
                   \Re(w-q_n)\ge-\epsilon |w-q_n| .               \tag{11}
$$
On the complementary cone the gradients of $G_n$ are bounded. Indeed the filled strip contains the cone pointing to increasing $\Re v$ with arbitrarily small angular loss from a half-plane, truncated at a fixed small radius about the stopping point. This uses the small slopes, the fixed distance from the strip ends and the lower thickness bound. Under $Z$ its directions change from those of multiplication by $-1/\lambda^2$ by arbitrarily little, and lengths are comparable. To see the inclusion, the images of the two bounding rays avoid the narrower cone and the image of the circular end stays a fixed distance away. Injectivity and the image of the center ray then give the inclusion by connectedness. Constants depending on the final patch size are allowed below.

We show at $q_n$ that
$$
       \partial_z(G_n-G^*)(q_n)=E_n G^*(q)+o(1)                   \tag{12}
$$
for bounded complex scalars $E_n$. We supply the details because a tangent disk with a fixed radius is unavailable. Write $u_0=G_1$ and $u$ for either controlled row. On a small fixed neighborhood there are measures $\nu_u=(\Delta+1)u$ of the zero extensions, with
$$
       \mu=\nu_{u_0}\ge0,\qquad |d\nu_u|\le C\,d\mu,\qquad
       u(x)=h_u(x)+\frac1{2\pi}\int\log|x-w|\,d\nu_u(w).           \tag{13}
$$
The integrals are restricted to a slightly larger fixed disk, masses are bounded, and the $h_u$ have uniformly equicontinuous bounded gradients. As in [the local comparison](local-field-growth-at-the-nearest-component.md), Section 2, a circle about $q$ with radius in a fixed small interval has arbitrarily small oscillation of $u_0$ by integrating angular energy over a sufficiently long logarithmic interval. At its leftmost point $u_0$ is uniformly positive by compact access. Comparison on the enclosed fluid with zero material traces gives positivity and domination of normal derivatives. A cutoff gives the mass bound and the remainders have bounded Laplacians and local $L^2$ norms, giving the asserted gradient bounds.

Put $\gamma=3/4$. Uniformly for small radii,
$$
                    \mu(B_r(q_n))\le C r^\gamma .                \tag{14}
$$
In fact evaluate the negative horizontal derivative at $q_n-2r$. Its logarithmic kernel without the constant is
$$
               \frac{\Re(w-q_n)+2r}{|w-q_n+2r|^2}.
$$
On $|w-q_n|\le r$ this is at least $1/(9r)$. Where it is negative in (11) it is bounded below by $-4\epsilon/|w-q_n|$ for $\epsilon<1/2$. The derivative is bounded by the filled cone. Thus for $r<r_0$ the mass $M(r)=\mu(B_r(q_n))$ satisfies
$$
      M(r)\le Cr+C_1\epsilon\sum_{j\ge0}2^{-j}M(2^{j+1}r)
$$
with $C_1$ numerical, using the fixed total mass away from the cone patch. Take the supremum of $M(r)/r^\gamma$, using the fixed mass bound for $r\ge r_0$. It is finite for each $n$ since $q_n$ lies in the fluid. Choose $\epsilon$ so $C_1\epsilon\,2^\gamma\sum_{j\ge0}2^{-j(1-\gamma)}<1/2$ and absorb to obtain (14).

For each small $r$ some circle about $q_n$ of radius in $[r,2r]$ has $|u(x)-u(q_n)|\le Cr^\gamma$ simultaneously for the two rows. For sources within $4r$ subtract the common $\log r$ from both kernels. At the center use (14) in dyadic shells. On the circle average the supremum of the absolute scaled logarithm over the choice of radius, using the uniform integrability of $|\log|t-s||$ on $1<t<2$ for $0\le s\le4$. For farther sources sum $Cr/|w-q_n|$ against (14). With $\ell=u(q_n)/u_0(q_n)$ comparison on this circle now gives
$$
                |\nu_{u-\ell u_0}|(B_r(q_n))\le Cr^{2\gamma}.
$$
Indeed $u_0$ is bounded below there, so compare both signs with $Cr^\gamma u_0$ and pass to boundary derivatives. Subtract gradients of (13) for this difference at $q_n$ and $q_n-h$ with small fixed $h>0$. Within $4h$ the kernel at the first point costs $O(h^{2\gamma-1})$ by dyadic summation and at the second the same by (11) and clearance at least $h/2$. Outside use $Ch/|w-q_n|^2$ and sum to get $O(h^{2\gamma-1})+O(h)$. The smooth terms have a common modulus. Let $n\to\infty$ and then $h\downarrow0$, using compact convergence at the earlier point. This proves (12).

At the stopping point subtract the reference differentiated zero (4) using (3). All trial evaluations and the known vertical derivatives converge up to the inner edge. Thus any limiting derivative error in (12) is a complex multiple of the outer vertical derivative, which in ray coordinates is $B/(2\lambda)$. The rotation changes only scalar factors. By (2) the error must vanish. This contradicts equality in (10).

The argument works for every smaller positive threshold on the same final patch, using compact convergence on the starting strip. Hence the derivatives converge uniformly there up to the moving edge. Mapping the central part of the edge back by $Z$ gives (9), since the limiting map is $b^2/v$ with nonzero derivative. On a smaller patch its inner side is covered up to the graph, and all the asserted data converge by (3)–(4). For the uniform convergence of the integral data, take a compact inner strip first and then use the derivative bound across the remaining arbitrarily thin strip. In particular the data $P^z,Q^v,z,v,I=\bar v$ along (9) have uniform Lipschitz bounds in $y$.

## 4. Paths from the graph

Use (9) in coordinates $z=x+iy$ in a fixed small rectangle. Put $r=x-\psi_n(y)$, positive on the side yet to be crossed. Shrink the rectangle throughout so the reference directions are close to the positive real ray. Define complex functions $b_0,b_1,b_2$ of $y$ by evaluating the coefficients of (8) at the starting data on the graph at height $y$:
$$
 b_0(y)+b_1(y)\xi_1+b_2(y)\xi_2
       =\det\big(\xi-C_G+(A_o)_G,D_G\big)/H_* ,
           \qquad \xi=(\xi_1,\xi_2)^t .                            \tag{15}
$$
We use the **fixed** denominator in (6). These coefficients are uniformly bounded and Lipschitz by Section 2 and the end of Section 3. For each $n$ they are $C^1$ on the graph by the one-sided formulas for the integrals. Define a single-valued real vector field in the physical fluid, represented by a complex number,
$$
                 F(z)=\overline{b_0(y)+b_1(y)\partial_zG_1(z)
                                           +b_2(y)\partial_zG_2(z)} .
                                                                    \tag{16}
$$
At the central reference point $F=\lambda^2$ by (5)–(6). Consequently on (9) the field crosses toward $r>0$ with $\nabla r\cdot F$ uniformly positive. Moreover
$$
       |F|+|\operatorname{div}F|\le C(1+|\nabla G|) .              \tag{17}
$$
Indeed for a coefficient $b=s+it$ and real field $g$, the real vector representing $\overline{b\partial_z g}$ is
$(s g_x+t g_y,s g_y-t g_x)/2$. The mixed derivatives cancel in the divergence, and $\Delta g=-g$ in the fluid. This is why a pointwise bound on second derivatives of the physical fields is unnecessary.

Start solutions $\dot z=F(z)$ on a fixed closed interval $J$ of the graph strictly inside the rectangle, with $y\in J$ the starting parameter. Use time $\tau$ and put
$$
 S(\tau)=\int_0^\tau(1+|\nabla G(z(t))|^2)\,dt,\qquad
 E(\tau)=\int_0^\tau |F(z(t))|^2\,dt .
$$
Stop at $S(\tau)=\eta_0$ for a sufficiently small fixed $\eta_0$ or at time $T<\eta_0$. All prefixes have $E\le C S$, and
$$
      \int_0^\tau (1+|\nabla G|)|F|\,dt\le\sqrt{2S(\tau)E(\tau)} .          \tag{18}
$$
Thus the physical paths stay inside the patch and $G_1$ stays strictly positive by taking $\eta_0$ small. For each $n$ they stay off the material and exist to the stopping rule by ordinary continuation. They cannot return to the graph by the strict outward sign there.

We show that these **same paths** continue (5) for all four fields. The start from the graph uses [the one-sided construction](passing-the-critical-circle-between-clusters.md), Section 3. Explicitly the inverse root $z=Z(v)$ is known from the gap side with nonzero derivative. Along an inner arc $I$ the data $v=\bar I,z=Z(\bar I)$ satisfy both zero equations. Solve (5) first in $I$, using the actual horizontal germs at $z$ and the known $P^I$ from the gap side. The inverse minor is nonzero there since the minor in (6) is nonzero and $I'$ is close to $\lambda^2$ by (3)–(5) and Section 3. The equations in $I$ are holomorphic inside the fluid side, continuous to its boundary and locally Lipschitz in the state for fixed $n$. Integration on a small one-sided graph patch agrees with the arc data by uniqueness along the arc. The remaining zero identities hold by holomorphic uniqueness from the arc, extending the zero differences there by zero. Local inversion starts our path since both $F$ and $I'$ are close to positive real numbers and the inner normal points into the fluid near the positive real axis. This step requires no uniform radius across the edge.

While the continuation stays in the chosen neighborhood and on that side, (7) and (18) bound its change from the initial data by $C\sqrt{S(\tau)E(\tau)}$. The same bound holds for its difference from the starting data at the **current** height, by the Lipschitz bound on (9) and (18). The denominator in (5) remains close to $H_*$, so (8), (15) and the coefficient bounds in Section 2 give
$$
   I'(z(t))=c(t)\overline{F(z(t))}+e(t),\qquad
   |c(t)-1|\le 1/8,\qquad
   |e(t)|\le C\sqrt{S(t)E(t)}(1+|\nabla G(z(t))|) .               \tag{19}
$$
Here $c(t)=H_*/\det((A_i)_G,D_G)$, and the prime is differentiation in $z$. The last error integrated against $|F|$ up to $\tau$ is bounded by $C S(\tau)E(\tau)$ by (18). Write the inner graph in the $I$ coordinate as $\Re I=g_n(\Im I)$ with $|g_n'|\le1/4$, fluid to the right. Using $\dot I=I'F$ gives
$$
       \Re I(\tau)-g_n(\Im I(\tau))
                    \ge (3/4-C S(\tau))E(\tau)\ge E(\tau)/2 .       \tag{20}
$$
First take the chart and patch small, then choose $\eta_0$ sufficiently small. The path starts transversely, so $E(\tau)>0$ for every positive time. Thus neither a return to the inner edge nor departure from the chart can interrupt the continuation. The bounds extend to the stopping time. In particular **all four physical rows** are bounded on these paths. Estimate (19) controls the integrated error relative to $E$ even when $F$ is very small on part of the path.

## 5. Enough paths pass through

We need paths reaching a positive distance independent of $n$. The flow from $(y,\tau)$ to $z$ is injective on the stopped paths, by uniqueness and the impossibility of a second crossing of the starting graph. Its absolute Jacobian starts at $\nabla r\cdot F$ and is multiplied by $\exp\int_0^\tau\operatorname{div}F(z(t))\,dt$. By (17) and the stopping rule it is uniformly bounded above and below by positive constants. Thus for any nonnegative measurable $f$
$$
       \int_J\int_0^{\tau_{\rm end}(y)} f(z(t))\,dt\,dy
                             \le C\int_{\mathcal R} f(z)\,dx\,dy ,          \tag{21}
$$
where $\mathcal R$ is any measurable region containing the stopped paths. This uses just the ordinary change of variables in the fluid. Until stopping, $0\le r\le C\sqrt{T\eta_0}$ by (18) or by the bound on $E$.

Set $V_j(y)=G_j^*(\sqrt{p^2-y^2}+iy)$ on the patch, $L(y)=V_2(y)/V_1(y)$ and
$$
                           w_n=G_{2,n}-L(y)G_{1,n}.
$$
The sign in (2) implies
$$
       \nabla G_1\cdot F\ge c_1|\nabla G_1|^2-C(1+|\nabla w_n|^2)
                                      \qquad(c_1>0).               \tag{22}
$$
In fact at the central reference the coefficient of $\partial_z G_1$ after this substitution is
$$
     b_1+L b_2
          =\frac{\det(V,D_G)}{V_1 H_*}
          =\frac{2(\alpha+\lambda\beta)}{V_1}.
$$
Its real part remains strictly positive by the choice of patch. The rotated gradient part has zero dot product with $\nabla G_1$. The remaining terms involving $b_0,\nabla L,G_1,\nabla w_n$ give (22) by the sup bound and Young's inequality.

Two limiting estimates on a slightly smaller rectangle containing these paths are
$$
 \begin{aligned}
 &\lim_{h\downarrow0}\limsup_n
        \int_{|r|<h}|\nabla w_n|^2\,dx\,dy=0,\\
 &\lim_{h\downarrow0}\limsup_n
        \sup_{|r|<h}\big(G_{1,n}(x+iy)-V_1(y)\big)\le0 .            \tag{23}
 \end{aligned}
$$
We justify both without assuming continuity of a limit across the material. Take local weak $H^1$ and strong $L^2$ limits of the zero extensions. On the left of the limiting graph they are the circular references. Thus the limit $w$ has zero trace on that graph. In the fluid $(\Delta+1)w_n=-2L'\partial_y G_{1,n}-L''G_{1,n}$ is bounded in $L^2$, and $w_n$ is zero on the material. Testing with $w_n$ times a squared cutoff on a band of width $2h$ and using an additional fixed lateral cutoff bounds the first integral by
$$
         C h^{-2}\int_{|r|<2h}|w_n|^2+C\|w_n\|_{L^2(|r|<2h)}
$$
on the enlarged patch. For fixed $h$ pass to the limit by (9). For $w$, integration along horizontal lines from the zero trace bounds the first term by a constant times the integral of $|\partial_x w|^2$ in that limiting band, tending to zero. This proves the first estimate.

For the second, use any sequence of points approaching the graph, with limit $q$. At a fixed small radius $\rho$, the mean inequality for the zero extensions gives an upper bound for $G_{1,n}$ at the moving points by the disk average of $|G_{1,n}|$ plus $C\rho^2$, since $\Delta|G_{1,n}|\ge-|G_{1,n}|$ and the fields are bounded. Pass to the limit for fixed $\rho$. The mean absolute difference of the limiting first row from its circular value at $q$ on $B_\rho(q)$ tends to zero. Indeed the mean oscillation from the disk average is bounded by $C\|\nabla G_{1,\rm lim}\|_{L^2(B_\rho(q))}$ by the planar Poincaré inequality. This tends to zero and on a fixed fraction of the disk the function is the smooth reference. Its reference value is positive. Letting $\rho\downarrow0$ proves (23).

Integrate (22) on each stopped path. By (9), (23), smoothness of $V_1(y)$ and the displacement bound $C\sqrt{T\eta_0}$, the increase of $G_1$ from its starting value is bounded above by a quantity whose positive part tends uniformly to zero as first $n\to\infty$ and then $T\downarrow0$. By (21) and the first part of (23), the integral of $|\nabla w_n|^2$ in time averaged over starting heights also tends to zero in this order. Since $|\nabla G|^2\le C(1+|\nabla G_1|^2+|\nabla w_n|^2)$, it follows that
$$
             \lim_{T\downarrow0}\limsup_n
                  \int_J S(\tau_{\rm end}(y))\,dy=0 .              \tag{24}
$$
In particular fix $T>0$ so small that for all sufficiently large $n$ at least $3|J|/4$ of the starting heights last until time $T$.

## 6. Enclosing a fixed disk

By (21) with $f=r^{-1/2}$ on $r>0$, its time integral is at most a fixed $M$ on a set of starting heights of measure at least $|J|/2$ lasting until $T$. Here $M$ can be taken as large as necessary. Fix $d>0$ so small that $T/\sqrt{2d}>M$. Each selected path must reach $r=2d$. Choose a level $d_n\in[d,2d]$ on which
$$
              \int |\nabla G_n(\psi_n(y)+d_n+iy)|^2\,dy\le C/d
$$
on the working patch, by the uniform energy bound. Take the ordinary absolutely continuous restrictions of the zero extensions on this graph, available for almost every level. Stop the selected paths at their first hits on it. At the hits,
$$
            d\le C\sqrt{TE},\qquad
            \Re I-g_n(\Im I)\ge c d^2/T
$$
by the displacement estimate and (20). Thus all hits have a uniform margin for continuation, though it may depend on $d,T$.

Two hits sufficiently close in height can be joined along the level while keeping all four fields bounded. Indeed the integral of $1+|\nabla G_n|$ along such an arc of height difference $l$ is at most $C(l+\sqrt{l/d})$. By (7) this preserves the chart and the margin on $I$ starting from the first hit. It also preserves strict positivity of $G_1$, so no material can interrupt the arc. We need no agreement of the continued auxiliary variables from the two paths. Fix a positive allowable height difference and partition the range of hit heights into finitely many intervals shorter than it. By the measure of the selected starting heights, two can be chosen a fixed distance apart at the start and in the same interval at the hits. For example choose more separated starting heights than the number of intervals by taking the required separation sufficiently small. Their paths are disjoint, and the joining arc meets neither path before its endpoint by first hitting.

Complete a simple closed curve by going left from the two starting points in the horizontal direction a small fixed distance to a common level $r=-d'$ and joining them along it. Here $d'>0$ is chosen in the filled part of Section 3. All four fields are bounded on these last three pieces. In $(r,y)$ coordinates, the whole open strip $-d'<r<0$ between the two starting heights lies inside the curve: a horizontal ray to the left from such a point crosses the closing side exactly once. Keep the entire construction inside a disk small enough for comparison with a positive cosine. Both signs of every field are bounded on the closed curve and vanish on any enclosed material. The maximum principle bounds all four throughout the interior.

We check that the enclosed regions contain a **fixed** disk across the limiting graph on a subsequence. The two starting heights have distinct limits after extraction. Extend each stopped path constantly to time $T$. They have uniformly bounded squared speeds in the integral by (18), so they have uniformly convergent subsequences with absolutely continuous limits. Neither limiting path can cover a subarc of the limiting graph. In fact the time spent at $0\le r<h$ is at most $M\sqrt h$ for $h<d$, including after the constant extension. By uniform convergence and (9) the limiting times on the graph have measure zero. Their image in the height coordinate has measure zero by absolute continuity. Choose a height strictly between the limiting starts missed on the graph by both limiting paths. The corresponding graph point has a fixed positive distance from the compact limiting paths, the outer joining levels and the three inner closing pieces. A small fixed disk about it therefore avoids the entire boundary for large $n$ and meets the enclosed inner strip. It lies inside, as required.

This gives four bounded fields on a fixed disk about a first hit of radius $p$. It contradicts the [three-row comparison at the transition](three-rows-at-the-transition.md), Sections 2–3. To specify the use of that proof, select a ray in this disk outside its finitely many projection exceptions for the first three rows. There is compact clear access from the gap to every point strictly before the hit, with convergence by Section 1. A short segment from a point just before the hit to nearest material is inside the disk. The first fixed small gradient change there must be in the direction of the limiting value by the local comparison. Differentiating the two zeros puts it in the span of the two derivative columns, contrary to the independence test (5) in that proof. These steps use only the bounds in the disk, the indicated initial convergence and the gap boundary estimates. In particular no exterior independence of three limiting incident fields is required. This proves both theorems.

**What worked.** The cone estimate lets the inverse zero reach a whole arc with controlled first derivatives. Freezing the numerator in (8) along that arc gives a single-valued vector field with bounded integrated divergence. Its paths keep the new zero coordinate on the correct side. The positive sign in (2) and the vanishing transverse energy in (23) prevent most paths from exhausting the estimate before crossing.

**Limit of the result.** The proof still needs two bounded normalized fields and initial clear access up to the critical circle. It does not address arbitrary central limits or unrestricted surrounding material when even the second best normalized field becomes unbounded.

[Checks](check_crossing_flow.py) test the determinant, divergence, cone estimate and path inequalities. The sign calculation for the specific circular crossing uses the earlier [interval checks](check_periodic_crossing.py). The tests do not prove the continuation or compactness arguments.
