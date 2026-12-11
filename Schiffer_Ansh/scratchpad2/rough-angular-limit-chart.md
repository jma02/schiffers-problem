# A rough Hausdorff limit forces angular escape into a resonant pocket

Fix a bounded planar sound-soft solid \(D\) with one-sided \(C^2\) boundary and connected exterior, and \(k>0\). Write \(D_0\) for any one of its closed Jordan components. For fixed finite \(M,B\), **only finitely many distinct incident directions** admit a matching contained rival \(K\) which changes \(D_0\) and satisfies
\[
 \#\pi_0(K\cap D_0)\le M,\qquad
 \|U_K\|_{L^2(D_0^\circ\setminus K)}\le B .
\]
Here \(U_K\) is the physical complex total at that direction. There is no common boundary atlas, thickness bound, or local connectivity assumption on a limiting solid. One may have no rival material at all in \(D_0\).

In particular, if the component count stays bounded on an infinite sequence of distinct angles, the physical norm must tend to infinity on **each** fixed changed component. On every subsequential material limit there must then be a sealed fluid pocket resonant at \(k^2\). This proves angular finiteness, for example, for buried rivals with bounded component count and nonseparating material limits. It leaves open the amplified case and arbitrary growth of component count. It does not rule out an isolated collision.

The argument uses the [angular trace theorem](../scratchpad/soft-angular-exceptional-rivals.md), the [exterior path and distinguishing pole argument](countable-planar-angular-exceptions.md), and the [rough characteristic edge lemma](rough-characteristic-edge.md). The issue here is to obtain that lemma's chart, including the two different lifts and the bounded moments, from a Hausdorff limit.

## 1. The limiting physical wave

Suppose there are distinct such directions \(d_j\to d_*\). Same-sided contact and analytic nodal continuation as in the [angular proof, §1](countable-planar-angular-exceptions.md) give an analytic rim of \(D_0\) and strictly buried material there. After discarding finitely many angles the erosion is uniform. Indeed choose a fixed thin analytic reflection collar around this rim. At each point immediately inside the rim the [reflected Green pole](countable-planar-angular-exceptions.md) on a short transverse spoke excludes a zero for all incidences. The compact angular trace theorem up to the rim, deleting the rim itself from the joint analytic zero set, leaves finitely many angles with any zero arc in the thinner open inner collar. A rival entering that collar has such an arc at its outermost collar height by equality on the accessible fluid side. This is the local collar argument of the [natural-core theorem, §1](../scratchpad/soft-angular-finite-natural-core.md) and requires only a regular preterminal collar.

Other components may be restored to \(D\) without changing the shell under consideration. Glue the actual field in the shell to the native exterior field along the rim, where their Cauchy traces agree, and use the native exterior elsewhere. Pass to a Hausdorff limit \(L\Subset D_0^\circ\) of \(K_j\cap D_0\), with at most \(M\) connected components, allowing the empty case. The real and imaginary parts on the shell belong to \(H^1_0(D_0^\circ\setminus K_j)\) and satisfy the Dirichlet eigenfunction identity at \(k^2\). Their zero extensions are bounded in \(H^1_0(D_0^\circ)\) by the asserted physical bound. The [planar Mosco theorem and shell argument](near-disk-rival-limits.md) give subsequential weak \(H^1\) and strong \(L^2\) limits in \(H^1_0(D_0^\circ\setminus L)\), solving the equation there. The complement counts for the shell are at most \(M+1\). In the free outer collar these limits agree with the analytic continuation of the \(D\)-field at \(d_*\), by the fixed collar construction.

Use \(V\) for the two real quadratures of this limiting field on the connected fluid accessible from infinity after replacing \(D_0\) by \(L\). They are linearly independent by their incident asymptotics. Let \(\Omega\) be the part of \(D_0^\circ\setminus L\) connected to its rim. Isolated point components of \(L\) have zero capacity, so \(V\) continues regularly through them. We still avoid them in paths used for comparison with \(K_j\).

For later use, if instead the physical \(L^2\) norms tend to infinity, divide by those norms before applying compactness. The resulting limit has unit \(L^2\) norm and vanishes in the collar, thus on \(\Omega\). Some other component of \(D_0^\circ\setminus L\) supports a nonzero Dirichlet eigenfunction at \(k^2\). Restriction to each open component preserves the zero-trace space, by compactly supported approximation. This gives the pocket assertion once the bounded case is excluded.

## 2. A moving characteristic formula

Use \(p=k^2/4\), independent coordinates \(z,w\) and
\[
 R(a,b)=\sum_{n\ge0}\frac{(-pab)^n}{(n!)^2}.
\]
Subscripts \(u,v\) on \(R\) denote its first and second partial derivatives. Take a rim point \(z_0\), \(w_0=\bar z_0\). The physical solution continues on the product of the two universal covers of its connected fluid and the conjugate fluid. Here this fact requires no layer on \(L\). For example the free edge \(G(w)=V(z_0,w)\) along the conjugate of a physical path to \(\bar w\) is \(V(z_0,w_0)\) plus
\[
 \int\left[
 R(z_0-X,w-\bar X)V_{\bar X}\,d\bar X
       -R_u(z_0-X,w-\bar X)V\,dX
 \right].
\]
All physical quantities under this integral are evaluated at \(X,\bar X\). The form is closed for fixed targets. On small patches deform first vertically in the independent coordinates and then horizontally to check the formula. The terminal germ is holomorphic in \(w\), since the endpoint term against \(dX\) vanishes. The other axis follows by conjugation. The ordinary [two-axis characteristic formula](../scratchpad/analytic-soft-all-waves-inner-probes.md) on these axes gives the product continuation, agreeing by analytic continuation with the physical solution on paired paths.

For a physical path \(\gamma\) from \(z_0\) to \(z\), introduce a trial coordinate \(Z\) independent of the endpoint. Put
\[
\begin{split}
 Y_\gamma(Z,w)={}&G(w)+\int_{w_0}^{w}R_v(Z-z_0,w-s)G(s)\,ds\\
 &+\int_\gamma \left[
 R(Z-X,w-\bar X)V_X\,dX
        -R_v(Z-X,w-\bar X)V\,d\bar X\right].
\end{split}                                                     \tag{1}
\]
It is entire in \(Z\), holomorphic on the \(w\)-cover, and solves \(Y_{Zw}=-pY\). The last form is closed since both cross derivatives equal \(-R_vV_X-pRV\). The identities
\[
        Y_\gamma(z,w)=V(z,w),\qquad
        Y_\gamma(Z,\bar z)=V(z,\bar z)
                                                               \tag{2}
\]
hold on the indicated paths, the second for the paired physical lift. In the first, deform the last integral to a horizontal leg followed by a vertical one, on which \(R_v(0,b)=0\), obtaining the usual two-axis formula. In the second, take the vertical leg first, cancelling the first integral. The remaining horizontal leg has kernel one. These deformations can be made on the product covers, with the lifts fixed. The same formulas apply separately to incident and scattered parts.

## 3. Arrival at a nondegenerate continuum

Run the analytic rim graph \(z=Z(w)\) from a strip of disjoint exterior \(w\)-paths going out to a radial sector, exactly as in [the exterior path argument, §§2–4 and 6](countable-planar-angular-exceptions.md), requiring \(z\in\Omega\) after the start. Both components of the limiting \(V\) vanish on this graph. On every compact reached segment all sufficiently late \(K_j\) avoid the physical path. Thus the universal continued real values \(T(e)\) of the exterior path argument equal the corresponding physical values at \(e=d_j\) for all sufficiently large \(j\). Coincident reached \(z\)-points imply equality of the two angular functions by analyticity. The distinguishing pole excludes this for distinct free endpoints, and similarly excludes a finite return to the rim. The map on the open reached strip is injective. At every finite terminal pair with a convergent \(z\)-path, some incidence \(e_0\) has \(T_b(e_0)\ne0\), by the same pole test, irrespective of the limit's regularity.

Use the normalized analytic zero curve of a nontrivial scalar phase of \(V\) to discard countably many free labels hitting projections of singular or critical points, as in that argument. The product continuation in §2 suffices. Also discard labels whose arriving branch can hit one of the finitely many isolated material points. In the enlarged physical domain through these removable points, the preimages of each such point under the nonconstant first projection on the normalization are discrete. The covers and normalizations are second countable. Thus any regular stop at an interior or removable point would extend, or was discarded.

The useful strengthening of the area estimate is
\[
 \int_{\rm reached}(1+|\nabla V(Z(w))|^2)\,|Z'(w)|^2\,dA_w
 \ \le\ |\Omega|+\int_\Omega |\nabla V|^2<\infty .                \tag{3}
\]
Consequently for almost every label the integral of \((1+|\nabla V|)|dz|\) up to a finite endpoint is finite, and through radius \(r\) on an infinite path it is \(O(1+\sqrt{\log r})\), by the radial Jacobian and Cauchy-Schwarz. The same bounds hold for the supremum of \(|V|\) there.

An infinite path is impossible. Along its free radial end the anchored scattered edge and its conjugate counterpart are bounded by \(\exp(C\sqrt r)\) by the native \(D\)-layer estimate of the exterior path argument. These are the edges of the limiting scattered field by equality on the exterior. The fixed rim coordinate can be treated by a short initial crossing chart or the integrable boundary logarithm. Evaluate (1) at \(Z=z\) for the scattered parts alone. All kernels have the same growth bound by their series, the free length is \(O(1+r)\), and the physical integral is controlled by (3) and the bounded incident wave and gradient on the physical path. Hence both continued scattered parts are \(O(\exp(C'\sqrt r))\). Of the incident plane and its conjugate, one grows as \(\exp(c r)\) off the two exceptional final ray directions. The continued zeros contradict this.

Fix a remaining label. It stops at a finite \(w_b\) in the free exterior with \(z\to z_b\) on a nondegenerate component of \(L\). Its physical path is a simple rectifiable arc with finite integrated gradient. In particular \(V\) has a finite limit on it.

## 4. A conformal chart and the order of the physical trace

Fill the bounded holes of the component of \(L\) reached at \(z_b\) and call the resulting full continuum \(C\). The arriving path lies in its exterior. Other components outside \(C\) have positive clearance, by the finite count. Use a Riemann map from the disk onto the spherical exterior of \(C\) with its pole at the center. Near its boundary it is bounded, univalent with finite area, and its image stays in \(\Omega\). Indeed all boundary clusters are on \(\partial C\subset L\), the remaining exterior components are separated, and this connected collar meets the arriving path. The filled component stays inside \(D_0^\circ\).

The inverse image of the arriving tail tends to one boundary parameter. Its cluster set is connected and on the circle. If it contained an arc, every intermediate radial line in some subarc would be crossed arbitrarily close to the boundary by continuity of the argument along the tail. The radial limits of the Riemann map would then equal \(z_b\) almost everywhere there, violating boundary uniqueness after cancelling the pole. Flatten at the resulting parameter, using a lower half-disk with coordinate \(\tau\), endpoint 0, and writing the physical map as \(z(\tau)\). By the Lindelöf principle its nontangential limit at 0 is \(z_b\). No statement about the full prime-end impression has been used.

Write \(u(\tau)=V(z(\tau),\overline{z(\tau)})\), \(\rho=|z'|^2\), \(y=|\Im\tau|\). Then \(u\in H^1\) with zero trace on the real edge. In fact approximate the shell field in \(H^1_0\) by compactly supported tests and pull back to this half-disk. Their traces vanish near the diameter by the boundary cluster property. Conformal invariance of Dirichlet energy and Poincaré with zero diameter give \(H^1\) convergence, identifying the limit on interior compacta. By [the rough edge estimate, §2](rough-characteristic-edge.md),
\[
       |u|\le C y,\qquad Q=\partial_\tau u
       \ \text{is continuous up to the edge, purely imaginary there}.
\]

We need a finite-order statement at the particular arrival parameter. Oddly reflect \(u\), evenly reflect \(\rho\), and use \(\bar\partial Q=b=-p\rho u\) on the doubled disk. There is no jump by the preceding trace statement. For a real scalar phase, express \(u\) as the integral of \(-2\Im Q\) along the vertical coordinate \(\Im\tau\) from the diameter. This defines a real-linear map \(Q\mapsto b[Q]\). On a small doubled disk of radius \(r\) set
\[
 \|f\|_j=\sup_{0<|\tau|<r}|f(\tau)|/|\tau|^j,\qquad
 T_j b(\tau)=\frac1\pi \int_{|\sigma|<r}
    \left(\frac{\tau}{\sigma}\right)^j
                   \frac{b(\sigma)}{\tau-\sigma}\,dA_\sigma .
\]
On the space with norm \(j\), both \(T_j b[\cdot]\) and \(T_{j+1} b[\cdot]\) have norm \(\le\delta<1/4\), uniformly in \(j\ge0\), by taking the disk small. Indeed \(|b[f]\,(\sigma)|\le 2p\rho(\sigma)|\Im\sigma||\sigma|^j\|f\|_j\), and
\[
 \sup_\tau \int_{|\sigma|<r}
    \frac{|\Im\sigma|\rho(\sigma)}{|\tau-\sigma|}\,dA_\sigma
 \ \le C\int_{|\sigma|<2r}\rho .
\]
For distances below \(y/2\) use the submean bound \(C y^{-2}\int_{|\sigma|<2r}\rho\) on the same side, and elsewhere \(|\Im\sigma|\le3|\tau-\sigma|\). The extra factor in \(T_{j+1}\) costs at most the additional kernel \(1/|\sigma|\), cancelled by \(|\Im\sigma|\).

If \(Q\) has finite norm \(j\), then \(Q-T_jb\) is holomorphic with order at least \(j\), first off 0 and then by removability. The ratio \(Q/\tau^j\) has a continuous limit at 0 by the same small local integral bound and truncation. If this limit is zero, \(Q-T_{j+1}b\) is holomorphic with order at least \(j+1\). Indeed \(T_{j+1}b/\tau^j\to0\) by splitting the integral into a small disk and its complement. Solve with this last holomorphic part prescribed by contraction in norm \(j+1\). Uniqueness in norm \(j\) identifies the solution with \(Q\). Infinite iteration is impossible for a nonzero phase, since the maximum principle on \(Q-T_jb\) gives
\[
           (1-2\delta)\|Q\|_j\le r^{-j}\|Q\|_0
\]
for every attained order, forcing zero on the open disk if all orders occur. Thus for the vector, taking the smaller order,
\[
          Q(\tau)=q\tau^h+o(|\tau|^h),\qquad
          0\ne q\in i\mathbb R^2,\quad h\ge0 .                   \tag{4}
\]
In particular \(u=O(y|\tau|^h)\).

## 5. Frozen histories and absence of characteristic factors

In (1) follow the arriving physical path into the half-disk and then vary \(\tau\) inside it. Write \(Y(\tau;Z,w)\) for this history. Use the reached free \(w\)-disk at \(w_b\). At fixed trial coordinates,
\[
 d_\tau Y=R(Z-z,w-\bar z)Q\,d\tau
              -R_v(Z-z,w-\bar z)u\,d\bar z .                     \tag{5}
\]
Local finite area gives \(y|z'|=o(1)\) uniformly at the edge by submean. Thus the histories are Lipschitz up to the diameter, uniformly on compact trial sets with all their trial derivatives. Write \(Y_x(Z,w)\) for the frozen history at a real parameter \(x\). In particular \(Y_0\) is given by the full arriving path, by (3). On compact trial sets
\[
 Y(\tau;Z,w)=Y_0(Z,w)+
       \frac{q\,\tau^{h+1}}{h+1}R(Z-z_b,w-\bar z_b)
                    +o(|\tau|^{h+1}).                            \tag{6}
\]
To verify uniformity even for tangential \(\tau\), integrate (5) from 0 to \(-i|\tau|\) and then to \(\tau\) by straight segments. The second term of (5) is uniformly \(o(|\tau|^h)\) on this path. For the first use (4) and the nontangential limit on all except a terminal length at most \(\epsilon|\tau|\) where its integrand is \(O(|\tau|^h)\). Finally let \(\epsilon\) decrease to zero.

Two properties of \(Y_0\) will be important.

* For each fixed \(Z\), every nonzero real scalar phase of \(Y_0(Z,\cdot)\) is nontrivial. Continue the free variable out to infinity along the exterior strip, choosing a growing ray for the incident phase. The scattered contribution is \(O(\exp(C\sqrt{|w|}))\) by (1), (3) as before. For the incident contribution, replace the last physical integral by the horizontal integral from \(z_0\) to \(Z\) at \(w_0\), obtaining exactly the entire incident phase at \((Z,w)\). The difference has the same subexponential bound by the finite histories. The incident phase grows exponentially on the chosen ray.
* For each nonzero real scalar phase, \(Y_0(\cdot,w_b)\) is nontrivial. To see this, take the joining arc in the second coordinate from \(w_b\) backwards along the free path to \(w_0\), then forward on the conjugate of the arriving physical path to \(\bar z_b\). This is a simple rectifiable arc, with one leg exterior and the other inside the rim. On this arc \(G\) extends continuously to the terminal point by the physical integral of §2 and (3). Hence so does \(Y_0\), with all trial \(Z\)-derivatives. At its physical end \(Y_0(Z,\bar z_b)=0\) for every \(Z\), by (2), (3) and \(u\to0\). If \(Y_0(Z,w_b)\) were also identically zero, then \(Y_{0,Zw}=-pY_0\) and integration along the arc would give
\[
        \int_{\bar z_b}^{w_b}(w_b-t)^m Y_0(Z,t)\,dt=0
                       \quad(m=0,1,2,\ldots).
\]
Indeed integrate the successive \(Z\)-derivatives from the physical end, where all vanish, and evaluate at the free end. The Cauchy transform of this finite measure is zero near infinity and hence on the connected complement of the simple arc. The arc has area zero, so the locally integrable transform vanishes as a distribution, forcing the measure to vanish. This contradicts the preceding vertical nontriviality.

In particular, on a small trial product about \((z_b,w_b)\), neither coordinate can be constant on a common zero branch of \(Y_x\) for any nearby \(x\). Choose fixed test values in the respective opposite coordinate detecting nonvanishing at the center fiber, and use continuity. Also no nonzero real scalar combination of \(Y_x\) is the zero germ, by compactness of unit real combinations and continuity from \(x=0\).

## 6. The entire conformal half-disk carries a joint graph

We first show that the only possible cluster in a sufficiently small closed trial product of
\[
        (z(\tau),w),\qquad Y(\tau;z(\tau),w)=0,\qquad \tau\to0,
                                                                    \tag{7}
\]
is \((z_b,w_b)\). Each cluster is a common zero of \(Y_0\). Off the center and sufficiently close, all common zeros, if any, lie on smooth common branches. These branches are noncharacteristic there, by the two fiber tests and local analytic curve decomposition. On each such branch
\[
                          J=\det(q,Y_0)
\]
has simple transverse zero except at isolated points. Indeed it is, up to a constant factor, a nontrivial real linear combination of the two trial phases, solving the analytic characteristic equation. If its gradient vanished along an open regular noncharacteristic part, Cauchy uniqueness would make it identically zero. Shrink the product so every exceptional point mentioned is excluded except possibly the center, using the finite local branch parametrizations.

At a hypothetical noncentral cluster, (6) gives \(J=o(|\tau|^{h+1})\) along the sequence. Since \(J\) is a regular local defining function there for the common branch, both components of \(Y_0\) are divisible by \(J\) locally. But (6) requires \(|Y_0|\gtrsim|\tau|^{h+1}\), since \(R\) is close to one. This proves the assertion.

Isolate a root of the first phase \(Y_{0,1}(z_b,\cdot)\) at \(w_b\) by a small circle in this product. For \(|z(\tau)-z_b|<a\), with \(a>0\) sufficiently small and \(\tau\) near 0, the circle remains root-free. At trial coordinate \(Z=z(\tau)\) the histories are holomorphic in \(\tau,w\) by (2). As in [the finite-wall argument, §1](finite-wall-free-characteristic.md), encode the first-phase roots inside the circle by a monic contour polynomial. The product of the second phase over these roots is holomorphic and vanishes on the arrival tail. It vanishes on the entire connected component of this restricted half-disk containing the tail. This component cannot approach \(|z-z_b|=a\) arbitrarily near 0, by (7) and compactness of the closed contour disk. Hence it contains a smaller full half-disk, by connectedness. Throughout that half-disk there is a joint root inside the circle. In particular \(z\to z_b\) unrestrictedly and all such joint roots tend to \(w_b\).

For clarity, \(z\) also extends continuously at every nearby diameter point \(x\ne0\). By (4), \(q_x=Q(x)\ne0\). For \(\tau\to x\) integrate (5) on the straight segment from \(x\), keeping trial coordinates in the small product. The kernel stays uniformly close to one since all physical \(z\) are now near \(z_b\). Thus
\[
 \det(q_x,Y(\tau)-Y_x)=o(|\tau-x|),\qquad
           |Y(\tau)-Y_x|\gtrsim_x|\tau-x| .
\]
No angular limit of \(z\) at \(x\) is needed. At a cluster of joint roots, the same defining-function argument as above excludes every regular noncharacteristic common branch point of \(Y_x\) with \(\nabla\det(q_x,Y_x)\ne0\). The remaining points form a discrete set locally, by §5 and analytic uniqueness on each branch. We may keep all clusters in a compact interior product by shrinking the half-disk at 0. There are therefore only finitely many possible first-coordinate clusters at \(x\), and connectedness gives one. This proves continuity on the edge.

Use the power-sum determinant of the maximum distinct-root count in the [finite-wall argument](finite-wall-free-characteristic.md) on the obtained half-disk. It is bounded holomorphic and continuous up to the diameter, so its edge zeros have length zero by boundary uniqueness. Away from its discrete interior zero set any joint branch can be continued, including the arriving one. Where the determinant is nonzero up to the edge, each separate root extends continuously there by its contour mean. A carried joint root remains joint by analytic continuation.

On such a subpatch write the selected joint root \(w(\tau)\). It is nonconstant. A constant would make an entire horizontal fiber of the actual limiting solution zero. Alternatively, a constant branch through an interior continuation would be constant back along the nonconstant arriving branch. The first-phase derivative \(\mu_1=V_{1,w}(z,w)\) cannot vanish identically there, by Cauchy uniqueness at a regular graph point. Its edge zeros have measure zero on the subpatch. In fact on a full-measure subset of the diameter **every** local joint branch has nonzero \(\mu_1\), by a countable cover of separated-root neighborhoods and the same argument for each nonconstant branch. A constant graph anywhere would imply a zero horizontal fiber of the actual solution, impossible by continuing that free lift in the other coordinate to infinity. For this last test the symmetric version of (1) with the fixed, finite free path gives the same incident growth comparison as in §5.

The hypotheses of the rough characteristic edge lemma hold for the carried branch. The two coordinates are separated from the physical pairing since the small free disk is strictly exterior. The remote derivatives of orders one through three are bounded by (1) and (5). For \(j=0,1,2\) the moments in that lemma equal
\[
 \int_{\bar z}^w \frac{(w-t)^j}{j!} V(z,t)\,dt
         =(-p)^{-j-1}\partial_Z^{\,j+1}Y(\tau;z,w),
\]
by (2) and the equation, starting at the paired lift and returning through the base to the reached free lift. Thus they are bounded. Formula (1) supplies regular germs on compact parts of the joining region. In a patch where \(z'\) has become continuous and nonzero up to the diameter, \(V_X=Q/z'\) is continuous on the physical side. The axis integrals in §2 then have continuous first derivatives up to that edge, as follows by differentiating the kernels and endpoint terms, and the two-axis formula gives the corresponding joint first derivatives with mixed derivative \(-pV\). This verifies the last regularity requirement for the lemma's analytic ODE. Consequently an open edge subinterval, arbitrarily localized within a separated-root patch, has a regular analytic crossing of \(z,w\) on the selected branch.

## 7. Preserving one nonzero angular value without a length hypothesis

We must reach a regular analytic crossing on the carried branch at which some continued angular value remains nonzero. The edge of the limiting continuum could have infinite length even on tiny patches. There are two steps.

First choose a point of the full-measure separated-root set of §6 with a short physical access. In a half-annulus of parameter radii \(r,2r\), Cauchy-Schwarz and finite area give a semicircle of physical length \(o(1)\) as \(r\to0\). It can avoid the countable interior determinant zeros. It meets the incoming tail, which has finite physical length. Follow the tail to this circle, then the circle to a vertical segment with real coordinate in \((r/4,r/2)\), then that segment to the diameter. Such a segment of physical length \(o(1)\) exists by integrating \(|z'|\) on the radius \(2r\) half-disk and dividing by the length \(r/4\) of the interval. We may select from a positive-measure set of short segments, avoiding the interior determinant zeros and ending at a good point \(x\) of §6. Follow the selected root throughout the new pieces. All free excursions stay in an arbitrarily small disk at \(w_b\) as \(r\to0\), by (7).

For the fixed incidence \(e_0\) of §3 use real quadratures and denote its two independent axis histories by \(F(z)\), \(G_e(w)\), anchored at the initial rim point. On a carried graph the two-axis zero equation of [the exterior path proof, §6](countable-planar-angular-exceptions.md) becomes
\[
\begin{split}
 F(z)&=-B(z,w)-K(z,w),\\
 B(Z,W)&=G_e(W)+\int_{w_0}^W R_v(Z-z_0,W-s)G_e(s)\,ds,\\
 K(Z,W)&=\int_{z_0}^z R_u(Z-t,W-w_0)F(t)\,dt .
\end{split}                                                       \tag{8}
\]
Here \(K\) denotes only the moving integral history in this section. The fixed \(B\) is analytic at the reached free disk, independent of excursions within it. The incoming history has a finite limit by its finite physical length and the second-kind equation (8). The new short physical pieces perturb \(K\) by \(o(1)\) uniformly on compact trial sets, by the same equation and Gronwall's inequality. The real angular value is
\[
                       2\Re\{F(z)+K(z,\bar z)\}
\]
componentwise, by conjugate symmetry of the two axes for each real phase. It therefore tends at the new endpoints to \(T_b(e_0)\) as \(r\to0\). Choose the move small enough that the limit at the chosen \(x\) is nonzero.

Second, the value extends continuously on an entire smaller diameter interval about \(x\). To verify this despite possibly infinite lengths, use \(\mu_1\ne0\) to solve
\[
            Y_1(\tau;Z,W)=0,\qquad W=A(\tau,Z)
\]
near the edge pair. Here \(A\) is holomorphic in \(Z\), uniformly Lipschitz in \(\tau\) by (5) and the implicit function theorem with parameters, and \(C^1\) in interior real parameters. On the selected graph \(w=A(\tau,z(\tau))\). On compact trial disks covering the needed evaluations take the sup norm of holomorphic histories \(K\), and augment by one constant coordinate. Equation (8) gives
\[
 d\binom{K}{1}
      ={\cal L}(\tau,z(\tau))\binom{K}{1}\,dz(\tau),
\quad
 {\cal L}(\tau,t)\binom{K}{c}
 =\binom{-R_u(Z-t,W-w_0)\,[K(t,A(\tau,t))+c B(t,A(\tau,t))]}{0}.
                                                                    \tag{9}
\]
Take the trial disks large enough that all moving evaluations are strictly inside. This operator is bounded, holomorphic in \(t\) on a small disk, and uniformly Lipschitz in \(\tau\) in operator norm by Cauchy estimates. The histories from a fixed interior starting point exist along interior paths by (8), and are single-valued on the local half-disk by the ordinary holomorphic linear equation there, since the actual \(w(\tau)\) is holomorphic.

At frozen \(\tau\) solve \(P_t={\cal L}(\tau,t)P\) from the identity at a fixed disk center. The resulting bounded invertible operators and inverses have uniformly bounded real parameter derivatives in the open patch by iteration on straight segments, using the uniform Lipschitz bound on \({\cal L}\). Write \((K,1)^T=P(\tau,z(\tau))J(\tau)\). In (9) the \(dz\) terms cancel, leaving \(dJ=-P^{-1}(d_\tau P)J\), where the differential on the right is at fixed trial \(t\). It follows by straight-line integration in the half-disk that \(J\) is bounded and Lipschitz. Thus \(K\) extends continuously up to the diameter, since \(z\) does, as do \(F\) and the real value by (8). This argument makes no claim of uniform rectifiability of the rough edge.

Shrink to keep the nonzero value. Section 6 now gives a regular analytic crossing on this carried branch in the resulting interval. Its physical point lies on \(\partial C\subset L\). The angular family extends jointly analytically across that point with the compact finite-order angular estimate, using (8) along any fixed interior access and then the analytic terminal chart, as in the [exterior path proof, §6](countable-planar-angular-exceptions.md). We have preserved an incidence nonzero at the crossing, hence on a smaller disk. The angular trace theorem allows only finitely many angles with a zero arc there.

Finally fix a reached physical point on the open side well inside this last disk, with a compact interior access to it. All sufficiently late \(K_j\) miss the access, so the continued field at \(d_j\) agrees there with the actual field. By Hausdorff convergence some point of \(K_j\) lies inside the same disk near the crossing. A straight segment inside the disk to that material meets a first wall point. On the free side of its own small smooth wall chart the physical field agrees with the continued germ by uniqueness from the segment, and therefore this germ vanishes on a nontrivial wall arc. The chart size may depend arbitrarily on \(j\). The infinitely many distinct directions contradict the preceding finiteness, proving the result.
