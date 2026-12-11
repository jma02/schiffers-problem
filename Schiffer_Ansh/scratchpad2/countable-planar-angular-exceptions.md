# At most countably many bad directions for an arbitrary planar obstacle

Fix a bounded nonempty planar sound-soft solid \(D\) with one-sided \(C^2\) boundary and connected exterior. For each fixed \(k>0\) the directions \(d\in S^1\) for which some different admissible sound-soft solid has the same full complex far field form an **at most countable set**. Neither the host nor the rivals require a shape model. A rival may change with the direction and may have any finite number of components.

The [earlier angular theorem](../scratchpad/soft-angular-exceptional-rivals.md) gives finitely many protruding directions and confines the remaining directions to a countable union of compact polar sets. Such a set can still be uncountable. The argument here excludes a perfect compact set even of capacity zero. The new ingredient is to continue the **wall's Schwarz graph** in a family of disjoint exterior paths. At each reached point the continued total as a function of incidence has a singularity test that recovers its path endpoint. Injectivity then bounds the area of all the lifts. The proof uses only the existence of individual one-wave coincidences at the directions under consideration. Section 6 gives a second argument, proving the stronger assertion that each compact graph class used below contains **only finitely many** exceptional directions.

## 1. A hypothetical perfect family

Use the exterior exclusion and compact normal-graph charts of [the angular theorem, §§2 and 5](../scratchpad/soft-angular-exceptional-rivals.md). If the assertion fails, one compact chart of contained matches has uncountably many incident directions and hence contains a nonempty perfect compact set \(A\) of directions. The corresponding \(K_d\), \(d\in A\), depend continuously in \(C^1\) on \(d\), with \(C^{1,1}\) walls allowed in the chart closure. In brief, one uses small tubes whose total area is below the Faber–Krahn threshold, so two different members cannot match at the same direction. Compactness follows by bounding the first-derivative Lipschitz constants, and the forward map is continuous. Shared true components are fixed, with a uniform positive erosion on each remaining component. A countable cover suffices, by separability and the same-sided contact theorem.

Choose a changed true Jordan component \(D_0\). Its rim is real analytic since a physical \(K_d\)-field vanishes there and is analytic across it. For this planar fact, a nonzero scalar phase at a zero has a harmonic leading homogeneous polynomial. Its simple angular roots give analytic arcs with distinct tangents, and a regular wall must follow one arc. Put
\[
 M=\bigcup_{d\in A} K_d,\qquad \Omega=D_0^\circ\setminus M,\qquad
 E=\mathbb C\setminus D,\qquad E^*=\{\bar x:x\in E\}.
\]
Inside \(D_0\) the envelope is the union of the fixed graph cores with the regions below the attained maximum graph heights. It is a positive distance from the rim. It may be empty there. All the \(K_d\)-fields coincide with their respective \(D\)-fields on \(E\).

## 2. Use the free characteristic as the path parameter

In independent characteristics \(z=x+iy,\ w=x-iy\), write \(V_{zw}=-aV\) with \(a=k^2/4\), and
\[
           R(u,v)=\sum_{j\ge0}\frac{(-auv)^j}{(j!)^2}.
\]
Choose a narrow smooth family of disjoint simple paths in \(E^*\), beginning on an open arc of \(\partial D_0^*\) and going to infinity. More precisely let \(w=w(r,\theta)\) be an embedded strip with positive absolute Jacobian, \(r\ge0\), \(\theta\) in a bounded open interval. It is transverse to the rim at \(r=0\), and for large \(r\) is a sector of radial rays \(w=r e^{i\theta}\). Such a family follows by thickening a simple smooth exterior path normal at the rim and radial beyond a large circle, then widening the end to a small sector. We can shrink the interval to have uniform derivative bounds and Jacobian bounded below on every bounded strip. The reflected initial point is \(z_0=\bar w_0\), where \(w_0=w(0,\theta)\).

The complexified true rim is a graph \(z=Z(w)\) near \(w_0\), with \(Z(w_0)=z_0\), sending the starting exterior path inward. Continue it along a chosen path as long as \(Z\) is locally holomorphic with \(Z'\ne0\) and \(Z(w)\in\Omega\) after the start. Write \(w_b\) for a current endpoint and \(z_b=Z(w_b)\). Every matched physical \(K_d\)-field vanishes along the complex graph: continue its initial zero identity in the product of its two characteristic exteriors, using its compact-boundary layer representation. Logarithms are continued along the path, with no single-valuedness in independent coordinates presumed.

For **every** incidence \(e\), write \(V_e\) for the physical \(D\)-field complexified at the starting point. Its known edges \(A_e(w)=V_e(z_0,w)\), \(B_e(s)=V_e(s,w_0)\) extend along the exterior path and its conjugate. The analytic Dirichlet rim gives the starting bidisk, and the exterior Green representation gives the remainder. One may first fix the anchored coordinate slightly outside, then let it approach the rim. The only kernel term singular in the fixed coordinate is logarithmic and uniformly integrable on the source curve. The same edges can instead be obtained by a characteristic rectangle from the starting bidisk and an exterior anchoring point. On compact path pieces they and their first derivatives have at most exponential growth in \(|\zeta|+|\zeta|^{-1}\) for complex incident parameter \(\zeta=e^{i\arg e}\), by the fixed linear exterior solution operator and local analytic Dirichlet regularity.

Put \(\widehat Z(s)=\overline{Z(\bar s)}\). The equations
\[
\begin{split}
 A_e(w)&=\int_{w_0}^w \mu_e(t) R(z_0-Z(t),w-t)\,dt,\\
 B_e(s)&=\int_{z_0}^s \nu_e(u) R(s-u,w_0-\widehat Z(u))\,du
\end{split}                                                        \tag{1}
\]
determine \(\mu_e,\nu_e\) by differentiating once. Each resulting Volterra equation has diagonal coefficient one. Its integral kernel is bounded on bounded path pieces by a bound depending only on coordinate ranges. In particular no \(Z'\) occurs. Define the real endpoint value
\[
\begin{split}
 T_b(e)={}&-\int_{w_0}^{w_b}\mu_e(t)R(z_b-Z(t),\bar z_b-t)\,dt\\
          &-\int_{z_0}^{\bar w_b}\nu_e(u)R(z_b-u,\bar z_b-\widehat Z(u))\,du.
\end{split}                                                        \tag{2}
\]
This is the continued real total. To check the signs, near the starting arc \(\mu_e(t)=\partial_w V_e(Z(t),t)\) and \(\nu_e(u)=\partial_z V_e(u,\widehat Z(u))\). The differential identity on the zero curve is \(V_z\,dz=-V_w\,dw\). In that initial chart the integral from \(Z^{-1}(z)\) to \(w\) of \(\mu_e(t)R(z-Z(t),w-t)\,dt\) solves the characteristic equation, with zero trace and the indicated derivative. Splitting at \(w_0\) and changing variable on the second leg gives (1)–(2). The endpoint germs then continue by (1) and (2), independently varying the endpoints on the two legs. This also proves equality with the physical \(K_d\)-field for \(d\in A\): locally along the real path the latter furnishes the same continuation, since \(Z\) has regular inverse and the two paths are conjugates. See the [characteristic integral](schwarz-period-exclusion.md) and [compact path continuation](../scratchpad/analytic-soft-all-waves-inner-probes.md).

At a finite terminal parameter where \(Z\) merely converges to a point of \(\overline\Omega\), (1)–(2) still make sense by continuity. Ordinary Volterra iteration bounds them linearly in the \(C^1\) edge data. They are holomorphic in \(\zeta\in\mathbb C^*\) with the same finite angular order. For \(d\in A\) the terminal real value is the limit of the physical \(K_d\)-field.

## 3. The continued value distinguishes the free endpoint

For every endpoint after the start, including a finite terminal limit, \(T_b\) is not identically zero in incidence. Two distinct endpoints in the strip give distinct functions \(T_b\).

To see this, replace the physical \(D\)-total in the edges by its outgoing Dirichlet Green function with real source \(y\in E\) off the conjugated slit \(\{\bar w(r,\theta):0\le r\le b\}\). The output of (2) is an outgoing Helmholtz field in the source variable there, with far coefficient a fixed nonzero multiple of \(T_b(-\hat y)\) by reciprocity. Indeed the native scattered Green part is given by the fixed physical boundary operator applied to the source fundamental solution, and the bare source kernel has its usual far expansion uniformly on the compact characteristic paths with first edge derivatives. The bounded linear operations (1)–(2) preserve those expansions. The source logarithms are continued from the starting real kernel along the exterior edges, giving a single-valued source field off the slit. These are the same input facts as in the [reflected Green pole argument](../scratchpad/analytic-soft-all-waves-inner-probes.md).

As \(y\) approaches \(\bar w_b\) transversely, the edge \(A_e\) with Green data has leading endpoint term \(-\log(w_b-\bar y)/(4\pi)\); the conjugate leg has \(-\log(\bar w_b-y)/(4\pi)\). All scattered Green edge terms are bounded with bounded derivatives as the source stays near this free point. The bare edge derivatives near the endpoint are bounded by a constant times
\[
            1+\left|\log|t-\bar y|\right|+|t-\bar y|^{-1}
\]
on the first leg, and similarly on the second. The logarithms have bounded arguments on such a transverse approach, using the final smooth simple portion of the path. Put \(h=|y-\bar w_b|\). In (2) replacing the kernel by 1 costs \(o(\log(1/h))\) for this singular derivative. Indeed \(R-1=O(|z_b-Z(t)|)\) on the first leg and tends to zero by continuity. Outside any fixed terminal subarc the resulting error is bounded. On the subarc it is bounded by its supremum factor times \(O(1+\log(1/h))\), since transverse approach gives \(|t-\bar y|\gtrsim h+|t-w_b|\) there. First take \(h\) to zero and then shrink the subarc. The conjugate leg has the same estimate. The integral remainder when replacing \(\mu\) by \(A'\) costs \(O(1)\): the resolvent kernel of (1) differentiated is bounded, so interchanging the two absolute integrals supplies the length from \(t\) to the endpoint as a factor. Neither estimate requires endpoint differentiability of \(Z\). The two signs in (2) therefore give a nonzero singularity
\[
                       \frac1{2\pi}\log h+o(\log(1/h)).
\]
The exterior minus one or two chosen slits is connected, since these are disjoint arcs attached at one end or two nested parts of the same arc. For distinct endpoints choose an endpoint omitted by the other slit. Its pole is absent from the other output. Rellich uniqueness and continuation in the slit exterior prove both assertions.

In particular the map from the reached strip parameters to \(z_b\) is **injective**. If two reached points give the same \(z_b\), the physical \(K_d\)-values are equal for every \(d\in A\), so angular analyticity makes the two \(T_b\)'s equal. The same reasoning forbids a return to \(\partial D_0\) at any finite terminal endpoint, because the matching physical values would all be zero.

## 4. Almost every path has finite length on bounded intervals

Fix one \(d_0\in A\). Its physical \(K_{d_0}\)-field complexifies on the product universal cover of \(\Omega\) and the open exterior strip. Its zero locus there is an analytic curve. The component carrying the initial graph is nonconstant in both coordinates. On its normalization the critical points of either projection form a discrete, hence countable, set. The cover is second countable since these plane domains have countable fundamental groups. Discard the countably many path labels whose free paths meet any of the projected bad values, also including singular points of the reduced curve. This costs no area. Starting from the rim we use the natural initial germ. Before a finite endpoint an available regular germ extends locally to nearby path labels by compact continuation on the preceding segment. Thus the reached set in the strip is open, with a locally holomorphic map \(w\mapsto Z(w)\), defined by following the prescribed paths. This applies prior to discarding labels as well, stopping wherever regular continuation first fails.

By injectivity and the change of variables formula,
\[
                        \int_{\rm reached}|Z'(w)|^2\,dA_w
                                 \le |D_0| .
\]
Fubini and Cauchy–Schwarz now give finite path length in \(z\) up to every finite endpoint for almost every label. For a label reaching infinity the length through radius \(R\) is \(O_\theta(1+\sqrt{\log R})\), using the polar Jacobian \(r\) on the final sector. Fix a label with these properties and outside the countable exclusions.

It cannot reach infinity. For each of two nonparallel directions in \(A\) use the two continued physical totals, the original and its conjugate, both vanishing on the graph. On the free radial end \(|w|=R\), with \(z\) bounded, each scattered part is \(O_\theta(\exp(C\sqrt R))\). Here are details concerning the logarithms in this estimate. The \(w\)-path has bounded winding on its final radial part. The \(z\)-path is in the exterior of the fixed \(K_d\). On each component pick an interior point a positive distance from the wall. The change in argument about that point is at most a constant times the path length. To compare with any boundary source, join the interior point by an interior path to the start of a fixed short inward normal segment at that source, and then use the segment up to its endpoint. The interior paths may be chosen with uniformly bounded length and a uniform positive wall clearance by the fixed tubular collar and compactness. Argument variation along the final straight segment is at most \(\pi\). Lifting arguments on the parameter rectangle of observation and source paths therefore bounds the continued arguments about all sources by \(O_\theta(1+\sqrt{\log R})\). The remaining \(|\log|z-y||\) is uniformly integrable on a fixed \(C^{1,1}\) source wall, with bounded physical conormal by boundary regularity. The compact-boundary Hankel series with characteristic product \(O(R)\) proves the estimate, as in the [one-pole bound](finite-pole-traveling-wave-escape.md).

The larger of the two incident moduli for direction \(d\) now gives \(|\Im((d_1+id_2)w)|\le C\sqrt R\). Two nonparallel directions bound \(|w|\) itself by \(C'\sqrt R\), impossible.

## 5. Finite stops at the envelope are impossible

The selected path stops at finite \(w_b\), with \(z_b\) well defined by finite length. If \(z_b\in\Omega\), the tail lifts to a single local product chart and the endpoint lies on the same zero curve. The regularity exclusions in §4 give continuation there, a contradiction. Return to the true rim was excluded in §3. Thus \(z_b\in\partial M\) in the changed component. If every family member touches there, (2) vanishes for all \(d\in A\), contradicting §3.

Otherwise some \(K_{d'}\) misses \(z_b\). Its continued field is analytic on a full terminal bidisk in \((z,w)\), and its zero set contains the arriving graph. In particular the graph continues on a finite local curve normalization. For clarity, the terminal branch is nonconstant in both coordinates. A vanishing fiber at fixed \(w_b\) is impossible by continuing in \(z\) to infinity on the physical characteristic exterior with \(w_b\) fixed. On a growing incident ray the scattered part has order at most \(\exp(C\sqrt{|z|})\) by the same layer series. The interchanged statement uses that \(z_b\) is free for \(K_{d'}\). Weierstrass preparation, or the finite local branch decomposition of a plane analytic curve, gives an arriving branch with parameter
\[
                        z=z_b+\lambda^m,\qquad w=W(\lambda),
                 \qquad W(0)=w_b .
\]
After restricting the terminal segment this is one branch, since distinct branches meet only at the center in a sufficiently small bidisk.

Equations (1)–(2) extend all the real angular fields as jointly real analytic functions of \(\lambda\) near zero. Indeed use the earlier history followed by the holomorphic parameter path in (1), with the analytic factor \(W'(\lambda)\) on the differential. Picard iteration for the differentiated equation in \(w\), composed with the parameter, gives a holomorphic endpoint density and bounded solutions on a smaller parameter disk. The conjugated leg is treated independently, giving the complexification of (2). All these operations preserve the compact-patch finite angular order. The value at zero is the \(T_b\) of §3, so some incidence is nonzero there and on a whole smaller disk.

Only finitely many directions can have a zero arc in this smaller disk, after shrinking once more. Indeed away from zero each local physical projection is regular and an accessible continuation by the path and the terminal cover. The [angular trace theorem, §1](../scratchpad/soft-angular-exceptional-rivals.md) bounds the real joint zero set in position and incidence by dimension one there, since the all-incidence locus is empty. At the center the incidence fiber is finite by angular analyticity. The joint set is analytic on a neighborhood of a compact disk times the incidence circle, so finite subanalytic stratification gives finitely many directions with a positive-dimensional fiber. This step includes arcs arbitrarily close to ramification.

Choose a maximizing direction \(d_*\in A\) at the envelope point and distinct \(d_j\to d_*\) in \(A\). The \(K_{d_j}\)-walls approach \(z_b\) in the common graph box. Each has a nontrivial arc in the projected terminal disk, with a lift on which its continued field in (2) vanishes. To check this last access, take a terminal point of the arriving path in the graph box, above the maximum graph. In a smaller rectangular graph box inside the projected disk the region above each candidate graph is connected, and removing the center point leaves path access. Follow such a path from the chosen point to the free side of a small arc away from the center, lifting by \(\lambda\mapsto z_b+\lambda^m\). Continuation identifies the lifted field with that member's actual physical field, and the zero wall limit gives the claimed arc. Continuity of the graphs permits one common box for all sufficiently large \(j\). This contradicts finiteness and completes the proof.

## 6. No accumulation in a compact graph class

More strongly, suppose \(d_j\) are distinct, \(d_j\to d_*\), and the corresponding \(K_j\) converge in one of the above graph charts in \(C^1\) to a \(C^{1,1}\) solid \(K_*\), still uniformly separated from a changed rim. The continuous forward map gives equality at \(d_*\) with \(K_*\). This configuration is impossible. In this part use the [finite-wall characteristic argument](finite-wall-free-characteristic.md) and its [continuation on the arriving branch](unramified-wall-endpoint.md).

Set \(\Omega=D_0^\circ\setminus K_*\). In §§2–4 follow the curve supplied by the physical \(K_*\)-field. On **every compact initial segment** all sufficiently late \(K_j\) are disjoint from the reached \(z\)-path, so their corresponding physical fields give precisely (2) by continuation. The two real projections in the proof of injectivity therefore agree at infinitely many directions if they coincide in space. The same observation forbids return to the true rim at finite \(w_b\), since the entire returned path is compact and free for late members. This proves the same area and length estimates. To exclude infinity it now suffices to use the single limiting direction and both quadratures of its continued complex zero along the graph. Omit the two final ray labels at which \(\Im((d_{*,1}+id_{*,2})e^{i\theta})=0\). The lower incident growth on every other final ray contradicts the scattered estimate of §4.

The resulting finite endpoint \(z_b\) lies on the wall of \(K_*\) and \(w_b\) is free. There is an incidence \(e_0\) with \(T_b(e_0)\ne0\). The unramified-wall argument allows the arriving graph to be followed to a nearby point on the same wall, where the graph and the physical limiting field are analytic across the wall. We justify that this move can preserve a nonzero continued value at \(e_0\).

Work in a small terminal disk in \(w\) contained in \(E^*\). Over a sufficiently small one-sided \(z\)-patch at \(z_b\), all the roots in the isolating contour of the [finite-wall proof, §1](finite-wall-free-characteristic.md) stay in this disk. Start on the arriving tail just before \(z_b\) and outside the discrete exceptional set of the contour power-sum determinant. Join that point, in the free one-sided patch minus the discrete set, to a small subpatch adjacent to a regular edge interval. The path can be taken of length tending to zero as the \(z\)-patch shrinks: use a smaller one-sided Lipschitz box, with a polygonal access and arbitrarily small detours round the finitely many exceptional points on a compact interior subpath. In the terminal subpatch the determinant stays nonzero up to an interval by the contour construction. Follow the selected root there and apply the [unramified-wall result](unramified-wall-endpoint.md) to reach an analytic crossing on that branch. Keep the final access in that subpatch. In particular all new \(z\)-segments have total length tending to zero, while the \(w\)-excursions stay in an arbitrarily small disk. We may choose the one-sided box before choosing the regular subinterval because the contour determinant cannot vanish on any whole edge interval.

For control of the changed path, use the independent edge traces
\(F(z)=V_{e_0}(z,w_0)\) and \(G(w)=V_{e_0}(z_0,w)\), initially based at the starting rim mark. On the selected lifted graph \(w=W(z)\) the equation is
\[
 \begin{split}
 0={}&F(z)+G(W(z))+
       \int_{z_0}^{z} R_u(z-x,W(z)-w_0) F(x)\,dx\\
    &+\int_{w_0}^{W(z)} R_v(z-z_0,W(z)-y) G(y)\,dy .             \tag{3}
 \end{split}
\]
This is the [two-axis Goursat formula](../scratchpad/analytic-soft-all-waves-inner-probes.md) evaluated on the zero graph, with zero base value. It is an equation of the second kind in the first-coordinate path. The final integral on the new \(w\)-disk is independent of the path within the disk, since the reached \(G\) is single-valued and holomorphic there. The fixed incoming history has finite length in both variables by §4. Thus (3) gives a uniform bound for \(F\) and a vanishing contribution from each new short first-coordinate segment. The old-history terms converge to the original endpoint terms by continuity of the kernels. The same holds on the conjugate leg. Evaluating the full two-axis formula at the new real endpoint proves convergence to \(T_b(e_0)\). This argument controls even paths with no uniform bound on the length of the final \(w\)-excursion. At an isolated vertical tangent use a local parameter in (3), which needs only the differential \(dx\) and the value of \(W\). Finite critical points along a chosen compact interior path may also be bypassed on the normalization.

Choose the move small enough to preserve nonvanishing. Across this new endpoint the continued angular family is jointly analytic with the finite-order bound, by (3) and the analytic crossing, and the all-incidence zero locus is empty in a smaller neighborhood. All large \(K_j\) have a wall arc there. The path up to a fixed interior point near the crossing is free for all sufficiently large \(j\) by compactness. Local graph access above the respective wall, as in §5, then shows the continued field vanishes on its arc at \(d_j\). This contradicts the finite angular trace theorem.

The second proof requires compactness in a regular graph chart. A sequence degenerating to a screen or losing graph regularity has not been excluded. Neither argument rules out one isolated exceptional direction fixed in advance.
