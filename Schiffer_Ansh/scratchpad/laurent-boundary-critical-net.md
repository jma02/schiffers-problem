# A dense family of short critical paths on every smooth planar reference

Let \(g(t)=a t+a_0+\sum_{j=1}^{\ell}b_jt^{-j}\) be univalent and regular on the closed exterior \(|t|\ge1\). Fix \(P>\max(r,2)\) and define \(f_m(t)=g(t)+\varepsilon_m t^{-m}\), \(\varepsilon_m=m^{-P}\), \(m>\ell\). For large \(m\) the new boundary is a regular Jordan curve and exterior univalence follows by the argument principle. Write \(D_m\) for the filled solid, \(C_m=\operatorname{conv}D_m\), and \(\delta_m=\log(m)/m\). All constants below may depend on the fixed \(g,P\). The reference may have flat, strongly nonconvex or reentrant smooth portions.

For any competitor producing the same single traveling-wave column, let \(K_*\) be its unique component carrying the exterior inverse \(H\) of \(f_m\), as proved in [the component and pullback argument](laurent-oval-convex-singularity-triangle.md). This construction applies to arbitrary relative locations and componentwise physical labels. No visibility or branch simplicity assumptions on the rational map enter that argument.

## 1. Location and access of the critical points

The derivative \(g'\) has a single-valued analytic logarithm \(L\) on a fixed collar of the unit circle: it has no zeros there, and its winding vanishes because \(g'\) is nonzero on the entire exterior, with \(g'(\infty)=a\ne0\). For \(j=0,\ldots,m\) set
\[
 b_j^{(m)}=\frac{\log(m\varepsilon_m)+2\pi i j}{m+1},\qquad
 v_j=b_j^{(m)}-\frac{L(e^{v_j})}{m+1}.
\]
The right side is a contraction on \(|v-b_j^{(m)}|\le M/(m+1)\) for fixed \(M>\sup|L|\) and large \(m\), since \(|e^vL'(e^v)|\) is uniformly bounded there. The solutions give distinct simple critical points \(\tau_j=e^{v_j}\): their defining identity is \(\tau_j^{m+1}g'(\tau_j)=m\varepsilon_m\), and \(m+1+e^{v_j}L'(e^{v_j})\ne0\). Two solutions equal modulo \(2\pi i\) would have indices equal modulo \(m+1\). In particular
\[
 1-C\delta_m\le|\tau_j|<1,\quad
 \arg\tau_j=2\pi j/(m+1)+O(m^{-1}),\quad
 \varepsilon_m|\tau_j|^{-m}=|\tau_j g'(\tau_j)|/m\le C/m .
\]
Write \(u_j=\tau_j/|\tau_j|\). The \(u_j\) form an \(O(1/m)\) net, and the short arcs
\[
 A_j=\{f_m(su_j):|\tau_j|\le s\le1\}
\]
lie in \(B(f_m(u_j),C\delta_m)\). The latter follows from the derivative bound for \(g\) in the fixed collar and the bound just obtained on the added term. The estimates apply to each index simultaneously.

Whenever a parameter path from the exterior native branch to \(\tau_j\) has \(f_m(t)\notin K_*\) throughout, the identity \(H(f_m(t))=t\) propagates along this path. At the endpoint its derivative reads \(1=0\). This test is valid even if the path self-intersects in the physical plane or passes critical values on other sheets: the identity is propagated in the **parameter** plane on the connected open preimage of the inverse's domain.

## 2. Three consequences at a prescribed wave

1. **Actual coverage of all true boundary arcs under containment.** If \(K_*\subset D_m\), every \(A_j\) intersects \(K_*\). Otherwise, the segment from \(\tau_j\) to \(u_j\) and the ray \(s u_j,\ s>1\), would give the forbidden path. At \(s=1\) a possible wall contact already counts as an intersection. The whole measured boundary thus lies within \(C\delta_m\) of the same actual rival component, including all concave bays.

2. **Near containment on one side.** More generally, if \(K_*\subset D_m^{+\tau}\) for \(0\le\tau\le\tau_0\) small, the same statement holds with \(C(\delta_m+\tau)\). Extend each short segment out to \(s=1+C'\tau\). The remaining exterior radial half-ray stays outside \(D_m^{+\tau}\). To check this uniformly, \(\partial_s f_m(su)|_{s=1}\) is the exterior normal velocity with size bounded below, and the parametrizations have a uniform \(C^2\) normal collar. There \(\operatorname{dist}(f_m(su),D_m)\ge c(s-1)\); for \(s\) bounded away from one, exterior univalence of the fixed \(g\), compactness on bounded annuli and divergence at infinity give uniform positive separation. The extended short arc has diameter \(O(\tau+\delta_m)\).

3. **Near support in every direction without any location prior.** For every \(|\eta|=1\),
\[
 h_{K_*}(\eta)\ge h_{D_m}(\eta)-C\delta_m .
\]
Choose \(x=f_m(t)\) maximizing the support in direction \(\eta\). Lift the open ray \(x+q\eta,\ q>0\), which is in the true exterior for any shape, by the exterior inverse from the infinity sheet. The lift reaches \(t\) by boundary regularity. From \(t\) go on the parameter unit circle to a nearest \(u_j\), then down to \(\tau_j\). The physical image of the circular segment has length \(O(1/m)\), and \(A_j\) has diameter \(O(\delta_m)\). Any proposed support deficit larger than \(C\delta_m\) would leave this entire path free of \(K_*\), contradicting Section 1.

**What worked.** The small term in the map has a derivative of angular order \(m+1\). It yields a near-boundary critical value at every \(O(1/m)\) angular spacing with a short explicit access path. The remaining \(\ell\) critical points are immaterial.

## 3. A fixed frequency band with completely arbitrary convex crossings

Assume the true solid and each component of the rival are sound soft, and that each rival component is convex. There is no bound on their finite count or their diameter. The support bound forces \(K_*\supset C_m\ominus C\delta_m B\): if \(x+C\delta_m B\subset C_m\), all supporting functionals at \(x\) are at most \(h_{K_*}\). Write \(F\) for the filled union of \(K\) and \(D_m\), namely the complement of their unbounded common exterior. Then
\[
 F\setminus K\ \subseteq\ (C_m\cup K)\setminus K\
 \subseteq C_m\setminus(C_m\ominus C\delta_m B).
\]
For the first inclusion, \(C_m\cup K\) has connected exterior. Indeed every rival component meeting \(C_m\) is convex and attaches by a connected convex set; no two rival components meet. For precision, arbitrarily small open convex thickenings have the same star nerve plus isolated convex pieces (use positive separation for the finitely many disjoint compact pieces). Their union has no holes, by the nerve theorem or induction on the convex attachments. A bounded complementary component of the original compact union would contain a point still outside all sufficiently small thickenings that could not reach infinity avoiding the smaller original union. This is a contradiction.

The area on the right is \(O(\delta_m)\) uniformly: \(C_m\) is bounded with uniformly bounded perimeter, and its convex inner parallel sets have perimeter at most that of \(C_m\). Every nonempty open filled discrepancy outside \(K\) supports a nonzero Dirichlet eigenfunction at \(k^2\). Use the physical field of \(K\), which is smooth in its fluid and vanishes on its own wall and on the exposed boundary of \(D_m\) by equality in the common unbounded exterior. The trace on the rest of the filled boundary follows by continuity. For an arbitrarily shaped open discrepancy take a nonzero real quadrature and truncate it toward zero in positive or negative level domains; the truncated functions have compact support away from the zero boundary, proving the \(H^1_0\) property. Faber–Krahn bounds its area below by \(\pi j_{0,1}^2/k^2\). Consequently for every fixed \(k_{\max}\) and all sufficiently large \(m\), every equal-data convex-component rival at \(0<k\le k_{\max}\) must contain \(D_m\) in one component. It must be \(K_*\), which already meets the interior of \(D_m\) since its erosion of \(C_m\) contains any fixed interior ball of the reference for large \(m\). Convexity then gives \(C_m\subseteq K_*\).

In particular, if the fixed reference is genuinely nonconvex, there are no buried convex-component rivals even at arbitrary frequency for all large \(m\): the inner erosion of the convex hull already contains an open ball exterior to \(D_m\). The frequency band in the preceding result is used to eliminate possible crossings when no nesting is assumed.

## 4. Buried nonconvex rivals with one-sided exterior rolling

Assume only that the single component \(K_*\) has an exterior rolling disk of radius \(\rho>0\) at each point. A smooth filled component with this property has a continuous metric projection from exterior points of clearance \(s<\rho\), by the strictly internally tangent smaller disks. For any \(a<\rho\) its exterior therefore retracts continuously into clearance \(\ge a\), displacing points by at most \(a\). If \(\epsilon=\sup_{\partial D_m}\operatorname{dist}(x,K_*)>0\) and \(2\epsilon<\rho\), take \(a=2\epsilon\). Every exterior point deeper than \(a\) inside \(D_m\) would have a path to infinity, whose displaced path still starts inside and has clearance \(a\) at a crossing of \(\partial D_m\), contrary to \(\epsilon<a\). Thus \(D_m\ominus2\epsilon B\subset K_*\). The same inclusion follows directly from connectedness of the exterior when \(\epsilon=0\).

Under nesting, Section 2 gives \(\epsilon=O(\delta_m)\). The area of the remaining uniformly smooth boundary collar is \(O(\delta_m)\), so no strictly buried soft rival can match on the fixed frequency band for large \(m\). All its other components may have arbitrary geometry. For the near-enclosure \(K\subset D_m^{+\tau}\) use \(\epsilon=O(\delta_m+\tau)\) instead. The smooth embedded \(D_m\) have a uniform two-sided normal collar by \(C^2\) convergence, so \(D_m^{+\tau}\) is a filled Jordan solid for small \(\tau\); hence it contains the filled union. Both the true and rival differences lie in the same thin collar and the soft discrepancy argument applies in both directions. The constants for this extension depend on the fixed clearance prior and frequency band.

Finite exterior Laurent truncations approximate the normalized Riemann map of any smooth planar Jordan solid in every specified finite \(C^r\) boundary norm. The conformal derivative stays nonzero up to the boundary, and sufficiently accurate truncations preserve embeddedness. Applying this experiment after choosing one such approximation gives the stated family near an arbitrary simply connected smooth reference.

**Limit.** A competitor with an arbitrarily narrow exterior inlet can approach every boundary point while omitting a large sealed chamber in the limit. The actual point coverage alone does not settle these hidden chambers. The all-convex conclusion leaves competitors that strictly contain the true solid; the lower support bounds place no upper bound on their size.
