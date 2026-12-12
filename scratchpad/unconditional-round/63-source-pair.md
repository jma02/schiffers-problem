# What remains of the native walls in an exactly nonradiating source difference

Suppose two distinct bounded sound-soft solids \(D_1,D_2\subset\mathbb R^n\), \(n\ge2\), with one-sided \(C^2\) walls and connected exteriors have the same complex far field for the single plane \(P=e^{ikd\cdot x}\). Write \(T_i\) for their native totals extended by zero through the material, \(\Gamma_i=\partial D_i\), and \(q_i=\partial_{\nu_i}U_i\), with \(\nu_i\) out of the solid. For \(L=-\Delta-k^2\),
\[
 v=T_1-T_2,\qquad Lv=\mu=-q_1\,dS_1+q_2\,dS_2.
\]
The function \(v\in H^1\) is compactly supported by Rellich. The exact far column of \(\mu\) is zero. The conclusions below concern this particular difference of **native** sources and hold with trapped pockets or intersecting walls. [Source identity and the on-shell cancellation](20-source-cancellation.md)

## Removing a source patch can reverse the incident plane

Let \(O\) be a full ball on which \(\mu=0\), meeting \(\Gamma_1\). Then \(\Gamma_1\cap O\subset\Gamma_2\). Indeed no relatively open patch of a native wall can have identically vanishing pressure: the Dirichlet and Neumann data would vanish and force the total to vanish in its connected exterior. Exchanging indices gives local equality of the walls wherever either is present. Shrink around one wall point, and the common patch has \(q_1=q_2\) by equality of the surface measures and continuity. There are two possibilities.

* With the same material side, \(v\) solves homogeneous Helmholtz on the ball and is zero on its material side. It vanishes throughout the ball. The native fields therefore agree on the adjacent joint-fluid component. Propagation of a coincident patch along that component identifies the whole wall components, even if the adjacent joint-fluid component is bounded. [Local patch propagation](../../finite-list/finite_list.tex#L374) · [Application on a bounded joint-fluid component](../../finite-list/finite_list.tex#L7422)
* With opposite material sides, \(v\) is a single analytic field across the patch, equal to \(U_1\) in the first local fluid and \(-U_2\) in the second. Take a real path from a far common basepoint through \(E_1\) to the patch, traverse it using this solution, and return through \(E_2\) along the determination \(-U_2\). The common total germ at the basepoint has continued to **its negative**. Its scattered germ \(w=U-P\) returns as \(-w-2P\). In particular this continuation has changed the coefficient of the incoming plane by \(-2\), with the same phase origin. Repeating the loop twice returns the starting germ. The jump on the far end cannot agree with any entire Helmholtz field: the jump is \(-2U\), and an entire extension of \(U\) would give an entire outgoing extension of \(U-P\), forcing \(U=P\) on the native wall. The component of \(\mathbb R^n\setminus\operatorname{supp}\mu\) containing this patch is bounded. Otherwise continuation from the far region where \(v=0\) would make \(U_1\) zero on its local fluid side.

Thus a determination with only additive entire jumps at the far end cannot lose a nonshared wall patch in the source difference. This uses an explicit path and a solution on the joining ball. Two different germs at an endpoint alone would not guarantee continuation of the first along the reverse of the second path. An existing example for other incidence has additive entire jumps. [Loop-access qualification](../finite-list-shell-and-overlap-audit.md) · [Physical example of additive entire jumps](53-boundary-monodromy.md)

## Every translation direction retains a cubic singularity

For a real unit vector \(a=(a_1,a_2)\) put \(v_a=a_1\Re v+a_2\Im v\) and use the same convention for \(q_{i,a}\). For a unit spatial vector \(e\), let
\[
 J(e,a)=\int_{\Gamma_1\cup\Gamma_2}|e\cdot\nu|^3
  |\mathbf1_{\Gamma_1}q_{1,a}-\mathbf1_{\Gamma_2}q_{2,a}|^2\,d\mathcal H^{n-1}.
\]
Here \(\nu\) is either choice of unit normal to the union almost everywhere. Nonparallel intersections have zero surface area. The integral counts a shared surface only once, allowing either material orientation. For this fixed pair,
\[
 \min_{e,a}J(e,a)>0,\qquad
 \int v_a(x+te)v_a(x)\,dx
   =\|v_a\|_2^2-\frac{t^2}{2}\|\partial_e v_a\|_2^2
                         +\frac{|t|^3}{12}J(e,a)+o(|t|^3).                \tag{1}
\]
The remainder in (1) is asserted for each fixed \(e,a\).

Here is the local limit behind (1). For any continuous compactly supported test \(\chi\),
\[
 \lim_{t\downarrow0}\frac1t\int \chi(x)
   |\partial_e v_a(x+te)-\partial_e v_a(x)|^2\,dx
   =\int_{\Gamma_1\cup\Gamma_2}\chi|e\cdot\nu|^3
      |\mathbf1_{\Gamma_1}q_{1,a}-\mathbf1_{\Gamma_2}q_{2,a}|^2\,dS.    \tag{2}
\]
Slice in the direction \(e\). For almost every base point \(y\in e^\perp\) the line meets both compact walls transversely in finitely many points, by Sard's theorem for the two wall projections. In order of increasing axial coordinate, the jump of the axial derivative of each zero-extended total is \(|e\cdot\nu_i|q_{i,a}\), whether the line enters or leaves that solid. The two jumps subtract at shared endpoints. Away from the walls this derivative is absolutely continuous on almost every slice, with integrable squared derivative locally by boundary \(H^2\) regularity. One can use a fixed smooth cutoff equal to one near both walls and the support of \(v\). The native gradients on this compact set are bounded by boundary regularity. On each such line the limit of the weighted squared increments divided by \(t\) is the sum of the squared jumps times the corresponding test values. The absolutely continuous part contributes zero, by the one-dimensional translation estimate. For passage under the transverse integral, the absolute weighted integral divided by \(t\) is at most \(2\|\chi\|_\infty\|\partial_e v_a\|_\infty\) times the total variation on the line. Those variations are integrable by Fubini for the bulk derivatives and the area formula for the wall jumps. A final area formula supplies the third factor \(|e\cdot\nu|\) and gives (2).

Use a cutoff covering the support to obtain the unweighted limit. The autocorrelation in (1) has second derivative \(-\langle\partial_e v_a(\cdot+te),\partial_e v_a\rangle\). The squared increment in (2) therefore gives its second derivative as \(-\|\partial_e v_a\|_2^2+|t|J(e,a)/2+o(|t|)\). Integrating twice proves (1).

To prove strictness for **every** direction, take an open ball in the interior of one solid outside the other; regular closedness and inequality of the solids give one after a possible interchange. For any \(e\) choose a line through the ball transverse to both walls. The two bounded one-dimensional material slices differ there. Their sets of endpoints must differ, since each starts empty and toggles membership at each transverse endpoint. There is consequently an open patch of just one wall with \(|e\cdot\nu|>0\). The real pressure \(q_{i,a}\) cannot vanish throughout that patch. Its real native quadrature would have zero Cauchy data and vanish in the connected exterior, although at infinity it is a nonzero standing quadrature of the incident plane plus a decaying field. This gives \(J(e,a)>0\). Continuity of the integral in \(e,a\) and compactness give the stated positive minimum. The argument finds an unshared transverse patch even for parallel-sided contacts elsewhere on the two solids.

A consequence is \(v_a\in H^s(\mathbb R^n)\) for every \(s<3/2\) and \(v_a\notin H^{3/2}\) for every nonzero quadrature. For the upper inclusion, each compactly supported gradient component is bounded and has finite total variation, by the piecewise bulk estimate and the two compact smooth walls. Its squared translation increments are at most a constant times the translation length, uniformly in direction. The fractional difference norm then gives every exponent below \(1/2\) for the gradient. For failure at the endpoint, if \(\partial_e v_a\) were in \(H^{1/2}\), Plancherel and dominated convergence would give \(t^{-1}\|\partial_e v_a(\cdot+te)-\partial_e v_a\|_2^2\to0\), using \(|e^{it\xi\cdot e}-1|^2/t\le C|\xi|\). This contradicts (2). In particular the residual native source \(Lv_a\) fails to belong to \(H^{-1/2}\) by high-frequency ellipticity. Averaging the localized limits (their right sides) over \(e\) gives, up to a positive dimensional constant, the squared contrast of the native pressures as a spatial measure. For a strictly nested pair its support is the union of both complete walls, by boundary Cauchy uniqueness applied to each quadrature.

The equal far field permits removal of the *radiation* of the source difference. It does not supply the interior zero extensions whose autocorrelation appears in (1). The formula excludes every smooth compact-potential model for an exact native difference, including in an individual translation direction or quadrature. It leaves the strictly nested case, where both surface sources persist and can cancel on the frequency sphere, unresolved.
