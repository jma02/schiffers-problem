# First-order distance from a traveling plane to the common responses of bounded incident beams

Fix \(k>0\) and two distinct nonempty compact regular-closed sound-soft solids with connected exteriors in dimension \(n\ge2\). Use their variational Dirichlet scattering problems. Let \(F_1,F_2\) be the scattered far-field maps, with the same normalization, and put
\[
 V=\{\mu\in\mathcal M(S^{n-1};\mathbb C):F_1\mu=F_2\mu\},\qquad
 D=\{v:\delta_v\in V\}.
\]
Here \(\mathcal M\) denotes finite complex measures and each plane has unit amplitude at the chosen origin. The return-space injection into a bounded discrepancy eigenspace gives \(\dim V<\infty\), including for crossing walls. In particular \(D\) is finite. [Injection for distributions and rough walls](333-receiver.md)

Choose any nonempty open observation aperture. There are finitely many ordinary receiver bearings in it such that, on writing \(P\mu=((F_1\mu)(\theta_j))_j\) and \(B=\{P\mu:\mu\in V,\ \|\mu\|_{\rm TV}\le1\}\),
\[
 c\,\mathrm{dist}(d,D)\ \le\ \mathrm{dist}(P\delta_d,B)
       \ \le\ C\,\mathrm{dist}(d,D) \qquad(d\in S^{n-1}) .                 \tag{1}
\]
Use Euclidean chord distance on the sphere and Euclidean distance on the finite complex data vector. If \(D=\varnothing\), the middle expression in (1) has a strictly positive minimum. The constants may depend on the pair, frequency and aperture. The same finite receiver set works with the two solids interchanged, by taking the union of their receiver sets. Every member of \(B\) is the common response of its beam on the two solids. Allowing beam variation \(1+\eta\), with \(\eta\ge0\), enlarges \(B\) to \((1+\eta)B\) and reduces its distance from any point by at most \(\eta\max_{b\in B}\|b\|\).

Thus even a high order of angular contact between the *two plane columns* permits only first-order contact between the native plane-column curve and the entire convex set of common beam responses of variation at most one. The order in (1) is sharp whenever a matching bearing exists, by its upper bound. Only receivers of the one original plane are needed to form \(P\delta_d\). Constructing \(B\) requires information about the proposed pair. [Order of angular contact of two plane columns](320-agreement-jet.md)

## A finite-aperture receiver exposing each physical plane

For a single such solid \(K\), let \(f_\theta(\omega)=(F_K\delta_\omega)(\theta)\). In any open aperture there is a fixed finite set of bearings such that for **every** \(d\) a complex linear combination \(R_d\) of these rows satisfies
\[
 R_d(d)=1,\qquad |R_d(\omega)|\le1-c_0|\omega-d|^2.                    \tag{2}
\]
The row coefficients can be chosen uniformly bounded in \(d\). The same rows span the full complex first jet (value and tangential derivatives) at each bearing.

To prove this, write \(X=C^2(S^{n-1};\mathbb C)\), and \(Y\subset X\) for the closed linear span of the aperture rows. For every \(x\in\partial K\), the incident trace row \(a_x(\omega)=e^{ik\omega\cdot x}\) belongs to \(Y\). Indeed a continuous linear functional \(T\) annihilating the rows defines angular incidence of distribution order at most two with entire incident field \(H(x)=T(a_x)\). Linearity and continuous dependence of the variational exterior solution on the smooth incident field on bounded sets give scattered far field \(T(f_\theta)\). Equivalently, the plane solutions depend smoothly on the incident parameter in local energy norm, by applying the fixed outgoing solution operator to the smooth cutoff incident fields. The scattered field vanishes on the connected exterior by angular analyticity and Rellich uniqueness. Its total is then \(H\) on that exterior, and the zero extension of the total is in \(H^1_{\rm loc}\). If \(H(x)\ne0\) at a boundary point, division by \(H\) in a small ball would put the indicator of the exterior in \(H^1\) there. An \(H^1\) indicator has weak gradient zero, so is constant a.e. on a ball. Both the solid interior and the exterior contain open sets in this ball by regular closedness. This proves \(T(a_x)=0\), and Hahn–Banach proves the assertion about \(Y\).

Take a probability \(\tau\) of full support on the compact wall and set
\[
 h_d(\omega)=\int_{\partial K}e^{ik(\omega-d)\cdot x}\,d\tau(x)\in Y .
\]
For nonzero \(q\), the projection \(q\cdot\partial K\) contains an interval. Indeed for every \(x\) in a fixed interior ball, a ray from \(x\) perpendicular to \(q\) exits the compact solid at a boundary point with the same projection. Thus the wall cannot be contained in any phase lattice \(e^{iq\cdot x}=\mathrm{const}\), and the covariance of \(\tau\) is positive definite. Expanding the squared modulus of its characteristic function at the origin gives deficit \(q^T\operatorname{Cov}(\tau)q+O(|q|^3)\). Compactness on \(0<|q|\le2k\) away from zero supplies the remaining gap. Taking \(q=k(\omega-d)\) gives (2) for \(h_d\) uniformly in \(d\). This extends the wall-phase observation to a rough wall and will transfer it to actual far-field receivers. [Wall-phase estimate for smooth patches](20-source-cancellation.md)

The aperture rows span all first jets at \(d\). Otherwise a nonzero linear functional on these jets would annihilate \(Y\) and hence all \(a_x\), giving \((a+ikv\cdot x)e^{ikd\cdot x}=0\) for every \(x\in\partial K\), for a complex scalar \(a\) and a complex tangent vector \(v\). The real affine span of the wall is full, so \(a=v=0\). Finite sets of rows spanning the jets at individual \(d\)'s continue to span them in a neighborhood. A finite cover therefore gives one finite row set with uniformly bounded right inverses for its first-jet evaluation maps in local orthonormal frames.

The \(h_d\) form a compact family in \(Y\). Given \(\varepsilon>0\), a finite collection of finite row combinations approximates this family in \(C^2\) to error \(\varepsilon\). For each \(d\), correct its chosen approximant by the preceding fixed rows to match the value and first derivatives of \(h_d\) exactly at \(d\). The resulting \(R_d-h_d\) has \(C^2\) norm \(O(\varepsilon)\), uniformly, and vanishing first jet at \(d\). Taylor's formula along a shortest great-circle arc gives \(|R_d(\omega)-h_d(\omega)|\le C'\varepsilon|\omega-d|^2\). Fixing sufficiently small \(\varepsilon\) gives (2) with bounded coefficients on the final finite set of receivers.

In particular a single **complex weighted reading** normalized to be one on the native plane has, on every complex input with \(\|\mu\|_{\rm TV}\le1\), the one-sided deficit
\[
 1-\Re\int R_d\,d\mu\ \ge\ 1-\|\mu\|_{\rm TV}
               +c_0\int|\omega-d|^2\,d|\mu|(\omega).                    \tag{3}
\]
Equality of the reading with one forces \(\mu=\delta_d\). This uses the native scattered field and applies at its original phase center.

## The linear lower bound for the pair

Choose \(P\) from the preceding construction for \(K_1\) and set \(p_d=P\delta_d\). The first-jet assertion gives \(p_v\ne0\) and \(D_u p_v\notin\mathbb C p_v\) for every nonzero real tangent vector \(u\). The unit ball of \(V\) is compact in variation norm, so \(B\) is compact. By (3), \(p_d\in B\) exactly when \(d\in D\). This gives a uniform positive distance on compact sets separated from \(D\), including the whole sphere when \(D\) is empty. The upper bound in (1) follows by using the nearest \(p_v\in B\) and smoothness of the native column.

Fix \(v\in D\) and split each \(\mu\in V\) as \(a\delta_v+\nu\), where \(\nu\in V_v=\{\eta\in V:\eta(\{v\})=0\}\). The summands have disjoint variation, so \(\|\mu\|=|a|+\|\nu\|\). On \(V_v\) one has
\[
 \int|\omega-v|^2d|\nu|(\omega)\ \ge\ b_v\|\nu\|_{\rm TV},\qquad b_v>0 .
\]
Indeed the left side is a norm there and \(V_v\) is finite dimensional. If \(V_v=0\), the assertion is vacuous. Suppose now \(d_j\to v\), \(t_j=|d_j-v|>0\), and some \(\mu_j=a_j\delta_v+\nu_j\) in the unit ball satisfies \(\|p_{d_j}-P\mu_j\|=o(t_j)\). The real part of \(R_v\) has a smooth maximum of one at \(v\), hence \(1-\Re R_v(d_j)=O(t_j^2)\). Apply its fixed receiver weighting to the assumed data difference. Formula (3) at \(v\) and the last norm bound yield \(\|\nu_j\|=o(t_j)\). Consequently \(p_{d_j}-a_jp_v=o(t_j)\) and \(a_j-1=O(t_j)\). Pass to a subsequence on which \((d_j-v)/t_j\to u\) and \((a_j-1)/t_j\to a'\). Then \(u\) is a unit tangent vector and \(D_u p_v=a'p_v\), contradicting the first-jet assertion. This supplies a positive local constant at each of the finitely many bearings and proves (1).

## An isolated matching atom survives both receiver tests in the reciprocal model

At an exact matching direction the common response body contains \(p_d\), through \(\delta_d\) itself. The compulsory second returning input \(\delta_{-d}+J F_1\delta_d\), in the free-identity normalization with \(Jf(\omega)=\overline{f(-\omega)}\), has variation strictly larger than one because \(F_1\delta_d\) is a nonzero smooth density. Rescaling this beam to unit variation changes its physical response.

In fact, start with **any** such physical \(K\) and any \(d\). The reciprocal model gives an abstract unitary endpoint arbitrarily close to its scattering matrix in smooth-kernel seminorms. Its space of returning distributions with the original matrix is exactly the span of \(\delta_d\) and \(\delta_{-d}+JF_K\delta_d\). Thus \(d\) is the only returning pure bearing. Both endpoints can simultaneously be required to satisfy (2), (3), the full first-jet condition and (1). [Reciprocal one-column model](333-atomic-rank.md)

Indeed these native receiver properties are open under small \(C^2\) perturbations of the fixed finite rows. Their first-jet evaluations remain onto with uniformly bounded right inverses by compactness. Applying the old uniformly bounded weights to the new rows perturbs each \(R_e\) by \(O(\varepsilon)\) in \(C^2\), uniformly in the bearing \(e\). Use the perturbed right inverses to correct the value and first derivative at \(e\) to the old ones. The remaining difference is bounded by \(C\varepsilon|\omega-e|^2\), so (2) persists with a smaller positive constant. Formula (3) and the proof of (1) now apply to the abstract endpoint as well. This proves that finite-dimensional return, time reversal, and quantitative exposure by physical receivers at both endpoints together cannot force a second pure atom. The geometry of a second sound-soft solid would impose further conditions.
