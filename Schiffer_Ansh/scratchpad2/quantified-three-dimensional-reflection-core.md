# A polynomial support estimate for rough convex hosts near a three-dimensional reference

Fix a smooth strictly convex body \(E\subset\mathbb R^3\) with positive principal curvatures. Let \(D\) be a smooth convex sound-soft host at filled Hausdorff distance \(\epsilon\le\epsilon_E\) from \(E\). Let \(K\subset E_{+\epsilon}\) be a smooth sound-soft rival star-shaped about an arbitrary interior point. If the complete far fields under one plane at \(k\ge1,d\in S^2\) agree, then
\[
 h_K(u)\ge H_{E,d}(u)-C_E\big(\sqrt\epsilon+k^{-1/160}\big)
                         \qquad(u\in S^2).                           \tag{1}
\]
Here \(H_{E,d}(u)\) is the supremum of \(u\cdot p\) over the grazing rim of \(E\) and the specular points with outgoing unit direction \(r\perp u,\ r\ne d\). The specular point has outward normal \((r-d)/|r-d|\). All three-dimensional orientations are included. For a unit ball, this in particular gives the [sharp geometric core](compulsory-reflection-core-of-a-ball.md) up to the error in (1), with no curvature bound on either approximating body. The constants are qualitative. We give a conservative exponent to keep the losses in the elementary oscillatory estimates explicit.

## The size of a deficient patch

Take any point \(p\) from the indicated target set with deficit \(u\cdot p-h_K(u)\ge s\), where \(0<s<s_E<1\). Put \(\nu=\nu_E(p)\). We can assume \(\epsilon\le c_0s^2\). Otherwise the deficit is already bounded by \(C_E\sqrt\epsilon\). Use \(L=E_{+\epsilon}\cap\{u\cdot x\le h_K(u)\}\) as an enclosing cap of \(K\). Put \(\delta=c_1s^2\). The same cutoff construction as in the [three-dimensional exact chord proof](convex-reflected-chords-three-dimensional-hausdorff.md), with zero near \(L\) and one off \(N_\delta(L)\), gives a free outgoing volume source \(H\) with
\[
        \operatorname{supp}H\subset N_\delta(L),\qquad
                 \|H\|_{2}\le C_E k s^{-4}.
\]
Indeed its two commutator terms have respective budgets \(C_E\delta^{-1}k\) and \(C_E\delta^{-2}\), by the uniform point-star Dirichlet resolvent. The observation wall patch lies within \(u\cdot x>h_K(u)\). Even if the rival protrudes outside the true host, nearby exterior points in this half-space can reach infinity there while avoiding \(D\). Choose a separating normal to the convex \(D\) at the exterior point and a ray direction nonnegative against both that normal and \(u\); if they are opposite a common perpendicular works. Hence exact far-field equality provides the native zero trace there, as in the [planar access proof](reflection-core-sharp-trace-rate.md).

As in the [planar rolling estimate](quantified-planar-reflection-core.md), for \(y\in L\) we have \(|p-y|\ge s\) and \((p-y)\cdot\nu\ge c_E|p-y|^2-C_E\epsilon\). Thus \(v=(p-y)/|p-y|\) has \(|v-d|\ge c_Es\), since \(d\cdot\nu\le0\). For a specular test \(|v-r|\ge|u\cdot v|\ge c_Es\); for a grazing test \(r=d\). On plane tangent coordinates let \(x(t)=p+t+f(t)\nu\) be the local upper graph of \(D\). The uniform inner/outer parallel squeeze gives \(|f(t)|\le C_E(\epsilon+|t|^2)\) and \(|\nabla f(t)|\le C_E(\sqrt\epsilon+|t|)\), by concavity and one-dimensional forward and backward difference quotients on each coordinate line.

Restrict \(t\) to a disk of radius \(\ell_0=c_1s^2\). For all \(z\in N_{2\delta}(L)\) the arrival direction \(v_t=(x(t)-z)/|x(t)-z|\) and its reflected target \(r_t=d-2(d\cdot\nu_t)\nu_t\) retain \(|v_t-d|,|v_t-r_t|\ge c_Es\), with \(|x(t)-z|\ge c_Es\). This follows by comparison with the preceding \(y\), since changes of the arrival direction are \(O_E((\epsilon+\ell_0+\delta)/s)\) and changes of the unit wall normal are \(O_E(\sqrt\epsilon+\ell_0)\). Choose \(c_0,c_1\) sufficiently small. In any dimension one has
\[
        |\Pi_{\nu_t^\perp}(v_t-d)|\ge\tfrac12|v_t-d|\,|v_t-r_t|.
\]
Indeed, abbreviating the tangential components by \(v_T,d_T\), the square of the left side minus the square of the right side is \(|v_T|^2|d_T|^2-(v_T\cdot d_T)^2\ge0\). The graph parametrization has both tangent singular values at least one. The wall phase \(\phi(t,z)=|x(t)-z|-d\cdot x(t)\) therefore has \(|\nabla_t\phi|\ge c_Es^2\) on the whole patch and the enlarged source collar.

## Tracking the squared-kernel estimate

Normalize a nonnegative smooth bump \(w\) on the wall parameter disk to integral one, with \(|w|\le C_Es^{-4}\), \(|\nabla w|\le C_Es^{-6}\). The tested kernel is \(P(z)=\int w(t)e^{ik\phi(t,z)}/(4\pi|x(t)-z|)\,dt\). Take a smooth \(\zeta\) supported in \(N_{2\delta}(L)\), equal to one on \(N_\delta(L)\), with \(|\nabla\zeta|\le C_Es^{-2}\). The preceding chord proof writes \(k\zeta P\) as a fixed finite sum of oscillatory integrals against \(dt\) or a single signed Hessian measure \(\partial_{ab} f(t)\,dt\), with coefficient \(A(t,z)\). The total variations have fixed total mass and give \(O_E(\lambda)\) on parameter disks of radius \(\lambda\le1\), independently of \(s\). Indeed each absolute Hessian entry is bounded by \(-\Delta f\), whose mass bound on disks follows from integration against a cutoff with gradient \(O(1/\lambda)\) and bounded slope on the larger fixed graph chart.

The coefficients satisfy the relaxed bound
\[
              |A(t,z)|+|\nabla_z A(t,z)|\le C_E s^{-15}.            \tag{2}
\]
For details write \(R=|x(t)-z|\), \(P_0=\nabla_t\phi\), \(B(P_0)=P_0/|P_0|^2\). After integrating by parts once in \(t\), the terms are given by
\[
     \zeta B\cdot\nabla_t(w/R),\qquad
     \zeta (w/R)\,DB:\nabla_t^2\phi
\]
up to fixed factors. We have \(|B|,|DB|,|D^2B|\le C_E(s^{-2},s^{-4},s^{-6})\) respectively, and \(|\nabla_z P_0|\le C_Es^{-1}\). Each entry of \(\nabla_t^2\phi\) has a part \(O_E(s^{-1})\) and a coefficient \(O_E(1)\) multiplying the corresponding Hessian entry of \(f\); their \(z\)-derivatives cost at most one extra inverse power of \(s\). The kernel \(1/R\) and its first derivatives are bounded by \(C_Es^{-1}, C_Es^{-2}\), its mixed \(t,z\) derivative by \(C_Es^{-3}\). In particular before \(z\)-differentiation the largest regular coefficient has order \(s^{-10}\) and the curvature coefficient has order \(s^{-9}\). Differentiating \(DB\) costs at most three extra inverse powers, and differentiating the external cutoff costs two. Bound (2) follows.

Square the \(L^2_z\) norm of each term and integrate in \(z\) first. The parameter near-diagonal part \(|t-t'|<\lambda\) costs at most \(C_Es^{-30}\lambda\) by the curvature-measure bound. On its complement the two wall points \(x,x'\) are separated by at least \(\lambda\). Within a tube of radius \(2\sigma\) around their joining line the compact source integration costs \(C_Es^{-30}\sigma^2\). Outside the tube of radius \(\sigma\), \(|\nabla_z(R-R')|\ge c_E\lambda\sigma\) by the cross-product formula. Its Hessian is \(O_E(s^{-1})\). Use a smooth tube cutoff with first derivative \(O(1/\sigma)\). With \(\lambda,\sigma\le1\), one integration by parts in \(z\) bounds the remaining inner integral by \(C_Es^{-31}k^{-1}\lambda^{-2}\sigma^{-2}\), since (2) bounds both the product and its derivative by \(C_Es^{-30}\). All the support and volume bounds are uniform. As a result,
\[
    k^2\|\zeta P\|_2^2
         \le C_Es^{-31}(\lambda+\sigma^2+
                              k^{-1}\lambda^{-2}\sigma^{-2}).
\]
Set \(\lambda=\sigma^2=k^{-1/4}\). The exact normalized wall pairing has modulus one, so the source estimate and Cauchy–Schwarz give \(1\le C_Es^{-39/2}k^{-1/8}\). Hence \(s\le C_E k^{-1/156}\), which implies the stated weaker exponent. Deficits above the fixed small cutoff are handled by first applying the estimate just below that cutoff and using boundedness of both bodies, as in the planar proof. Taking the supremum over test points proves (1).

For a centered ellipsoid \(E=\{x:x^TQx\le1\}\) of smallest and largest semiaxes \(b,a\), define \(n=Qd/|Qd|\), \(H=b^2/(\sqrt2a)\), \(r_0=bH/[4(2a+b)]\), and \(t=C_E(\sqrt\epsilon+k^{-1/160})\). The ball \(B_{r_0-t}(-r_0 n)\) is contained in every convex rival when \(t<r_0\) and \(\epsilon\le a/4\). To check it, \(K+\bar B_t\) contains every grazing point and its hull, the central ellipse section with a transverse disk of radius \(b\). A unit outgoing \(r\perp n\) with \(d\cdot r\le0\) has specular point at \(n\)-height \(-H'\le-H\). Condition (1) at both normals \(n,-n\) ensures an intersection with that *plane* at some \(y\), with \(|y|\le2a\). Interpolating its transverse projection with the radius-\(b\) base disk gives a centered radius-\(b/2\) disk at every depth from 0 to \(2r_0\). This cylinder contains \(B_{r_0}(-r_0 n)\). Support comparison subtracts \(t\) and proves the claim for \(K\).

**What worked.** The inverse powers lost to the patch and its source tube are finite despite unbounded principal curvatures of the actual hosts. The off-diagonal source integration supplies an explicit algebraic gain; one curvature derivative suffices in the wall integration.

**Where it stops.** The result gives a location and thickness requirement on a matching convex rival. It does not identify its whole boundary or provide an experimental far-field noise tolerance. The exponent and unspecified shape-dependent constants have not been optimized.
