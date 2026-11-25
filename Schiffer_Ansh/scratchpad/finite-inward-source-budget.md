# A measured total-variation budget for inward sources at a fixed frequency

Consider one smooth compulsory planar soft room which is the whole true obstacle \(G\), with one traveling incident plane wave at \(k>0\). Use the far-pattern normalization \(q(\omega)=\int_{\partial D}e^{-ik\omega\cdot x}\partial_{\nu_D}U_D(x)\,ds_x\), where the normal points from solid to fluid. More generally the same argument applies to an isolated compulsory room with a known smooth background illumination in it and its separately normalized partial pattern. A proposed partial solid \(K\) can be disconnected, has compact \(C^2\) wall and connected exterior, and has closure in a trial domain \(L\Subset G\). Suppose the measured germ yields Cauchy values \(u,g=\partial_{\nu_L}u\) along the outer test curve \(\partial L\), which the putative smaller generator must match. For example continue from the exterior through the original smooth wall along a path to a whole test collar disjoint from \(\bar K\). A proper rival is positively separated from the original wall, and continuation along such a path is the rival's actual field by unique continuation. If the measured outgoing germ continues on the connected exterior of the proposed compact support, this matching property is automatic. [Inward localization](full-rank-inward-room-tests.md)

## 1. Read an upper bound for the allowed source measure from one collar

Let \(\varphi\) be any real Helmholtz solution strictly positive on \(\bar L\). Define the measured finite number

\[
 B_\varphi=\int_{\partial L}
       \bigl(\varphi\,|g|+|u|\,|\partial_{\nu_L}\varphi|\bigr)\,ds .
\]

Every such proposed filling satisfies

\[
       \int_{\partial K}\varphi(x)|\partial_{\nu_K}U_K(x)|\,ds_x
                         \le B_\varphi .
\]

In fact put \(\rho=|U_K^0|\), with the superscript denoting zero extension through the solid. For each \(\epsilon>0\) the convex smoothing \(\rho_\epsilon=(|U_K^0|^2+\epsilon^2)^{1/2}-\epsilon\) and its entire first jet are zero on the inner wall from both sides. In the fluid its Helmholtz image is bounded below by \(-k^2\epsilon\): the Hessian in the two real values of \(U\) is positive semidefinite, and \(\rho_\epsilon-U\cdot\nabla_U\rho_\epsilon\ge-\epsilon\). Thus \((\Delta+k^2)\rho\) is a positive Radon measure. On every wall patch with nonzero conormal, \(\rho\) vanishes there and its fluid normal derivative into the exterior is \(|\partial_{\nu_K}U_K|\). This follows by flattening the smooth wall and using \(U_K(z+s\nu)=s[\partial_\nu U_K(z)+o(1)]\) with its \(C^1\) first jet. Integration on approach surfaces gives that boundary part of the positive measure, and at conormal zeros the claimed lower bound contributes zero. In the positive-value fluid the remaining absolutely continuous density is \(|\operatorname{Im}(\bar U_K\nabla U_K)|^2/\rho^3\).

Integrate \(\varphi(\Delta+k^2)\rho_\epsilon\) by parts over \(L\). The outer integral is at most \(B_\varphi\), by \(|\partial_\nu \rho_\epsilon|\le |g|\) and \(\rho_\epsilon\le |u|\). Testing against inner compact cutoffs and taking \(\epsilon\downarrow0\) gives the asserted bound, including any irregular interior nodal curves. More sharply, subtract from \(B_\varphi\) the integral of the displayed positive fluid density times \(\varphi\) on any known continued free subset of \(L\). A sharper outer endpoint uses the signed limit of the boundary flux \(\int_{\partial L}(\varphi\partial_\nu\rho_\epsilon-\rho_\epsilon\partial_\nu\varphi)\), computed from \(u,g\); at \(u=0\) the smoothing derivative is zero. Fatou on internal nonnegative measures gives the same bound with this signed outer quantity.

Let \(P\Subset L\) be the proposed closed carrier, \(\bar K\subset P\). For every finite set of directions and complex coefficients one obtains

\[
 \left|\sum_{j=1}^m c_j q(\omega_j)\right|
 \ \le\ B_\varphi\,
   \max_{x\in P}\frac{\left|\sum_{j=1}^m c_j e^{-ik\omega_j\cdot x}\right|}
                           {\varphi(x)} .
\]

This whole collection of *finite* inequalities is necessary and sufficient for \(q\) to be produced by a complex measure \(\mu\) on \(P\) with \(\int\varphi\,d|\mu|\le B_\varphi\). Indeed the left side defines a bounded linear functional on the span in \(C(P)\) of \(e^{-ik\omega\cdot x}/\varphi(x)\). Any linear dependency is respected by the inequality. Hahn–Banach followed by the complex Riesz representation theorem gives a measure of norm at most \(B_\varphi\) representing that functional; divide it by \(\varphi\) to obtain \(\mu\). Conversely such a measure immediately gives all inequalities. Therefore failure of this capped source class has a strict finite-receiver witness, even when an unconstrained interior distribution or arbitrarily large \(L^2\) source produces the exact data.

**What worked.** The absolute-value Helmholtz measure and a positive exact test function replace unspecified conormal estimates with an observed Cauchy norm. **Limit.** Passing the capped-measure test alone does not make a carrier the boundary of a physical Dirichlet obstacle. The full Cauchy collar is input to the norm even when only two receiver values form the violation.

## 2. Two receivers force a quantitative minimum transverse width

Choose coordinates so that the proposed line is \(y=0\) and \(R\) is reflection in that line. Suppose \(L\) lies in \(|y|<\pi/(2k)\). Its length along the line is unrestricted. The explicit positive multiplier is \(\varphi=\cos(ky)\). If \(P\subset\{|y|\le h\}\), the two probes at \(\omega,R\omega\) differ on \(P\) in modulus by \(2|\sin(k\omega_y y)|\). Hence necessarily

\[
 |q(\omega)-q(R\omega)| \le
       2B_\varphi\,\frac{\sin(k|\omega_y|h)}{\cos(kh)}
       \le 2B_\varphi\tan(kh).
\]

In particular a measured defect \(\delta>0\) at just one pair implies

\[
         \sup_{\bar K}|y| \ \ge\ k^{-1}\arctan\!\frac{\delta}{2B_\varphi}.
\]

If \(B_\varphi=0\), even a nonzero partial pattern is impossible. For a translated line one first removes its known far translation phase. The bound applies to compact smooth test domains in the strip. It also holds for a finite rounded rectangle or a Lipschitz rectangle in a free analytic collar by the same Green identity. Larger families of probes or optimized positive multipliers can be used without changing the carrier criterion.

**What worked.** The estimate is uniform over the number, roughness and longitudinal extent of the proposed obstacles within the chosen core. Prior thin-carrier results bounded the same antisymmetry defect by an existence constant times the thickness, using a family compactness argument. The bound here is a measured, quantitative test on a specified interior core at arbitrary frequency. [Prior thin-carrier estimate](thin-carrier-data.md)

## 3. An analytic rank-two ellipse with a nonpolar focal segment

Let \(G\) be any planar ellipse, take \(y=0\) as its major axis, and let \(d_y\ne0\). Choose \(k^2\) off the Dirichlet spectrum of \(G\). Its two real source quadratures are independent: otherwise the missing real quadrature continues regularly through the wall, producing a nonzero interior Dirichlet eigenfunction at \(k^2\). Any desired number of room eigenvalues below \(k^2\) is possible by scaling and avoiding the discrete resonant radii. The exact complex nonzero exterior is connected, so \(G\) is a single measured room. The confocal partial waves also continue the total throughout the complement of the closed focal segment. [Ellipse field proof](soft-ellipse-angular-audit.md) · [Quadrature rank](room-quadrature-rank.md)

At least one reflected pair has \(\delta=|q(\omega)-q(R\omega)|>0\). Otherwise in the physical exterior the odd scattered field vanishes by Rellich. Reflection of the ellipse reduces the odd total to its odd incident part, proportional to \(e^{ikd_xx}\sin(kd_y y)\). That function does not vanish on the entire ellipse since its \(y\) coordinates contain an interval. The complex analytic partial pattern can be sampled until a nonzero pair is found, or the odd-sector optical theorem gives a violation at the forward reflected pair. Only the existence argument is needed here.

Choose \(L\) to be a fixed sufficiently thin smooth capsule containing the focal segment compactly, contained in \(G\cap\{|y|<\pi/(2k)\}\). The known \(\partial L\) lies away from the segment and supplies finite measured \(B_\varphi\). Every putative core supported in a sufficiently thin neighborhood of the segment therefore fails the explicit two-receiver bound. Nevertheless every such open neighborhood supports a smooth *unconstrained* source producing \(q\), by cutting the continued outgoing field off on a smaller neighborhood of the segment. The focal segment has positive \(H^1\) capacity in two dimensions, so a zero-capacity puncture exclusion is inapplicable. The finite-budget test instead forces a positive transverse extent.

To use the bound for full shape identification, choose \(h>0\) strictly below its inferred width and take a closed inner capsule in \(|y|<h\) containing the segment. The wall-crossing/angular theorem gives connected dense nonzero access in the portion of \(G\) outside that capsule: away from the true wall and segment any continuous common zero arc would be confocal, and a second full confocal zero level is excluded by sufficiently high angular separation orders. Thus any proper filling is confined to that one fixed capsule and the finite inequality excludes it. This uses only a finite-thickness inward continuation for the last exclusion and permits a strict margin in both \(B_\varphi\) and the reflected receiver defect. Prior ellipse uniqueness also follows directly from the full angular classification without this budget.

**What worked.** The example combines analytic outer wall, full real radiation rank, unbounded possible spectral index, and a positive-capacity nonspherical continuation carrier. The two-receiver test succeeds where every unbounded-norm inward source test passes. **Limit.** Confinement to the fixed capsule is a separate geometrical step. A finite receiver defect alone cannot exclude an inner rival reaching farther transversely.

## 4. A nonconvex analytic physical room

The same test has actual nonconvex examples independent of the special ellipse continuation formula. Fix \(k\), choose \(a\) so the disk \(B_{a/2}\) has any requested number of eigenvalues below \(k^2\), and avoid the discrete Dirichlet resonances of \(B_a\). Consider the analytic, reflection-symmetric wall \(r=a(1+\epsilon\cos N\theta)\). For sufficiently small \(\epsilon\) it lies in the Hausdorff neighborhood of the disk where the complex nonzero physical exterior stays connected at this \(k,d\), uniformly over the derivatives of the true shape. The enclosing and enclosed concentric disks, together with min–max and the spectral gap at \(k^2\), keep the perturbed domain nonresonant. Take \(N\) large with \(\epsilon N^2>1\), so the signed curvature is negative in an arc about a radial minimum. This supplies a genuinely nonconvex analytic connected single room \(G\) with full real rank. [Hausdorff stability of nonzero access](planar-hausdorff-nonzero.md)

For any \(d_y\ne0\) the reflection argument in section 3 again supplies a strictly nonzero receiver defect. A compact analytic continuation box is available across the outer wall at its positive \(x\)-axis intersection, by analytic boundary regularity for homogeneous Dirichlet data. Place a small compactly interior test disk \(L\) in this box along the \(x\)-axis, contained also in the positive cosine strip. Join its outer collar to the actual exterior within the box avoiding \(\bar L\). For any proposed core compactly inside \(L\) this continuation is the rival's own field near \(\partial L\). Thus the measured bound excludes all sufficiently thin inner solids in this inward neighborhood, with an explicit positive threshold. If the threshold exceeds the disk radius it excludes the whole disk immediately.

**What worked.** An analytic indentation and arbitrary spectral index coexist with the certified two-receiver budget without a radially symmetric point singularity or an extendible real quadrature. **Limit.** For this corrugated nonconvex example, coverage of *all* possible partial fillings by the tested inward neighborhood has not been established.

## 5. A uniqueness neighborhood strictly short of the focal coordinate

Let \(G_0\) be an arbitrary noncircular ellipse, with focal distance \(f\) and wall coordinate \(\mu_0>0\) as in section 3. At every \(k>0\) and every \(d_y\ne0\) there is a strip width \(0<B_*<\mu_0\) such that each sufficiently small real periodic elliptic radial height \(h\), holomorphic with small \(C^2\) norm on \(|\Im\theta|<B_*\), gives a true soft shape uniquely determined against arbitrary soft rivals. No symmetry of \(h\) is needed. The earlier arbitrary-ellipse neighborhood theorem includes axial incidence as well, and proves stability using a strip wide enough to propagate onto the other sheet of the focal segment. Here the required width is strictly less than the distance \(\mu_0\) from the true boundary to the focal coordinate. [Prior wide-strip theorem](near-arbitrary-ellipse.md)

Choose a small fixed confocal test ellipse \(L=\{\mu<\mu_L\}\) with \(0<\mu_L<\mu_0\) and \(f\sinh\mu_L<\pi/(2k)\). Compute \(B_0=B_\varphi\) on its boundary and any nonzero reflected receiver difference \(\delta_0\) for the reference ellipse. Choose \(0<\mu_c<\mu_L\) so that

\[
        2(B_0+1)\tan(k f\sinh\mu_c)<\delta_0/2 .
\]

The selection can avoid the finitely many interior zero radii on any closed interval of positive elliptic coordinates. Choose any \(B_*\) strictly between \(\mu_0-\mu_c\) and \(\mu_0\). We need only the compact annulus down to \(|s|=e^{\mu_c-\mu_0}\), with small positive margins on both sides.

Here are the inward-continuation details. The holomorphic wall parametrizations on \(e^{-B_*}<|s|<e^{B_*}\) are

\[
   \Phi_h(s)=f\cosh\bigl(\mu_0+\log s+h(-i\log s)\bigr).
\]

The periodicity makes these single-valued. The reference \(\Phi_0=(f/2)(e^{\mu_0}s+e^{-\mu_0}s^{-1})\) is univalent on \(|s|>e^{-\mu_0}\). Compact annuli strictly inside the prescribed strip, containing the desired inward circle, its reciprocal and the wall in their interior, stay univalent for all small \(h\). Indeed convergence in \(C^1\) and a positive minimum derivative give local univalence uniformly, and compact separated parameter pairs have uniformly separate reference images. The outer partner \(\Phi_h(1/\bar s)\) of every fixed interior spoke stays in the ordinary exterior.

The analytic Dirichlet field continues through each such compact conformal collar and converges to the reference field there with its first derivatives. We give the continuity justification for this use of the conformal-collar reflection result. Start with a smaller fixed uniform crossing chart at the wall. The conformally pulled-back Helmholtz equation has principal part the flat Laplacian and real-analytic potential \(k^2|\Phi'_h|^2\) with the polar-coordinate factor if logarithmic coordinates are used. The coefficients have uniform factorial bounds in fixed charts by Cauchy's estimates. The physical real \(H^1\) norms there stay bounded and converge under shape pullback by ordinary exterior Dirichlet stability. The homogeneous analytic Dirichlet boundary estimates give a common smaller complex crossing chart on each of finitely many initial arcs. Normal-family compactness and agreement on the physical open side give convergence of the analytic germs and all fixed derivatives there. Beyond those starting charts use the characteristic Goursat formula \(V_{z\zeta}=-(k^2/4)V\) and impose zero boundary data at \((\Phi_h(s),\Phi_h^*(1/s))\). Along a radial spoke the resulting scalar second-kind Volterra equation determines one inner characteristic trace from its outer partner. Its kernel is the convergent entire Riemann kernel and its first derivative times \(\Phi'_h\); on compact spoke tubes all these coefficients converge uniformly. The input characteristic traces at an exterior anchor are obtained from the physical compact-layer representation, since both complex characteristic coordinates along the outer partner are in the exterior away from the source wall once the short starting interval is removed. Continuing the logarithm along each compact spoke keeps the same germ; separation on this compact part gives locally uniform convergence of the layer kernels and their derivatives as \(h\to0\). Integration on the varying smooth wall is justified using the convergent pulled-back conormals. The Volterra series on a finite path has geometric-coefficient bounds divided by the iteration factorial, giving convergence to the reference characteristic traces. The transposed equation supplies the other trace. The Goursat formula then gives the physical inner values on the spoke, and slightly wider tubes and Cauchy's estimates give the first derivatives. A finite covering gives the uniform compact-collar statement. [Conformal Goursat reflection proof](analytic-soft-all-waves-inner-probes.md) · [Boundary analytic estimates, Costabel–Dauge–Nicaise](https://costabel.perso.math.cnrs.fr/publis/CoDaNi_Analytic_Part_I.pdf)

In the real parameter collar the normalized field \(V_h(s)=U_h(\Phi_h(s))/\log|s|\), extended through the wall by its radial derivative, thus converges uniformly to \(V_0\). The compact collar between \(t_c=\mu_c-\mu_0\) and \(0\) in \(t=\log|s|\) has only finitely many zeros of \(V_0\). In the punctured open interior the angular-fiber theorem and the exclusion of a second confocal zero wall give isolated zeros. Around the outer wall, the analytic quotient has no real zero arc crossing or approaching the wall unless it gives a nonconfocal zero arc of the physical total or an identically zero conormal on a true wall arc. Both are impossible. The local real analytic zero-set theorem and compactness exclude an infinite isolated accumulation there. The inner circle can be chosen to miss all zeros.

Remove pairwise disjoint small closed coordinate disks about these zeros, using half-caps inside the collar for zeros on \(t=0\). Make their slightly larger full image disks small enough to lie in the continuation annulus, to be disjoint from its inner core, and to have first Dirichlet eigenvalue above \(k^2\), uniformly for small \(h\). Outside the disks \(V_h\) is nonzero. The remaining collar is connected to a free starter immediately inside a regular point of the original outer wall: in a cylinder with two boundary circles removing finitely many separated small interior disks and isolated small outer caps leaves a connected annulus with indentations and holes.

Any rival lies in \(G_h\) by Hausdorff stability of the connected nonzero exterior at the ellipse. A proper rival is disjoint from its outer wall by exposed same-side contact, so paths from the starter cannot hit it anywhere in the remaining collar. Thus its components must lie in the inner compact core bounded by \(\Phi_h(e^{t_c+i\theta})\) or in one of the small separated zero neighborhoods. The latter cannot contain any material: the full field is analytic across its enlarged image disk. It agrees with the rival on the exterior of its local solid components there, since their separated compact smooth curves can be bypassed to the known outer collar of the disk. Its restriction to a nonempty component would be a nonzero Dirichlet mode at \(k^2\), contradicting the chosen first eigenvalue bound. This argument permits any finite number of disconnected satellites and a zero neighborhood crossing the original true wall.

The entire rival therefore lies in the inner core, which for small \(h\) is compactly inside \(L\) and has transverse half-width at most \(f\sinh\mu_c+o(1)\). The matched Cauchy collar of the fixed \(L\) and its measured \(B_\varphi\) converge to those of the reference by the inward continuation already proved. Its reflected far-field difference converges to \(\delta_0\) by real exterior stability. The strict displayed inequality and section 2 exclude the rival. No evaluation at, or continuation through, the focal coordinate is needed.

The shorter-strip hypothesis includes amplitudes whose unique elliptic radial height cannot meet a prescribed wider-strip assumption beyond \(\mu_0\). For example choose \(B_*<b<\mu_0\) and a small real multiple of \(\sum_{j\ge1}e^{-b2^j}2^{-3j}\cos(2^j\theta)\). It is real analytic and bounded with two derivatives on the required strip. Its Fourier coefficients fail even the necessary exponential decay for a holomorphic continuation to any strip of width greater than \(b\), by integration over horizontal translates. This distinction concerns the unique elliptic radial parametrization of the actual boundary. Away from the reference Dirichlet spectrum, small examples keep full local source rank by ordinary spectral continuity.

**What worked.** A nonzero odd radiation pair forces a positive transverse thickness, allowing the inward continuation to stop at a positive confocal radius. This gives a less restrictive analytic assumption than a proof continuing past the focal line. **Limit.** The odd pair vanishes for exactly axial incidence on the reference ellipse. The width improvement shown here does not cover that case.

## 6. Numerical check on physical high-index disk data

For \(k=1\), true disk radius \(a=6\), incidence along \(y\), and a centered circular core test curve of radius \(r=1.3\), expand the continued field in the modes \(\epsilon_m i^m[J_m(r)-J_m(a)H_m^{(1)}(r)/H_m^{(1)}(a)]\cos(m(\theta-\pi/2))\), with \(\epsilon_0=1,\epsilon_m=2\) otherwise. In the paper's Fourier-charge convention the reflected forward/backward defect is \(16|\sum_{m\ {\rm odd}}J_m(a)/H_m^{(1)}(a)|\). The norm on the core test circle is the angular integral of \(r[\cos(r\sin\theta)|\partial_r U|+|\sin(r\sin\theta)\sin\theta|\,|U|]\). Direct Bessel series for \(J_m\), the logarithmic \(Y_0\) series with its differentiated \(Y_1\), upward \(Y_m\) recurrence, and midpoint angular integration gave

| Orders through | Angular samples | Reflected defect | Measured upper charge budget | Transverse half-width lower bound |
|---:|---:|---:|---:|---:|
|30|512|26.21740313|5,486,354.14|\(2.3893284\times10^{-6}\)|
|44|1024|26.21740313|5,486,216.68|\(2.3893882\times10^{-6}\)|
|56|4096|26.21740313|5,486,216.68|\(2.3893882\times10^{-6}\)|

This floating-point example checks the receiver normalization and the magnitude of the lower bound. The exact inequality and the ellipse/perturbation results do not rely on these rounded values. The small numerical margin reflects the very large magnitude of this disk's continued interior Cauchy field at radius \(1.3\).
