# A measured period of the analytically continued Dirichlet field

One prescribed plane wave gives a frequency-independent *criterion* for excluding some strictly buried planar competitors, including explicit families on a nonsymmetric host. The certified period is the entire Herglotz wave with density equal to the **measured full far-field column**. A candidate cycle on which the two characteristic wall coordinates have different windings forces this wave to vanish on the candidate wall. The physical far-field representation forbids that conclusion for a generating wall. A real closed circuit always gives equal characteristic windings and cannot supply this obstruction by itself. The available analytic strip in the criterion may depend on the frequency and illumination.

## Experiment 1. Compute the period from the native single wave

Let a connected analytic host wall have a counterclockwise regular conformal parametrization \(z=G(e^{it})=\gamma(t)\), with \(G\) one-to-one on an annulus containing the unit circle and its inside mapped inward. Use complex characteristic coordinates \(z=x+iy,w=x-iy\) and \(\gamma^*(t)=\overline{\gamma(\bar t)}\). The measured native solution has zero wall trace; in the inward conformal coordinate \(h\) let \(g(t)=\partial_h U_D(\gamma(t+ih))|_{h=0}=-|\gamma'(t)|\partial_\nu U_D\). Fix a periodic horizontal strip \(|\Im t|<b\) on which \(\gamma,\gamma^*,g\) are holomorphic, with the two charts regular and injective modulo period. Such a strip exists by analytic elliptic boundary regularity. Write
\[
 R(z,w;s)=\sum_{j=0}^\infty\frac{[-k^2(z-\gamma(s))(w-\gamma^*(s))/4]^j}{(j!)^2}.
\]
For inverse characteristic feet \(z=\gamma(v)\), \(w=\gamma^*(u)\), the continued Cauchy solution is
\[
                  V(z,w)=\frac1{2i}\int_u^v g(s)R(z,w;s)\,ds .                 \tag{1}
\]
Use lifts to the simply connected strip. For a physical point in the collar take \(v=t+ih,u=t-ih\). To verify (1), differentiate with respect to \(z,w\). The endpoint at \(v\) contributes \(g(v)/\gamma'(v)\) to the first derivative, independently of \(w\), since its kernel is 1. The other endpoint contributes nothing to the mixed derivative of the remaining integral since \(R_z(z,w;u)=0\) when \(w=\gamma^*(u)\). Each fixed integrand satisfies \(4R_{zw}=-k^2R\). On the real wall (1) vanishes, with inward \(h\)-derivative \(g\) by the endpoint formula. Analytic Cauchy uniqueness proves the identity. It incorporates the Helmholtz kernel even on curved walls: ordinary pointwise odd Schwarz reflection fails by the [fourth normal derivative calculation](../scratchpad/annular-double.md).

If a closed path in the complexification of a real candidate wall returns the two inverse feet to \(v+2\pi p\), \(u+2\pi q\), the new expression (1) differs from the old one by \((p-q)\mathcal P/(2i)\), where
\[
                \mathcal P(z,w)=\int_0^{2\pi}g(s)R(z,w;s)\,ds .                \tag{2}
\]
All along the path the inverse feet have to remain in the designated strip, and both come back to the original local inverse branches modulo the indicated periods. This avoids any contour passage over an unknown singularity. Formula (2) is entire in both characteristic coordinates. For real \(x\in\mathbb R^2\), the kernel is \(J_0(k|x-\gamma(s)|)\), the circular average of \(e^{ik\omega\cdot(x-\gamma(s))}\). Therefore \(\mathcal P\) is a fixed nonzero normalization constant times
\[
                  P_F(x)=\int_{S^1} e^{ik\omega\cdot x}F(\omega,d)\,d\omega,
\]
where \(F\) is the measured scattered far field of the native incident wave. Indeed fix the convention \(F(\omega,d)=C_k\int_{\partial D}q_D(y)e^{-ik\omega\cdot y}ds_y\) for \(q_D=\partial_\nu U_D\) and a nonzero universal \(C_k\). Equation (2) on the real slice then gives \(\mathcal P=-P_F/(2\pi C_k)\).

For **any** candidate \(K\) generating that very column, the identical far formula and Fubini give
\[
             \|F\|_{L^2(S^1)}^2=C_k\int_{\partial K}q_K(y)\overline{P_F(y)}\,ds_y .       \tag{3}
\]
The left side is positive: a zero column would make the outgoing scattered wave zero by Rellich, whereas the incident plane cannot vanish on the obstacle wall. Thus \(P_F\) cannot vanish identically on the whole boundary of any generator. This pairing is the step using the global single-wave scattering condition; the Cauchy equation by itself has many doubly vanishing shells.

Suppose an analytic real arc of the candidate is reached from the exterior through fluid on which (1) agrees with the physical field. For an equal-data rival its continued germ on the complexified arc is zero. Continue this zero germ along a closed cycle as above; the continued germ remains identically zero and the difference of the two germs shows \((p-q)\mathcal P=0\) on the original arc. For a connected real-analytic candidate wall, \(p\ne q\) forces \(P_F=0\) on the complete wall, contradicting (3). For multiple walls it suffices to force this conclusion on each component, or on one connected complexified curve carrying all the real components. If only one of several unrelated components is detected, (3) alone does not exclude their union.

**What worked.** A different winding of the two complex characteristic feet gives a single period with a direct measured far-field meaning. Reciprocity or normality of the scattering operator is unnecessary for (3). **Where it stops.** On a physical closed contour the feet are complex conjugates in the logarithmic parameter. Their real parts acquire the same net increment, so \(p=q\). Even a nontrivial real winding around the entire shell gives exactly zero period difference. A second cycle in the complexification is essential for this test.

## Experiment 2. Generate explicit nonround candidate curves with an unbalanced cycle

Fix any analytic Jordan competitor given on \(|\zeta|=1\) by \(z=G(f(\zeta))\), with \(f\) holomorphic on a neighborhood of that circle, a regular embedding there, and \(e^{-b}<|f|<1\) on the circle. The candidate lies strictly inside the host and its complete wall lies in the inward reflected chart. No symmetry of either wall is needed. For \(h>0\) small, put \(a=1-h\), \(b_0=a-e^{-1/h^2}\), and set
\[
               f_h(\zeta)=f(\zeta)\frac{\zeta-a}{\zeta-b_0},\qquad
               \Gamma_h=\{G(f_h(\zeta)): |\zeta|=1\} .                         \tag{4}
\]
For all sufficiently small \(h\), every \(\Gamma_h\) is a regular analytic Jordan curve strictly buried in the host, and **none can be the sole boundary of an equal-data competitor**. These curves approach the prescribed one in every fixed real \(C^j\) norm as \(h\downarrow0\), since differentiating the rational factor costs only powers of \(1/h\) on the real parameter circle. The assertion applies also when \(G\) and the original competitor are already asymmetric. The assertion concerns the explicit perturbed candidates and does not decide whether the limiting prescribed candidate could match.

For the proof put \(f_h^\#(w)=\overline{f_h(\bar w)}\). The two exponentiated inverse feet along the candidate complexification can be chosen as
\[
                 e^{iv}=f_h(\zeta),\qquad e^{-iu}=f_h^\#(1/\zeta).
\]
This gives the correct physical pair on \(|\zeta|=1\); holomorphic substitution gives both continuations. Choose a constant \(c<1\) close enough to one that both \(|f(1)|\) and \(c|f(1)|\) are strictly inside \((e^{-b},e^b)\). In the complex \(\zeta\) plane use the Apollonius circle \(|(\zeta-a)/(\zeta-b_0)|=c\). It encloses \(a\) and excludes \(b_0\), and lies at distance \(O_c(e^{-1/h^2})\) from \(a\). Join its rightmost real point to \(\zeta=1\) along the real segment. The rational ratio on this segment is positive and lies between \(c\) and 1. On the circle its modulus is exactly \(c\). Throughout the path, \(f(\zeta)\to f(1)\) uniformly, and \(f_h^\#(1/\zeta)\to\overline{f(1)}\) uniformly: the reflected zero and pole are near \(1/a,1/b_0\) on the other side of \(\zeta=1\), at least order \(h\) away. These estimates put both feet strictly inside the native strip all along the based loop. The rational factor's one zero inside its Apollonius circle gives \(p=1\), whereas the reflected-coordinate function is holomorphic and nonvanishing on the enclosed disk, giving \(q=0\). This is the argument principle applied to the complexified parametrization, independently of any winding of the physical wall.

For completeness, native contact along the real perturbed curve follows without a competitor assumption about the placement of the enclosed center. At its maximum \(|f_h|\), the outer concentric chart levels up to the true wall are free of any such rival: the rival's compact solid cannot enter that annular region without its own boundary entering it. The continued field and the rival total agree on the exterior side of an open arc there by local continuation. Thus (1) vanishes on that arc. Its restriction to the complete real analytic curve is single-valued, since the feet on the real circle acquire equal periods, and it is real analytic there. Its zero propagates to the arc based at \(\zeta=1\), and the complex loop contradiction applies.

**What worked.** A close zero-pole pair makes one foot travel once around the full wall while leaving the opposite foot in a tiny neighborhood. Its effect on the real candidate wall can be arbitrarily small, even in all fixed differentiability norms. The proof works throughout any available holomorphic strip, with no eigenvalue or nodal-count test. **Where it stops.** The original finite-Fourier angular-cover proofs for [ellipses and Laurent walls](../scratchpad/annular-double.md) access distant characteristic sheets and can treat candidate arcs extending far beyond the native collar. The present local-strip result assumes access to both characteristic feet; smoothness of the real wall alone gives no prescribed continuation through a wider strip.

## Experiment 3. A quantitative real-contour check that allows simple pressure zeros

For a merely \(C^2\) host, a strictly buried matching rival would give a real-analytic Helmholtz extension across the whole true wall. A smooth contained curve in a planar real Helmholtz nodal set follows an analytic branch, including at singular zeros by the harmonic leading term and distinct tangent rays. Thus any nonanalytic true wall germ already rules out strict burial. For an analytic host, the earlier [uniform inward-clearance proof](../scratchpad/analytic-inner-frequency-clearance.md) gives qualitative positive clearance without a simplicity condition on the wall pressure. Formula (1) supplies the following quantitative test when native complex-strip bounds are available.

Fix \(0<b_0<b\). On \(|\Im t|\le b_0\) bound the absolute values of \(g^{(j)}\) by \(M_j\) for \(0\le j\le3\), and of \(\gamma',\gamma''\) by \(A,B\). Use the same bounds for both conjugate charts. For \(0<h\le b_0\) put \(L=k^2 A^2h^2/4\) and \(H(t,h)=U_D^{\rm cont}(\gamma(t+ih))/h\). Then
\[
 |H-g|\le \frac{h^2}6(M_2+k^2A^2e^L M_0),\qquad
 |H_t-g'|\le\frac{h^2}6(M_3+k^2A^2e^L M_1+2k^2ABe^L M_0).
\]
Indeed write (1) as the average of \(g(t+ihu)R\) over \(-1\le u\le1\). The product of characteristic differences in the kernel has size at most \(A^2h^2(1-u^2)\); its \(t\)-derivative has size at most \(2ABh^2(1-u^2)\). The constant and linear terms of \(g\) give exactly \(g(t)\) on averaging, and similarly for \(g'\). Taylor's formula and the entire kernel series then give both estimates since the mean of \(1-u^2\) is \(2/3\).

For any \(c>0\) and desired depth \(h_0\le b_0\), if \(\min_t(|g|+c|g'|)\) strictly exceeds the first error bound plus \(c\) times the second, evaluated at \(h_0\), every putative strictly buried rival is inside the core bounded by \(\gamma(t+ih_0)\). At its first contact with a level of the decreasing annular chart one must have \(H=H_t=0\): the material wall is tangent to that level, the field vanishes on the wall, and its outer-side germ agrees with the continuation. The two error bounds preclude this. More generally the same conclusion follows from direct validation of \((H,H_t)\ne(0,0)\) on the closed band of positive depths, extending at zero by \((g,g')\). This conditions on a multiple zero of the one-variable tangential trace, allowing isolated simple real zeros in the evaluated region. A zero-free contour need not be certified pointwise everywhere.

**What worked.** Symmetry of the characteristic integration segment removes the linear Taylor error of the divided field. Combining the value with the tangential derivative permits simple measured conormal zeros. **Where it stops.** A material singularity or loss of injectivity of the analytic normal chart can end continuation. The bounds measure how deeply a native real germ controls a rival and by themselves need not remove its remaining interior core.
