# Can a proposed inner region supply the measured wall source?

Fix the frequency and the single incident plane. Suppose the full complex far field is given and one proposes that **all** material lies in a specified closed region \(\overline Q\). The question includes the possibility of a shape with many separate components anywhere in \(\overline Q\). Two tests on the same data give lower and upper bounds on the number of Dirichlet modes of a bounded fluid region in a frequency window. A contradiction rejects every such shape. The test uses both quadratures of the original experiment and works without positivity of the Helmholtz operator on \(Q\).

Take smooth bounded regions \(Q\Subset\Omega\) with connected exterior for \(Q\). Let \(t=k^2\). Denote by \(U\) the known incident wave plus the outgoing continuation of the measured scattered field in \(\mathbb R^n\setminus\overline Q\). A compatible solid \(K\subset\overline Q\) supplies such a single-valued continuation. Use the normalization of the [equivalent-source calculation](30-source-pair.md), so that \(F(\omega)=\int e^{-ik\omega\cdot y}\,d\mu_K(y)\) for the complex charge \(\mu_K=-\partial_\nu U_K\,dS\) on the wall. The normal points into the fluid.

For a real phase angle \(\alpha\), define
\[
 u_\alpha=\Re(e^{i\alpha}U),\qquad
 F_\alpha(\omega)=\tfrac12\left(e^{i\alpha}F(\omega)+e^{-i\alpha}\overline{F(-\omega)}\right).
\]
The second expression is the Fourier transform on the measurement sphere of the real charge \(-\partial_\nu u_\alpha\,dS\). The antipodal argument is an **observation** direction of the given experiment. An outgoing-wave interpretation for the real part of a scattered field is unnecessary.

Let \(T_\alpha\) be any lower bound for the total variation of sources in \(\overline Q\) representing \(F_\alpha\). For instance, take the maximum of \(|\sum_j c_j F_\alpha(\omega_j)|\) over any collection of tests for which \(\sup_{\overline Q}|\sum_j c_j e^{-ik\omega_j\cdot y}|\le1\). Integrating over receivers works as well. Choose real cutoffs \(0\le\psi,\chi\le1\) of compact support in \(\Omega\), with \(\psi=1\) near \(\overline Q\) and \(\chi=1\) near \(\operatorname{supp}\psi\cup\overline Q\). The following quantities are computed in the known fluid:
\[
\begin{aligned}
 f_\alpha&=-(\Delta\chi)u_\alpha-2\nabla\chi\cdot\nabla u_\alpha,\\
 J_\alpha&=\int_{\Omega\setminus\overline Q}|u_\alpha|(\Delta\psi+t\psi),\\
 B_\alpha^2&=\int_{\Omega\setminus\overline Q}\chi^2 u_\alpha^2+
       \frac{(T_\alpha-J_\alpha)_+^2}{t^2|Q|}.
\end{aligned}
\]

**Exclusion criterion.** Choose a window \(I=[t-\delta,t+\delta]\), \(\delta>0\). If
\[
    B_\alpha>\|f_\alpha\|_2/\delta
    \quad\text{for every }\alpha,\qquad
    N_{\Omega}^{\le}(t+\delta)-N_{\Omega\setminus\overline Q}^{<}(t-\delta)\le1 ,
    \tag{1}
\]
then no admissible \(K\subset\overline Q\) produces the measured pattern. The counts are the ordinary Dirichlet counts with multiplicity on two known regions. For an upper count of zero, a single phase with the strict inequality suffices. A simpler valid lower bound in place of \(B_\alpha\) is
\[
 \frac{T_\alpha}{\|(\Delta\psi+t\psi)_+\|_{L^2(\Omega)}}.
 \tag{2}
\]
This version only needs a bound on the known cutoff forcing together with the source test. The actual native normal derivative on an unknown wall never has to be measured.

## Proof

Assume such a \(K\) exists, and use its native \(u_\alpha\) on \(\Omega\setminus K\), extended by zero into \(K\). Write \(v_\alpha=\chi u_\alpha\). This belongs to the domain of the Dirichlet Laplacian \(A_K\) on \(\Omega\setminus K\) and
\[
                  (A_K-t)v_\alpha=f_\alpha .
\]
The cutoff commutator is supported where the known continuation agrees with the native field.

For a real Dirichlet solution and nonnegative \(\psi\) as above,
\[
   \int_{\partial K} |\partial_\nu u_\alpha|
       \le \int_{\Omega\setminus K}|u_\alpha|(\Delta\psi+t\psi).
       \tag{3}
\]
One way to see the wall contribution explicitly is to use \(g_\epsilon(s)=\sqrt{s^2+\epsilon^2}-\epsilon\) in the fluid exterior to a parallel wall at distance \(h>0\). There \((\Delta+t)g_\epsilon(u_\alpha)\ge-t\epsilon\) by convexity and the equation. Integrate by parts against \(\psi\), then let \(\epsilon\downarrow0\) at fixed \(h\). The remaining inner-boundary terms are \(\psi\,\operatorname{sgn}(u_\alpha)\partial_{\nu_h}u_\alpha-|u_\alpha|\partial_{\nu_h}\psi\), with \(\nu_h\) into the fluid and \(\operatorname{sgn}(0)=0\). As \(h\downarrow0\), the first term converges to \(|\partial_\nu u_\alpha|\) wherever that derivative is nonzero, by the one-sided Taylor expansion; where it is zero the term tends to zero by continuity of the gradient. The second term vanishes. The smooth compact wall gives uniform bounds and convergence of the surface elements. This proves (3), including for several components. Internal nodal surfaces can contribute further positive terms. Since \(\psi=1\) on \(\overline Q\), Cauchy–Schwarz on \(Q\) gives \(B_\alpha\le\|v_\alpha\|_2\). Bounding the full right side of (3) directly gives (2).

The spectral theorem gives \(\|(1-P_I)v_\alpha\|_2\le\|f_\alpha\|_2/\delta\), where \(P_I\) is the spectral projection of \(A_K\) on \(I\). The two real fields are the two quadratures of a single complex field. Under the strict inequalities in (1) the real-linear map from their coefficient plane to \(\operatorname{ran}P_I\) has trivial kernel. Hence there must be at least two Dirichlet modes in \(I\), counted with multiplicity. On the other hand \(\Omega\setminus\overline Q\subset\Omega\setminus K\subset\Omega\), so Dirichlet monotonicity bounds their number by the difference in (1). This is the contradiction. The argument concerns the actual fixed wavenumber even though the auxiliary eigenvalues are counted in a window.

One may use an asymmetric window \((t-l,t+r)\) with \(l,r>0\). All moments of the shifted operator \(H=A_K-t\) of positive order against \(v_\alpha\) are known if \(\chi\) is smooth. The first is \(\langle Hv_\alpha,v_\alpha\rangle=\int|\nabla\chi|^2u_\alpha^2\), by testing the native equation with \(\chi^2u_\alpha\). Higher powers satisfy \(H^jv_\alpha=(-\Delta-t)^{j-1}f_\alpha\) for \(j\ge1\), supported in the known region. In particular, off the indicated window \((H+l)(H-r)\ge0\). For every phase with zero projection onto the window this forces
\[
        lr B_\alpha^2 \le \|f_\alpha\|_2^2+
                  (l-r)\int |\nabla\chi|^2 u_\alpha^2 .
\]
This permits a frequency window tailored to the bracket spectra. No differentiated frequency data enter the moments.

## Removing the common material before the test

In the minimal-pair argument the rivals can share a nonempty union \(D_*\) of entire material components. Suppose the proposed remaining material \(K\) lies in \(\overline Q\Subset\Omega\Subset E_{D_*}\). The test above still works with the same two bracket spectra. In particular the size and resonances of the shared components do not enter these counts. There is one necessary change to the source measurement.

Compute the field and far field for the proposed background \(D_*\) alone. Subtract its far field from the measured one, using the same fundamental-solution normalization, to obtain \(f\). The normalized outgoing Green function of this background maps a charge \(\mu\) in \(\overline Q\) to
\[
       (\mathcal L_*\mu)(\omega)=\int U_*(y,-\omega)\,d\mu(y).
\]
Here \(U_*(y,d')\) is the native background total for a plane at \(d'\). The formula follows by Green reciprocity with the outgoing point source. Extend the total by zero in \(K\), leaving the background wall in place. Subtracting the regular background solution gives an outgoing field with source \(\mu=-\partial_\nu U_{D_*\cup K}\,dS_K\) and zero trace on \(D_*\). Hence \(f=\mathcal L_*\mu\). The tests for the dual source norm now bound the corresponding combinations of \(U_*(y,-\omega_j)\) on \(\overline Q\).

To recover the *real* charge measurements, let \(S_*\) be the unitary background scattering matrix in the convention in which conjugating the total for a Herglotz input \(h\) gives the total for \(JS_*h\), where \(Jh(\omega)=\overline{h(-\omega)}\). Then
\[
   \mathcal L_*(\bar\mu)=J S_*^*f,\qquad
   f_\alpha=\tfrac12(e^{i\alpha}f+e^{-i\alpha}J S_*^*f).
\]
Indeed write \(U_*[h]=\int U_*(\,\cdot\,,e)h(e)\,d\sigma(e)\) using normalized sphere measure. Bilinear pairing gives \(\mu(U_*[h])=\int f(\omega)h(-\omega)\,d\sigma\). Conjugating the same identity for \(JS_*h\) gives \(\bar\mu(U_*[h])=\int\bar f(\omega)(S_*h)(\omega)\,d\sigma=\int\overline{(S_*^*f)(\omega)}h(\omega)\,d\sigma\), as claimed. The uncorrected antipodal formula is recovered for empty background. [Conjugation convention](22-relative-angular-cost.md) · [Background Green functions in the finite-list reduction](../../finite-list/finite_list.tex)

All local functions in the cutoff and wall estimates are still the **total** field, continued from the original measurement on the known fluid outside \(D_*\cup\overline Q\). Take this exterior to be connected. The field satisfies the same Helmholtz equation throughout the guard fluid, so (1)–(3) apply to the variable component alone with \(T_\alpha\) obtained from \(f_\alpha\). Calculating background responses uses the proposed known geometry and supplies no additional measurements of the unknown obstacle.

## What this decides for the finite list

There is a verified example at \(k=1\) with a disk of radius \(32\) as the source of the data. For any proposed filling inside the concentric disk of radius \(2.5\), two angular moments of that single pattern force \(T_\alpha>2\cdot10^{89}\) in every real phase. The upper bound compatible with at most one guard mode is below \(10^{76}\). The trial disk itself has first eigenvalue below \(k^2\), so no positive Helmholtz comparison solution exists on its closure. This example verifies a strict inequality for exact data. The high angular orders make it unsuitable as evidence of robustness to measurement noise. [Example and bounds](29-guard-example.md) · [Reproducible interval check](29-guard-check.py)

For a proposed buried rival the known wave on the cutoff transition is the continuation of the original measured column, even if the transition lies inside the solid of another candidate. This is a support exclusion using the complete original complex pattern. Its connection to the [earlier two-quasimode argument](../two-exterior-resonances-for-any-one-wave-pair.md) is the cutoff identity. Here the measured absolute wall-source requirement lower-bounds the unknown norm, and Dirichlet bracketing on bounded regions makes the upper count independent of the filling. The [positive-condenser test](30-source-pair.md) gives another upper bound when a positive comparison solution exists on an entire enclosing region.

A small inferred source cost, a large cutoff residual, or two available modes can all leave the proposed filling viable. An exactly silent extra component behind shared material also needs no nonzero extra far-field source. These facts leave the general minimal pair at the prescribed incident direction unresolved.
