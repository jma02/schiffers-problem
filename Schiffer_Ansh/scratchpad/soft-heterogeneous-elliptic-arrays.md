# Elliptic arrays with irregular grains, varying cell charges and missing cells

Fix an elliptic plate \(S\), an upper wave number \(K\), and a constant \(C>1\). Use its tangent grid of mesh \(\ell\) as in the [spherical array experiment](ellipsoidal-critical-soft-arrays.md), trimming the edge cells. In each retained cell \(Q'\) the true solid may consist of an arbitrary smooth closed grain \(E_Q\), itself possibly disconnected or absent, within the concentric ambient ball \(B_{\ell/8}\). Write \(\mu_Q=\operatorname{cap}_{B_{\ell/4}}(E_Q)\). With \(y_Q\) the cell center and \(\beta(y)=(1-\sum_{i>1}y_i^2/a_i)^{-1/2}\), let
\[
       t=\frac{\sum_Q\mu_Q}{\int_S\beta\,dy},\qquad
       \nu=\frac1t\sum_Q\mu_Q\delta_{y_Q}.
\]
Assume \(t>0\) and \(\mu_Q/t\le C\int_{Q'}\beta\,dy\) in every cell. There exist positive \(\ell_0,\delta\) such that
\[
 \ell<\ell_0,\qquad
 \sup_{\|f\|_\infty+\operatorname{Lip}f\le1}
 \left|\int f\,d\nu-\int_S f\beta\,dy\right|<\delta
\]
imply identification of the true solid against **every admissible sound-soft rival** at every direction and \(0<k\le K\). The sup is on functions on the plate. Thus the capacities may vary over the mesh, the grains can be off-center or nonspherical, and individual cells may be empty. The criterion uses an averaged match with the known profile and does not require matching the target value in each cell.

## Experiment 1. Replace a spherical particle by an arbitrary capacitor

Set \(b=\ell/4\) and let \(p_Q\) be the equilibrium potential equal to one on \(E_Q\) and zero on \(\partial B_b\), extended across the grain. It is the Dirichlet Green potential of a positive charge \(\rho_Q\) supported on the grain of mass \(\mu_Q\). This follows by testing the energy minimizer against smooth functions, using the variational inequality for nonnegative variations and then testing by its potential. The outward flux density of \(w=1-p_Q\) on \(\partial B_b\) is the integral of the ball Poisson kernel against \(\rho_Q\). Since all charge lies in \(B_{b/2}\), the positive outer flux has mass \(\mu_Q\) and density at most \(C_n\mu_Q/b^{n-1}\). It is zero for an empty cell. The ball is a device for this local calculation and imposes no symmetry on the material inside it.

Patch \(w\) equal to one outside the outer balls. Test against \(v_j=\psi u_j\), where \(u_j\) is the zero-extended physical field and \(\psi\) is smooth. The identity for \(\int\nabla w\cdot\nabla v_j\) is now the sum of these flux integrals of \(v_j\). The inner terms vanish since \(v_j\) is zero on the grains. Each normalized flux average differs from the plane-cell trace average by at most \(C_n\ell^{(2-n)/2}\|\nabla v_j\|_{L^2(Q)}\): subtract the full cube mean, apply the fixed-cube sphere and plane trace inequalities after scaling, and use the uniform bound on the normalized flux density. This is exactly the error power of the spherical calculation.

Let \(t_j\to t_*\in(0,\infty)\) and let both mesh and measure mismatch tend to zero. Cauchy–Schwarz and the cell capacity upper bound give a total replacement error \(O(\sqrt{\ell(1+|\log\ell|)})\|\nabla v_j\|_2\) because the integral of \(\beta^2\) on the trimmed region grows only logarithmically. The normalized piecewise face densities \(\eta_j=\mu_Q/(t_j\ell^{n-1})\), set to zero on omitted cells, are bounded in \(L^p(S)\) for every \(1<p<2\) by Jensen. Replacing center evaluation of a continuous test by its cell average costs at most its modulus of continuity times \(\int_S\beta\). Thus \(\eta_j\rightharpoonup\beta\) in these \(L^p\) spaces. Bounded bulk \(H^1\) fields have strongly convergent traces on \(S\) in some \(L^q\), \(q>2\). Use the conjugate \(p\) to pass to the face integral against \(T(\psi u)\). All other terms in the corrector test are handled by the ordinary product rule. This gives the same positive delta screen \(t_*\beta\), at arbitrary elliptic footprint and orientation. The normalization argument for physical fields and the limiting screen resolvent are in the [independent homogenization audit](elliptic-critical-array-audit.md).

**What worked.** Positivity of the equilibrium measure bounds its outer flux even if the charge on the physical wall is very concentrated. Weak convergence of the averaged capacities is adequate with the displayed cell upper bound. **Limit.** A grain touching the auxiliary outer sphere can concentrate the outer flux and is outside this local argument.

## Experiment 2. The two extreme strengths, including arrays with empty cells

For \(t_j\to0\) the sum of the energies \(\sum\mu_Q\to0\), and the union has vanishing relative capacity. For \(t_j\to\infty\) fix a compact inner patch of \(S\). For nonempty cells there the scaled trace and capacitary Poincaré estimate gives
\[
 \int_{Q'}|Tu_j|^2\le C_n(\ell+\ell^{n-1}/\mu_Q)\int_{3Q}|\nabla u_j|^2 .
\]
For the capacity term use a cutoff supported in \(B_b\), equal to one on \(B_{b/2}\), times \(1-u_j/\operatorname{avg}_{3Q}u_j\). The ambient mean-zero part is controlled by ordinary cube Poincaré. This proves the estimate directly with the actual condenser \(\mu_Q\). Multiply by \(\eta_j\); empty cells contribute zero. On the patch \(\eta_j\) is uniformly bounded, and \(\eta_j\ell^{n-1}/\mu_Q=1/t_j\) on occupied cells. Bounded overlap now gives
\[
             \int_{\rm patch}\eta_j|Tu_j|^2
             \le C_{\rm patch}(\ell+1/t_j)\|\nabla u_j\|_2^2 .
\]
Strong \(L^2\) convergence of traces on the patch and weak-* convergence of \(\eta_j\) there force the limit to have zero trace since \(\beta>0\). Cover the interior and use removability of the relative rim. The opposite Mosco inclusion follows from smooth tests avoiding \(S\). Thus the limiting screen is the Dirichlet plate even if a fixed proportion of cells is empty.

In all three regimes the limiting field has a path-connected nonzero exterior of full measure. Compactness, path access from infinity and the positive discrepancy volume apply as in the [ellipsoidal screen proof](soft-ellipsoidal-screens.md). If \(k\to0\), rescale the fixed enclosing ball and apply the one-sided small-capacity criterion. Failure of any pair of thresholds \(\ell_0,\delta\) would give one of these impossible countersequences.

**What worked.** Weighting the trace inequality by the observed cell capacity handles both empty and strongly occupied cells with one limit. **Limit.** The hypotheses compare the cumulative capacity distribution with an ellipsoidal density. They do not imply the same zero-set property for an arbitrary limiting density.

## Experiment 3. Weak convergence of raw capacity measures can give the wrong physical limit

In dimension three, partition the interior of a fixed elliptic disk into coarse squares of mesh \(h\), omitting its rim strip. At each coarse center distribute the desired mass \(m=\int_{\rm square}\beta\) among active fine cells in a concentric plane disk of radius \(r=h^3\), on a globally aligned fine mesh \(\ell=h^6\) (take integer-compatible scales). There are order \(r^2/\ell^2=h^{-6}\) such cells per coarse square. Each needs capacitor strength \(O(mh^6)=o(\ell)\), achievable by a ball inside \(B_{\ell/8}\), since the relative capacity of \(B_{\ell/8}\) in \(B_{\ell/4}\) is a fixed constant times \(\ell\). All other cells are empty. The total masses carried by these fine cells converge weakly to \(\beta\,dy\) by uniform continuity of tests. However each entire clump lies in a ball of radius \(2h^3\). There are \(O(h^{-2})\) clumps, so the Newton capacity of the true solid is \(O(h)\). Its physical scattered field tends to zero away from the disk. In particular its limit differs from the nonzero finite-coupling column predicted by testing the raw capacity measure alone. Nonzero scattering in the latter model follows because an identically zero outgoing correction would leave a nonvanishing incident wave trace on a positive sheet.

**What failed.** The raw cell capacities add even when the particles within coarse clumps shield each other. Weak convergence alone loses this local concentration. These configurations still satisfy the independent small-total-capacity uniqueness theorem.
