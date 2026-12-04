# Auditing multiple shrinking openings of a fixed planar pocket

Let the planar Dirichlet pocket \(O\) be fixed and smooth. The enlarged shells satisfy \(O\subset\Omega_j\) in a fixed box and \(|\Omega_j\setminus O|\to0\). In finitely many disjoint arclength intervals centered at \(p_{l,j}\to p_l\), with distinct limits, the old boundary can open over \(|s|<Ah_l\), while a crossing disk \(B_{bh_l}(p_{l,j})\) lies in \(\Omega_j\). All widths tend to zero, with no assumption on their relative sizes. The rest of the old wall is retained. The following checks use the [single-gate variational proof](single-gate-doublet-splitting.md) and preserve its fixed-pocket condition.

Fix an interior eigenvalue \(\lambda\) of multiplicity \(M\) and real eigenspace \(E\) with the pocket \(L^2\) norm. Choose finite \(L\) so that at each limiting center the jet of the outward conormal \(q_u\) through order \(L\) is injective on \(E\). The boundary strong unique continuation argument in the linked proof excludes a nonzero flat conormal, so finite dimensionality and the finite list of centers allow such an \(L\). At each moving center the smallest singular value of this *unscaled* jet map stays bounded below uniformly. Set
\[
   (T_lu)_a=h_l^{a+1}q_u^{(a)}(p_{l,j})/a!,\qquad 0\le a\le L,
   \qquad T=(T_l)_l.
\]
If \(\sigma_1\ge\cdots\ge\sigma_M\) are the singular values of \(T\) and \(\mu_1\le\cdots\le\mu_M\) the eigenvalues in the enlarged shell cluster, then
\[
               c\sigma_i^2\le\lambda-\mu_i\le C\sigma_i^2.          \tag{1}
\]
The constants are common along the sequence and independent of the width ratios. The inequalities by themselves need not separate branches on the same asymptotic scale.

## Checks on the two variational bounds

For \(|t|\le A\), Taylor expansion gives \(h_lq_u(p_{l,j}+h_lt)=\sum_{a=0}^L (T_lu)_a t^a+R_l(t)\) with \(\|R_l\|_\infty\le C h_l^{L+2}\|u\|\). The uniform unscaled injectivity shows \(\|T_lu\|\ge c h_l^{L+1}\|u\|\). In particular \(\|R_l\|_\infty\le C' h_l\|T_lu\|\) *separately at each center*, even for moving singular vectors and arbitrarily disparate gate widths.

Let \(Q(v,w)=\int_{\Omega_j}(\nabla v\cdot\nabla w-\lambda vw)\). The \(H^{1/2}\) trace of \(v|_O\) on each short gate has \(L^2\) norm at most \(C\sqrt{h_l}\,\|v\|_{H^1(\Omega_j)}\) by comparison with a neighboring zero interval of length \(h_l\). The distinct limiting centers supply disjoint such neighborhoods for all large \(j\); no global sign assumption on the traces is necessary. Combining with Taylor gives \(|Q(u,v)|\le C\|Tu\|\|v\|_{H^1}\), since the number of gates is fixed. The lower-index shells converge spectrally to the fixed pocket by the vanishing-area compactness in the linked proof. In the bottom \(M-i+1\) right singular subspace \(\|Tu\|\le\sigma_i\|u\|\). Projection onto the shell cluster then loses \(O(\sigma_i^2)\) squared norm and form, giving the right side of (1) by max–min. In particular the square arises from the exactly zero Rayleigh defect of the original extension, together with the squared dual residual off the cluster.

For the opposite bound, at each gate use test bumps with traces \(\chi(t)t^a\), \(0\le a\le L\), with a common nonnegative smooth \(\chi\) supported inside the crossing disk in scaled coordinates. A normal-distance cutoff at scale \(h_l\) gives uniformly bounded gradient norms and \(L^2\) norms \(O(h_l)\). Their residual vector \(B_lu\) satisfies \(B_lu=G T_lu+O(h_l\|T_lu\|)\), where \(G_{ab}=\int\chi(t)t^{a+b}\,dt\) is strictly positive definite. Thus \(\|Bu\|\ge c\|Tu\|\) for the stacked matrices, with \(\|Bu\|\le C\|Tu\|\) as well. In the span of the largest \(i\) right singular vectors take \(w=u-\tau\sum_r(Bu)_r\psi_r\) with fixed small \(\tau>0\). The cross term is \(-2\tau\|Bu\|^2\); the quadratic bump form is at most \(C\tau^2\|Bu\|^2\).

Include the fixed spectral subspace strictly below \(\lambda\). For \(z\) in it, \(|Q(z,\psi_{l,a})|\le C h_l\|z\|\). This estimate includes the boundary term against its bounded conormal and the bulk term \((\lambda_z-\lambda)\int_O z\psi_{l,a}\) for each lower eigenmode. Since \(Q(z,u)=0\), completing the square against the strictly negative lower-space gap absorbs \(O(\max h_l)\|z\|\|Bu\|\). The trial subspace has the full dimension by strict negativity and its squared norm is bounded by \(C(\|u\|^2+\|z\|^2)\). Min–max now proves the left side of (1). All uses of \(h_l\to0\) are relative to the appropriate block or use \(\max_l h_l\), so no hidden width-ratio assumption enters.

## Exact scale of the second disk singular value

For a fixed disk of radius \(R\), a doublet of angular order \(n\ge1\) has basis conormals proportional to \(\cos n\theta,\sin n\theta\) with the same nonzero factor in a real orthonormal basis. Here \(L=1\) works at every mark. Put \(h=\max_l h_l\), and let \(\theta_*\) be the center of a gate attaining this maximum. With \(v_l=(\cos n\theta_l,\sin n\theta_l)\) and \(w_l\) its perpendicular, the scaled rows, apart from their common factor, are \(h_l v_l\) and \((n/R)h_l^2 w_l\). Thus
\[
 \sigma_1^2\asymp h^2,\qquad
 \sigma_2^2\asymp h^4+\sum_l h_l^2\sin^2(n(\theta_l-\theta_*)).       \tag{2}
\]
For the upper small-eigenvalue bound test \(T^TT\) on \(w_*\). The derivative rows cost at most a constant times \(h^4\) since the number of gates is fixed. For the lower bound use the two-column Cauchy–Binet determinant identity. The two rows at the dominant gate contribute \((n/R)^2h^6\). Its value row paired with each other value row contributes \(h^2h_l^2\sin^2(n(\theta_l-\theta_*))\). Divide their sum by \(\sigma_1^2\asymp h^2\). This also checks the regime of unequal widths and an angular mismatch tending to zero on an unrelated scale.

In particular, two approximately antipodal gates split every doublet in a prescribed bounded band by at least \(c h^2\), independent of their width ratio. Indeed the small-eigenvalue upper bound is \(O(h^4+h^2 n^2\delta_j^2)=o(h^2)\), where \(\delta_j\to0\) is mismatch from antipodality, and only finitely many \(n\) occur. More generally one gate dominating all other widths by a factor tending to infinity suffices at **arbitrary distinct centers**. For a selected angular order the more precise sufficient condition is \(\sum_l h_l^2\sin^2(n(\theta_l-\theta_*))=o(h^2)\). The finite-band constants can be made common by taking a finite maximum or minimum; the simple limiting clusters remain isolated by spectral convergence.

If the entire shell is pushed forward by a common ambient bi-Lipschitz map whose metric distortion is \(1+o(h^2)\) in both directions, the Rayleigh quotients change by relative \(1+o(h^2)\) by change of variables. In a fixed band this alters each eigenvalue by \(o(h^2)\) and preserves the \(ch^2\) splitting. A bound only on point displacements gives no such min–max estimate. This perturbation conclusion concerns the split gap; preserving a much smaller individual branch shift of order \(\sigma_M^2\) would require finer comparison.

**What worked.** Uniform finite-jet injectivity controls each gate's Taylor remainder by the same small block that it corrects. The disk's two-column determinant also resolves the exact competing scales from width and angular misalignment, giving a split for one dominant gate at arbitrary positions.

**Where it stops.** Comparable widths at well-separated nonaliased angles can place both shifts on the same \(h^2\) scale. The comparison constants in (1) do not then prove simplicity, nor does the argument exclude doublets after unrestricted independent retuning of the pocket interior.

## Uniform audit when the number of mouths grows

Allow the number of gates to grow with \(j\). Suppose their enlarged arclength intervals \(|s-p_{l,j}|<(A+2)h_l\) are pairwise disjoint, with \(h=\max_l h_l\to0\). Compactness of the fixed smooth wall supplies a finite \(L\) and an unscaled jet lower bound valid at every point: around each point first use finite-order injectivity and continuity, cover the wall by finitely many such neighborhoods, and take the maximum order. Put \(S=\sum_lh_l^2\). The disjoint intervals give \(\sum_lh_l\le C\) and \(S\le Ch\to0\).

The localized scalar trace bounds must be summed before taking a square root. Use for each allowed gate its comparison zero interval inside the same enlarged interval; the selected domains of the double-integral trace seminorm are pairwise disjoint. Thus \(\sum_lh_l^{-1}\|g\|_{L^2(I_l)}^2\le C\|v\|_{H^1}^2\). Cauchy–Schwarz in \(l\) now gives the same dual bound \(C\|Tu\|\|v\|_{H^1}\). For the lower estimate choose the bump supports inside disjoint arclength ranges and inside each crossing disk, with normal coordinate depth \(O(h_l)\). A fixed smooth compact embedded wall has injective tubular coordinates at all the required small depths, so summing the gradient integrals costs no factor of the number of gates. Stacking the block moment matrices still has a uniform lower bound because the Taylor error in block \(l\) is at most \(C h_l\|T_lu\|\). For the lower-space completion use \(\sum_{l,a}|Q(z,\psi_{l,a})|^2\le C S\|z\|^2\). Hence the cross error is \(O(\sqrt S)\|z\|\|Bu\|\). All constants needed for (1) remain uniform. The ordinary core compactness and count of limiting clusters use only vanishing total added area and smoothness of the fixed core.

For each disk angular order \(n\), write \(S_4=\sum_l h_l^4\), \(Z_b=\sum_l h_l^b e^{2in\theta_l}\), and \(\gamma=n^2/R^2\). For \(L=1\) the exact eigenvalues of \(T^TT\), up to the squared common disk conormal factor, are
\[
             \sigma_{1,2}^2=\tfrac12\big(S+\gamma S_4
                              \ \pm |Z_2-\gamma Z_4|\big).
\]
Indeed the value and derivative rows in each orthogonal frame contribute opposite doubled-angle traceless parts. Here \(S_4\le h^2 S\), so \(\sigma_1^2\asymp S\) and weighted angular concentration on the lines \(n(\theta_l-\theta_*)\in\pi\mathbb Z\) implies \(\sigma_2^2=o(S)\). Thus the actual disk cluster gap is then at least \(c S\), preserved under ambient metric distortion \(1+o(S)\). In a fixed band this applies to all the angular orders satisfying the condition. The disjoint-window hypothesis is substantive; arbitrary overlapping gate labels could overcount the residual and repeat the same test support. Multiple distinct radial cuts all passing through an annular band also split the material into multiple components. Such a particular construction gives an admissible disconnected rival class. The result applies to connected material whenever its actual shell meets the opening hypotheses; counting windows alone does not establish the topology of a proposed geometry.

**Additional outcome.** Disjoint trace comparisons and bump supports give a common bound independent of the number of windows. The finite-separated-window leading matrix, which can decide simplicity even when the two singular values have comparable order, needs a different argument. [Separated-gate effective matrix](separated-gate-effective-matrix.md)
