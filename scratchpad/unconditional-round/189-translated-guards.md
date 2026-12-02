# Nested reporting regions and spatially weighted energy at the first resonance

For the two real phases of a traveling-wave experiment, every enclosing disk that contains the entire known native disk inherits its signed energy test from that native disk. This statement holds for translated disks and for guards above the first Dirichlet resonance. At a fixed Dirichlet index the larger defect matrix is greater in Loewner order. At an index crossing the number of new negative directions in its difference is bounded by the increase in index. Neither argument requires a physical realization of the exterior data. [Real trace energies](180-quadrature-budget.md) · [Single-guard inertia theorem](../../Schiffer_Ansh/scratchpad/supercritical-guard-inertia.md)

## Exact difference and inertia

Let $\overline{\Omega_1}\subset\Omega_2$ be two bounded Lipschitz guards with $k^2$ outside their Dirichlet spectra. Let $A=\Omega_2\setminus\overline{\Omega_1}$. Consider any finite list of real Helmholtz fields $u_\alpha$ in the closed shell, with one-sided Cauchy traces. Write $v_{i,\alpha}$ for the regular Helmholtz lift in $\Omega_i$ of the corresponding Dirichlet trace. Put
\[
 a_G(f,g)=\int_G(\nabla f\cdot\nabla g-k^2fg),\qquad
 (D_i)_{\alpha\beta}
 =\tfrac12\!\int_{\partial\Omega_i}
 (u_\alpha\partial_\nu u_\beta+u_\beta\partial_\nu u_\alpha)
 -a_{\Omega_i}(v_{i,\alpha},v_{i,\beta}).
\]
Normals point out of the respective guard. Conormal dualities suffice for the boundary integrals. Patch $v_{1,\alpha}$ to $u_\alpha$ across the inner wall, obtaining $P_\alpha\in H^1(\Omega_2)$, and put $w_\alpha=P_\alpha-v_{2,\alpha}$. The latter has zero trace on the outer boundary. Green's identity in the shell and orthogonality to the regular outer lift give
\[
            (D_2-D_1)_{\alpha\beta}=a_{\Omega_2}(w_\alpha,w_\beta).
\]
In particular, this matrix is computable from the two reporting surfaces and the field between them.

Write $N_i=N_{<k^2}(\Omega_i)$ and $N_A=N_{\le k^2}(A)$. Every $w_\alpha$ is Helmholtz on each side of the inner interface. It is therefore energy-orthogonal to the zero extensions of both $H^1_0(\Omega_1)$ and $H^1_0(A)$. Any strictly negative subspace of the Gram matrix gives a strictly negative subspace of $H^1_0(\Omega_2)$ of the same dimension. Adjoin the negative inner modes and all the nonpositive shell modes. These extensions have disjoint supports and their span is orthogonal to the selected differences. The sum is direct since a strictly negative vector cannot belong to the radical of that span. The sum is nonpositive. The nonresonant outer guard has maximum nonpositive dimension $N_2$, by projection onto its negative eigenspace. Hence
\[
                       n_-(D_2-D_1)\le N_2-N_1-N_A .
\]
In particular, $D_2\ge D_1$ whenever $N_1=N_2$. This includes each band in which the two guards have already passed the first eigenvalue.

For any two real symmetric matrices, $n_{\le0}(B+C)\le n_{\le0}(B)+n_-(C)$. Intersect a positive subspace of $B$ with a nonnegative subspace of $C$ to see this. If the inner data already satisfy $n_{\le0}(D_1)\le N_1$, the outer data necessarily satisfy the strengthened inequality
\[
                        n_{\le0}(D_2)\le N_2-N_A .
\]
Known free controls placed in $\Omega_1$ carry through the same calculation. The underlying single-guard inertia rule for a physical soft obstacle uses independence of the interior corrections of the two traveling-wave phases. The propagation between guards above is an implication between matrices of exterior data.

Thus one cannot strengthen the native-disk inertia test by imposing the same rules in any number of larger translated reporting disks containing it, even if those disks lie in different spectral bands. Below the first resonance this also applies to every positive combination of the phase energies with the common optical identity: the optical term is unchanged, and the energy defect only increases. Tangentially nested disks with nonresonant endpoints follow for the comparison with $N_A$ omitted by increasing the larger radius and taking the continuous limit. If additional shape information puts the native material in the intersection of nonnested reporting disks, their intersection can instead be the smallest guard. When its regular Dirichlet problem is invertible, the proof applies to each strictly larger region containing that intersection.

There is also a version exactly at a native disk resonance. Let the native disk have radius $a$ with $k^2$ in its Dirichlet spectrum, and take any sequence of nonresonant centered cuts $a_j\downarrow a$ strictly larger than $a$. Every strictly enclosing translated disk eventually contains those centered cuts. Its inertia inequality therefore follows from the checks on that sequence, without ever dividing by a Bessel value at the resonant radius. For a collection of strictly enclosing translated disks with positive common clearance, one sufficiently close centered cut works for the entire collection. This argument concerns an enclosing disk that must accommodate every possible obstacle inside the native disk. Center shifts that exploit independently known localization of the material can instead reduce the admissible core.

## Positive spatial multipliers retain the negative direction

Let $h>0$ be smooth on the closed connected guard and bounded away from zero. The real quadratic form corresponding to the symmetric Green boundary work of the spatial multiplier $hu$ is
\[
 \mathcal E_h(u)=
 \int_\Omega \left[h(|\nabla u|^2-k^2u^2)-\tfrac12(\Delta h)u^2\right].
\]
For Helmholtz fields it is the boundary integral of
$hu\,\partial_\nu u-\tfrac12(\partial_\nu h)u^2$. For harmonic $h$ the volume correction vanishes. For a zero-trace test put $v=\sqrt{h}\,u$. One integration by parts gives the exact identity
\[
       \mathcal E_h(u)
       =\int_\Omega \left[|\nabla v|^2-
                   \left(k^2+\tfrac14|\nabla\log h|^2\right)v^2\right].
\]
Thus every positive multiplier of this form preserves at least the unweighted negative index. For nonconstant $h$ all eigenvalues of the conjugated Dirichlet operator $-\Delta-\tfrac14|\nabla\log h|^2$ are strictly below their unweighted counterparts. Indeed its additional potential has strictly positive integral against $|v|^2$ on the unit sphere of every fixed finite span of Dirichlet eigenfunctions. Nonzero vectors of the span cannot vanish on an open interior set, by interior analyticity. Compactness on that finite-dimensional unit sphere completes the min–max argument.

There is even a common direction before conjugating. If $\phi_1$ is the ground state of the empty guard, then
\[
       \mathcal E_h(\phi_1)
           =(\lambda_1-k^2)\int_\Omega h\phi_1^2 .
\]
Here testing its eigenvalue equation with $h\phi_1$ produces precisely the displayed Laplacian correction. The same conclusion holds simultaneously for a real symmetric matrix-valued phase multiplier $W(x)$, with the symmetric boundary form corrected by $-\tfrac12\Delta W$. Take the two-component test $\phi_1 e$ and use $h=e^tWe$ for each constant phase vector $e$. If $W$ is positive definite, the resulting two-dimensional space is strictly negative above the first resonance, and has identically zero form at the resonance. Allowing arbitrary positive harmonic matrix weights, or arbitrary positive smooth weights with the measured correction, cannot restore positivity of the unrestricted Dirichlet comparison form on this space. A spatially weighted regular lift also need not be stationary for this form. Its interior Euler equation contains the extra first-order expression $\nabla h\cdot\nabla u+\tfrac12(\Delta h)u$.

The stationarity problem is already rigid for a single physical plane. Suppose $h$ is harmonic and the physical total field $U$ satisfies the weighted Euler equation on a connected open fluid patch. Subtracting its Helmholtz equation gives $\nabla h\cdot\nabla U=0$. For any nonempty bounded sound-soft obstacle, the gradients of $\Re U,\Im U$ span the plane on an open dense subset of its connected exterior. Indeed rotate $d=e_1$. On a fixed far ray with $\sin\theta\ne0$ and $F(\theta)\ne0$, the differentiated outgoing expansion gives
\[
 \det(\nabla\Re U,\nabla\Im U)=
 k^2 r^{-1/2}\sin\theta\,
        \Im\!\left(e^{ikr(1-\cos\theta)}F(\theta)\right)+O(r^{-1}).
\]
Here the outgoing far-field convention is $u^s=r^{-1/2}e^{ikr}F+O(r^{-3/2})$. Some such ray exists since the far field is continuous and nonzero: an identically zero scattered field would leave the nonvanishing plane as the soft boundary trace. Along that ray the leading term has both signs at arbitrarily large radii. Analyticity of the exterior field now makes its nonzero Jacobian set open and dense. It follows that $\nabla h=0$ throughout the patch. Consequently, a harmonic multiplier keeping both actual pressure quadratures stationary in any open fluid patch must be constant there. The argument uses the incoming plane explicitly. [Related pressure and current Jacobian](../../Schiffer_Ansh/scratchpad/joint-flow-barriers.md)

## One connected discrepancy and local Rellich identities

For a concrete limitation of identities confined to the discrepancy and its two walls, set $U=J_1(kr)e^{i\theta}$ and take the nested disks whose radii are two successive positive zeros of $J_1(kr)$. This is an entire Helmholtz field with independent real quadratures, both satisfying the soft boundary condition on both circles. The annular discrepancy between the chosen disks is connected, with $|U|>0$ throughout its interior. All polarized Green identities and all smooth Rellich multiplier identities of this doublet hold in that same discrepancy. Moreover the incident field itself is the Herglotz wave with angular density proportional to $e^{i\varphi}$, by the circular plane-wave expansion. Both disks scatter this incident field by zero. Thus even the full set of these identities is compatible with a connected discrepancy in an actual smooth-density experiment. The prescribed single traveling plane imposes a different incoming angular measure. This construction isolates the global condition still needed for the last-pair problem. [More restrictive two-mode example](17-confocal-doublet.md) · [Existing affine pressure identities](../../Schiffer_Ansh/scratchpad/buried-affine-multipliers.md)
