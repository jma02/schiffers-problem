# A prescribed traveling-wave column lies outside the range of its far-field operator

Let \(n\ge2\), \(k>0\), and \(d\in S^{n-1}\). For every nonempty bounded \(C^2\) sound-soft obstacle \(D\) with connected exterior, including at an interior Dirichlet eigenfrequency, let \(S_D=I+F_D\) be its unitary scattering matrix in the incoming plane-wave convention. The smoothing operator \(F_D\) is a fixed nonzero scalar multiple of the physical far-field operator. Then
\[
     F_D\delta_d\ \notin\ F_D(L^1(S^{n-1})).
\]
Moreover \(F_D\delta_d,F_D^2\delta_d,\ldots\) are linearly independent in \(L^2\). Consequently, at this frequency one prescribed traveling wave distinguishes any two sound-soft obstacles for which \(S_1-S_2\) is normal. This includes any pair with commuting scattering matrices.

## The zero-set theorem

Consider the entire function
\[
 U(Z)=a e^{ikd\cdot Z}
     +\int_{S^{n-1}}e^{ik\theta\cdot Z}g(\theta)\,d\sigma(\theta),
 \qquad a\ne0,\qquad g\in L^1(S^{n-1}).
\]
Write \(U^\#(Z)=\overline{U(\bar Z)}\), \(Z=y+td\), \(y\in\mathbb C^{n-1}=d^\perp_{\mathbb C}\), \(t\in\mathbb C\), and \(X=\{U=U^\#=0\}\). The real zero set of \(U\) is compact and contains no open piece of a real \(C^1\) hypersurface. In the plane it is finite.

**Escape along complex fibers.** On \(|\Im y|\le M\) the growing atom in \(U\) for \(\Im t=-b<0\) has modulus \(|a|e^{kb}\). After division by \(e^{kb}\), the integral has bound
\[
 e^{kM}\int |g(\theta)|\exp[-kb(1-\theta\cdot d)]\,d\sigma(\theta)
 \ \longrightarrow\ 0 \quad(b\to\infty).
\]
Only \(\theta=d\) can avoid exponential decay, and surface measure has no atom there. Applying the same calculation to \(U^\#\) for \(\Im t>0\) proves \(|\Im t|\le C_M\) throughout \(X\) in this tube, uniformly over all real parts.

**Escape on horizontal tubes.** The spherical Fourier transform of an \(L^1(d\sigma)\) density tends to zero at real infinity. Indeed approximate by smooth densities in \(L^1\), and use the stationary-phase decay of each smooth spherical transform, uniform in direction. For imaginary shifts in a compact set the same convergence is uniform, since the shifted densities \(e^{-k\theta\cdot\Im Z}g(\theta)\) form a compact subset of \(L^1\). On \(|\Im y|\le M,\ |\Im t|\le C_M\), the modulus of the plane atom is bounded below. There is thus \(R_M<\infty\) such that every joint zero in this tube has \(|\Re Z|\le R_M\).

These two estimates make the projection \(\pi:X\to\mathbb C^{n-1}\), \(\pi(y,t)=y\), proper. Its image is closed complex analytic by Remmert's proper mapping theorem. For real \(y\) of sufficiently large norm the entire fiber is empty by the same estimates. Hence the image is a proper analytic subset of the connected base. It cannot contain any real open set in \(\mathbb R^{n-1}\), by the identity theorem applied to local defining functions. Every fiber is finite, being a compact complex analytic subset of a line. [Demailly, *Complex Analytic and Differential Geometry*, Chapter II, Theorem 8.8](https://www-fourier.ujf-grenoble.fr/~demailly/source_files/analgeom/agbook.pdf)

A real wall patch transverse to \(d\) projects onto a real open set, an impossibility. If \(d\) is tangent throughout a patch, the patch contains a segment parallel to \(d\), as is seen in any graph chart with a transverse coordinate perpendicular to \(d\). Vanishing on the segment forces \(U\) to vanish on the whole complex line, contradicting finite fibers. The horizontal estimate gives compactness of the real zeros. In dimension two their projection is compact and contained in a discrete complex analytic set, giving the finiteness claim.

The same conclusions hold after adding any angular finite measure \(\mu\) with \(\|\mu\|_{\rm TV}<|a|\). Work over a connected tube \(|\Im y|<M\) chosen so that \(e^{kM}\|\mu\|_{\rm TV}<|a|\). At each point, use the one of \(U,U^\#\) whose atom has modulus \(|a|e^{k|\Im t|}\). The extra measure contributes at most \(e^{kM}\|\mu\|_{\rm TV}e^{k|\Im t|}\) to that field. The positive margin suffices for both escape estimates. The strict threshold is sharp for wall patches, as two equal antipodal atoms give a cosine. Even a smooth closed planar wall is possible at equality after adding a smooth angular density. For instance \(J_0(k|x|)+\epsilon\cos(kd\cdot x)\) has a closed regular zero curve near each fixed simple positive zero circle of \(J_0\) for sufficiently small nonzero real \(\epsilon\).

## Range and angular spectrum

If \(F_D\delta_d=F_Dg\) with \(g\in L^1\), apply exterior uniqueness to the zero scattered pattern of \(\delta_d-g\). Its scattered wave vanishes, so its entire incident field vanishes on the wall. The zero-set theorem excludes this. The same proof applies to a dominant angular atom as above after any \(L^1\) correction.

The compact operator \(F=F_D\) is normal because \(I+F\) is unitary. Let \(p=F\delta_d\) and let \(\Pi_\lambda\) denote its orthogonal eigenspace projection for a nonzero eigenvalue \(\lambda\). For \(v\in\ker F^*\), the smooth function \(F^*v\) vanishes at \(d\), so \(p\perp\ker F^*\). The compact normal spectral theorem and the range exclusion now give
\[
  \sum_{\lambda\ne0}\frac{\|\Pi_\lambda p\|_2^2}{|\lambda|^2}=\infty.
\]
In particular \(p\) has nonzero components at infinitely many distinct eigenvalues. A polynomial annihilating \(p\) under \(F\) would have to vanish at all of them. This proves the asserted independence of the positive powers of \(F\) applied to \(\delta_d\).

For any orthonormal eigenbasis \(e_{\lambda,j}\) of the nonzero modes, the displayed sum is \(\sum_{\lambda,j}|e_{\lambda,j}(d)|^2\). Thus it diverges at **every** direction, even after deletion of any finite collection of modes. In any enumeration of a full such basis the increasing partial sums diverge uniformly in \(d\), since each summand is continuous and the sphere is compact.

## Consequences for two physical obstacles

For distinct obstacles use \(A=S_1-S_2\) and \(V=\ker_{\mathcal D'} A\) on angular distributions. For any one soft discrepancy region \(C\) of the pair the map from \(V\) to the complex Dirichlet eigenspace on \(C\) given by restriction of the physical total field is injective. A zero restriction propagates into the whole connected exterior of the corresponding obstacle. The resulting entire incident field agrees there with an outgoing field, hence is zero, and Fourier injectivity gives zero angular input. The zero trace and \(H^1_0(C)\) property follow by continuous zero boundary values and truncation even when the discrepancy has a nonsmooth boundary. Consequently \(\dim V\le h=\dim_{\mathbb C} E_C(k^2)<\infty\). [Discrepancy and time reversal](../Schiffer_Ansh/scratchpad/reversed-column.md)

Suppose now that \(\delta_d\in V\). The space \(V\) cannot be invariant under \(S_1\), since it would then contain the infinitely many independent positive powers of \(F_1=S_1-I\) on \(\delta_d\). Unitarity gives
\[
 A^*S_1=-S_2^* A,\qquad
 S_1 V=\ker_{\mathcal D'} A^* .
\]
Thus the distributional kernels of \(A,A^*\) must differ. If \(A\) were normal on \(L^2\) they would coincide even on distributions. Indeed for any distribution \(f\), approximate it distributionally by smooth \(f_\ell\). Since both kernels are smoothing, \(Af_\ell,A^*f_\ell\) converge in \(L^2\), and normality gives \(\|Af\|_2=\|A^*f\|_2\). If \(S_1,S_2\) commute, \(S_1\) directly preserves \(V\). This proves both one-wave uniqueness statements. For every putative collision the self-adjoint trace-class operator \(A^*A-AA^*\) has both signs, since it is nonzero with trace zero.

**A finite sequence of additional illuminations.** Initiate with \(g_0=\delta_d\). At each round take the measured far field, normalized as above, as the Herglotz density for the next round. If both objects are still indistinguishable at step \(j-1\), their common next input is \(g_j=F_1^j\delta_d\). At a first-column collision \(V\) also contains \(JS_1\delta_d=\delta_{-d}+JF_1\delta_d\), where \(Jg(\theta)=\overline{g(-\theta)}\), by acoustic reciprocity and unitarity. These two singular elements are independent modulo smooth functions. The smooth \(g_j,\ j\ge1\), are linearly independent. Therefore equality cannot persist for all of \(g_1,\ldots,g_{h-1}\). If \(h=2\), the very first feedback illumination \(g_1\), available from the prescribed measurement, separates the pair. The general stopping bound depends on the discrepancy, and each feedback round is an additional experiment.

For the unrestricted one-wave problem a distinct pair could in principle have a nonnormal difference and a finite distributional coincidence space that fails to contain \(F_1\delta_d\). The range result uses non-scattering by one obstacle. Equality of columns of two obstacles supplies an outgoing correction on their common exterior and need not supply an entire \(L^1\) Herglotz correction across either wall.
