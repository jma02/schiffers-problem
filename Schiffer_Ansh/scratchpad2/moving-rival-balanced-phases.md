# A measured phase can force expansion of a moving rival in every rigid frame

Let \(D\) be a fixed smooth bounded sound-soft solid, let \(d\) be one fixed traveling incident direction, and let \(K(k)\Subset D^\circ\) be a differentiable branch of equal-column rivals. All physical exteriors are connected. Write \(h\) for the normal velocity per unit increase in \(k\), pointing out of the inner material. On either wall let \(Q=(\Re\partial_\nu U,\Im\partial_\nu U)^t\), using the solid-outward normal and the native field there. Write \(\Omega=D^\circ\setminus K\) and \(G=\int_\Omega(\Re U,\Im U)^t(\Re U,\Im U)\) for the real shell Gram matrix, using the rival field in the shell. It is positive definite by continuation to the traveling incidence. A real rigid velocity has the form \(Y(x)=a+Bx,\ B^t=-B\).

**Measured test.** On the true wall form the symmetric \(2\times2\) matrices
\[
     P(Y)=\int_{\partial D}(Y\cdot\nu_D)Q_DQ_D^t\,dS.
\]
Find a nonzero positive semidefinite \(Z\) with \(\operatorname{tr}(ZP(Y))=0\) on a basis of all translations and rotations. If it exists, then at that frequency
\[
 \inf_{Y\ \mathrm{rigid}}\ \sup_{p\in\partial K}
       \frac{k\,[h(p)-Y(p)\cdot\nu_K(p)]_+}{s(p)}
          \ \ge\ \frac1{8(n+1)}.                                      \tag{1}
\]
Here \(s(p)\) is the distance to the closed medial axis of the inner boundary, capped by the distance to the outer wall. In particular a persistent inner competitor must have genuine outward motion even after subtracting its best instantaneous translation and rotation. The test allows arbitrary frame speeds and a changing axis. It uses one-wave exterior Cauchy data on the proposed true wall; no frequency derivatives of measured data enter it.

## 1. A finite-dimensional test for simultaneous rigid motions

Both real physical phases are Dirichlet modes at \(k^2\) on the shell. Differentiating the moving zero trace on the inner wall, using the fixed zero trace on the outer wall, and pairing the differentiated equation against each mode gives the polarized Hadamard identity
\[
     \int_{\partial K} h Q_KQ_K^t\,dS=2kG .
\]
This holds regardless of other eigenfunctions at the same energy. The bilinear Rellich identity for each rigid vector field has zero bulk term, so \(\int_{\partial K}(Y\cdot\nu_K)Q_KQ_K^t=P(Y)\). Consequently the measured balancing equation is exactly what cancels every possible frame contribution in
\[
  \int_{\partial K}(h-Y\cdot\nu_K)\,Q_K^t ZQ_K\,dS=2k\operatorname{tr}(ZG)>0.   \tag{2}
\]
The local-feature-size Rellich estimate applied to the nonnegative real spectral decomposition of \(Z\) gives \(\int_{\partial K}s Q_K^tZQ_K\le16(n+1)k^2\operatorname{tr}(ZG)\). Substitution in (2) gives (1). If the test holds on a whole interval, its pointwise lower bound integrates to \(\log(k_2/k_1)/[8(n+1)]\) for the integral of the best-frame positive speed divided by the local feature size, with no smooth choice of \(Z(k)\) needed. [Hadamard matrix](https://github.com/jma02/schiffers-problem/blob/9d89b8e/Schiffer_Ansh/scratchpad/analytic-collision-paths.md) · [Killing fluxes and local-feature-size estimate](https://github.com/jma02/schiffers-problem/blob/9d89b8e/Schiffer_Ansh/scratchpad/moving-inner-spectral-capacity.md)

The test is a semidefinite feasibility problem in three real entries, with \(\operatorname{tr}Z=1\) for normalization. Equivalently the linear span of the measured \(P(Y)\) contains no positive definite matrix. This equivalence follows by separating that linear subspace from the open positive definite cone and using self-duality of the closed positive semidefinite cone. If the span does contain a positive definite matrix, an arbitrarily large multiple of that matrix dominates \(2kG\); a matrix order comparison that drops all information about which part of the wall moves then cannot yield (1).

**What worked.** A nonnegative combination of the two physical pressure forms can have zero force and torque even when the complex total has strictly nonzero drag. It removes every rigid velocity at once. The earlier single scalar work and integrated drift estimates constrain particular translations and rotations through their measured work budgets. **What remains.** Existence of a balancing weight depends on the measured column. A branch with genuine deformation can satisfy (1).

## 2. Smooth physical examples with arbitrarily many low interior modes

In three dimensions use \(U^s=e^{ikr}F(\omega,d)/r+O(r^{-2})\) and suppose \(D\) is invariant under all orthogonal maps fixing its incidence axis (with origin on the axis). Both physical phases have that symmetry. For every phase the transverse force and all torques vanish: the vector force is fixed by this group, and an invariant axial pseudovector torque is killed by a meridional reflection. Only the symmetric axial pressure matrix \(P(d)\) can be nonzero. Its trace and the modulus of its traceless part follow from the Hermitian and bilinear pressure identities
\[
 L=d\cdot\int_{\partial D}\nu_D|q|^2=-2k^2\sigma_{\rm tr},\qquad
 B=d\cdot\int_{\partial D}\nu_Dq^2=-8\pi i kF(-d,d),\qquad
 \sigma_{\rm tr}=\int_{S^2}(1-\omega\cdot d)|F(\omega,d)|^2d\omega .
\]
The eigenvalues of \(P(d)\) are \((L\pm |B|)/2\). Thus the directly testable strict inequality
\[
                        4\pi |F(-d,d)|> k\,\sigma_{\rm tr}
                        \tag{3}
\]
supplies a real physical phase of zero axial pressure and hence a rank-one balancing \(Z\). The condition persists on a frequency neighborhood. [Physical pressure identities](https://github.com/jma02/schiffers-problem/blob/9d89b8e/Schiffer_Ansh/scratchpad/nested-translation-and-torque-pencil.md)

Here is a connected example at any specified \(k\), with any prescribed number of interior Dirichlet eigenvalues strictly below \(k^2\). Scale to \(k=1\). Start with a ball at the origin large enough to have the requested count strictly below one. Add \(N\) identical small soft balls of radius \(a\) centered at \(j\pi m\,d\), \(1\le j\le N\), for an integer \(m\) to be chosen large. For an isolated small ball \(F_a(\omega,d)=-a+O(a^2)\) uniformly, hence \(\sigma_{{\rm tr},a}=O(a^2)\). For example the outgoing spherical-wave coefficients are \(-i^\ell (2\ell+1)j_\ell(a)/h_\ell^{(1)}(a)\); the monopole gives the stated leading constant after taking its far field, and the higher orders sum to \(O(a^3)\). This tail also follows by scaling the single-layer equation to the unit sphere: its static operator is invertible from \(H^{-1/2}\) to \(H^{1/2}\), the Helmholtz perturbation is \(O(a)\), and the unit constant yields static density of total mass \(4\pi\) in the \(1/(4\pi r)\) normalization. [Spherical Bessel limiting forms](https://dlmf.nist.gov/10.52)

Choose \(a\) small so \(4\pi|F_a(-d,d)|>\sigma_{{\rm tr},a}\). For fixed \(N,a\) and \(m\to\infty\), the true far field differs uniformly by \(o(1)\) from the phased sum of isolated far fields. Indeed the off-diagonal combined-layer operators on the finitely many fixed-size spheres tend to zero in translated boundary norms as \(O(1/m)\), by the smooth \(e^{ir}/(4\pi r)\) kernel and its fixed derivatives. The diagonal inverses are fixed, and geometric-series inversion gives convergence of all densities to the isolated ones times the incident center phases. Translation by \(c_j\) multiplies the one-column pattern by \(e^{i(d-\omega)\cdot c_j}\). At backscatter these factors all equal one exactly. In the transport integral every cross term tends to zero by the Riemann–Lebesgue lemma in the spherical height \(\omega\cdot d\). Thus the limiting comparisons are between \(4\pi|F_{\rm large}(-d,d)+NF_a(-d,d)|\) and \(\sigma_{{\rm tr},{\rm large}}+N\sigma_{{\rm tr},a}\). The strictly positive small-ball margin allows one to choose \(N\) finite so the first strictly exceeds the second, and then \(m\) finite so the actual array satisfies (3).

Join the balls by smooth increasingly thin axisymmetric tubes along the axis. Choose the joins to include the large ball and approach the union of all balls and the finitely many joining line segments in Hausdorff distance, with connected exterior. The ball-union exterior Dirichlet space is the Mosco limit: the unchanged ball interiors give the weak constraint, while smooth tests avoiding the closed line segments and balls are dense in the ball-union space, since compact line segments have zero \(H^1\) capacity in three dimensions by a transverse logarithmic cutoff. Recovery therefore holds by outer containment in shrinking neighborhoods of the limit union. The fixed outer-sphere outgoing variational argument gives convergence of Cauchy data on a free sphere and hence of the far columns uniformly in angle. Condition (3) survives for a thin enough smooth join, and monotonicity preserves the lower interior mode count. [Fixed-sphere convergence argument](ellipsoid-convex-piece-rivals.md)

The connected host can even have a real-analytic wall, so the phenomenon does not depend on a nonanalytic join. For one fixed successful smooth join choose an axis-invariant smooth defining function with nonzero wall gradient, constant positive outside a large ball and uniformly separated from zero outside its wall collar. Convolution with narrow rotationally invariant Gaussians preserves axial symmetry and yields real-analytic defining functions converging in \(C^2\) there and uniformly on the whole space. Their zero sets are single \(C^2\)-small normal graphs by the compact normal collar and the sign separation. Far-field continuity preserves (3), and the new solid still contains any preassigned slightly smaller central ball, chosen initially to have the requested strict eigenvalue count.

**What worked.** Coherent backscatter is linear in the small-ball amplitudes. At large separations the transport cross sections add quadratically in those amplitudes. This realizes the matrix test on a nonspherical connected true obstacle even when simple low-frequency or small-interior-mode comparisons do not apply. **What failed.** Axial symmetry alone removes the other rigid loads but does not imply indefiniteness of the axial one. Inequality (3) supplies that missing sign.

## 3. How much of the expansion can one conormal phase sector carry?

Fix \(c\) and let
\[
 A=\int_{\partial D}((x-c)\cdot\nu_D)Q_DQ_D^t\,dS .
\]
Assume \(A>0\), a directly verifiable condition which follows, for example, for a domain strictly star-shaped about \(c\) by boundary Cauchy uniqueness for each phase. For the normalized shapes \(k(K(k)-c)\) the normal speed, expressed on the physical wall, is \(w=k h+(x-c)\cdot\nu_K\). Adding \(k\) times the Hadamard identity to the inner contribution in the dilation Rellich identity gives
\[
             \int_{\partial K} w Q_KQ_K^t\,dS=A .
\]
Indeed the outer minus inner dilation flux equals \(2k^2G\), so the unknown shell mass cancels. Put \(z=A^{-1/2}Q_K\) and let \(\phi\in\mathbb R/\pi\mathbb Z\) be its projective angle wherever \(z\ne0\). If \(w\ge0\), the measure \(d\mu=w|z|^2dS/2\) is a probability and \(\int e^{2i\phi}d\mu=0\). For any interval of projective angles of half-width \(\beta<\pi/4\), its complement must carry at least
\[
                  \frac{\cos(2\beta)}{1+\cos(2\beta)}
\]
of the pressure-weighted normal advance. Rotate the angle to center the interval at zero; the real part of the exponential is at least \(\cos(2\beta)\) inside and at least \(-1\) outside. This bound is sharp for the matrix moment by placing mass at the two endpoints and at the perpendicular angle. Attainment by a scattering wall is a separate question. For generally signed \(w\), write \(P=\int w_+|z|^2,\ N=\int w_-|z|^2\), so \(P-N=2\). The outside positive mass is at least \([\cos(2\beta)P-N]/[1+\cos(2\beta)]\) by the same real-part bound. This measures how much retreat is needed if the advance concentrates in one phase sector.

**What worked.** The matrix normalization uses measured outer pressures, and an arbitrarily high speed within one narrow phase sector cannot substitute for the required second direction in a monotone normalized motion. **What remains.** Computing which wall regions form the tested sector uses the proposed rival's current pressure. The sector bound is a necessary constraint on a branch and does not establish that a field persists when the matrix moments pass.
