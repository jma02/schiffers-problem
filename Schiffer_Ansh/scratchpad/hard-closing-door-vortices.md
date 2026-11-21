# Tiny sound-hard obstacles with actual one-wave vortices

Fix \(k>0\), the plane wave \(e^{ikx}\), and any prescribed positive diameter bound. There are \(C^\infty\) sound-hard Jordan obstacles below that bound whose *physical exterior total field* has positive and negative Brouwer degree at zero on two disjoint compactly contained smooth test regions. Each region therefore contains an actual zero. This example tests the possibility of removing geometric hypotheses from diameter-based or thin-obstacle phase arguments. The construction makes no competing equal-data pair.

## Experiment 1. A phase and eigenvalue test that permits field zeros

Let \(D\Subset B\) be one filled smooth Jordan obstacle in a disk, with \(\Omega=B\setminus\bar D\). Let \(U\) be its physical Neumann total field. Suppose \(\Re U>0\) on \(\partial B\). Let \(\lambda_1\) be the principal eigenvalue of the Laplacian in \(\Omega\) with Dirichlet condition on \(\partial B\) and Neumann on \(\partial D\). Then
\[
       \lambda_1\le k^2
       \quad\Longrightarrow\quad
       \text{some compact smooth test region in the physical exterior has nonzero degree at zero.}
\]
The outer right half-plane can of course be rotated by a fixed angle.

Suppose first that every loop in \(\Omega\setminus\{U=0\}\) has zero winding of its field trace. Then each connected component \(V\) of this open set admits a real phase lift \(\varphi\) of \(U\). Write \(J=\Im(\bar U\nabla U)=|U|^2\nabla\varphi\) there. The collar of \(\partial B\) belongs to one component \(V_0\). Choose its lift in the real interval \((-\pi/2,\pi/2)\) on that collar. The outer trace belongs to a compact subinterval \([m,M]\) of this interval. On every component the following identity applies with the indicated outer boundary condition:
\[
                 \int_V F'(\varphi)|U|^2|\nabla\varphi|^2=0 .
\]
Here \(F\) is any bounded nondecreasing Lipschitz function with bounded derivative, taken to vanish on the values near the outer boundary when \(V=V_0\). Indeed insert \(F(\varphi)\) times a cutoff \(\chi_\eta(|U|)\), extended by zero off \(V\), in \(\operatorname{div}J=0\). The cutoff is zero below \(\eta\), one above \(2\eta\), with derivative at most \(2/\eta\). The cutoff error is bounded by \(4\|F\|_\infty\int_{\{0<|U|<2\eta\}}|\nabla U|^2\to0\). The integrand above is dominated by \(\|F'\|_\infty|\nabla U|^2\). For a compactly supported interior test also cut off a width-\(h\) collar about the physical wall and let \(h\to0\) first. Its error is bounded by a constant times \(\|F\|_\infty\sup |J\cdot\nabla\operatorname{dist}(\cdot,\partial D)|\) there, which tends to zero by the Neumann condition and continuity. The remaining tests are admissible Sobolev functions since all points near the relative boundary of \(V\) inside \(\Omega\) with zero field are cut off.

On a component disjoint from the outer collar take \(F(t)=\arctan t\). The identity forces constant phase on a nonempty open set. This would make a fixed real component of \(U\) zero throughout the connected physical exterior, contradicting the single incident plane wave at infinity. Thus \(V_0\) is the only component. For any small \(\sigma>0\) take a bounded nondecreasing \(F\) vanishing up to \(M+\sigma\) and strictly increasing above it (for example a translate of the positive part followed by arctangent). It vanishes on the outer collar after shrinking the collar. Any open set on which \(\varphi>M+\sigma\) again forces a constant phase and contradicts continuation. Use a bounded nondecreasing \(F\) that is zero above \(m-\sigma\) and strictly increasing below it for the lower bound. Sending \(\sigma\to0\) proves \(\varphi\in[m,M]\) on \(V_0\). Thus \(w=\Re U\ge0\) throughout \(\Omega\), including zeros by continuity. It is nontrivial and satisfies \(\Delta w=-k^2w\), hence is strictly positive in \(\Omega\).

Let \(\psi>0\) be the principal mixed eigenfunction. Green's identity and Hopf's strict outer normal derivative on \(\partial B\) give
\[
 (k^2-\lambda_1)\int_\Omega w\psi
      =\int_{\partial B}w\,\partial_\nu\psi<0.
\]
This proves that a nonzero winding loop exists under the displayed spectral inequality. Approximate it by a polygon in \(\Omega\setminus\{U=0\}\) in general position and split its self-intersections; some simple loop has nonzero winding. Smooth its corners in the same zero-free region. The connected solid either lies wholly inside or wholly outside that loop. If outside, use the bounded interior as test region. If inside, use the annulus between the loop and \(\partial B\); the field winding on \(\partial B\) is zero, so its degree is the negative of the loop winding. Both are compactly contained in the physical exterior. This proves the claim.

**What worked.** In two dimensions a zero might have degree zero or belong to a common nodal arc. The cutoff of \(|U|\) proves the stronger conclusion of a genuinely nonzero total degree. Smooth wall zeros need no separate local model.

## Experiment 2. A closing annular door at fixed frequency

Choose \(R\) as small as desired, so \(k^2\) lies below the first *positive* Neumann eigenvalue of \(B_R\) and the total field of the solid hard disk \(B_R\) has positive real part on \(\partial B_{2R}\). The former follows by scaling; the latter follows from low-frequency convergence to one for the hard unit disk under the scaling \(x=R\hat x\). The compact region \(|\hat x|=2\) suffices here. [Disk field and energy estimates](hard-disk.md)

In polar coordinates \(0<\theta<2\pi\) take the filled smooth Jordan domains
\[
  D_j=\left\{(r,\theta):
       \left(\frac{r-R}{t_j}\right)^2+
       \left(\frac{\theta-\pi}{\pi-\delta_j}\right)^2<1
  \right\},\qquad 0<t_j<R/4,\quad 0<\delta_j<1,\quad t_j,\delta_j\downarrow0 .
\]
These are images of ellipses in \((r,\theta)\) coordinates under a smooth embedding on their closures. Their Hausdorff limit is the circle \(K=\{r=R\}\). The door closes at \(p=(R,0)\). Every radial ray meets each filled solid in an interval or the empty set. All \(D_j\) are symmetric under \((x,y)\mapsto(x,-y)\).

The physical fields converge uniformly on \(\partial B_{2R}\) to the hard disk field. For detail, truncate outside at \(3R\) with the outgoing circle DtN map. If the \(H^1\) norms of the total fields there diverge, normalize them to one. By local compactness off \(K\) their subsequential limits have finite energy on both limiting components. There is no \(L^2\) concentration in \(|r-R|<h\): every exterior point there connects on its ray to all radii in \([R+h_0,R+2h_0]\) or in \([R-2h_0,R-h_0]\), for \(t_j<h_0<R/4\) and \(h<h_0\). Comparing the value at the point to its values on these fixed intervals by one-dimensional Cauchy–Schwarz and integrating gives
\[
  \int_{\Omega_j\cap\{|r-R|<h\}} |v_j|^2 \le C(R,h_0)h\|v_j\|_{H^1(\Omega_j)}^2,\qquad
                       \Omega_j=B_{3R}\setminus\bar D_j.
\]
Polar Jacobians are bounded above and below on the annuli used here. On any angular interval compactly away from \(p\), every ray crosses the solid for large \(j\). On this interval interior and exterior tests can be separately extended from their smooth side across \(K\) and set to zero on the opposite component. For fixed smooth tests, their integral against the gradients in a strip of width \(h\) is \(O(\sqrt h)\). Passing to the limit proves the Neumann condition separately on both lips away from \(p\). Logarithmic point cutoffs at \(p\) converge with vanishing gradient energy, and bounded truncations are dense in \(H^1\). The limiting variational problems thus carry Neumann data on the entire circle independently on each side. This is the same mass and weak-test argument as [the transparent segment proof](hard-thin-interval-sections.md), now with a closed limiting screen and two connected components.

The normalized exterior limit is zero by radiation uniqueness; the normalized interior limit is zero since \(k^2\) is not a Neumann eigenvalue of the disk. The radial mass bound gives convergence of the full normalized \(L^2\) norm to zero. The real part of the energy identity forces the gradient norm to zero as well, since the real part of the outgoing circular DtN quadratic form is nonpositive and the normalized incident forcing tends to zero. This contradicts normalization. Repeating the limit with bounded physical fields gives the solid-disk solution on the outside and zero inside. Interior elliptic regularity yields uniform convergence on the fixed outer circle \(\partial B_{2R}\), so \(\Re U_j>0\) there for all sufficiently large \(j\). [Nicholson's integral for the DtN sign](https://dlmf.nist.gov/10.9.E30)

On the other hand the principal eigenvalue of the mixed domain \(B_{2R}\setminus\bar D_j\) tends to zero. Let \(a_j=2R\delta_j\), \(b_j=\sqrt{R a_j}\). Take a radial logarithmic cutoff about \(p\) equal to zero within \(a_j\), one beyond \(b_j\), and harmonic on the intervening annulus. Use this function on the component \(r<R\) and put zero on \(r>R\). Its possible jump along \(r=R\) lies inside the solid, except on the angular door \(|\theta|\le\delta_j\) modulo \(2\pi\), where the cutoff vanishes in a neighborhood. It is therefore an admissible \(H^1\) mixed trial with energy at most \(2\pi/\log(b_j/a_j)\to0\); its mass tends to \(\pi R^2\). Experiment 1 produces a compact smooth test region \(A\) of nonzero degree at zero in the real exterior for each sufficiently large \(j\).

Reflection in \(y=0\) leaves the incident wave and the obstacle invariant. Uniqueness of the forward problem gives \(U_j(x,y)=U_j(x,-y)\). If \(\sigma(x,y)=(x,-y)\), the degree of \(\sigma A\) is the negative of that of \(A\). One may take the two tests disjoint: \(A\cap\sigma A\) is reflection invariant, has zero-free boundary since this boundary is contained in \(\partial A\cup\sigma\partial A\), and has zero degree by reflection. Degree excision and additivity imply that \(A\setminus\overline{\sigma A}\) carries the original nonzero degree and its reflection carries the opposite degree. Their zero sets are compactly contained; take smooth interior neighborhoods of these compact sets by regular sublevels of smooth exhaustions. This method also gives single connected components with the indicated sign if desired.

**What worked.** The incident field and all obstacles are physical, smooth and fixed-frequency. The shrinking door separates an interior constant mode with arbitrarily small Rayleigh quotient, while the chosen positive \(k^2\) is outside the Neumann spectrum of the limiting chamber. The two statements concern different limiting modes and hold simultaneously.

**Where it stops.** The example disproves a universal zero-free or zero-degree hypothesis even for arbitrarily small hard obstacles. Opposite vortex degrees are necessary tests for some proposed rival configurations. Their presence here establishes no second obstacle with the same far field.

## Experiment 3. One fixed obstacle for all directions and a prescribed frequency band

Given \(0<k_-\le k_+<\infty\) and a positive diameter bound, choose \(R\) small enough for the limiting hard-disk estimate \(\Re U>1/2\) on \(\partial B_{2R}\) uniformly over this band and every incident direction; disk rotation and low-frequency scaling give this choice. Require also \(k_+^2<\lambda_{1,+}^N(B_R)\). The compactness argument above is uniform on the band and direction circle. Otherwise take a violating subsequence \(k_j\to k\in[k_-,k_+]\), \(d_j\to d\), using the continuity of the incident forcing and circular outgoing DtN on a compact positive band. The disk-independence of the limiting chamber problem and uniform limiting outer margin give exactly the same contradiction. Choose one sufficiently large \(j\) for this uniform margin and for the mixed eigenvalue to be less than \(k_-^2\).

This *one* real-analytic C-shaped obstacle, inside the prescribed diameter, now has a compact region of nonzero degree for **every** illumination direction and **every** wavenumber in the prescribed compact positive band. The degree test region may depend on the illumination. For incidence along the reflection axis the disjoint opposite-sign conclusion holds simultaneously for every wavenumber in the band.

**What worked.** Varying incidence and wavenumber in a compact parameter set does not introduce exceptional parameters in the nonresonant limiting transmission argument. **Where it stops.** The obstacle and degree tests may depend on the frequency band. Independent single-incidence zeros do not imply a shared zero of several fields.

## Experiment 4. Exact spectral criterion inside an enclosing measurement circle

The test of Experiment 1 has a converse. Under the same open-half-plane condition on \(\partial B\), the following three properties are equivalent:

1. The mixed principal eigenvalue on \(B\setminus\bar D\) satisfies \(\lambda_1>k^2\).
2. The real part of the rotated total field is strictly positive throughout \(\overline{B\setminus\bar D}\).
3. Every loop in \((B\setminus\bar D)\setminus\{U=0\}\) has zero winding of its field trace.

Indeed the negative part of the rotated real field is an admissible test vanishing on the outer circle and satisfies \(\int|\nabla w_-|^2=k^2\int w_-^2\). The Rayleigh infimum in (1) forces \(w_-=0\); strict positivity follows by the strong minimum principle and the Neumann Hopf argument. Property (2) implies (3). Experiment 1 proves that (3) implies (1). In fact \(\lambda_1=k^2\) cannot occur with strictly positive outer trace: the Green identity against the principal mixed eigenfunction gives \(0=\int_{\partial B}w\partial_\nu\psi<0\), irrespective of the sign of \(w\) inside.

Consequently a candidate hard Jordan obstacle admits a spectral and exterior-data inclusion certificate without curvature, size or slope assumptions. Assume the common measured exterior field is zero-free outside the encompassing circle and takes values in a single open half-plane on the circle. Nonvanishing outside is verifiable from the field there; at infinity the field has winding zero. If (1) holds for the candidate, it has a global exterior phase, hence contains every equal-data rival by the phase-flux comparison. A single nonanalytic true germ gives uniqueness against unrestricted rivals by the contact and continuation arguments. With wholly analytic candidates, two such candidates satisfying the spectral condition for the same measurement circle coincide by two inclusions. The second candidate need not be known to lie in the circle in advance if it is first subjected to the inclusion argument for the first candidate.

**What worked.** The mixed eigenvalue exactly detects the loss of phase trapping under a half-plane outer measurement. The closing-door family lies on its low-eigenvalue side. **Where it stops.** Without the enclosing half-plane trace hypothesis the equivalence need not apply, and the inclusion step alone does not distinguish a strictly interior candidate below the spectral threshold.
