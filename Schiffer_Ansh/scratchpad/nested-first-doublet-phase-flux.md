# A finite phase-flux obstruction at the first shell doublet

Fix one complex far column for the traveling plane \(e^{ikd\cdot x}\). Suppose that a smaller soft generator \(K\) and a strictly enclosing soft generator \(D\) match, and that their shell \(C=D\setminus\bar K\) is connected. Its physical total \(U\), from the smaller obstacle, has zero trace on both walls. Its real and imaginary parts are independent threshold modes. Write
\[
  \rho=|U|,\qquad e^{i\theta}=U/\rho,\qquad
  J=\Im(\bar U\nabla U)=\rho^2\nabla\theta,\qquad
  Q(f,g)=\int_C(\nabla f\cdot\nabla g-k^2fg).
\]
Phase functions of \(\theta\) below are \(2\pi\)-periodic; no global real lift is needed. The first doublet condition means \(\lambda_2^D(C)=k^2\). It gives precisely one strictly negative Dirichlet direction, even when the threshold multiplicity exceeds two.

## 1. All degree-one phase probes give precisely three nonpositive directions

There exists a constant \(c>0\) such that
\[
 (\arg U)_\#\bigl(\rho^2|\nabla\theta|^2\,dx|_{\{\rho>0\}}\bigr)=c\,d\vartheta
 \quad\text{on }\mathbb R/(2\pi\mathbb Z).                                  \tag{1}
\]
Indeed integrate \(\operatorname{div}J=0\) against \(h(\theta)\chi_\varepsilon(\rho)\) for any smooth real periodic \(h\), cutting off \(\rho<\varepsilon\) and restoring it by \(2\varepsilon\). The test vanishes near the physical boundary. The cutoff error is bounded by a constant times \(\int_{0<\rho<2\varepsilon}|\nabla U|^2\to0\). The finite pushforward annihilates all angular derivatives. If \(c=0\), then \(\arg U\) is constant on an open nonzero patch, so a real quadrature would vanish throughout the connected physical exterior. Its nondecaying incident quadrature at infinity excludes this.

For real smooth angular profiles \(f,g\), the Lipschitz homogeneous functions \(\rho f(\theta)\), set to zero at \(U=0\), belong to \(H^1_0(C)\). Direct polar differentiation gives
\[
 Q(\rho f(\theta),\rho g(\theta))
       =c\int_0^{2\pi}(f'g'-fg)\,d\vartheta.                                \tag{2}
\]
For a weak justification, test the equations for the two components of \(U\) with the zero-trace vector \((\Re U,\Im U)\,f(\theta)g(\theta)\). Its entries are Lipschitz homogeneous functions of the two real phases. The resulting identity cancels all radial-gradient terms from the polarization of the left side of (2), using \(|\nabla U|^2=|\nabla\rho|^2+\rho^2|\nabla\theta|^2\) almost everywhere on the nonzero set. The zero set has measure zero by analyticity. Equation (1) gives the final integral. Trigonometric polynomials and completion give the exact Fourier signature: there is one negative direction (constant profile) and two null directions (\(\cos,\sin\)); higher angular orders are positive. In particular \(Q(\rho,\rho)=-2\pi c\). Arbitrarily many homogeneous functions of the two measured real phases cannot increase this three-dimensional nonpositive count.

**Worked.** The full homogeneous relaxation has exact signature even when the spatial domain is unknown or its true index exceeds one. **Limit.** Sharpness of a probe class does not assert that any pair of physical solids matches the plane wave.

## 2. One negative local cell caps the flux on every phase level

Let \(T\) be a known bounded free subdomain of the proposed shell. Let \(h\in H^1_0(T)\) be real with \(Q(h,h)=-\gamma<0\), extended by zero. Form the single local amplitude observable \(a=-Q(\rho,h)\). If the shell has just one lower eigenvalue, then
\[
                   2\pi c\,\gamma\le a^2 .                                  \tag{3}
\]
Indeed a combination of \(h\) and \(\rho\) orthogonal for \(Q\) to the latter cannot have negative energy. For the normalized positive Dirichlet ground state \(\phi\) in a smooth \(T\), \(\gamma=k^2-\lambda_1(T)>0\) and all terms in
\[
 a=(k^2-\lambda_1(T))\int_T\rho\phi-\int_{\partial T}\rho\,\partial_\nu\phi
\]
are measured moduli or known ground-state data. This follows by integration by parts and remains valid if \(U\) has zeros inside \(T\).

Let \(\Sigma\) be **any compact regular patch of a level of** \(\arg U\) with \(\rho>0\), lying in the proposed shell. Then \(c\ge\int_\Sigma |J|\,dS\). Indeed flow the patch through a short tube of neighboring level sets. Its partial flux is continuous in the angle and bounded by the total density \(c\) for almost every neighboring angle by the coarea formula and (1). By continuity the same holds at the selected angle, including when another part of that same global level is singular. Disjoint regular patches on the same level may be summed. Consequently the single-frequency certificate
\[
               2\pi\gamma\int_\Sigma |J|\,dS>a^2                             \tag{4}
\]
forces \(\lambda_2(C)<k^2\). The two real physical threshold modes then imply \(\lambda_4(C)\le k^2\). A known upper enclosure \(\Omega\) for \(C\) with \(\lambda_4(\Omega)>k^2\) therefore excludes the proposed rival altogether. The phase patch need not enclose any volume and its known free neighborhood can have arbitrarily large ground eigenvalue. The current and modulus used here are from the one physical column, after continuation into the claimed free sets if required.

The same gain applies at any baseline index \(r\). Take any known free trial plane with basis \(h_1,\ldots,h_r\) and positive definite negative Gram \(G_{ij}=-Q(h_i,h_j)\). Put \(a_i=-Q(\rho,h_i)\). The strict condition
\[
                 2\pi\int_\Sigma |J|\,dS>a^tG^{-1}a
\]
forces \(N_C^<(k^2)\ge r+1\): subtract the \(Q\)-orthogonal projection of \(\rho\) to that plane and use (2). The traveling phases add the two threshold modes, hence \(\lambda_{r+3}(C)\le k^2\). The physical benchmark below scales to arbitrary \(r\) by using \(r\) disjoint radius-four test balls and one transverse disk of radius \(6\sqrt r\), all in fixed compact sets away from the shrinking obstacle. The ball upper costs and the limiting plate flux both multiply by \(r\). The plate's containing tube still contributes zero lower Dirichlet modes when it is sufficiently thin.

An alternative using only two cells uses normalized positive grounds \(\phi_\pm\) on disjoint known \(T_\pm\), with \(\lambda_-<k^2<\lambda_+\) and \(a_\pm=-Q(\rho,\phi_\pm)\). The compactly supported trial \(a_+\phi_- -a_-\phi_+\) is \(Q\)-orthogonal to \(\rho\). Hence
\[
 (k^2-\lambda_-)\,a_+^2>(\lambda_+-k^2)\,a_-^2
\]
also forces \(\lambda_2(C)<k^2\). In every physical open set \(\mu=(\Delta+k^2)\rho\) is a nonnegative distribution by the convex-norm inequality, and is strictly positive somewhere there since the phase is not locally constant. Thus \(a_+>0\), also as a smooth ground-state cell tends to its critical radius away from the true obstacle. A near-critical cell is sufficient for this two-cell variant; (4) dispenses with it.

**Worked.** One phase-current measurement on an interior sheet and one local amplitude integral can give a second strict lower eigenvalue. A purely geometric lower-mode count on the single known cell would give only one. **Limit.** An enclosing wall must genuinely put both measurement regions in its shell. The estimate bounds the first doublet, rather than all shell indices.

## 3. Physical plane-wave benchmark, directional and with a strict margin

In three dimensions take \(k=1\), \(d=e_3\), and any fixed nonempty smooth reference obstacle of connected exterior scaled down about a point separated from two fixed test regions. On compact sets excluding that point its soft total tends in \(C^2\) to \(I=e^{iz}\). This standard small-body limit can be obtained by scaling the outgoing simple-layer problem to the reference surface. Its static single layer is invertible from \(H^{-1/2}\) to \(H^{1/2}\) in three dimensions; for small scale \(\varepsilon\) the rescaled operator differs from it by \(O(\varepsilon)\), and the physical far-away potential and its first two derivatives are \(O(\varepsilon)\). One may alternatively fix any true obstacle and translate the test regions sufficiently far into its incident-dominated exterior.

Let \(T\) be a radius-four ball. The normalized ground function is \(\phi(r)=\sin(\pi r/4)/(r\sqrt{8\pi})\). For a general radius \(R\) its squared integral is \(8R^3/\pi\), and the first eigenvalue is \(\pi^2/R^2\). In the incident limit \(\rho=1,\ -Q(\rho,\phi)=\int\phi\), so (3) gives
\[
 c\le \frac{8\cdot4^3}{2\pi^2(1-\pi^2/16)}<68 .
\]
For the exact limiting plane any transverse disk of radius six is a constant-phase patch with current integral \(36\pi>113\). Choose it away from the ball and the small solid. For small positive obstacle scale the physical \(\rho\) remains positive there and \(\partial_z\arg U\to1\) uniformly. In any fixed thin tube about that transverse disk the implicit function theorem gives a physical constant-phase graph over the disk. Its flux tends to \(36\pi\), while the upper bound from the ball tends to the number above. Thus (4) holds strictly for actual nonempty soft-obstacle data. For every sufficiently thin prescribed tube, choosing the obstacle sufficiently small guarantees the graph fits. The test uses no limiting zero-strength datum.

One can impose a smooth connected enclosure with exactly three lower eigenvalues and fourth eigenvalue above one, to show what this adds to geometric counting. Take three separated round lobes of radii between \(\pi\) and the first equal-degree-one spherical Bessel root (greater than \(4\)); choose the first lobe slightly larger than four to contain \(T\). Add a disjoint thin flat smooth container for the radius-six plate, with first Dirichlet eigenvalue strictly above one by the one-dimensional transverse Poincaré bound, and join these pieces by tubes of sufficiently small radius. Put the shrinking true obstacle in the first lobe but outside \(T\) and away from the thin plate. The connected enclosure then still has exactly three eigenvalues below one and its fourth above one. For justification choose shrinking tubes about fixed finite polygonal centerlines, smooth the unions from within slightly enlarged tubes, and enclose all of them in one fixed ball. Dirichlet zero extensions with bounded form energy are compact in bulk \(L^2\). Any weak \(H^1\) cluster point vanishes almost everywhere outside the fixed smooth separated pieces, since the limiting tube centerlines have zero volume, so it belongs to the direct sum of their \(H^1_0\) spaces by the Lipschitz trace characterization. Testing in the fixed component interiors gives the reverse eigenvalue bounds by min–max. This proves eigenvalue convergence and the asserted strict gap. The geometry-only triple count permits a first doublet, while (4) rejects every enclosing candidate in the comparison domain that puts the cell and phase graph in its shell. The small-body example is a controlled witness, also independently identifiable by other small-obstacle criteria.

**Worked.** The patch's aperture perpendicular to the actual incoming direction controls its contribution, even as its thickness tends to zero. Far-field intensity by itself does not appear as a substitute for this phase flux. **Limit.** This example does not assert a collision or that the spectral test is the only way to exclude its enclosing rivals.

## 4. All local angular moments depend on one common constant

For a smooth real test \(h\) compactly supported in a known zero-free region of the proposed shell, with regular phase on its support, define \(e_h\) by
\[
 e_h(\vartheta)\,d\vartheta
      =(\arg U)_\#\left(h\rho|\nabla\theta|^2dx\right).
\]
The density is smooth by the submersion assumption. Integration by parts against \(\rho f(\theta)\) in this known region yields
\[
 Q(h,\rho f)=\int_0^{2\pi}(e_h'f'-e_hf)\,d\vartheta .
\]
Subtract \(\rho e_h(\theta)/c\) from \(h\) and use (2). The result is exactly orthogonal to all the homogeneous probes and in particular to the strictly negative direction \(\rho\). At the first doublet it must therefore be nonnegative, giving
\[
             c\,Q(h,h)\ \ge\int_0^{2\pi}(|e_h'|^2-|e_h|^2)\,d\vartheta.      \tag{5}
\]
One identical \(c\) must satisfy (3), (5) and every phase-patch lower bound. A finite selection of cells producing inconsistent lower and upper bounds rules out the first doublet. If \(Q(h,h)<0\) but the right side of (5) is nonnegative, that single spatial test is enough. These tests use only one fixed frequency. They impose no winding condition and require no derivative of the measured pattern.

**Worked.** All angular probes can be eliminated exactly before testing spatial defects. **Limit.** When the lower and upper bounds overlap, this form calculation has not resolved whether a physical first-doublet shell exists.
