# A central guard excludes all small rivals and closes the connected fourfold case

For each \(k\in[7,7.536]\), the one-wave far field of the unit sound-soft disk has a **uniform positive \(L^2(S^1)\) gap** from the far fields of all sound-soft rivals contained in \(\overline B_{0.30}\). The gap is uniform in \(k\) and incidence, and qualitative. The inner solids may be disconnected and arbitrarily irregular within the admissible class. The same separation holds with a possibly smaller positive gap when the true obstacle is any filled \(C^2\) Jordan solid in a sufficiently small filled-Hausdorff neighborhood of the disk.

Combining this with the [angular-gap spectral comparison](angular-gap-radial-spectrum.md) gives the following exact-data theorem. On \(7\le k\le7.5357\), **any single plane wave distinguishes every sufficiently near-disk true Jordan obstacle from every other connected admissible rival with cyclic rotational symmetry of order \(N\ge4\) about the reference center.** No symmetry or radial graph assumption on the true host is needed. The rival has no prescribed size, radial extent, or curvature bound. Cyclic symmetry of the rival is an assumption of this corollary. The positive gap above is asserted only in the central-burial class.

A [two-quadrature refinement](central-burial-quadrature.md) increases the central-burial radius to \(0.50\) on the same band. An additional [threefold transfer row](angular-gap-radial-spectrum.md) then removes the size condition for connected threefold rivals through \(k=7.50\).

## 1. An interior flux inequality for arbitrary central material

On \(S_\rho\), \(\rho=0.31\), take the radial derivative pointing away from the origin; let \(\Lambda_0(k)\) be the free disk's interior Dirichlet-to-Neumann map. Throughout the band \(k\rho<2.34<j_{0,1}\). Every physical field \(U_K\) for material \(K\subset\overline B_{0.30}\) must satisfy
\[
 {\cal E}_\rho(U_K)=\Re\int_{S_\rho}\overline{U_K}\,
          (\partial_r U_K-\Lambda_0(k)U_K)\,ds\ \ge0.                 \tag{1}
\]
In fact its zero extension inside \(K\) has the same trace as the regular free solution \(v\) with these data on \(S_\rho\). Green's identity and the free weak equation identify the left side with the energy \(\int_{B_\rho}(|\nabla(U_K-v)|^2-k^2|U_K-v|^2)\). The difference belongs to \(H^1_0(B_\rho)\), so the first disk eigenvalue gives the sign. This reasoning also applies to a variational Dirichlet compact set through form testing.

## 2. The continuation of the unit disk field has the opposite sign

Rotate the incident direction to angle zero. Write \(j=J_n(k)\), \(y=Y_n(k)\), \(x=k\rho\). The \(n\)-th angular Fourier coefficient of the physical disk total continued to \(r=\rho\) has one unimodular phase times
\[
 \frac{J_n(x)y-Y_n(x)j}{j+iy}.
\]
The regular disk derivative acts by \(kJ_n'(x)/J_n(x)\). The Wronskian \(J_nY_n'-J_n'Y_n=2/(\pi x)\) gives exactly
\[
 {\cal E}_\rho(U_B)=-4\sum_{n=0}^\infty m_n
   \left[\frac{jy}{j^2+y^2}-
        \frac{j^2}{j^2+y^2}\frac{Y_n(x)}{J_n(x)}\right],
 \qquad m_0=1,\quad m_n=2\ (n\ge1).                                \tag{2}
\]
The formula follows coefficient by coefficient for any hypothetical smooth limit on a free neighborhood of \(S_\rho\), which is all the contradiction uses. In particular, the series in (2) is the pairing of the two smooth traces there. Independently the separated disk continuation is smooth on every positive-radius free annulus by the fixed-argument Bessel large-order series.

All summands in brackets with \(n\ge4\) are nonnegative. Indeed \(k<j_{4,1}\le j_{n,1}\), hence \(J_n>0\) on \([x,k]\) and \(Y_n/J_n\) is strictly increasing there by the Wronskian. For \(n=0,1,2,3\) the bracket is at least \(-1/2-|Y_n(x)/J_n(x)|\). Keeping the positive \(n=6\) term and these four lower bounds gives a sum exceeding \(1000\) throughout all 536 frequency boxes of width \(0.001\). Thus \({\cal E}_\rho(U_B)<-4000\). Angular rotation changes no sum of squared Fourier coefficients. [Reproducible Arb certificate](central_burial_flux_check.py)

## 3. Far-field convergence would force the disk data on the guard

Suppose for contradiction that the far fields of \(K_j\subset\overline B_{0.30}\) at \(k_j\to k\) and \(d_j\to d\) converge to the corresponding unit disk data in \(L^2(S^1)\). Let \(U_j\) be their total fields extended by zero on their material. They are bounded in \(L^2(B_1)\). Here is the compactness argument, including possible trapping inside the central region.

If their norms diverge, divide the fields by those norms. The normalized incident and scattered far fields tend to zero. On compact subsets of \(B_1\), Caccioppoli estimates for the zero-extended Dirichlet equation give uniform energy bounds. In the material-free collar these estimates give smooth subsequential convergence. The normalized scattered traces on \(r=0.7\) are bounded in every smooth norm, so outgoing well-posedness exterior to that fixed circle gives local smooth compactness throughout the exterior, also across \(r=1\). Its limiting far field is zero and Rellich's lemma forces the limit to be zero on \(r>0.7\), hence throughout \(r>0.30\) by continuation. We have uniform \(H^1(B_1)\) bounds and strong \(L^2(B_1)\) convergence along a subsequence to a nonzero \(u\), with norm one. Its support lies in \(\overline B_{0.30}\). The ordinary boundary energy identity on \(B_1\) has vanishing boundary term because both smooth traces tend to zero there. Weak lower semicontinuity yields \(\|\nabla u\|^2\le k^2\|u\|^2\), impossible in \(H^1_0(B_{0.30})\) since \(0.30\,k<j_{0,1}\).

The resulting bounded physical fields have the same compactness with no normalization. Their exterior limit has the given disk far field and incident wave. By fixed-sphere exterior well-posedness and Rellich, it equals the disk field for \(r>1\); every Fourier coefficient continues by its free radial ODE through \(r>0.30\). In particular the traces and derivatives converge smoothly on \(S_{0.31}\). The free map \(\Lambda_0(k)\) depends continuously on \(k\) here, below its first pole. Passing to (1) contradicts (2). Compactness of the parameters gives a uniform positive far-field distance. Filled near-disk true Jordan walls have far fields converging to the disk by the exterior Mosco argument, even with deep folds; the triangle inequality gives the asserted near-disk gap. [Filled-host exterior field convergence](hausdorff-one-wave-near-disk.md)

## 4. Removing the size condition on connected cyclic rivals

For \(7\le k\le7.5357\), every distinct exactly matching rival would already be strictly buried for a sufficiently near-disk true host. Use \(R=\max(1,\sup_W |x|)\) and normalize lengths by \(R\). The physical frequency then is \(kR\in[7,7.536]\), and the rescaled hosts remain filled-Hausdorff close to the unit disk. A connected admissible planar solid with connected exterior and \(C^2\) boundary is a closed Jordan disk. Its nonidentity generating rotation has a fixed point on this disk by the Brouwer fixed point theorem. The rotation's only fixed point in the plane is its center, so the center belongs to the rival. Its continuous radial projection therefore contains the whole interval from zero to its maximum radius.

If that maximum is at most \(0.30\), the positive central-burial gap excludes the rival. Otherwise the rival meets every circle of radius \(0.15\) to \(0.30\), and an \(N\)-fold orbit on each such circle leaves gaps at most \(360^\circ/N\le90^\circ\). The \(100^\circ\) row of the angular-gap theorem gives the contradiction. Approaching the unit disk along any violating sequence verifies uniformity of the chosen Hausdorff neighborhood over all orders \(N\ge4\). The small-rival proof uses physical field compactness, and the large-rival proof uses the exact energy comparison; neither needs a bound on the scattering fields of the other class.

## What worked and what remains

The material-free guard is small enough to make the interior Helmholtz energy coercive. A single sixth angular harmonic of the analytically continued measured disk field contradicts this condition by a large margin. This supplies the missing alternative when a connected cyclic rival stops before the radial belt. An arbitrary disconnected cyclic rival could instead have radial gaps between its central and outer components, leaving both tests inapplicable. The threefold case has a \(120^\circ\) possible gap between pointlike radial arms and lies beyond the \(100^\circ\) row as stated.
