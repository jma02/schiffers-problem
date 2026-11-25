# Thin convex sound-hard obstacles in codimension at least two

Let \(n\ge3\), fix a bounded compact carrier \(S\) in an \(m\)-dimensional affine subspace with \(m\le n-2\), and fix \(I=[k_-,k_+]\subset(0,\infty)\). For every convex \(C^2\) true hard obstacle \(K\subset S_\delta=\{\operatorname{dist}(x,S)<\delta\}\), its actual scattered field for a plane wave satisfies
\[
 \sup_{k\in I,\,d\in S^{n-1}}\|U_K-e^{ikd\cdot x}\|_{L^\infty(\overline E_K)}
 \ \le\ C_{S,I}\,|\partial K|^{1/(n+2)}
 \ \le\ C'_{S,I}\delta^{(n-m-1)/(n+2)}
\]
for all sufficiently small \(\delta\). The constants also depend on \(n\). In particular every such obstacle whose wall contains no regular real-analytic arc is identified among all admissible \(C^2\) rivals of either boundary type by each plane wave in the stated band. Convex hard rivals themselves require no arc-exclusion condition. The initial size, width, connectedness or convexity of an unrestricted rival is unprescribed. In three dimensions the carrier can be a segment of any length and the incident direction can be arbitrary.

## 1. Uniform energy estimate

Enclose the fixed carrier with fixed clearance in a ball \(B_R\), also leaving room for an exterior parallel tube of length one around any relevant obstacle. Put \(\Omega_K=B_R\setminus\bar K\). The following estimates have constants independent of the shrinking inner obstacle.

* The Sobolev inequality \(\|v\|_{2n/(n-2)}\le C_n\|\nabla v\|_2\) holds for compactly supported \(H^1\) functions on \(\overline E_K\), without a boundary condition at \(\partial K\). Indeed the relative isoperimetric inequality in the exterior of any convex body and coarea give the \(L^1\) gradient inequality, then apply it to \(|v|^{2(n-1)/(n-2)}\) and use Hölder. [Choe, Ghomi and Ritoré, main theorem](https://ghomi.math.gatech.edu/Papers/CGRrelative.pdf)
* For arbitrary \(v\in H^1(\Omega_K)\), \(\|v\|_{L^2(\partial K)}\le C\|v\|_{H^1(\Omega_K)}\). Integrate the fixed unit-interval trace estimate along the outward normals to the convex wall. These rays never intersect. The area multiplier \(\prod_i(1+t\kappa_i)\) is at least one for convex \(K\).
* After rotation and translation the carrier lies in a bounded box in an \(m\)-plane, with remaining box sides \(O(\delta)\) for \(K\). For each coordinate \(\int_{\partial K}|\nu\cdot e_i|=2|\pi_{e_i^\perp}K|\) by projection and convexity. Summing and using \(\sum_i|\nu\cdot e_i|\ge1\) gives \(|\partial K|\le C_S\delta^{n-m-1}\).

The scattered field \(w=U_K-e^{ikd\cdot x}\) has Neumann load of magnitude at most \(k_+\) on the inner wall. Its truncated outgoing weak problem has therefore a linear right-hand side of norm \(O(|\partial K|^{1/2})\) on \(H^1(\Omega_K)\). We claim
\[
             \|w\|_{H^1(\Omega_K)}\le C_{S,I}|\partial K|^{1/2}.
\]
Otherwise there are \(\delta_j\downarrow0\) and a sequence whose ratio tends to infinity. Normalize \(v_j=w_j/\|w_j\|_{H^1(\Omega_j)}\), with \(k_j\to k\in I\) after extraction. Its right-hand side tends to zero. On each compact set away from \(S\) we have local weak \(H^1\) and strong \(L^2\) convergence to \(v\), and similarly in a fixed collar up to \(\partial B_R\). There is no loss of \(L^2\) mass at \(S\): apply the uniform Sobolev inequality to a fixed interior cutoff times \(v_j\), then use \(\int_{S_h\cap\Omega_j}|v_j|^2\le C |S_h|^{2/n}\). Therefore the \(L^2\) norms converge globally, extending by zero solely for the norm comparison.

The limit lies in \(H^1(B_R\setminus S)\). A bounded subset of a codimension-at-least-two affine subspace has zero \(H^1\) capacity. At codimension two use transverse logarithmic cutoffs between radii \(h^2,h\), with gradient energy \(O(1/|\log h|)\) and vanishing \(L^2\) mass. In higher codimension ordinary transverse cutoffs suffice. Multiply by a fixed longitudinal cutoff equal to one near \(S\). Thus \(v\in H^1(B_R)\), and test functions avoiding \(S\) are dense. Pass to the limit on these tests in the variational equation. At \(\partial B_R\) the exact outgoing DtN \(\Lambda_{k_j}\) converges to \(\Lambda_k\) in \(H^{1/2}\to H^{-1/2}\) norm. The resulting function extends to a free entire outgoing Helmholtz field, so \(v=0\). The individual outer traces converge strongly to zero in \(L^2(\partial B_R)\) by compactness in that fixed collar. On a sphere \(\Re\langle\Lambda_{k_j}g,g\rangle\le C_I\|g\|_{L^2(\partial B_R)}^2\), either by the spherical multipliers or the negative order-one principal part with an order-zero remainder. Testing by \(v_j\) now gives \(\|\nabla v_j\|_2\to0\), contradicting the normalized energy. [Fixed-sphere outgoing estimate](thin-carrier-data.md)

**What worked.** Convex exterior Sobolev and the fixed outward normal trace estimate control concentration without uniform two-sided extensions or bounds on the surface curvature. Zero capacity lets the limit problem see the full ball for every incident direction.

## 2. Uniformity on the moving wall

Fix \(x_0\) in a slightly smaller ball. Set \(v\) to either real component of \(U_K-e^{ikd\cdot x_0}\). It satisfies a homogeneous Neumann condition at the inner obstacle and \(-\Delta v=k^2(v+c)\), \(|c|\le1\). For balls of radius \(2r\) in the truncation, \(k_+r\le1\),
\[
 \sup_{\overline E_K\cap B_r(x_0)} |v|
 \le C_n\big(r^{-n/2}\|v\|_{L^2(E_K\cap B_{2r}(x_0))}+k_+^2 r^2\big).
\]
For details set \(z=|v|+k_+^2r^2\). The weak Kato inequality gives \(-\Delta z\le2r^{-2}z\), including tests reaching the Neumann wall, by smoothing the absolute value. Test by \(\eta^2z^{p-1}\), \(p\ge2\), and apply the first section's global convex-exterior Sobolev to the local cutoff \(\eta z^{p/2}\). The usual iteration with \(p=2(n/(n-2))^j\) and shrinking radii from \(2r\) to \(r\) gives \(C_n r^{-n/2}\|z\|_{L^2}\). All constants are independent of the position, width and curvature of \(K\). Continuity extends the estimate to the closed exterior.

Inside \(B_{2r}(x_0)\) the plane wave differs from its center value by at most \(2k_+r\). Thus the last supremum is bounded by \(C(r^{-n/2}|\partial K|^{1/2}+k_+r+k_+^2r^2)\). Choosing \(r=|\partial K|^{1/(n+2)}\) for small enough area gives the asserted uniform estimate near every point of the obstacle. In the remaining whole exterior use an outgoing free-space representation of a radial cutoff times \(w\). Its forcing consists of \(w\) and its first derivatives on a fixed source annulus, with \(L^2\) norm \(O(|\partial K|^{1/2})\). Make the cutoff one well before the region to be estimated, so the outgoing kernel is uniformly bounded there for \(k\in I\). The far contribution is therefore \(O(|\partial K|^{1/2})\).

**What worked.** Subtracting the incident wave's *locally constant value* preserves the homogeneous Neumann condition. Direct iteration on the scattered field would carry a boundary forcing term.

## 3. Unrestricted rivals for explicit thin solids

Once the scattering upper bound is less than one, the phase-current identity forces every equal-data rival (of either type, or componentwise mixed types) to be contained in \(K\). If the true boundary contains no regular analytic arc, the exposed true-wall gradient-flow argument gives the reverse inclusion and identifies the footprint as well as the homogeneous boundary condition. An explicit example is any sufficiently thin affine copy of the [uniformly convex dense-ridge solid](dense-ridge-hard-solids.md). Its longitudinal semiaxis can be prescribed in advance, independently of \(k_+^{-1}\). For \(n\ge4\) as many as \(n-2\) principal axes can be prescribed before choosing the two remaining thickness scales.

There is also uniqueness of **every** sufficiently thin convex hard true obstacle against all convex hard rivals, at each of these waves. Any rival is first contained in the true obstacle by the phase identity, hence is itself in the same tube. The uniform estimate now applies to that rival, giving reverse inclusion. The rival need not satisfy any a priori diameter or position bounds.

**Limitation.** The threshold and constants are qualitative functions of the fixed carrier and band. A limiting segment in the plane or a codimension-one plate in higher dimensions has positive \(H^1\) capacity. The all-direction removable-limit step above does not apply there.
