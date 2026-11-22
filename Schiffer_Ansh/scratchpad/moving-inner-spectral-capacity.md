# Finite frequency increments of a moving inner soft rival

Fix a bounded true soft solid (D) with smooth boundary and one traveling incidence (d). A strict inner rival (K\Subset D^\circ) at (k) gives a shell (\Omega_K=D^\circ\setminus K) with Dirichlet eigenvalue (k^2) of multiplicity at least two. The real and imaginary physical fields supply two independent shell eigenfunctions. An analytic branch of inner rivals is a family of actual equal-column generators at the corresponding individual frequencies. Earlier work supplies the signed infinitesimal Hadamard matrix and a convex Hausdorff modulus. The following finite comparison needs neither convexity nor a differentiable branch. [Signed shell matrix](analytic-collision-paths.md) and [convex frequency estimate](nested-frequency-core-interpolation.md)

## Experiment 1. Two independent positive capacities in a finite frequency step

Let (K,L\Subset D^\circ) be actual inner rivals at (k_1<k_2), without assuming either material inclusion. In the fixed Hilbert space (H^1_0(D^\circ)), use the real energy inner product (E(u,v)=\int\nabla u\cdot\nabla v). Let (V_K,V_L,V_{K\cup L}) be the zero-extended Dirichlet form spaces of the three shells, and (P) the energy projection onto (V_{K\cup L}\subset V_K). Let (H\subset V_K) be the span of *all* its shell modes up to and including (k_1^2). On an energy-orthonormal basis (\phi_i) of (H), form the positive matrix
\[
     C_{ij}=E((1-P)\phi_i,(1-P)\phi_j).
\]
The projected difference is the minimum-energy function in (V_K) matching (\phi_i) quasi-everywhere on the newly occupied (L\setminus K); it is harmonic on the remaining shell. Old material released by (L) makes no contribution to this matrix. The observation being used is still one column at each individual frequency, and the static projection is a necessary audit of a proposed branch.

Set (m=\dim H=N_{\Omega_K}^{\le}(k_1^2)), (r=N_{\Omega_L}^{<}(k_2^2)). Then at least (m-r) eigenvalues of (C), whenever this number is positive, satisfy
\[
                            \lambda(C)\ge 1-(k_1/k_2)^2.
\]
Indeed let (H'\subset H) be the spectral subspace of (C) with eigenvalues strictly below (\eta=1-(k_1/k_2)^2). Every singular value of (P|_{H'}:H'\to PH') is greater than (\sqrt{1-\eta}). Its adjoint, the energy projection from (PH') back onto (H'), has the same smallest singular value. Thus for any (v\in PH'\setminus\{0\}), its energy projection (Q_Hv) onto all low modes has (\|Q_H v\|_E^2>(1-\eta)\|v\|_E^2). Expansion of (v\in V_K) in the energy-normalized Dirichlet basis gives
\[
             \|v\|_2^2\ge \|Q_H v\|_E^2/k_1^2
                             >\|v\|_E^2/k_2^2 .
\]
As (PH'\subset V_L), the strict min–max principle gives (\dim H'=\dim PH'\le r). This proves the claimed rank bound, including at eigenvalue crossings.

In particular, at any two points of a physical branch with the same number of lower shell eigenvalues there are at least **two** independent positive capacities of this explicit minimum size. On a bounded band there are finitely many possible counts, uniformly in the rival, by enclosing-domain min–max. This conclusion is stronger than a qualitative nonzero shape velocity and works at separated frequencies, for rough candidate shapes with meaningful variational Dirichlet spaces and under arbitrary simultaneous loss of old material.

At a smooth (C^1)-in-parameter graph increment with signed normal height (t h+o(t)) in (C^1), the capacity matrix at its initial material has first variation
\[
           C_{ij}=t\int_{\partial K} h_+\,\partial_\nu\phi_i\,
                                 \partial_\nu\phi_j\,dS+o(t).
\]
On the added thin layer the minimizing function is (\phi_i), giving that contribution by tubular coordinates. An explicit admissible extension from the outer layer surface has energy (O(t^2)) away from it: hold (\phi_i(p+s_+(p)\nu)) constant along the remaining short normal fibers, times a fixed smooth cutoff, where (s_+) is the positive part of the actual graph height. That boundary trace and its weak tangential derivatives are (O(t)), since (\phi_i=0) at the original wall and (s_+=O(t)) in Lipschitz norm. Polarization proves the matrix expansion. The finite theorem uses no infinitesimal asymptotic premise.

**What worked.** Principal angles compare the initial low eigenspace to the new static Dirichlet constraint with exact dimensionless threshold. Simultaneous removals cannot substitute for the required positive additions. **Where it stops.** Positive capacitary motion is consistent with an inner obstacle expanding as frequency increases; these inequalities alone do not exclude an uninterrupted branch in that direction.

## Experiment 2. Bound outward speed using the local width of a normal collar

For a smooth current inner material (K) set (s(p)=\operatorname{dist}(p,\overline{\operatorname{Med}(\partial K)}\cup\partial D)) on its wall. Use both sides of the full boundary in defining the medial axis (points with multiple nearest wall points) and its closure. Thus the local feature size is capped by the clearance to the outer true wall. It is positive and 1-Lipschitz on the compact embedded smooth wall. Principal curvatures at (p) have absolute value at most (1/s(p)) and the normal segment of length strictly below (s(p)) has nearest point (p).

There is a compactly supported global Lipschitz vector field (X) vanishing around \(\partial D\), equal to \(s\nu_K\) on the inner wall, with \(\|DX\|_{\mathrm{op},\infty}\le8\). In the normal chart (x=p+t\nu(p)) use
\[
             X(x)=s(p)(1-4|t|/s(p))_+\,\nu(p),
\]
setting it to zero away from the chart. On its support the projection derivative has norm at most (4/3) by the ordinary tubular formula, and (\|D(\nu\circ\pi)\|\le4/(3s(p))). The scalar factor is simply ((s(p)-4|t|)_+); the product rule bounds the derivative by (4/3+4+4/3<8). There is no mismatch at the edge of the tube, and the support stays a positive distance from the outer wall by compactness and the clearance cap. Smooth approximation or direct Lipschitz integration gives the same multiplier identity.

For any real shell Dirichlet eigenfunction (u) of frequency (k), the Rellich identity with this multiplier yields
\[
          \int_{\partial K}s|\partial_\nu u|^2
                 \le 16(n+1) k^2\int_{\Omega_K}|u|^2 .
\]
Indeed the interior terms are bounded by (2\|DX\|\int|\nabla u|^2+\|\operatorname{div}X\|(\int|\nabla u|^2+k^2\int u^2)), with (|\operatorname{div}X|\le8n). The outer boundary contribution is zero and the sign from the inner shell normal is immaterial after absolute values. On an increasing-frequency analytic branch, the physical shell Hadamard identity has (\int_{\partial K} h(\partial_\nu u)^2=2k\int_{\Omega_K}u^2) for each physical real quadrature (u), where (h) is the actual velocity along the *outward material* normal. Consequently
\[
        \max_{p\in\partial K}\frac{h_+(p)}{s(p)}
                 \ge\frac{1}{8(n+1)k}.
\]
Integrating over any compact increasing-frequency segment gives the lower bound (\log(k_2/k_1)/(8(n+1))) for the corresponding integral of that maximum. A sharper constant in this estimate is possible. Unlike a single global reach, (s(p)) is evaluated at each actual site of possible outward movement; a remote thin neck cannot shrink all the weights.

There is a direct finite version. For (0<\alpha<1/8), (I+\alpha X) is a global bi-Lipschitz diffeomorphism in the Lipschitz sense, fixing the outer wall. Its image (K^+\) is exactly (K) with the added normal layer (0\le t\le\alpha s(p)): normal fibers remain on the same line and the scalar fiber map is strictly increasing. If all newly occupied (L\setminus K) lies in this layer, (\Omega_{K^+}\subseteq\Omega_L). The singular values of the map lie in ([1-8\alpha,1+8\alpha]). Under pullback the gradient form is at most ((1+8\alpha)^{n-1}/(1-8\alpha)) times its original value (multiply the other (n-1) singular values and divide by the chosen one), while the mass form is at least ((1-8\alpha)^n) times its original value. Therefore for every index (j),
\[
 \lambda_j(\Omega_L)\le\frac{(1+8\alpha)^{n-1}}{(1-8\alpha)^{n+1}}\,
                              \lambda_j(\Omega_K).
\]
Whenever (N_{\Omega_K}^{\le}(k_1^2)>N_{\Omega_L}^{<}(k_2^2)), this forces the same upper bound for ((k_2/k_1)^2). The later material can have arbitrary topology and need not be a graph over the earlier one. A finite-band geometric exclusion follows by computing the right side at the trial positive excursion.

**What worked.** Either some material advances by a definite fraction of its local collar width, or the shell loses enough spectral indices to account for the frequency step. The estimate does not require an outer star-shaped reference or uniform curvature across the branch. **Where it stops.** An inner neck can shrink and permit small absolute travel. The local scaling displays, rather than excludes, that possibility.
