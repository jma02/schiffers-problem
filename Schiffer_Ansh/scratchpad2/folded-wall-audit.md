# Wall pressure under Hausdorff convergence of filled planar obstacles

Let \(D_j\) be filled \(C^2\) Jordan solids converging in Hausdorff distance to the filled unit disk \(D\). The material may occupy arbitrarily little area. For \((k_j,d_j)\to(k,d)\) with \(k>0\), write \(U_j,U\) for the native sound-soft totals extended by zero through the solids. Take the wall normal into the fluid. Let \(g_j\) map the exterior unit disk conformally onto the exterior of \(D_j\), fixing infinity with positive derivative there. Then the complex pressure measures in conformal angle converge weakly, and their total variations converge:
\[
 \sigma_j^\theta=(g_j^{-1})_*
    \bigl(\partial_\nu U_j\,dS|_{\partial D_j}\bigr)
    \ \rightharpoonup\ \partial_\nu U(e^{i\theta})\,d\theta,\qquad
 |\sigma_j^\theta|(S^1)\longrightarrow
                \int_{\partial D}|\partial_\nu U|\,dS.                 \tag{1}
\]
The sign of a measured real projection therefore persists on each of any finite family of disjoint, cyclically ordered parameter arcs on which the reference has strict alternating signs. Smoothness is required of each individual Jordan boundary. The proof uses no uniform slope or uniform continuity of their boundary parametrizations.

## From a dense connected solid to the disk Dirichlet condition

Fix a large reporting ball. For \(x\) in any interior compact subset of \(D^\circ\) and fixed sufficiently small \(r>0\), the solid \(D_j\) contains points inside \(B_r(x)\) and outside \(B_{2r}(x)\), uniformly in \(x\) for all large \(j\). Connectedness makes it meet every intermediate circle. For any smooth \(v\) vanishing near \(D_j\), its restriction to each such circle has a zero. The one-dimensional Poincaré estimate based at that zero gives
\[
   \int_{r<|y-x|<2r}|v(y)|^2\,dy
       \le 16\pi^2r^2 \int_{r<|y-x|<2r}|\nabla v(y)|^2\,dy .
\]
Density gives the same estimate for the zero-extended Dirichlet form domain. For an interior compact set \(K\), integrate over centers in its \(2r\) neighborhood within \(D^\circ\). On the left every \(y\in K\) counts the full annulus area. On the right each \(y\) counts at most that area. Thus \(\|v\|_{L^2(K)}\le4\pi r\|\nabla v\|_2\). Taking \(j\to\infty\) then \(r\downarrow0\) shows that weak \(H^1\) limits vanish in \(D^\circ\) and hence have zero trace on its smooth wall. Exterior compactly supported tests avoid \(D_j\) for large \(j\); density yields the other Dirichlet Mosco condition, including tests on the fixed reporting boundary. The standard outgoing compactness argument gives a uniform reporting-ball \(H^1\) bound and strong \(L^2\) convergence to \(U\). On compact subsets of the disk exterior the fields and their derivatives converge locally uniformly by interior elliptic estimates. [Fixed-ball outgoing compactness](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/mosco-stability-of-nonzero-chambers.md)

## Pressure indexed by conformal boundary angle

The normalized maps \(g_j\) converge to the identity smoothly on compact subsets of \(|z|>1\) by exterior kernel convergence. Every exterior compact set eventually misses \(D_j\), and no interior disk compactly contained in \(D^\circ\) can be eventually free. Each individual map extends to its Jordan boundary as a homeomorphism, and the individual \(C^2\) regularity allows the usual boundary change of variables.

Extend a smooth angle test to a fixed smooth function \(\psi\) of \(z\), compactly supported in \(|z|<R\) and equal to the angle test near \(|z|=1\). Use the zero-Dirichlet physical equation and Green's formula to pair pressure with \(\psi\circ g_j^{-1}\). On \(1+\delta<|z|<R\) both Green integrals converge by interior convergence. For the gradient term on \(A_\delta=\{1<|z|<1+\delta\}\), conformal invariance of Dirichlet energy and Cauchy–Schwarz give
\[
   \left|\int_{A_\delta}\nabla(U_j\circ g_j)\cdot\nabla\psi\right|
       \le C\sqrt{\delta}.
\]
The physical set \(g_j(A_\delta)\) is inside \(B_{1+2\delta}\) for large \(j\), by uniform convergence on \(|z|=1+\delta\) and Jordan separation. Its area can stay large when the material is thin. The potential term is nevertheless bounded in modulus by
\[
          C |B_{1+2\delta}|^{1/2}\|U_j\|_{L^2(B_{1+2\delta})}.
\]
The limiting upper bound tends to zero with \(\delta\), since \(U=0\) in \(D\). These estimates prove (1) on smooth tests. The total-variation argument below also gives convergence on continuous tests. Boundaries may have several nearly coincident physical passages through a fixed sector. Conformal angle supplies their genuine cyclic ordering.

## Why the absolute pressure converges

This step applies in every dimension whenever the zero-extended fields converge strongly in \(L^2\) on a fixed reporting ball, the limiting solid has \(C^2\) boundary, and the wall supports of the approximants approach its closed solid from within arbitrarily small neighborhoods. Fix a real quadrature \(u_j=\Re(e^{-i\gamma}U_j)\) and write \(\sigma_j=(\partial_\nu u_j)\,dS\) in physical space. Distributionally \((\Delta+k_j^2)u_j=\sigma_j\), so \(\sigma_j\to\sigma\) on smooth compact tests. The modulus satisfies
\[
    \mu_j=(\Delta+k_j^2)|u_j|\ge0,\qquad |\sigma_j|\le\mu_j.
\]
Inside the fluid, this is the scalar Kato inequality. On the wall the mass is precisely \(|\partial_\nu u_j|\,dS\). Indeed the one-sided normal derivatives of \(|u_j|\) converge to \(|\partial_\nu u_j|\) at points with nonzero conormal, and their modulus tends to zero at points with zero conormal by continuity of the whole gradient. Applying a shrinking signed-distance cutoff across the wall gives the boundary measure by dominated convergence, for each fixed smooth solid separately. The cutoff's ordinary gradient and potential terms in the shrinking collar tend to zero. Equivalently one may first separate the interior positive nodal measure from the boundary flux. A nonnegative fixed test equal to one on a common support ball therefore bounds the total variations uniformly by the local \(L^2\) bound.

Strong \(L^2\) convergence gives \(\mu_j\to\mu=(\Delta+k^2)|u|\) on smooth tests. Any weak measure limit \(\lambda\) of \(|\sigma_j|\) is supported on the closed limiting solid and satisfies \(|\sigma|\le\lambda\le\mu\). In its interior \(\mu=0\); on its wall \(\mu=|\sigma|\) by the same collar argument. Thus \(\lambda=|\sigma|\). In particular the total variations of all real projections converge. The identity \(|z|=\tfrac14\int_0^{2\pi}|\Re(e^{-i\gamma}z)|\,d\gamma\), and the uniform total-variation bound, imply convergence of total variation for the complex pressure as well. A boundary homeomorphism preserves total variation, proving the second assertion of (1). The same lower-semicontinuity argument on \(S^1\) also gives weak convergence of the absolute pressure measures there.

## Scope of the near-disk uniqueness conclusion

At \(k=129/20\) the unit disk has fourteen ordered strict signs of a single pressure projection. Their persistence by (1) would require nine strictly lower Dirichlet eigenvalues for any partial replacement. The outer Hausdorff inclusion \(D_j\subset B_{1+o(1)}\) already puts its ninth eigenvalue above \(k_j^2\). The disk's connected exterior nonzero set also persists by the bounded-chamber Mosco theorem, excluding protruding rivals. For the disk one may use the explicit receiver barriers at this frequency, or use the local angular theorem at any positive frequency. In the latter argument no spatial point in the physical exterior vanishes for every incidence: mixed reciprocity would give a Dirichlet point-source Green function with zero far field, contradicting its pole by Rellich. A disk exterior arc would rotate to a whole interval of angles carrying arcs in a common compact exterior ball, contradicting the local angular theorem. Compactness of the incident circle gives uniformity over directions. [Fourteen-sign test](winding-example.md) · [Disk barriers](near-disk-exterior.md) · [Local angular theorem, §1](https://github.com/jma02/schiffers-problem/blob/9d89b8e/Schiffer_Ansh/scratchpad/soft-angular-exceptional-rivals.md)

The ninth-eigenvalue upper-count obstruction survives an arbitrarily thin material pattern. The claim that this frequency lies above the host's *eighth* eigenvalue needs a lower eigenvalue-count hypothesis on that host. For example smooth thin tubular neighborhoods of increasingly fine simple serpentine paths can fill out the disk in Hausdorff distance while their areas tend to zero. Faber–Krahn then makes even their first eigenvalue diverge. The absolute-pressure convergence in physical space extends to higher dimensions under the given field-convergence and support assumptions. Both the circular Poincaré argument for arbitrary connected thin materials and the conformal cyclic parametrization use dimension two.
