# Why a thin planar bridge loses the two-wall example

The [one-wave construction](343-one-wave.md) separates the common reflector \(A\) from the changing parts \(K\Subset W\). Connecting \(A\) to both parts by thin tubes looks tempting. For the near-disk planar examples there is a uniform obstruction even when the tubes move, the old walls change everywhere, and the new walls have no uniform curvature bound.

## A spectral statement

Let \(K\Subset W\) be bounded \(C^2\) Jordan domains in \(\mathbb R^2\), and let \(\Omega=W\setminus\overline K\). Write \(\lambda_j\) for the Dirichlet eigenvalues counted with multiplicity. Suppose \(\lambda_2(\Omega)\ge k^2\), \(k>0\). There are constants \(\eta,\delta>0\) depending only on the reference domains and \(k\) with this property.

Take any bounded open \(V\) and an open connected set \(D\) disjoint from \(V\) that meets both \(K\) and \(\mathbb R^2\setminus\overline W\). Then
\[
       |V\setminus\Omega|<\delta
             \quad\Longrightarrow\quad
       \lambda_3(V)\ge k^2+\eta .
\]
We use \(+\infty\) if \(V\) is empty. There is no fixed enclosure for \(V\).

## Proof

Assume a sequence with \(|V_j\setminus\Omega|\to0\) and \(\lambda_3(V_j)\le k^2+o(1)\). Extend three orthonormal real first eigenfunctions (orders 1 through 3) by zero to the plane. Their \(H^1\) norms are bounded. They are precompact in \(L^2\) on every bounded ball, and the \(L^2\) mass outside \(\Omega\) tends to zero by the \(H^1\) bound in \(L^4(\mathbb R^2)\) and Hölder's inequality. Thus after extraction they converge strongly in \(L^2(\mathbb R^2)\) and weakly in \(H^1\). Their limits belong to \(H^1_0(\Omega)\) because \(\Omega\) is Lipschitz and the limits vanish off it.

The three limits are orthonormal, and every linear combination has Rayleigh quotient at most \(k^2\) by lower semicontinuity. In the subspace perpendicular to the ground state of \(\Omega\) there are at least two independent such combinations. The bound on \(\lambda_2(\Omega)\) forces equality. Take two orthonormal ones \(e_1,e_2\). They are second eigenfunctions. For the corresponding combinations \(v_{h,j}\) of the original three functions, using the same coefficients, we have
\[
            v_{h,j}\longrightarrow e_h
                      \quad\text{strongly in }H^1(\mathbb R^2).
\]
Indeed the limiting energy is \(k^2\) and the approximating energies have upper limit at most \(k^2\). This equality of energies is essential.

Two independent planar second eigenfunctions have only isolated common zeros in the interior. To see this, a second eigenfunction has at most two nodal domains, even at a multiple eigenvalue. Otherwise one can combine two of its nodal restrictions to be orthogonal to the ground state while leaving a third domain out. Equality of its Rayleigh quotient then makes the combination an eigenfunction vanishing on an open set. At an interior zero of order at least two, the alternating positive and negative sectors force at least three nodal domains by the planar separation argument in [the prescribed-wave index proof](../planar-prescribed-wave-index.md#a-planar-eigenspace-forces-lower-eigenvalues). In particular no nonzero second eigenfunction has a singular interior zero. At a common zero the gradients of \(e_1,e_2\) are therefore independent, since otherwise some nonzero combination would have a singular zero. This gives isolation.

Choose a closed band in a tubular neighborhood of \(\partial K\) on the fluid side, strictly inside \(\Omega\). Only finitely many joint zeros lie there. A smaller band between positive distances \(a<b\) from \(\partial K\) therefore has \(|e_1|^2+|e_2|^2\ge c^2>0\). Every crossing \(D_j\) meets each parallel curve \(\Gamma_t\), \(a\le t\le b\), on a nonempty relatively open set. For almost every \(t\) the restrictions of \(v_{h,j}\) are \(H^1\) on \(\Gamma_t\) and vanish on that set. The continuous representatives there agree with zero, since the functions vanish almost everywhere in \(D_j\). Uniform one-dimensional Sobolev bounds on this fixed family of curves give
\[
 c^2\le C\sum_{h=1}^2\int_{\Gamma_t}
       \big(|v_{h,j}-e_h|^2+|\nabla(v_{h,j}-e_h)|^2\big)\,ds .
\]
Integrating in \(t\) contradicts strong convergence. This proves the spectral statement.

## Which area matters in a scattering pair

Let \(D_1,D_2\) be sound-soft candidates with the same prescribed plane and full far field. Use \(E_i=\mathbb R^2\setminus\overline{D_i}\), \(G\) the unbounded component of \(E_1\cap E_2\), and \(V=E_1\setminus\overline G\). Assume \(V\ne\varnothing\) and a connected component of \(D_1\) crosses from \(K\) to outside \(\overline W\).

On any connected component of \(V\), the real and imaginary parts of \(U_{D_1}\) are independent Dirichlet eigenfunctions at \(k^2\). Equality on \(G\) gives zero boundary values on its exposed parts. The remaining boundary belongs to the first wall. Truncation gives the zero Sobolev trace even at irregular intersections. Independence follows by unique continuation back to the plane at infinity. The ground state of that component is simple, so \(\lambda_3(V)\le k^2\). Consequently \(|V\setminus\Omega|\ge\delta\).

In the nested case \(D_1\subset D_2\), \(V=D_2\setminus\overline{D_1}\). Thus no nested connected replacements can add only vanishing discrepancy outside the old shell while joining its core to the remote reflector. For a crossing pair, **trapped common fluid counts**. Thin connectors can close off a large fluid pocket, and small area of material change alone gives no bound on that pocket.

For the constructed small positive \(\beta\) and sufficiently close local input, \(W\) fits in a disk of radius strictly below \(j_{2,1}/k\). Hence \(\lambda_4(\Omega)>k^2\), by disk separation of variables and domain monotonicity. The physical field supplies two independent real eigenfunctions at \(k^2\). Simplicity of the ground state forces \(\lambda_2(\Omega)=\lambda_3(\Omega)=k^2\), as required.

## Uniformity as the small core shrinks

In scaled units take \(k=1\) and \(b_*=j_{1,1}\). Suppose \(\Omega_j\subset B_{b_*+o(1)}\) and the crossing material meets both \(B_1\) and the exterior of \(\overline B_2\). Then any sequence with \(\lambda_3(V_j)\le1\) has \(\liminf |V_j\setminus\Omega_j|>0\). Otherwise the same proof works with the fixed comparison disk \(B_{b_*}\), since \(|V_j\setminus B_{b_*}|\to0\) along a subsequence. Its first angular doublet has no joint zero on \(1\le r\le2\). One can slice on those circles. This gives a common positive lower bound in the near-disk regime without uniform regularity of the shrinking cores.

This argument grew out of the [reflected-component spectral estimate](../two-disk-buried-bridge-spectral-gap.md). It does not treat arbitrary large connected obstacles, or put a bound on the radius of the remote components. In dimension three and above a curve can have zero \(H^1\) capacity. The one-dimensional restriction step on surrounding curves is special to the plane.
