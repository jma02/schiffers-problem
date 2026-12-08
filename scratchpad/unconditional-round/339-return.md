# A matching thin gap needs two nearby poles of the lower obstacle

Consider the matching sequences and the ordered pair of exposed \(C^{1,\alpha}\) graphs in the final section of [338-shared-arc](338-shared-arc.md#the-cost-on-a-patch-with-only-uniform-c1alpha-control). Let \(K_j\) be the owner of the lower graph and \(h_j\to0\) the maximum gap on the fixed disk used there. All obstacles are smooth, have connected exteriors, and lie in a fixed ball. Along the subsequence on which the graphs are ordered, the matching wavenumbers \(k_j\) stay in a compact positive interval. Write
\[
 A_j=\min_{|c|=1}\|\Re(cU_{K_j})\|_{L^2(\mathrm{gap})} .
\]
For large \(j\), the **outgoing exterior Dirichlet resonances of \(K_j\) itself**, on the continuation adjacent to the positive wavenumber axis, obey
\[
 \#\{z:\ |z-k_j|<C A_j^{-1}\}\ \ge 2                         \tag{1}
\]
with algebraic multiplicity. In particular the bound \(A_j\ge c_0\exp(c_1/h_j)\) gives two poles within \(C'\exp(-c_1/h_j)\). The two phases come from the **same** traveling plane. A single simple nearby pole of the lower owner is insufficient, whatever happens in the other owner's exterior. The same estimate applies with arbitrary growing \(A_j\) in place of a gap whenever the scaled-down cutoff errors below are \(O(1/A_j)\). In particular the two growing phases for a strictly buried pocket also force two poles to converge to the measured wavenumber on a bounded band. [Buried-pocket quadrature growth and bounded enclosing totals](../both-physical-phases-amplify-at-a-buried-pocket.md)

Earlier two-pole conclusions at large wavenumber have constants depending on fixed walls. Here the spectral parameter is in a fixed bounded positive band and the geometry may degenerate. We establish the uniform local resolvent bound used for this change of quantifiers. The earlier real-quadrature cutoff construction applies once the common field on the outer annulus is controlled. [Fixed nested pair at high frequency](../two-exterior-poles-at-a-buried-one-wave-match.md) · [Fixed crossing pair at high frequency](../two-exterior-resonances-for-any-one-wave-pair.md)

## A bounded-band estimate uniform over the obstacle

Fix \(0<k_-<k_+\) and concentric guard balls. Let \(K\) be any smooth obstacle inside the innermost ball, with connected exterior. Let \(P_K=-\Delta^D_{E_K}\). Suppose an \(m\)-dimensional complex subspace of \(\operatorname{Dom}(P_K)\) consists of functions supported in a second fixed ball and satisfies
\[
       \|(P_K-k^2)u\|_2\le\epsilon\|u\|_2,\qquad k\in[k_-,k_+] .        \tag{2}
\]
For sufficiently small \(\epsilon>0\), the disk of radius \(C_m\epsilon\) about \(k\) contains at least \(m\) outgoing resonances counted algebraically. The constants depend only on the balls, band, dimension and \(m\). In particular no uniform interior boundary regularity estimate for the varying \(K\) is needed.

**A uniform polynomial estimate away from poles.** Take a larger fixed ball \(B\) and a real cutoff \(0\le\chi\le1\) compactly supported there and equal to one on a neighborhood of the support ball in (2). For \(z\) near the band let \(D(z)\) be the exterior outgoing Dirichlet-to-Neumann map on \(\partial B\), with the normal pointing out from \(B\). Around each positive real \(k_*\) it is holomorphic on a fixed disk containing \(k_*\). This follows also by spherical separation: for angular degree \(\ell\) the multiplier is the radial logarithmic derivative of \(r^{-(n-2)/2}H^{(1)}_{\ell+(n-2)/2}(zr)\). The large-degree expansion on compact complex neighborhoods of a positive argument gives \(-(\ell+n-2)/r+O((1+\ell)^{-1})\) for large \(\ell\), locally uniformly. The finitely many other denominators are nonzero at positive real \(k_*\). The same large-order estimate applies at \(z=i\). In particular \(D(z)-D(i)\) is compact from \(H^{1/2}\) to \(H^{-1/2}\) on this sphere. [Large-order Bessel expansions](https://dlmf.nist.gov/10.19) · [Bessel recurrences](https://dlmf.nist.gov/10.6)

Use \(X=H^1(B)\) with inner product given by the free guard-ball form at \(z=i\),
\[
 (u,v)_X=\int_B(\nabla u\cdot\nabla\bar v+u\bar v)-\langle D(i)\gamma u,\gamma v\rangle .
\]
The boundary contribution on the diagonal is the positive massive energy of the decaying exterior lift. Thus this norm is equivalent to the usual fixed-ball norm. Let \(\Pi_K\) be the orthogonal projection onto the subspace of zero-extended Dirichlet functions vanishing on \(K\). With this Riesz map, the exact outgoing guard-ball form on \(X\) is \(I+C(z)\), where \(C(z)\) is holomorphic and compact: the volume perturbation factors through the compact \(L^2(B)\) embedding, and the boundary perturbation uses the preceding compact DtN difference. The truncated exterior problem on the subspace, extended by the identity on its orthogonal complement, is precisely
\[
                         A_K(z)=I+\Pi_K C(z)\Pi_K .                       \tag{3}
\]
There are no auxiliary guard poles in the chosen disk. Invertibility of (3) is equivalent to outgoing invertibility there by gluing the unique free exterior lift, on the continued outgoing sheet if \(\Im z<0\). Its characteristic values there are exterior resonances. In particular the cutoff resolvent is obtained from \(A_K^{-1}\) by bounded forcing and restriction maps with norms uniform in \(K\).

Here are details giving constants uniform under the compressions (3). Center a disk at \(z_c=k_*+ib\) of radius \(4b\), choosing \(b>0\) small enough that the closed disk lies in the free DtN chart and \(\Re z>0\). At \(z_c\), \(\|A_K(z_c)^{-1}\|\le C\) uniformly. Indeed the diagonal variational form is the full \(\int(|\nabla u|^2-z_c^2|u|^2)\) of the joined interior and exponentially decaying exterior lift. A fixed complex rotation makes its real part coercive, since \(\Im z_c^2>0\). This controls the fixed \(X\) norm of the interior part, and the complement in (3) is just the identity.

Choose a finite-rank orthogonal projection \(L\) in \(X\) with \(\sup_z\|(I-L)C(z)\|<1/2\) on the disk. This follows by compactness of each operator and a finite net for the continuous family in operator norm. Write \(A_K=B_K+U_K V_K\), where in this paragraph \(B_K=I+\Pi_K(I-L)C\Pi_K\), \(U_K:\operatorname{ran} L\to X\) is \(\Pi_K\) restricted to that space, and \(V_K=LC\Pi_K\). The inverse of \(B_K\) is uniformly bounded. The finite matrix \(M_K=I+V_K B_K^{-1}U_K\) has uniformly bounded entries. The inverse identity \(M_K(z_c)^{-1}=I-V_K(z_c)A_K(z_c)^{-1}U_K\) gives a uniform inverse bound at the center. Consequently \(d_K=\det M_K\) is uniformly bounded on the disk and bounded away from zero at the center. Its zeros are exactly the characteristic values there. The finite-dimensional adjugate formula in the inverse identity for \(A_K\) bounds \(d_K A_K^{-1}\) uniformly on the disk.

Jensen's formula bounds the number \(N\) of zeros of \(d_K\) in \(|z-z_c|\le5b/2\), uniformly with multiplicity. Take a concentric radius \(s\in(2b,5b/2)\) free of boundary zeros. Divide by the Blaschke factors for its interior zeros. The resulting zero-free holomorphic quotient is bounded above uniformly by its boundary values, and bounded away from zero at \(z_c\). Harnack applied to a constant minus the logarithm of its modulus bounds it away from zero on \(|z-z_c|\le3b/2\), uniformly in \(K,s\). Each Blaschke factor has modulus at least \(|z-z_l|/(2s)\) there. Thus the cutoff resolvent satisfies
\[
  \|\chi(P_K-z^2)^{-1}\chi\|\le C\min(1,\operatorname{dist}(z,\operatorname{Res}(K)))^{-N} .       \tag{4}
\]
Only the poles in the chosen local chart need be included in the distance. Finitely many such disks cover the band with fixed smaller neighborhoods. All bounds here are for \(L^2\) forcing and output. In the physical upper half-plane the self-adjoint resolvent also gives the uniform sharper bound \(C/\Im z\) near the whole band.

**Counting resonant directions.** Suppose fewer than \(m\) poles, with algebraic multiplicity, lie in \(|z-k|<4r\). Take \(r>0\) small relative to the fixed chart margins. Orthogonally project in output \(L^2\) off the ranges of all negative Laurent coefficients of the cutoff resolvent there. The dimension removed is less than \(m\): on a fixed exterior complex scaling, these ranges lie in the restrictions and cutoffs of the generalized eigenspaces of the scaled exterior operator. Scaling can be taken beyond \(B\), and the map from wavenumber to energy is locally invertible on the positive band. This step uses the actual resonance multiplicity, independently of the upper bound \(N\) for the guarding determinants. [Black-box resonance multiplicity via complex scaling](https://www.cambridge.org/core/journals/canadian-mathematical-bulletin/article/multiplicity-of-resonances-in-black-box-scattering/665016FF95B7B59046CFB1CD95E9EEF6)

Call the projected cutoff resolvent \(T(z)\), which is holomorphic in \(|z-k|<4r\). Take a fixed small \(s_0>0\) such that the \(3s_0\) disk about \(k\) stays in the polynomial-estimate region. Choose \(s\in[s_0,2s_0]\) so that the circle \(|z-k|=s\) stays a fixed positive distance from every pole. Indeed the chart has at most \(N\) determinant zeros in that region, and each excludes a radii interval of length at most \(s_0/(2N+2)\) if the requested distance is \(s_0/(4N+4)\). Poles outside the \(3s_0\) disk are farther away. The bound (4) on this circle is therefore independent of \(K,k,r\). Cauchy's integral
\[
  G(z)=\frac1{2\pi i}\int_{|w-k|=s}\frac{T(w)}{w-z}\,dw
\]
is holomorphic and uniformly bounded on the \(s_0/2\) disk. By residues, \(T-G\) in that disk is the sum of the principal parts at the poles inside the circle. Projection has killed every principal part in \(|z-k|<4r\). The sum of the pole orders that remain is at most \(N\): at each pole the adjugate estimate for the unprojected resolvent bounds its order by the order of the scalar determinant zero.

Let \(Q(z)\) be the product of the remaining factors \((z-p)^{o_p}\), using the pole order \(o_p\), and put \(Q=1\) for an empty product. Then \(L(z)=(T(z)-G(z))Q(z)\) is an operator-valued polynomial of degree at most \(N\), by the principal-part representation. For sufficiently small \(r\), sample at \(N+1\) equally spaced points \(z_t=k+i\theta_t r\) with \(1/2\le\theta_t\le1\) (one point suffices when \(N=0\)). The physical upper-half-plane bound gives \(\|T(z_t)\|\le C/r\). Each remaining pole has \(|k-p|\ge4r\), so \(|Q(z_t)|\le (5/4)^N |Q(k)|\). Consequently \(\|L(z_t)\|\le (C_N/r)|Q(k)|\). Lagrange interpolation at \(k\) has coefficients depending only on the fixed scaled nodes \(i\theta_t\). Dividing by \(|Q(k)|>0\) gives
\[
                           \|T(k)\|\le C_N/r .                            \tag{5}
\]

Pick a unit quasimode \(u\) in (2) orthogonal to the fewer than \(m\) removed output directions. With \(f=(P_K-k^2)u\), compact support gives \(\chi u=u\) and \(\chi f=f\); outgoing uniqueness gives \(T(k)f=u\). Therefore \(1\le C_N\epsilon/r\). Taking \(r\) a sufficiently large fixed multiple of \(\epsilon\) contradicts this estimate. Absorbing the disk factor four in the constant proves the bounded-band assertion.

## Making the two quasimodes from one measured column

Choose a real cutoff equal to one on the solids and the entire gap, falling to zero in a fixed free annulus outside the enclosing tube. On the annulus the matching total is the common field of the filled union, with uniformly bounded \(H^1\) norm by the filled-obstacle convergence in 338. Multiply the two real phases of the lower native total by this cutoff. For real coefficients \(a,b\), the norm of their combination is at least \(A_j\sqrt{a^2+b^2}\) by the definition on the gap. The same bound holds for complex coefficients by splitting real and imaginary coefficient vectors and using the real-valued cutoffs and phases. The residual is just the Laplace commutator with the cutoff in the fixed annulus. Its norm is at most \(C\sqrt{|a|^2+|b|^2}\), regardless of any large gradients inside. The two-dimensional complex span thus satisfies (2) with \(\epsilon=C/A_j\). This proves (1).

The gap estimate requires a common graph patch and the measured agreement that controls the exterior annulus. The pole condition allows two simple poles or a pole of algebraic multiplicity at least two. A doubly resonant cavity in a closing-screen limit is compatible with the count, which supplies a rate and a restriction on the actual exterior poles of the lower owner but leaves the general one-wave uniqueness question open.
