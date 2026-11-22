# A finite Gaussian receiver test at an eccentric triple shell resonance

Fix \(k>0\), one incident traveling wave \(I=e^{ikd\cdot x}\), a known outer sound-soft candidate \(D\), and a putative inner candidate \(K\Subset D\). All measurements below apply angular **receivers** to the original far-field column. No illumination changes. In three dimensions the test separates a pair of strictly convex real-analytic obstacles with different centers and no common nonidentity rigid symmetry, whose shell has an exact **three-dimensional Dirichlet eigenspace at the prescribed frequency**. Both measured real quadratures have a positive spectral angle to that whole eigenspace in finitely many receiver coordinates.

## 1. The two real signatures of one complex measurement

Write \(A=D\setminus\bar K\) and \(q_D=\partial_{\nu_D}U_D\). Use the angular charge transform \(H(q)(\omega)=\int_{\partial D}e^{-ik\omega\cdot x}q(x)\,dS_x\), a known nonzero constant times the physical far field of \(D\) when \(q=q_D\). If the two candidate columns match, gluing the common exterior wave to the field in \(A\) gives
\[
 q_D\in C_A+iC_A,\qquad
 C_A=\{\partial_{\nu_D}\phi|_{\partial D}:
        \phi\in\ker_{\mathbb R}(-\Delta_A^{\rm Dir}-k^2)\}.
\]
The converse also holds for exact conormal equality by weak gluing across \(\partial D\), followed by uniqueness of scattering by \(K\). Each individual shell density has the same Herglotz readings on its two walls by Green's identity; the issue is its ability to realize the **physical** outer conormal. [Shell nullspace and controls](gaussian-shell-countercontrol.md)

Take \(p_a(\omega)=e^{\tau a\cdot\omega}/(4\pi)\) on \(S^2\), with any \(\tau>0\); multiplying by its normalization to total mass one is harmless. This is the von Mises–Fisher angular Gaussian weight. The entire receiver is the angular superposition of exact plane waves. Let \(h(a)=\int p_a H(q_D)\). The signature of the real part of \(q_D\) is \([h(a)+\overline{h(-a)}]/2\), and that of its imaginary part is \([h(a)-\overline{h(-a)}]/(2i)\). Both are known from the same column. Use the real coordinate rows
\[
 L^+_a(q)=\tfrac12(h_q(a)+h_q(-a)),\qquad
 L^-_a(q)=\tfrac1{2i}(h_q(a)-h_q(-a)).
\]
Both are real for a real density. Choose any finite stack \(L\) of these rows; complexification acts on the physical \(q_D\). Write \(Y=[\Re L(q_D),\,\Im L(q_D)]\) and \(C\) for the real matrix of \(L\) on a real shell conormal basis. With \(P_C\) the orthogonal projection onto its columns, compatibility requires \(Y^T(I-P_C)Y=0\). A positive eigenvalue excludes the trial shell, and a positive least eigenvalue excludes every real phase \(q_\alpha=\Re(e^{-i\alpha}q_D)\) with a common positive lower bound in this signature norm. If the smallest singular value of \([C\ Y]\) is positive, basis and measurement errors smaller than that singular value in operator norm preserve independence. A projection computation that omits nearly invisible shell directions needs a lower bound on the measured singular values of \(C\).

For a fixed width, the continuous Gaussian convolution is injective on angular patterns: all its harmonic multipliers \(i_l(\tau)\) are positive (their series appears below). Heat-kernel Gaussians give the same fact with multipliers \(e^{-t l(l+1)}\). If \(m\) shell signatures and both physical quadrature signatures are real-linearly independent as full patterns, then they are also complex-linearly independent, since all are transforms of real densities and share the involution \(h(a)\mapsto\overline{h(-a)}\). On any prescribed nonempty open cap there are \(m+2\) centers where their complex evaluation matrix has full rank: otherwise the evaluation vectors would span a proper subspace, and an analytic linear combination would vanish there and then on the whole sphere. Using those Gaussian centers and their antipodes therefore preserves real rank \(m+2\), for arbitrarily narrow specified beam widths. Constants can deteriorate as the allowed cap shrinks. If some shell conormals are invisible, first quotient out their common zero-pattern space.

When \(k^2\) is also an interior eigenvalue of \(D\), a vanishing far-pattern residual alone may miss an interior conormal. The missing information is finite-dimensional and can be supplied from known incident moments. For a candidate shell conormal \(r\) having the physical \(H(q_D)\), the outgoing single layer \(S_D(r-q_D)\) vanishes outside \(D\) by Rellich and its interior restriction is a Dirichlet eigenfunction of \(D\). The physical \(S_Dq_D=I\) throughout \(D\), by the distributional single-layer representation obtained by extending the total field by zero. Thus \(r=q_D\) exactly when \(\int_D(S_Dr-I)\overline{\psi}=0\) for each basis element \(\psi\) of this interior eigenspace; vanishing on both sides forces a zero conormal jump. This gives a finite completion at such a coincidence. Boundary densities and eigenfunctions in this test are computed for the proposed geometries.

## 2. Three Gaussian receiver pairs suffice on a resonant reference

Set \(k=1\), \(a=\pi\), \(d=e_z\), \(K=B_a\) and \(D=B_b\). Choose \(b\) to solve
\[
 b-a-(\arctan b-\arctan a)=\pi .
\]
The left side increases strictly, and \(2\pi<b<2\pi+1/\pi\). This is the first shell Dirichlet resonance of the dipole sector, since the spherical Hankel phase speed there is \(p_1(r)=r^2/(1+r^2)\). The monopole speed is 1 and \(\pi<b-a<2\pi\); all \(l\ge2\) have strictly smaller speed than \(p_1\) by the positive spherical Hankel polynomial (its degree-\(r^{-2}\) coefficient alone is \(l(l+1)/2>1\)). Thus the eigenspace at 1 consists exactly of the three real dipoles. Its outer conormals span \(x_i/b\), \(i=1,2,3\). Moreover \(j_1(b)\ne0\): the shell resonance and \(j_1(b)=0\) would imply \(j_1(a)=0\) by the Bessel Wronskian, whereas \(j_1(\pi)=1/\pi\). [Radial phase and polynomial recurrences](soft-nested-relative-phase-index.md)

Use Gaussian centers \(\pm e_x,\pm e_y,\pm e_z\) at the specific width parameter \(\tau=1/10\). The three odd coordinates \(L^-_{e_i}\) are an invertible diagonal matrix on the three dipoles, up to the choice of their basis: the nonzero common factor includes \(j_1(b)i_1(\tau)\). All even rows vanish on those dipoles. We will use the two even rows centered on \(e_x\) and \(e_z\).

Let \(C_l(r)=j_l(r)/h_l^{(1)}(r)\), so \(|C_l(r)|\le1\). With common scaling \(i/(4\pi)\), the two normalized even readings at centers parallel and perpendicular to \(d\) are
\[
 T_u(r)=\sum_{l\ {\rm even}}(2l+1)i_l(\tau)C_l(r)P_l(u),
       \qquad u=1,\ 0 .
\]
Indeed the physical sphere's conormal coefficient at \(P_l\) is \(-i(2l+1)i^l/[r^2h_l^{(1)}(r)]\) by the Wronskian; the charge transform multiplies this coefficient by \(4\pi r^2(-i)^lj_l(r)\). The Gaussian angular convolution has multiplier
\[
 i_l(\tau)=\tfrac12\int_{-1}^1 e^{\tau t}P_l(t)\,dt
     =\sum_{j\ge0}\frac{\tau^{l+2j}}
       {2^j j!\,(2l+2j+1)!!}
\]
by the Rodrigues formula and termwise integration. The row scaling rotates the two physical quadratures together and has no effect on their independence. [NIST, spherical Bessel power series](https://dlmf.nist.gov/10.53)

Here is an elementary certificate that these two rows are independent on the true quadratures. Let \(\delta=b-2\pi\). Then \(\delta=\arctan((b-a)/(1+ab))\) lies in \((1/9,1/3)\): use \(3.14<\pi<22/7\), \(b<2\pi+1/\pi\), and \(\arctan(1/8)>1/9\). Thus \(|C_0(b)|=\sin\delta>1/10\), \(6<b<7\), and
\[
 h_2^{(1)}/h_0^{(1)}=3/b^2-1-3i/b,\qquad
 j_2/j_0=3/b^2-1-3\cot(b)/b.
\]
Consequently \(|\Im(\overline{C_0}C_2)|>3/1000\); indeed \(|j_2/j_0|>9/10\), the squared modulus of the displayed Hankel ratio is at most \(5/4\), and \(3/b>3/7\). Since \(P_2(1)=1\) and \(P_2(0)=-1/2\), keeping \(l=0,2\) gives an absolute quadrature determinant greater than
\[
 \tfrac32\cdot5\,i_0(\tau)i_2(\tau)\cdot3/1000
      \ \ge\ 1.5\,10^{-5}.
\]
For each receiver, the omitted absolute sum is below \(10^{-6}\):
\[
 \sum_{l\ge4}(2l+1)i_l(1/10)
 \le e^{1/600}\sum_{l\ge4}\frac{(1/10)^l}{(2l-1)!!}
 \le e^{1/600}\frac{10^{-4}}{105(1-1/90)}<10^{-6}.
\]
The two truncated readings have modulus below \(1.02\), so the final determinant \(|\Im(\overline{T_1(b)}T_0(b))|\) exceeds \(1.2\,10^{-5}\). This certifies \(\operatorname{rank}_{\mathbb R}[C\ Y]=5\). The same original-wave receivers also show a direct forward-data gap. Since \(C_0(a)=0\), \(i_0\ge1\), \(5i_2<0.0034\) and \(|C_l|\le1\), one has \(|T_1(b)-T_1(a)|>0.093\). The latter is an actual normalized Gaussian measurement difference; the former tests the full shell eigenspace without computing the inner physical scattering solution.

The same three pairs also work as **narrow** Gaussian beams. Normalize their angular densities to total mass one, dividing each \(T\) by \(i_0(\tau)\). Direct outward interval enclosures gave the following conservative lower bounds, with the exact same axes and frequency.

| \(\tau\) | Absolute quadrature determinant | Squared parallel even-pair measurement gap |
|---:|---:|---:|
| \(0.1\) | \(0.0001999\) | \(0.02349\) |
| \(1\) | \(0.01790\) | \(0.02621\) |
| \(10\) | \(6.1649\) | \(5.3054\) |
| \(100\) | \(41.4353\) | \(85.9502\) |

At \(\tau=100\) the local angular Gaussian width is \(0.1\) radians. At this width the single forward receiver alone has squared gap \(>296.155\), and the single backward receiver alone has squared gap \(>3.3033\). The proof brackets \(6.43724013864<b<6.43724013869\). It uses the nonnegative series for \(i_l\), the alternating series for \(j_l\), the ordinary recurrence for \(y_l\), and the exact norms of the omitted harmonic weights. Specifically \(y_{22}<y_{21}<-1\) at both radii implies this order and bound for every higher spherical order by recurrence; the Poisson integral gives \(|j_l(r)|\le r^l/(2l+1)!!\). Each omitted reading is bounded by \(\sum_{l\ge23}7^l/(2l-1)!!<10^{-8}\). The interval proof encloses the normalized readings before multiplying to obtain their determinant and squared gap. [Reproducible Gaussian certificate](soft_gaussian_triple_check.py)

### A displaced beam that misses the inner wall and grazes the outer wall

Shift the physical waist to \(p\perp d\) by multiplying the forward angular receiver by \(e^{i\omega\cdot p}\); keep the Gaussian direction \(d\). For \(0<|p|<\tau\), let \(s=\sqrt{\tau^2-|p|^2}\). The exact normalized reading for \(B_r\) is
\[
 J(r;p,\tau)=\sum_{l\ge0}(2l+1)C_l(r)
                 \frac{i_l(s)}{i_0(\tau)}P_l(\tau/s).
\]
For a real vector \(\xi\) the spherical integral of \(e^{\xi\cdot\omega}P_l(d\cdot\omega)\) equals \(4\pi i_l(|\xi|)P_l(d\cdot\xi/|\xi|)\) by Funk–Hecke. Both sides extend holomorphically in \(\xi\) (the power series cancels the apparent singularity). Taking \(\xi=\tau d+ip\) proves the formula. Each normalized angular multiplier has modulus at most one directly from its defining integral, so the preceding \(10^{-8}\) tail remains valid after shifting the waist. In the above normalization \(J\) is the original physical Gaussian boundary integral multiplied by the fixed factor \(i/(4\pi)\).

| Central ray of this single receiver | Parameters | Lower bound on \(|J_D|^2\) | Upper bound on \(|J_K|^2\) | Lower bound on \(|J_D-J_K|^2\) |
|---|---|---:|---:|---:|
| Crosses \(D\), misses \(K\) | \(p=4e_x,\ \tau=5,\ s=3\) | \(22.6127\) | \(4.5686\) | \(8.6516\) |
| Tangent to \(D\), misses \(K\) | \(p=be_x,\ \tau=5b/3,\ s=4b/3\) | \(36.1883\) | \(2.4810\) | \(20.4772\) |

These are bounds on the actual complex conormal integrals on the two walls. Diffraction still gives a nonzero reading on the inner solid for these placements. The same script verifies the table using the Legendre recurrence.

## 3. Maintain the resonance while destroying all common symmetry

Take the inner obstacle to be a triaxial ellipsoid with semiaxes \(a(1+\epsilon t_i)\), with fixed distinct real \(t_i\), and translate its center by \(\epsilon(1,1,1)\) in those principal coordinates, for small \(\epsilon>0\). Permit six outer radial graph controls \(g_j(\hat x)\) spanning all real quadratic forms on \(S^2\), including the constant. Pull the shell Laplacian back by a smooth deformation, analytic in these seven real parameters. The isolated cluster of three at 1 has an analytic real orthonormal frame via its Riesz projection, and the matrix of its operator in this frame is real symmetric. Since the unperturbed restriction is the identity, the outer-control derivative in this frame is the Hadamard matrix
\[
    -c_b\int_{S^2}g_j(\hat x)\,\hat x\hat x^T\,d\hat x,\qquad c_b>0.
\]
This map from quadratic forms to \({\rm Sym}_3\) is invertible, since its contraction with its coefficient matrix is the integral of the square of that quadratic form. The implicit function theorem gives six analytic outer coefficients for which the cluster matrix remains exactly the identity. The remaining eigenvalues stay separated. The strict containment, strict convexity and smooth real analyticity persist. The outer radial wall is even and its centroid is zero. Any common rigid isometry fixes both centroids, hence acts orthogonally and fixes \(\epsilon(1,1,1)\). A triaxial ellipsoid permits only independent sign changes in its principal coordinates once the center is fixed. All signs must therefore be positive. Scaling both solids by \(1/k\) treats any preassigned positive \(k\); rotating the whole pair prescribes \(d\).

Outer conormals in the cluster frame and all receiver readings vary continuously by elliptic regularity and continuity of the physical scattering solutions. Thus for every sufficiently small positive \(\epsilon\), the same three antipodal Gaussian receiver pairs retain rank five and give an actual gap \(>0.09\) in the specified broad normalized reading. The displaced tangent beam retains \(|J_D|^2>36,\ |J_K|^2<2.5,\ |J_D-J_K|^2>20\) when its waist is moved to the actual outer supporting point with normal \(e_x\); the line in direction \(d\) is tangent to the new outer wall and misses the inner solid by strict inclusion. The bounds also hold simultaneously for every incoming direction, rotating the receiver frame with that direction: at the concentric reference the margins are rotation invariant, and the frames range over compact \(SO(3)\), where all the readings and spectral matrices vary jointly continuously with the shape. The exactly resonant nonsymmetric pair may therefore be chosen once for every incident direction at the prescribed frequency. The construction establishes a positive perturbation interval; it has no numerical lower bound for its length.

There is a class of unknown inner supports for which the test needs no inner curvature or complexity bound. Fix any one of the above reference pairs with its positive rank angle, keep the outer wall fixed, and let inner candidates \(K_j\) be arbitrary admissible smooth solids between the inner and outer \(\eta_j\)-parallel sets of the reference inner solid, with \(\eta_j\downarrow0\). The zero-extended Dirichlet spaces on \(D\setminus\bar K_j\) converge to that of the reference shell in the Mosco sense. Recovery follows by compactly supported smooth tests, and every weak limit is zero in the regular limiting inner solid and has zero trace on the fixed outer wall. The bounded-ball energy embedding is compact. Thus only the same isolated three-dimensional spectral cluster occurs nearby and arbitrary normalized cluster vectors converge along subsequences in \(L^2\) to reference cluster vectors. On a fixed collar of the outer wall the equations are smooth, with homogeneous outer boundary; the conormals of individual normalized eigenvectors converge there by boundary elliptic regularity. Extracting simultaneous orthonormal eigenframes gives the whole cluster signature convergence up to orthogonal frame changes. If only part of that cluster has exactly the tested energy, its signature image is contained in the full cluster signature span. The latter's uniformly injective odd anchor and positive angle with the observed quadratures exclude every sufficiently tightly sandwiched competitor. Interior cavities or shrinking fine structure in the sandwich do not introduce an unobserved low eigenbranch.

**What worked.** The odd receivers measure every conormal direction of a genuine multiple resonance. The even receivers give two independent measured discrepancies with the same single traveling illumination, and this full matrix condition persists when no symmetry survives. Gaussian convolution at any fixed width retains this finite-dimensional discrimination with suitable receiver centers.

**Where it stops.** A positive angle requires actual information on the shell cluster and the measured pattern. A Gaussian missing part of the wall geometrically supplies neither. The size of the nonsymmetric neighborhood and the number or conditioning of receivers needed for arbitrary narrow angular caps have no uniform bound here. No pressure bound, high-frequency propagation approximation, or probability assumption is used.
