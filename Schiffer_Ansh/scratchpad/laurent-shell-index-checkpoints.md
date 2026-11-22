# Dirichlet shell eigenvalue crossings for the nonsymmetric Gaussian-test oval

In the normalization \(k=16\), take the [outer Laurent oval and its exterior map](beam-finite-grid-and-hidden-geometries.md)
\[
 f(t)=2t+.32e^{.22i}/t+.16e^{.85i}/t^2+.045e^{-.41i}/t^3 .
\]
This experiment addresses inner obstacles that already enclose a critical-value cut. It uses the two independent real parts of one physical traveling-wave total and never assumes a second plane or varying frequency.

## 1. The spectral test on a real cylinder

For log thickness \(\ell>0\), set \(C_\ell=(0,\ell)\times S^1\) with zero Dirichlet conditions at both ends. In \(t=e^{-x+i\theta}\) the operator controlling a zero wall is
\[
 T_\ell=-\partial_x^2-\partial_\theta^2-V(x,\theta),\qquad
 V=256\left|\sum_{d\in\{-3,-2,-1,1\}} g_d e^{-d x+i d\theta}\right|^2 .
\]
Here \(g_1=2,\ g_{-j}=-j a_j\) for the triple \(a_j\) above. The potential is the same function at all widths. The operators have compact resolvent, and every ordered eigenvalue decreases strictly as the width increases, by strict Dirichlet domain monotonicity with unique continuation. Eigenvalues are continuous by rescaling to a fixed cylinder. If a smaller exterior level \(K=f(\{|t|=e^{-\ell}\})_{\rm filled}\) had equal data, \(f\) would be univalent outside that level. Its unique-common-exterior total in the shell pulls back to two real linearly independent eigenfunctions for the zero eigenvalue of \(T_\ell\). Dependence of its quadratures on an open set would globally make a real phase vanish, contrary to the traveling incident plane plus outgoing decay.

The largest critical parameter modulus is at least .6787663, from the [separate critical-point certificate](laurent_oval_pole_access.py). Thus an admissible inner coordinate level has \(\ell<.388\). It suffices to examine \(\ell\le.39\). The claim is independent of the direction of the one wave.

## 2. Continuum control from finite-dimensional Schur complements

Use integer angular modes \(-H\le n\le H-1\) and normalized radial sines with \(1\le j\le P\). Call this projection \(\Pi\), with complementary projection \(Q\). The kinetic energy is diagonal with entries \(n^2+(j\pi/\ell)^2\). Write \(A=\Pi T_\ell\Pi\), and bound the high-mode compression \(Q T_\ell Q\ge\gamma I\), where
\[
 \gamma=\min\{H^2,((P+1)\pi/\ell)^2\}-
   256\max_{s\in\{0,\ell\}}\left(\sum_d |g_d| e^{-d s}\right)^2>0 .
\]
Convexity of the positive exponential sum on the interval justifies its endpoint maximum. Completing the square in the high variables shows that the negative index and nullity of the full operator equal those of its finite Schur complement, satisfying
\[
 A-\gamma^{-1} B\ \le\ A-\Pi VQ(QT_\ell Q)^{-1}Q V\Pi\ \le A,
 \qquad B=\Pi V^2\Pi-(\Pi V\Pi)^2\ge0 .
\]
The first form remains a lower bound after replacing \(B\) by the diagonal of its absolute row sums. This follows by applying \(2|v_i v_j|\le |v_i|^2+|v_j|^2\) and Hermiticity. Call that lower matrix \(\underline A\). In particular, if \(\underline A\) and \(A\) have the same negative index and both are nonsingular, that exact count holds for \(T_\ell\) and it has no zero.

Each radial matrix entry multiplying a Fourier coefficient \(e^{-s x}\) is
\[
 C_{|j-j'|}-C_{j+j'},\qquad
 C_h=\frac{s\ell(1-(-1)^h e^{-s\ell})}{(s\ell)^2+(h\pi)^2}.
\]
At \(s=0\) the radial matrix is the identity. Expanding the finite products of the \(g_d\) gives these integrals for both \(V\) and \(V^2\), including the modes discarded in \((\Pi V\Pi)^2\). The upper and diagonal-corrected lower matrices have angular bandwidth four; grouping four adjacent angular degrees makes them block tridiagonal with block size \(4P\).

The [certificate](laurent_level_inertia_certificate.py) uses Arb complex ball arithmetic. For each block Schur step it counts negative eigenvalues from the signs of the real coefficients of the characteristic polynomial evaluated at minus the variable. Descartes' rule is exact since every root is real and zero is excluded separately. An ambiguous sign triggers higher precision. Each succeeding Schur block is enclosed using a validated linear solve. Its inertia adds by Hermitian congruence, including indefinite intermediate blocks. No floating eigenvectors or assumed residual estimates enter this certificate. The [fast exploratory scan](laurent_level_inertia_scan.py) only proposes the [decimal checkpoints](laurent_level_widths.txt).

**What worked.** The exact squared-potential matrix retains the small tail coupling of the relevant low modes. A uniform estimate using the full supremum of \(V\) for every projected mode was much too large. A first attempt with only 64 angular degrees in each direction gave overlapping eigenvalue-count brackets at two checkpoints. Increasing the angular cutoff there resolves the overlap.

## 3. Intermediate indices and what they exclude

Let \(\ell_i\), \(0\le i\le134\), be the increasing checkpoints, beginning at .035 and ending at .39, and let \(\delta=0.0000015\). At each checkpoint it is enough to check that \(A(\ell_i-\delta)\) has negative index \(i\) and \(\underline A(\ell_i+\delta)\) has negative index \(i\), both nonsingular. The finite Schur inequalities imply the index at the left end is at least \(i\), while the index at the right end is at most \(i\) and its \((i+1)\)-th eigenvalue is strictly positive. Strict domain monotonicity therefore implies index \(i\) and absence of zero throughout the closed checkpoint window. The \(i\)-th eigenvalue is already strictly negative at the left endpoint, including at the right endpoint. For \(i=0\) this last statement is vacuous.

All 135 windows passed using 256, 512, or 1024 bits; all four batches completed with zero exit status and their combined output was checked against all 135 decimal checkpoints. The continuum operator has exactly 134 zero crossings from thickness zero to \(.39+\delta\), each of multiplicity one. Indeed the negative index starts at zero, achieves every consecutive integer through 134 and ends there. Strict monotonicity makes a double crossing skip an integer. The distance between any two crossing widths exceeds \(2\delta=0.000003\), because between consecutive crossings there is a closed checkpoint interval of this length with no zeros. The interval below the first checkpoint contains no zeros by monotonicity from arbitrarily thin cylinders.

As a consequence a strict inner coordinate level cannot scatter identically at \(k=16\) for any incident direction. Strict inequalities and the finite number of checkpoints also give an open interval of frequencies about 16 on which the same conclusion holds. The width of that frequency interval is not estimated here. Small \(C^1\) changes of the exterior map on the working annulus preserve the conclusion whenever an accessible critical point still bounds all admissible inner coordinate radii away from .39 in log width, by ordinary continuity of the fixed-cylinder potentials and eigenvalues. This covers small Laurent coefficient changes for the stated cubic family.

## 4. Arbitrary nested rivals with an inverse cut

For a general smooth \(K\Subset D\) with the same column, let \(E_K=\widehat{\mathbb C}\setminus K\), let \(\mathcal U\) be the component of \(f^{-1}(E_K)\) containing infinity, and set \(K'=\widehat{\mathbb C}\setminus\mathcal U\). The [pole-separation result](beam-finite-grid-and-hidden-geometries.md) implies \(f:\mathcal U\to E_K\) is conformal of degree one and \(K'\) contains the other pole and all critical parameter points. Write \(a=\min_{\partial\mathcal U}|t|\), \(b=\max_{\partial\mathcal U}|t|\). The strict wall separation and the open other pole component ensure \(0<a\le b<1\). All points with \(|t|<a\) belong to \(K'\) and all points with \(|t|>b\) belong to \(\mathcal U\). In particular \(b\) is also the maximum radius on \(K'\), so \(b\ge.6787663\).

The true shell \(D^\circ\setminus K\) has conformal preimage \(\mathcal U\cap\{|t|<1\}\). In cylinder coordinates it lies between \(C_{-\log b}\) and \(C_{-\log a}\). The pullback of each physical zero-wall eigenfunction has zero Sobolev trace on this possibly irregular parameter domain. For details, approximate it in the physical Dirichlet space by smooth compactly supported tests. Their pullbacks have the same two-dimensional Dirichlet energy, and Poincaré after extension by zero in the bounded containing parameter disk gives convergence in \(H^1\). Local identification gives the stated pullback and differential equation. Passing between disk and cylinder is smooth here since \(a>0\). The two physically independent real quadratures therefore yield zero multiplicity at least two in the sandwiched shell.

Min–max then forces its radial range \([-\log b,-\log a]\) to contain at least two distinct circle-level crossing widths whenever the entire range lies in the tested band. Apply inclusion monotonicity to the two ordered eigenvalues that vanish in the actual shell; each must cross zero on the enclosing interval. The certified simple crossings are distinct. If the far end exceeds \(.39+\delta\), the near end is at most \(-\log(.6787663)<.388\), giving an even larger width directly. Thus every residual strictly nested rival must satisfy
\[
        \log(b/a)>0.000003 .
\]
The individual checkpoint windows give stronger exclusions according to location. In particular, a rival squeezed between two tested levels whose entire interval contains at most one possible crossing cannot share the column. This allows arbitrary wall shape and arbitrary component count under the stated enclosure.

**Where it stops.** A cut enclosing a very noncircular parameter region can cross many spectral levels. Domain comparison does not compare phase and conormal data there, and a double level for an arbitrary domain is not ruled out by this computation.
