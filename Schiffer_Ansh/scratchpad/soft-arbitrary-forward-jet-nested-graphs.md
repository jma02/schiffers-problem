# Strictly nested analytic normal graphs with any prescribed small finite forward scattering jet

In three dimensions fix a traveling wave \(e^{ikd\cdot x}\) and any integer \(M\ge0\). There is a connected regular real-analytic sound-soft solid \(D\) such that, for every sufficiently small complex angular jet \(b\) through order \(M\), a strictly enclosing analytic normal graph \(D'\) satisfies
\[
   j^M_{\omega=d}\big(F_{D'}(\omega,d)-F_D(\omega,d)\big)=b.
\]
The graphs can approach \(D\) in every fixed \(C^r\) norm as \(b\to0\). Also \(b=0\) admits arbitrarily close strictly positive graphs. Both boundaries and exteriors are connected. The discrepancy shell may be so thin that its first Dirichlet eigenvalue exceeds \(k^2\), guaranteeing that the full original-wave columns differ even when the entire specified forward jet agrees. In particular extinction and the integrated scattering cross section agree in the zero-jet example. The reference is designed for the requested jet order; it is not a prescribed arbitrary obstacle.

## 1. A full real span of even and odd forward angular derivatives

Scale to \(k=1\) and write \(\omega(y)=\sqrt{1-|y|^2}\,d+y\), \(y\in d^\perp\). Let \(N=(M+1)(M+2)/2\). Use \(N\) distinct transverse vectors \(v_i\in d^\perp\) making the monomial matrix \((v_i^\gamma)_{|\gamma|\le M,\,i}\) invertible. Such a grid exists because one can successively select evaluation points outside the zero set of a nonzero polynomial in the remaining nullspace. Put one soft sphere of radius six at each \(L v_i\). For the unit-frequency isolated sphere centered at zero let \(P(r)=U(rd;d)U(rd;-d)\). The independently rerun integer interval calculation gives
\[
 \begin{split}
 P(11)&\in(-.300,-.290)+i(.250,.260),\\
 P(7.9)&\in(-.190,-.180)+i(-.090,-.075).
 \end{split}
\]
Zero lies strictly inside the triangle with vertices \(1,P(11),P(7.9)\). Since \(P(r)\to1\) as \(r\to\infty\), fix a finite third \(r_3\) for which these two values and \(P(r_3)\) still positively span \(\mathbb C\) over the reals. Write \(r_1=11,\ r_2=7.9\), and choose the three auxiliary sample points \(z_{ij}=Lv_i+r_jd\) for each sphere. [Validated radius-six sphere products](soft-ball-forward-margin.js) · [Construction of the forward triangle](soft-finite-observations-nested-countertest.md)

For the full finite array \(E_L\) the candidate point-perturbation column at \(z_{ij}\) has entries
\[
    L^{-|\gamma|}\partial_y^\gamma
      [U_{E_L}(z_{ij};d)U_{E_L}(z_{ij};-\omega(y))]_{y=0}.
\]
As \(L\to\infty\) it converges to \(((-i)^{|\gamma|}v_i^\gamma P(r_j))_\gamma\). Indeed at the \(i\)-th sphere, for incoming direction \(-\omega(y)\), its reference field is multiplied by \(e^{-iL v_i\cdot y}\). Each derivative on a local incident factor in the coupled layer system costs at most \(O(L)\), while every off-diagonal interaction is \(O(1/L)\), uniformly in bounded local coordinates at the fixed three samples. An induction or differentiation of the incident loads behind the fixed inverse thus gives \(o(1)\) interaction error after row scaling. The derivative of the local untranslated isolated field contributes only lower powers of \(L\). For the incoming \(d\) the translational phase is one. [Separated fixed-wave jets and mixed reciprocity](nested-one-wave-finite-jet-and-phase.md)

For each \(i\) the three limit columns positively span the whole complex line through the \(i\)-th scaled Vandermonde column. These \(N\) lines form a complex basis, so their joint positive cone is all \(\mathbb C^N\) as a real vector space. Strict positive spanning is open for finitely many columns in a fixed finite-dimensional space, hence holds for some fixed finite \(L\). Removing the invertible real row rescaling preserves the property. The translated copies and local complex forward triangle eliminate the fixed-sign leading polynomial that obstructs a bare far-satellite argument at even forward orders.

## 2. Convert the point derivatives into ordinary shape derivatives on one smooth wall

Around every \(z_{ij}\) insert a permanent sphere of radius \(\rho\) in the reference. Reserve a smooth nonnegative normal velocity on a fixed exposed patch of each such small sphere, represented by the same bump of positive integral in its unit angular coordinates. Choose patch centers away from the future thin tube attachment caps. At every such bead and for all points on its surface, the true physical conormal for direction \(e\) satisfies
\[
   \partial_\nu U(z_{ij}+\rho\xi;e)
       =\rho^{-1}U_{E_L}(z_{ij};e)+O(1).
\]
This expansion holds with any of the finitely many incident derivatives needed here, with \(L\) now fixed. One proof uses small-sphere layers in the outgoing Dirichlet Green kernel of \(E_L\). After scaling every bead to the unit sphere and dividing its pulled-back charge by \(\rho\), the self-operator is the invertible Laplace single layer plus \(O(\rho)\); all smooth native corrections and cross-bead interactions are \(O(\rho)\). Smooth right sides and local boundary regularity give the same expansion for rescaled fields on the fixed fluid annulus up to the bead. The leading total field is \(U_{E_L}(z_{ij};e)(1-1/|\xi|)\), with differentiated remainder \(O(\rho)\). The incident direction enters only in the smooth loads. [Physical small-sphere expansion](soft-finite-gaussian-exact-blindness.md)

The ordinary shape derivative of each far output is \(-\frac1{4\pi}\int h\,\partial_\nu U_d\,\partial_\nu U_{-\omega}\,dS\). For the selected patch velocity, the two \(\rho^{-1}\) conormals cancel its area scaling. Up to one negative real factor shared by all patches, its forward jet tends to the point-perturbation column just proved positively spanning. Fix \(\rho>0\) small enough to retain that strict property. No radius tending to zero appears in the final analytic normal graphs.

Join every permanent sphere, both large and small, by narrow tubes around an embedded tree avoiding the test patches and unrelated spheres. A regular neighborhood of this tree of balls has connected boundary and connected exterior. As the tube radii shrink, the zero-extended Dirichlet spaces converge to the disconnected reference spaces by the zero capacity of finite smooth arcs in dimension three; the original scattering solutions and their finite incident derivatives converge on free compact sets by the energy argument. On each unchanged smooth testing patch the convergence also holds for conormals, by homogeneous boundary elliptic regularity in a fixed local collar. Thus the derivative matrix stays positively spanning on an ordinary connected smooth reference. Approximate that reference in \(C^r\) for sufficiently large finite \(r\) by a regular real-analytic wall, maintaining positivity of its derivative span by standard pulled-back elliptic continuity. One can use polynomial approximation of a smooth defining function. Transport the patch velocities, approximate them uniformly on this analytic wall by real-analytic functions, and add arbitrarily small positive constants to make every velocity strictly positive. The Hadamard tests are continuous in those velocities in the uniform norm, preserving the finite positive span.

## 3. Exact positive normal graphs and full-column control

Let \(h_j>0\) be these analytic velocities on the now fixed analytic wall. For a finite vector of real coefficients \(s\) use the normal graph \(\sum_js_jh_j\), and write \(G(s)=j^M(F_{D_s}-F_D)\) in the chosen forward chart. This is a smooth map of the finite parameters, real analytic locally by direct scattering pullback. Its derivative \(A\) at zero has full real row rank and a kernel vector \(w\) with every entry positive. To obtain \(w\), represent a small negative multiple of each individual column as a nonnegative combination of the whole set and add these null relations. Let \(T\) be a real right inverse of \(A\). The map \((t,\xi)\mapsto G(tw+T\xi)\) has identity derivative in \(\xi\) at \((0,0)\). Solve \(G(tw+T\xi)=b\) locally, with
\[
       \xi=b+O\big((|t|+|b|)^2\big).
\]
The absence of a linear \(t\) term follows from \(Aw=0\). Pick \(t=C|b|\) with \(C\) large enough that \(tw\) dominates \(Tb\) componentwise, and then shrink \(|b|\). This gives strictly positive graph coefficients with \(G(s)=b\) exactly. For \(b=0\), any sufficiently small positive \(t\) works. The normal graph is analytic and strictly outside \(D\), with a tubular thickness \(O(|s|)\). In normal collar coordinates, one-dimensional Dirichlet Poincaré on each fiber and the bounded Jacobian give \(\lambda_1(D_s\setminus\bar D)\gtrsim |s|^{-2}\). Hence for all sufficiently small nonzero such graphs a genuine full-column equality is impossible by the shell Dirichlet obstruction. Scaling both solids treats the original \(k>0\).

## 4. Any fixed finite initial segment of genuine grazing-beam asymptotics can agree

Given \(q\ge1\), apply the prescription at \(M=2q\). In the forward transverse Cartesian chart prescribe the Taylor polynomial \(\eta H_q(y)\), where \(H_q\ne0\) is homogeneous and harmonic on \(\mathbb R^2\), and \(0<|\eta|\) is small. All other Taylor terms through degree \(2q\) are zero. In the Gaussian latitude expansion of the column difference, the first nonzero impact coefficient is exactly at index \(q\). Indeed the angular integrals of \(H_q(u)(u\cdot p)^j\) vanish for \(j<q\) by spherical harmonic orthogonality; at \(j=q\) the polynomial in the transverse impact \(p\) is a nonzero multiple of \(H_q(p)\). The higher unknown angular jets enter only at larger inverse-width orders. Thus all normalized tangent-waist readings agree through inverse-width order \(q-1\), simultaneously on every bounded footprint and for any fixed waist heights, although the prescribed physical columns differ. The order-\(q\) coefficient is nonzero at some boundary point of any bounded Lipschitz footprint by the harmonic polynomial maximum principle. If the footprint is the projection of a smooth strictly convex solid, that line grazes the solid. This construction supplies no universal finite upper bound on the order at which a single-wave Gaussian forward signature first separates nested regular solids. [Formula for grazing coefficients](soft-complete-grazing-gaussian-receivers.md)

**What worked.** Local physical forward-response phases plus a transverse polynomial interpolation grid provide both signs in every complex forward derivative, including even orders. Permanent sensing beads transfer that span to strictly positive analytic normal velocities, so an implicit-function argument imposes exact finite data on an arbitrarily thin shell.

**Where it stops.** The number of remote spheres, their placements and the designed reference can depend on the forward jet order. These pairs have provably different complete measured columns. The argument cannot prescribe infinitely many angular derivatives on one fixed pair.

## 5. A positively curved example through forward angular order fifteen

A separate calculation keeps the reference a **single ball** and the rival strictly convex. Write \(x=ka\) for its dimensionless radius, \(z=\hat x_{\rm wall}\cdot d\) for the wall latitude, and \(t=\omega\cdot d\) for the observation latitude. Take the physical normal velocities to be axisymmetric about \(d\). The scattered column of every deformed solid is then a real-analytic function of \(t\) alone near the forward pole: its analytic angular germ is \(SO(2)\)-invariant in transverse coordinates and so is analytic in \(|y|^2=1-t^2\). Consequently matching its complex \(t\)-derivatives through degree \(p\) matches its complete transverse angular jet through degree \(2p+1\).

Use the coefficients
\[
 B_l=\sum_{m=0}^l i^m\frac{(l+m)!}{m!(l-m)!(2x)^m},\qquad
 a_l=\frac{(2l+1)(-1)^l}{B_l},\qquad
 Q(z)=\sum_{l\ge0}a_lP_l(z).
\]
These give the physical conormal up to a common nonzero complex constant, since \(h_l^{(1)}(x)=(-i)^{l+1}e^{ix} B_l/x\). By the addition theorem, averaging the adjoint conormal around a wall latitude circle replaces its degree-\(l\) term by \(a_l(-1)^lP_l(z)P_l(t)\). Thus the zonal Hadamard vectors, up to invertible constant row/block factors, are the real and imaginary parts of
\[
  Q(z)\sum_l a_l(-1)^lP_l(z) P_l^{(j)}(1)/x^{2j},
       \qquad j=0,\ldots,p .
\]
For 201 equally spaced rational wall latitudes \(z\in[-1,1]\) the certificate starts from exact rational Hankel polynomials and exact rational Legendre values. Bounding \(|a_l|\le (2l+1)x^l/(2l-1)!!\) and \(|P_l(z)|\le1\) gives a rigorous \(10^{-20}\) bound on both conormal sums with all indicated derivative factors after the stated cutoff. Each real and imaginary coefficient and Legendre value is converted to an outward binary interval for the remaining dot products. A numerical entropy calculation merely proposes positive column scalings. After discarding prospective weights below \(10^{-12}\), the code encloses the scaled matrix \(A\), verifies \(\|I-AB\|_\infty<1\) for a proposed right inverse \(B\), and corrects its proposed all-ones null vector by \(B(AB)^{-1}A\mathbf1\). Strict positivity of the corrected vector is verified by interval norms. The table rounds the enclosed upper defects upward and the positive lower margins downward. [Reproducible spherical certificate](soft_sphere_forward_jet_cone_check.py)

| \(ka\) | Zonal derivative order \(p\) | Full forward angular order matched | Retained latitudes | Upper inverse defect | Lower positive rescaled margin |
|---:|---:|---:|---:|---:|---:|
| 6 | 1 | 3 | 201 | \(6.1\,10^{-13}\) | \(0.9999\) |
| 8 | 2 | 5 | 201 | \(2.6\,10^{-11}\) | \(0.9999\) |
| 12 | 3 | 7 | 201 | \(3.0\,10^{-10}\) | \(0.9999\) |
| 16 | 4 | 9 | 173 | \(3.0\,10^{-8}\) | \(0.9999\) |
| 24 | 5 | 11 | 161 | \(1.8\,10^{-6}\) | \(0.9999\) |
| 32 | 6 | 13 | 169 | \(7.7\,10^{-5}\) | \(0.9997\) |
| 40 | 7 | 15 | 137 | \(0.0174\) | \(0.9154\) |

Smooth nonnegative zonal bumps of integral one concentrating on each latitude circle (a shrinking cap at a pole) approximate its certified vector. Approximate those bumps uniformly by polynomials in \(z\), with tiny constant adjustments for positivity. The derivative span and positive null relation persist. The same IFT argument now produces strictly enclosing analytic **axisymmetric** normal graphs of the sphere with exactly equal forward jets to the tabulated orders. Their principal curvatures stay positive by \(C^2\) proximity. Their shell has no eigenvalue at the tested energy once the graph is sufficiently close, confirming full-column inequality. This convex construction has been certified only at the radii and orders shown; the arbitrary-order proof above uses a designed nonconvex reference.

**Numerical workflow outcome.** Unscaled absolute weight correction failed at \(p\ge4\) because the proposed null vector contained tiny entries. Verifying the same linear cone after positive column scaling made the large-order cases certify, while discarded columns were never used in the proof.
