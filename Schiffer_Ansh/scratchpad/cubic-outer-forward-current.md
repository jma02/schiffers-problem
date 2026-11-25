# A positive augmented forward current for the fixed cubic

For the unmodified sound-soft oval with Laurent chart `t + ...` as defined by the frozen `wall` routine in the [exterior network checker](certify-cubic-exterior-network.py), take (k=16), any incident direction (d), and its one physical total field (U). Write (r=|x|), (p=x\cdot d^\perp), (J_d=\Im(\overline U\partial_d U)). On the closed set

\[
2.7\le r\le6.5,\qquad |p|\le 2.1,\qquad x\cdot d\ge0,
\]

the following bound holds simultaneously in the parameters of this statement:

\[
\frac{J_d}{16}+0.1\left(\frac{|\nabla U|^2}{256}-|U|^2\right)
\;>\;0.005\left(|U|^2+\frac{|\nabla U|^2}{256}\right)+2.20\,10^{-7}.
\]

The angular Fourier coefficients used by the verifier are an offline representation of the family of forward solutions of this specified obstacle. Each scalar inequality uses the field for its own (d). The sign is useful on a bounded fluid component whose wall is soft because the integrals of (J_d) and of the gradient-minus-field energy both vanish there. A component that reaches other radii requires information on the rest of its support.

## Experiment 1. Locating the difficult points

At 512 equally spaced angles in each angular variable and 133 radii from 2.7 to 6, the smallest sampled augmented current divided by the mass was .09296. The smallest absolute sampled augmented current divided by (16) was (6.94\cdot10^{-7}) near (r=2.7), where the mass was (6.77\cdot10^{-6}). The angle of the receiver relative to incidence was approximately (-.07363), with incidence angle approximately .29452. This showed why a global absolute error on the quadratic form could obscure the sign.

**What worked.** Applying the current to the total field and retaining both normalized gradient components left margin at small-field points. **What failed.** A degree-eleven trial with 512 incidence angles gave a uniform scalar angular remainder (4.43\cdot10^{-4}). It did not settle positivity on the first radial layer. [Pilot](cubic_outer_current.py)

## Experiment 2. Full continuum and physical transfer

Let (Z=(U,\partial_d U/16,\partial_{d^\perp}U/16)), (q(Z)=\Im(\overline Z_0 Z_1)+.1(|Z_1|^2+|Z_2|^2-|Z_0|^2)). The computed tensor is the real scalar (f=q(Z_B)-.01|Z_B|^2), where (Z_B) is the exact Helmholtz field from the retained dyadic bank. Coordinates are radial distance (r), relative azimuth \(\phi\), and incidence azimuth \(\alpha\). Set \(I=\exp(16ir\cos\phi)\). Its two normalized derivative combinations \((\partial_d\pm i\partial_{d^\perp})I/16\) both equal (iI). A scattered mode has factor

\[
B_{m\ell}\operatorname{sgn}_m H_m^{(1)}(16r) e^{im\phi+i(m-\ell)\alpha}/H_{|m|}^{(1)}(43.2),\quad
\operatorname{sgn}_{-j}=(-1)^j,\ \operatorname{sgn}_j=1\;(j\ge0).
\]

Writing the radial part using the signed Hankel order, the two derivative combinations replace (e^{im\phi}H_m) by (-e^{i(m+1)\phi}H_{m+1}) and (e^{i(m-1)\phi}H_{m-1}), respectively. The difference between the incident and scattered sums gives the total. This computes spatial derivatives of the field itself.

**Transfer from the bank.** The previous [modal extraction](cubic-exterior-modal-sectors.md) bounds the summed retained-coefficient errors and omitted physical orders up to 320 by (5.0\cdot 10^{-7}+3.68\cdot10^{-7}). The combined analytic strip estimate for larger orders is (4\cdot10^5 e^{-|m|/8}) per signed order. For (n\ge1) the ratio to the anchor for the downward order is at most one, by the monotonicity of (J_n^2+Y_n^2) in both radius and order. The upward order costs at most (1+2n/43.2) by the recurrence. At (n=0) both orders cost less than 2 by the checked anchor values. Thus each error mode through 320 contributes at most

\[
\left[1+\tfrac12\{1+(1+640/43.2)^2\}\right]^{1/2}
\]

times its coefficient to the three-vector. The weighted geometric tail beyond 320 costs less than (6\cdot10^{-10}), including both signs. The physical-minus-MFS field is bounded by (4.57\cdot10^{-9}) here. For the true-minus-MFS gradient use the native (3.197\cdot10^{-6}) bound on (B_4\setminus D). Above radius 4, integrate the first angular harmonics on a circle of radius (1/16) about the target. Each fixed Cartesian component of the normalized gradient is bounded by (2(4.57\cdot10^{-9})/J_1(1)). All of these disks stay in the field-error region. Adding errors in Euclidean norm gives \(|Z-Z_B|<1.2\cdot10^{-5}\). [Native residual](cubic-incidence-native-residual.md)

The Hermitian matrix of (q) has norm \(\sqrt{.26}\). Put (A\) equal to that matrix minus (.005I). Then \(\|A\|<.516\). For \(\delta=1.2\cdot10^{-5}\), completing a real square bounds the loss on passing from (f) to (q(Z)-.005|Z|^2) by \((\|A\|+\|A\|^2/.005)\delta^2<10^{-8}\). This step preserves useful accuracy where the total wave is very small.

**Continuum interpolation.** Each tensor cell uses central interpolation at the 16 neighboring nodes (-7,\ldots,8) in each coordinate, with 1024 nodes per full turn in each angle. Padding the radial and relative angular domains supplies the full central stencil at endpoints. The exact truncated bank is defined on that padding. The true physical estimate is used only on the target annulus. Real one-variable interpolation costs

\[
h^{16}\,\sup|\partial^{16} f|\,\prod_{j=0}^7 (j+1/2)^2/16!.
\]

The computed Bernstein control matrix of the one-axis Lagrange interpolant has maximum absolute row sum below 1.773. Telescoping the tensor error in the best coordinate order gives weights (1,1.773,1.773^2\) on the descending pure errors. For the bank absolute derivative sums, a derivative in (\alpha) multiplies by (i(m-\ell)), and in \(\phi\) by (i(m+s)) for the applicable sideband shift (s=0,\pm1). Applying (j) radial derivatives replaces each absolute Hankel numerator by the majorant

\[
8^j\sum_{b=0}^j {j\choose b}\,\big|H_{|m+s+j-2b|}^{(1)}(16r_{\rm pad,min})\big|.
\]

The incident radial derivatives cost (16^j). To bound angular derivatives of \(e^{i16r\cos\phi}\), differentiate its first-order scalar equation. Bound the odd derivatives of its phase by \(16r_{\rm pad,max}\max|\sin\phi|\), the even ones by \(16r_{\rm pad,max}\). For conformance with the padded intervals the maximum includes the outermost sample. If (M_j) bounds any of the three field components in one coordinate, the Leibniz bound on the scalar (f) is (1.34\sum_{j=0}^{16}{16\choose j}M_jM_{16-j}). The exact sum of the absolute quadratic coefficients is 1.29.

**Positivity of the interpolant.** The one-dimensional change of basis (T) is formed in rational arithmetic from normalized Newton polynomials \(p_j(x)=\prod_{h<j}(x-x_h)/j!\), in the order (0,1,-1,2,-2,3,\ldots\). Their coefficients are forward differences on the corresponding contiguous sets. For an interval-valued stencil let (c_i\) be the midpoint and \(w_i\) its radius. In each Bernstein control, subtract the linear chord at its Greville point (j/15). The chord falls between the two endpoint bounds. The midpoint correction is bounded by the sum of the absolute higher forward differences times the largest absolute Bernstein coefficient of their (p_j). Add \(\sum_i \max_j|T_{ji}-L_{ji}|w_i\), where (L) is the endpoint chord matrix. This includes the uncertain part of the correction. Applying the enclosure along all three axes bounds every tensor Bernstein coefficient. Where this bound falls close to zero, compute the entire tensor of (16^3) Bernstein coefficients directly. Standard midpoint de Casteljau subdivision is available for a remaining uncertain box, preserving the coefficient hull. A radial/relative-angular cell is skipped only if its whole interior falls outside the transverse cutoff (2.1\). The screening comparison has an extra (10^{-10}) buffer.

**Arithmetic budget.** Each Hankel ratio is within (10^{-14}) of its binary midpoint at 448-bit Arb precision. Twiddles and relative angular exponentials have individual disk radii at most (1.3\cdot10^{-16}). The padded absolute sideband sums are checked below 50, the unweighted bank sum below 60, and the computed field components below 4. The ten-stage butterfly and 201-term complex dot products therefore cost less than (2\cdot10^{-11}) in any one field component. For example even a (\gamma_{6\cdot201+10}\) complex accumulation on the magnitude bound 50 costs below (7\cdot10^{-12}), for round-to-nearest unit (2^{-53}\). The plane exponential routine reduces an argument of modulus below 110 and uses its degree-18 Taylor polynomial on \([-\pi/4,\pi/4]\). Including its rounded argument and range reduction costs below (10^{-13}). The scalar sample error is below (3\cdot10^{-10}). The three tensor transforms amplify this by less than (1.773^3\). In the fast interval arithmetic the running values are below 32. The sum of the higher Newton coefficient bounds times (2^j) is below 5 and the sum of the (\max_j |T_{ji}-L_{ji}|\) is below one. Thus the errors building the forward differences and summing corrections are below (10^{-11}) per axis, using (\gamma_{32}\) and these sums. In propagating any numerical interval-endpoint defect a one-axis lower/upper bounding operation suffices with an additive inflation bounded by (1.773\) times that defect, since it encloses the exact (T) image of its computed input interval. The direct tensor dots, each of length 16, cost less than (10^{-11}) altogether. A total (10^{-8}) arithmetic budget covers these contributions. The positive absolute sums for the analytic derivative costs have a separate (1+10^{-10}) safety multiplier.

| Radius | Radial cells | Angular-radial boxes | Exact-control fallbacks | Analytic interpolation cost | Physical net lower bound |
|---|---:|---:|---:|---:|---:|
| 2.7–3.1 | 40 | 10,909,696 | 249 | (5.918\cdot10^{-9}) | (2.21597\cdot10^{-7}) |
| 3.1–4.1 | 67 | 14,161,920 | 72,261 | (6.003\cdot10^{-8}) | (2.20092\cdot10^{-7}) |
| 4.1–5.1 | 67 | 10,741,760 | 147,915 | (4.556\cdot10^{-8}) | (2.20019\cdot10^{-7}) |
| 5.1–6.5 | 84 | 10,547,200 | 188,524 | (1.716\cdot10^{-7}) | (2.20462\cdot10^{-7}) |

The net column includes the physical transfer and arithmetic budgets. Rounded entries are lower bounds for the net result and upper bounds for the displayed analytic costs. Reproduce with `python cubic_outer_current_certificate.py --all` in this worktree, using NumPy and python-flint. [Checker](cubic_outer_current_certificate.py)

**What worked.** The relative squared-mass reserve absorbs the exact physical modeling error. Bernstein control of the scalar current then handles vortices and weak-amplitude regions with the same test. **What failed.** Using (16r_{\max}) for the first angular phase derivative in the last band gave an interpolation cost (4.66\cdot10^{-4}), above the actual current at some samples. Restricting this derivative to its true padded forward aperture lowers the cost by more than three orders of magnitude.
