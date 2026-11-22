# Five angular escape loops between the true cubic wall and radius 2.7

Write \(z(t)=2e^{it}+.32e^{.22i-it}+.16e^{.85i-2it}+.045e^{-.41i-3it}\) and \(n(t)=z(t)/|z(t)|\). The five physical loops are
\[
         X_\eta(t)=(1-\eta)z(t)+2.7\eta n(t),
            \qquad \eta=1/6,2/6,3/6,4/6,5/6.
\]
The [interval verifier](cubic-guard-loop-angular-access.py) tests each loop for every incident azimuth at \(k=16\). It scans the two coordinates \((t,\alpha)\) and retains every mesh cell that could contain a complex zero. At each fixed incidence interval it selects a single circular arc containing every retained angular cell. A positive lower bound for one constant real projection of the native tangential derivative throughout this whole arc implies at most one zero on the physical loop for each incidence. The projection and the chosen cut of the periodic variable may change only between incidence intervals. This test allows genuine zeros; all other points of a tested loop lie in the same nonzero component.

## Geometric and analytic control on the native loops

The radial gauge, defined by \(m(\lambda z(t))=\lambda\) for \(\lambda\ge0\), is \(1/1.5\)-Lipschitz. Its gradient is constant along rays and equals \(\nu/(z\cdot\nu)\) at the wall, where the verified positive support exceeds 1.5. Thus \(m(X_\eta)=1+\eta(2.7/|z|-1)\). Each dyadic source is within \(10^{-12}\) of the .9-scaled wall; with \(|z|\le2.525\), its distance to the real loop is at least
\[
 C_\eta=1.5[.1+\eta(2.7/2.525-1)]-2\,10^{-12}.
\]
The physical wall itself is at distance at least \(1.5\eta(2.7/2.525-1)>.01\) on all five loops. Also \(|X_\eta'|<5\), by \(|z'|\le2.775\), \(|z|\ge1.5\), and the derivative bound for its unit direction. [Verified starred wall geometry and source locations](cubic-oval-exterior-network.md)

For real incidence, continue the *trial* field to \(|\operatorname{Im}t|\le a=.02\). Each independent characteristic \(z\) or \(z^\#\) moves from its real-axis value by at most
\[
 B=2.32(e^a-1)+.16(e^{2a}-1)+.045(e^{3a}-1).
\]
The normalized directions \(n,n^\#\) move by at most \(2B/(1.5-B)\). Indeed the continued radius \((zz^\#)^{1/2}\) moves by at most \(B\): the normalized factors are both in the disk \(D(1,B/|z|)\), whose principal logarithm has convex image. For \(g(w)=\log(1+\delta w)\) on the unit disk this follows from \(\operatorname{Re}(1+w g''/g')=\operatorname{Re}(1/(1+\delta w))>0\) for \(0<\delta<1\). Exponentiating the mean of the two logarithms proves the geometric-mean claim on the positive real branch. A subtraction in the normalized quotient now yields the stated direction bound. The continued characteristics of \(X_\eta\) therefore move by at most \(b=(1-\eta)B+2.7\eta\,2B/(1.5-B)\). The same geometric-mean argument for the two source-target characteristics shows that the continued kernel distance moves by at most \(b\); the code verifies \(C_\eta-b>.025\). With the full fixed modal strength sum \(m_c<11417\), the complex strip supremum of the trial total is bounded by
\[
 M=e^{16b}\left[1+\frac{m_c}{4}\sqrt{\frac{2}{\pi16(C_\eta-b)}}\right].
\]
The direct plane sees displacement at most \(b\) because any real directional coordinate is an average of its two normalized characteristic coordinates. The Hankel bound follows from the rotated integral on the continued right half-plane. The \(t\)-derivative of the field is bounded by \(M/.002\) on the narrower strip of half-width .018 by Cauchy.

## Pure interpolation remainders

Use 8,192 equally spaced real values of \(t\) and 1,024 periodic values of \(\alpha\). With the centered twelve-node stencil and the node product \(D=\prod_{i=0}^5(i+1/2)^2\) from the [exterior-circle proof](cubic-angular-escape.md), the field remainder in \(t\) is at most \(MD(h_t/.02)^{12}\), and the derivative remainder is at most \((M/.002)D(h_t/.018)^{12}\). All stencils are evaluated with periodic padding, including where the finite processing blocks meet.

For the incidence variable let \(M_{12}=\sum_{s,\ell}|c_{s\ell}||\ell|^{12}\). On the real loops \(|G|,|G'|<1/4\) for \(G=(i/4)H_0^{(1)}\) differentiated in its scalar argument; the shortest argument exceeds 2, and Nicholson monotonicity with \(|H_0^{(1)}(2)|, |H_1^{(1)}(2)|<1\) suffices. Write \(T_j(x)\) for the complete Bell polynomial with the same argument \(x\) in each position. The direct plane's twelfth incidence derivative is bounded by \(T_{12}(43.2)\) since \(16|X_\eta|\le43.2\). For the tangential derivative it is bounded by \(80 T_{12}(44.2)\): the additional factor \(16i X_\eta'\cdot d\) and all its angular derivatives have modulus at most 80, and the product rule is bounded by the Bell addition formula. Thus the two pure \(\alpha\)-derivative bounds are \(T_{12}(43.2)+M_{12}/4\) and \(80[T_{12}(44.2)+M_{12}/4]\). Multiply each by \(Dh_\alpha^{12}/12!\). The sum of the pure \(t\) error and twice the pure \(\alpha\) error bounds the tensor interpolation discrepancy for each field.

The local Everett differences and endpoint chords are exactly as in the exterior-circle proof with two dimensions. For every cell the code bounds its difference from the bilinear chord by the \(\alpha\) surplus on its two \(t\) nodes plus twice the \(t\) surplus maximized over its twelve angular nodes. The four corners of this chord are tested with their own value projection. For derivatives their real and imaginary ranges give rectangles containing all values. For any retained incidence bin, sum the derivative rectangle midpoints over the shortest cyclic span containing *every* possible zero cell. Test the real part in that common direction on all the rectangles, including gaps between the individual possible sites. A strict positive projection proves the root count.

## Physical and arithmetic errors

At every tested real loop point the verified all-incidence native minus trial discrepancy is below \(4.57\,10^{-9}\) by the wall RMS and .01 wall clearance. For the tangential derivative, use the full \(B_4\)-exterior native gradient error \(<3.197\,10^{-6}\) times \(|X_\eta'|<5\). This treats the incident plane explicitly and the source coefficients as the given dyadics; no other experimental incident field enters a response. [Uniform native bank certificate](cubic-incidence-native-residual.md)

Every exact loop position and tangent is converted from its Arb enclosure with Euclidean error less than \(2\,10^{-15}\) and \(3\,10^{-15}\), respectively. For \(s=16|X-y|\) its binary64 argument error is below \(8\,10^{-14}\), as in the earlier ring calculation. The scalar derivative \(16\operatorname{Re}(\overline{X-y}X')/|X-y|\) has error below \(4\,10^{-12}\): the minimum source clearance exceeds .15, target perturbation is below \(2\,10^{-15}\), and the remaining real arithmetic is bounded by the usual elementary product and division estimates. Evaluate the degree-ten Taylor kernel and its derivative simultaneously by Horner. For the values the existing bound is \(5\,10^{-14}\) per kernel including argument error. For its scalar derivative the underlying radius-one Cauchy majorant .55 and the omitted derivative tail cost less than \(.55\sum_{j\ge11}j(1/32)^{j-1}<6\,10^{-15}\); rounded coefficients cost less than \(5.5\,10^{-17}\), and the doubled Horner recursion costs below \(2\,10^{-15}\). The real argument error is multiplied by \(|G''|=|-G-G'/s|<.375\). Hence the scalar derivative error is less than \(4.2\,10^{-14}\).

After multiplication by the source-argument derivative, the error per kernel is below \(80(4.2\,10^{-14})+.25(4\,10^{-12})+10^{-14}\). Multiplication by \(m_c<11417\) costs below \(5.1\,10^{-8}\) for the derivative and \(5.71\,10^{-10}\) for the value. A complex dot of 448 terms is bounded conservatively by \(8(448)u/[1-8(448)u]\) times the absolute term mass at binary64 unit roundoff \(u\). Aggregate masses before multiplication are at most \(.25m_c\) and \(20m_c\). The 10-stage inverse angular butterfly has the earlier per-stage absolute-mass factor \(1+12u\); the matrix contains each input angular order at a distinct residue. Errors from the incident direction unit nodes, the direct cosine phase and the range-reduced exponential stay below \(10^{-11}\) at these arguments. This bounds each native trial-node value error below \(2\,10^{-9}\) and tangential derivative error below \(1.7\,10^{-7}\). The Everett difference amplifier per axis is below 2.434; the corner plus both surplus amplifications together cost less than \(1+3(2.434)<8.31\) times the nodal error. The checker adds \(2.5\,10^{-8}\) and \(5\,10^{-6}\), respectively, before the distinct physical and interpolation allowances. These also cover interval-projection and intermediate finite-difference rounding, which use only the bounded raw samples and fixed short stencils. An additional \(10^{-10}\) is subtracted from the final rectangle projection.

## Reproduction

    python cubic-guard-loop-angular-access.py --levels 1 2 3 4 5 --denominator 6 --grid 8192 1024

The full run finished with exit code zero and the following rounded-down strictly positive projections. Each level used the entire periodic incidence circle.

| Level | Incidence bins with a possible zero | Widest cyclic span in 8,192 cells | Minimum physical derivative projection |
|---|---:|---:|---:|
| 1/6 | 373 | 11 | .00992720 |
| 2/6 | 377 | 12 | .01958029 |
| 3/6 | 382 | 12 | .02938543 |
| 4/6 | 390 | 12 | .03980003 |
| 5/6 | 401 | 12 | .05077387 |

The [four-ray connector proof](cubic-four-accessible-connectors.md) certifies that at least one of four prescribed radial connectors, selected for the fixed physical incidence, has native modulus greater than .17171452 from \(\eta=1/7\) through \(\eta=1\). It joins all five loop portions to the accessible circle at 2.7. The [radial width computation](cubic-guard-layer-width.py) gives true radial width above 1.60; consecutive radial gaps are at most \((2.7-1.60)/6\). The Dirichlet lower bound on a region trapped between adjacent barriers exceeds \(\pi^2/[(2.7-1.60)/6]^2-1/(4(1.60)^2)>293>16^2\), by the one-dimensional Poincaré inequality after conjugation by \(\sqrt r\). Thus a bounded nonzero physical component cannot persist in any such strip: zero-extend its physical quadrature to the strip and test its Helmholtz equation. The extension belongs to \(H^1_0\) by cutting off where \(|U|\) approaches zero. Every exterior nonzero point is consequently accessible, and first contact precludes protrusion of any sound-soft rival. The [all-incidence inward critical-path theorem](cubic-all-incidences-inward.md) then gives full uniqueness against every admissible rival, including disconnected ones, for each single prescribed plane wave at frequency 16 on this specified asymmetric solid.

**What worked.** At most one physical zero per fixed loop was enough, even when hundreds of incident parameter cells needed the derivative check. Five predetermined loops and one of four predetermined connectors avoid testing the whole near-wall volume.

**What remains outside this result.** The loop and interior continuation bounds depend on this specific generator and frequency. They have not been verified for an arbitrary given soft obstacle.
