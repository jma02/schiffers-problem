# A certified simple vortex beyond radius 6.619495 on the asymmetric cubic

At \(k=16\), with the single traveling-wave direction at the exact azimuth \(\alpha=5.051316912178888\) radians, the true soft cubic total field has **exactly one zero of positive spatial Jacobian** in the ball of radius \(4\cdot10^{-6}\) centered at \((2.11301085,-6.27319523)\). Every point of this ball has radius greater than \(6.619495\). This gives a physical obstruction to global nonvanishing on \(6.5\le r\le7\); simple vortices can still be bypassed by a path.

The [Arb certificate](cubic_last_vortex_certificate.py) uses the actual exact dyadic 448-source bank and its published bound \(\sup_{\partial D}|\widetilde U|<3.309\cdot10^{-11}\). The exact azimuth fixes the source coefficients with no combination of physical experiments. Every observation point within \(2/16\) of the tested ball is more than \(3.75\) from the true wall. The Nicholson monotonicity and checked \(|H_0^{(1)}(60)|,|H_1^{(1)}(60)|<.2\) give \(|\Phi|\le.05,\ |\nabla\Phi|\le16(.05)\). The star-shaped reciprocity estimate with \(|x|\le2.525,\ x\cdot\nu>1.5,\ |\partial D|\le2\pi(2.775)\) gives uniform point-value error
\[
 E_0\le
 \frac{2|\partial D|}{1.5}
 [2.525(16)(.05)+(.5+16(2.525))(.05)]\,(3.309\cdot10^{-11})
 <3.128\cdot10^{-9}.
\]
[Native bank](cubic-incidence-native-residual.md) · [Physical reciprocity estimate](cubic-oval-exterior-network.md)

At the proposed center the raw trial has modulus below \(3.672\cdot10^{-10}\). Its real \(2\times2\) Jacobian \(A\) has signed determinant greater than \(0.00193003\) and least singular value at least \(\det A/\|A\|_F>0.00403004\). The center Hessian norm is bounded by the absolute sum of its entries, less than \(19.901\). These are direct interval evaluations of the original Bessel sources, including the derivatives of their Euclidean arguments.

For a Helmholtz solution on a disk of radius \(1/k\) with boundary magnitude bounded by \(M\), the circular Fourier expansion bounds each coefficient of \(J_{|j|}(kr)e^{ij\theta}\) by \(M/|J_{|j|}(1)|\). The first directional derivative has the sharper bound \(2kM/(\pi J_1(1))\), by integrating against a cosine. Apply this to the physical minus trial field with \(M=E_0\). The gradient error in real operator norm is below \(7.24\cdot10^{-8}\). The trial itself is bounded on these circles by \(1+0.05\sum_s|c_s|\), with the exact native strength sum below 2053. Differentiating the first and third Bessel modes at the center gives the real directional third derivative bound
\[
 M_3=k^3(1+0.05\textstyle\sum |c_s|)
       \left(\frac3{4J_1(1)}+\frac1{4J_3(1)}\right)<6.149\cdot10^6 .
\]
Ordinary real polarization of a symmetric trilinear map bounds its full multilinear norm by \(3^3M_3/3!=4.5M_3\).

For radius \(\rho=4\cdot10^{-6}\), the boundary error relative to the affine linear map \(y\mapsto Ay\) is below
\[
 |\widetilde U(x_0)|+E_0+19.901\rho^2/2+M_3\rho^3/6
 <3.720\cdot10^{-9}<1.612\cdot10^{-8}<\sigma_{\min}(A)\rho .
\]
Consequently the physical winding on the circle is \(+1\). Throughout the ball \(DU\) differs from \(A\) in norm by at most \(19.901\rho+4.5M_3\rho^2/2+7.24\cdot10^{-8}<0.000302<\sigma_{\min}(A)\). Integrating this derivative bound along segments proves injectivity on the ball and preserves the positive Jacobian.

The [local search](cubic_last_vortex_pilot.py) locates a turning point of the vortex curve as the incident azimuth varies. If \((r,p,\alpha)\mapsto U\), a smooth joint-zero curve can have a maximal radius when \(\det(U_p,U_\alpha)=0\), even while the spatial Jacobian \(\det(U_p,U_r)\) is nonzero. One start found the displayed point; a second start failed to converge. Only the subsequent interval proof is used for the prescribed physical incidence. This root is not certified to be the globally outermost vortex.

**Independent upper-band rerun.** The published 448-bit checker with \(2{,}048\) angles and tolerance \(2\cdot10^{-5}\) returned lower bounds \(0.0005014786852184308\) and \(0.0029743014611660922\) on radii \(7\)–\(7.5\) and \(7.5\)–\(8\). The fourth derivatives are below \(5.73\cdot10^6\) and the scalar phase arguments have magnitude below 37. Binary64 ulps and the eleven angular butterfly stages fit within the checked allowances from the earlier audit. [Interpolation and floating-point audit](cubic-forward-shadow-independent-audit.md)

## Tighter upper bound on the outermost vortex over all incidences

Every native column is nonzero on \(r\ge6.621\). Combining with the positive vortex above, the greatest radius of any exterior complex zero over all incident directions lies in \((6.619495,6.621)\). The maximum exists by joint continuity and the uniform remote nonvanishing; it equals the maximum over the compact closed band between the known vortex and the outer bound. This finding locates a physical interference phenomenon, independently of whether a competing soft wall exists.

The first improvement is geometric. Whenever the eight-corner lower projection is weak, test both signs of the real projection onto each vertex direction and onto every normal to a segment joining two vertices. Every such direction bounds below the distance of the whole convex hull from zero; the chosen direction can depend on the computed cell. In exact arithmetic the best bound is the hull distance when the origin is outside. The check needs only the validity of each lower bound individually. For example the mean-phase projection on \(6.65\)–\(6.7\) gave \(-.0013161\), while the new direction gives \(+.0001254\) before interpolation losses. Finite precision in selecting directions causes no issue since their norms stay at most \(1+O(2^{-53})\). [Eight-corner hull checker](cubic_shadow_convex_hull.py)

On the innermost cells, remove the global second-difference surplus by converting each local four-node Lagrange cubic to its four Bernstein coefficients on the cell. For a one-dimensional cubic \(P\) on \([0,1]\) they are \(P(0),P(0)+P'(0)/3,P(1)-P'(1)/3,P(1)\). Applying these transforms in all three coordinates gives 64 control points whose convex hull contains the full cubic's range. Test directions selected from its eight corner values against **all 64** points. The verifier uses the earlier chord bounds on the remaining cells, where their cheap eight-corner check exceeds .0008. The three change-of-basis matrices are generated from exact fractions, and their row absolute sums are \(<5\). The \(10^{-10}\) grid error therefore costs at most \(125\cdot10^{-10}\) at a control point; the four-term dot products and projection arithmetic still fit in the extra \(2\cdot10^{-7}\) allowance. The uniform physical truncation error at every radius in this experiment is below \(8.9\cdot10^{-7}\), since the actual omitted \(100<|m|\le320\) anchor sum is \(<3.68\cdot10^{-7}\), the \(|m|\le320\) extraction error \(<5\cdot10^{-7}\), the far angular tail \(<4\cdot10^{-11}\), and the native residual \(<4.57\cdot10^{-9}\). These components are already established in the [source extraction proof](cubic-exterior-modal-sectors.md). [Tensor Bernstein checker](cubic_shadow_bernstein.py)

| Radial band | Continuous native lower bound rounded down | Calculation |
|---|---:|---|
| 6.621–6.625 | \(2.0379\cdot10^{-6}\) | Bernstein, 4096 angles, tolerance \(10^{-6}\) |
| 6.625–6.629 | \(1.8329\cdot10^{-5}\) | same |
| 6.629–6.637 | \(2.0415\cdot10^{-5}\) | corner hull, 4096 angles, tolerance \(10^{-6}\) |
| 6.637–6.65 | \(5.2616\cdot10^{-5}\) | same |
| 6.65–6.7 | \(2.2812\cdot10^{-5}\) | corner hull, 2048 angles, tolerance \(2\cdot10^{-5}\) |
| 6.7–6.8 | \(2.1810\cdot10^{-4}\) | same |
| 6.8–7 | \(5.9356\cdot10^{-4}\) | same |

The physical residual remains uniform under the unit carrier used by all these checks. The prior outside-strip and distant-radius proof covers every remaining point above the threshold. Only one incident wave is used for each angle. A failed \(6.624\)–\(6.629\) corner-hull attempt missed its lower bound by \(1.78\cdot10^{-7}\); switching to the cubic range bounds resolved the gap.

## A smaller rival guard passes through actual vortices

For every fixed incidence the common zeros in \(6.5\le r\le6.621\) are isolated and have positive physical spatial Jacobian. With the upper-band results above, this confines **every equal-data rival to radius \(6.5\)**. At fixed incidence the complement of its isolated zeros in the open region \(r>6.5\) is path connected, and the field is nonzero at large radii. A protruding soft rival would contain a nonzero exterior point reachable from infinity along a physical nonzero path. A first soft-wall contact on that path contradicts equality of the exterior fields. A rival with maximal radius exactly \(6.5\) would give an accessible genuine zero hypersurface germ from its exterior side if it touched there; the certifying intervals actually extend past the requested endpoint in this run. The inclusive bound alone suffices for containment.

To certify all of the possible zeros, use the same finite complex normalized modal field \(F=\widetilde U_{\rm modal}/I\) as above. Its third-degree tensor polynomial on a cell is \(B=C_xC_yC_zF\), with physical coordinates \(p,t\) and illumination coordinate \(\alpha\). For a spatial coordinate \(x\in\{p,t\}\) with spacing \(h_x\), differentiate the telescope in \(x\) first. Write \(D_i\) for the certified pure fourth derivatives, \(\epsilon_y,\epsilon_z\) for the scalar fourth-order value remainders, and \(L_y\) for the Lebesgue constant. If \(\ell_j\) are the scalar cardinal cubics on the selected unit stencil and \(0\le s\le1\), then
\[
 \|\partial_x F-\partial_x B\|_\infty
 \le c'_x D_xh_x^3+(L'_x/h_x)(\epsilon_y+L_y\epsilon_z),
\quad
 L'_x=\max_s\sum_j|\ell_j'(s)|,\qquad
 c'_x=\max_s\sum_j|\ell_j'(s)|\,|j-s|^4/24 .
\]
For the first term subtract the third-degree Taylor polynomial at the **target point** before applying the derivative of the interpolation operator. The second term differentiates only the cardinal polynomials of \(C_x\); no mixed derivative input is required. Direct interval evaluation on 256 subintervals bounds the two constants by \(2.351,0.169\) on a centered stencil, and \(6.667,2.251\) at a clamped endpoint.

The raw true-minus-modal error solves Helmholtz on the entire exterior collar and is bounded there by \(E_0=8.9\cdot10^{-7}\). Circular Fourier projection supplies directional gradient error \(E_1=2kE_0/(\pi J_1(1))\). Since \(x\cdot d=\sqrt{r^2-p^2}\) and \(r=R/t\), let \(B_{\rm end}\) be the last radius of a band based at \(R\), and \(L=(1-(2.1/R)^2)^{-1/2}\). Passing to the normalized physical field adds at most \(L(E_1+k(2.1/R)E_0)\) to the \(p\) derivative and \((B_{\rm end}^2/R)L(E_1+kE_0)\) to the \(t\) derivative. These bounds hold on the surrounding \(1/k\)-disks too, since the raw comparison is valid from \(r=2.7\).

The derivative of a tensor cubic in direction \(i\) has Bernstein controls \(3\Delta_i b/h_i\). Include \(6\cdot 2\cdot10^{-8}/h_i\) to account for numerical error in these differentiated controls and the scalar arithmetic. If their two sets of complex coefficients are \(P,T\), then \(\Im(\bar B_p B_t)\) is bounded below by \(\min_{w\in P,z\in T}\Im(\bar w z)\), since convex coefficients of the two derivatives yield nonnegative product weights summing to one. With derivative radii \(e_p,e_t\), subtract \(e_p\max_T|z|+e_t\max_P|w|+e_pe_t\). The same argument tests the opposite sign. At a common zero the incident normalization does not affect degree and the coordinate determinant \(rR/(\sqrt{r^2-p^2}\,t^2)\) is positive.

The [signed derivative verifier](cubic_shadow_spatial_rank.py) used padded radii \([6.477,6.646]\), 1,328 transverse subdivisions, 4,096 incidence nodes, and 16 inverse-radius subdivisions. It tests every cell meeting \([6.5,6.621]\). Ordinary chords protected most cells; the next test used the full Bernstein hull. The 162 remaining cells all passed the positive signed Jacobian test. No combination of incidence derivatives enters that determinant.

A second full run with \(\texttt{--target 6.0 6.5 --padding 5.976 6.524}\) extended this result inward through the entire band \(6.0\le r\le6.5\). The grid had 1,490 transverse cells, 4,096 angular nodes and 59 inverse-radius subdivisions. The initial chord reserve was \(0.00076945\). All 294 boxes that needed the derivative test had positive determinant, exceeding \(0.00045952\) after the rigorous derivative debits. Thus every equal-column soft rival lies in \(\{r\le6.0\}\) for each individual incident angle, while genuine simple vortices exist beyond this radius.

For the particular physical incidence \(\alpha=5.051316912178888\), the positive vortex in the four-microunit ball is the **only** zero in \(r>6.5\). The [winding verifier](cubic_shadow_vortex_count.py) evaluated the ordinary modal field on 65,536 points of the circle \(r=6.5\). Its angular second derivative is bounded by \(kr+(kr)^2+\sum_m m^2|c_m|\), where the \(c_m\) include the certified radial multipliers and the single fixed incidence. Every polygon edge has certified distance greater than \(0.00047539\) from zero. The true field differs from its piecewise linear approximation by at most \(0.00001549\), including the fourth-section native error, the binary grid errors, and the scalar second-derivative chord remainder. Consequently the exact dyadic polygon winding, computed by real-ray crossings and rational determinant signs, equals the native circle winding of \(-1\). A sufficiently distant circle has winding zero, because its total is homotopic to the incident plane there. Every annular zero has index \(+1\) by the positive signed rank proof. Degree additivity gives precisely one, so the fixed-incidence outermost vortex radius is determined to within the radius of the small certified ball.

**What worked.** An actual spatial derivative and winding calculation turns a failed positivity estimate into an identified, oriented physical zero. Near-optimal supporting directions for tensor cubic ranges sharpen the all-incidence nonvanishing radius to \(6.621\). Testing the physical spatial determinant wherever the cubic value test fails extends the all-rival containment radius to \(6.0\).

**What remains.** These tests alone do not exclude zero walls below \(r=6.0\), or locate the exact incidence attaining the greatest vortex radius over all angles. An isolated vortex excludes zero-free contours through its center but permits nonzero paths around it.
