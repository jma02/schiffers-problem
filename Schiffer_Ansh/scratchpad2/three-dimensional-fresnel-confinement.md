# A \(k^{7/9}\) size bound for a convex rival in three dimensions

Let \(D\subset\mathbb R^3\) be a fixed bounded smooth sound-soft convex solid with strictly positive principal curvatures. There are \(C_D,k_D<\infty\) such that, for every \(k\ge k_D\), every real incident direction \(d\), and every bounded admissible **convex** sound-soft solid \(K\) matching the full far column of \(D\) for that single plane,
\[
                        K\subset B(0,C_D k^{7/9}).
\]
The origin and physical units are fixed. For a fixed direction \(d\) for which the orthogonal projection of \(D\) onto \(d^\perp\) is a disk, the exponent improves to \(2/3\). The disk hypothesis concerns the projected silhouette; the three-dimensional host need not be a ball or a surface of revolution. Rival diameters, curvatures and separations from \(D\) are unrestricted. These are size bounds, not full identifications of a convex rival.

## A bounded transverse strip when \(z\gg k^{2/3}\)

Take \(x=(b,z)\) along the incident direction, \(b\in d^\perp\), \(z=x\cdot d\), and \(r=|x|\), \(N=x/r\). For a contrary sequence \(d_j\to d_*\), rotate all coordinates by near-identity rotations making \(d=d_*\) fixed. The rotated hosts are a compact family of rotations of \(D\). In three dimensions the uniform corrected Kirchhoff estimate reads
\[
 e^{-ikd\cdot y}q(y)=2ik\min(d\cdot\nu(y),0)+O_D(k^{2/3}),\qquad
             q=\partial_\nu U_D .
\]
Taylor gives the estimate for the radiating response with boundary datum \(e^{-ik\omega\cdot y}\), jointly in the wall point and direction. Set \(\omega=-d\), subtract this response from the incident wave, and use its outward normal derivative \(ik(d\cdot\nu)e^{ikd\cdot y}\). This gives exactly the sign and factor above. The constant is uniform in \(d\) for the fixed host: the estimate is for the joint coefficient in \((y,\lambda,\omega)\) on the compact product of wall and direction sphere. A wall rotation merely rotates these parameters back. The physical single layer is
\[
 w(x)=U_D(x)-e^{ikz}=-\int_{\partial D}\frac{e^{ik|x-y|}}{4\pi |x-y|}\,q(y)\,dS_y .
\]
[Taylor, *Diffraction Effects in the Scattering of Waves*, §5, (5.1)–(5.6) and Theorem 5.3](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/diffscat.pdf#page=17)

For all sufficiently large \(r\) with \(r|d-N|\ge A_D\), these formulas imply
\[
                 |w(x)|\le \frac{C_D}{r|d-N|}+\frac{C_D k^{2/3}}r .       \tag{1}
\]
Indeed, factor out the constant radial phase and let \(\lambda=k|d-N|\). The residual phase divided by \(|d-N|\) is the restriction of
\[
       \frac{d-N}{|d-N|}\cdot y+O_{C^j}\big((r|d-N|)^{-1}\big)
\]
to the wall, with any fixed finite \(j\), by the exact distance expansion. The amplitude, after the factor \(k/r\), is a uniformly Lipschitz function proportional to \(\min(d\cdot\nu,0)r/|x-y|\). The height function on the strictly curved two-dimensional wall has two uniformly definite nondegenerate extrema and is uniformly nonstationary away from neighborhoods of those points. These facts survive the small smooth phase perturbation. Uniform Morse coordinates reduce each localized critical integral to \(\int e^{\pm i\lambda|v|^2}a(v)\,dv\), with compact uniformly Lipschitz amplitude. In two dimensions the substitution \(s=|v|^2\) gives an absolutely continuous angular average with derivative bounded by \(C/\sqrt s\), which is integrable. One integration by parts, retaining the finite endpoint at \(s=0\), gives \(O(\lambda^{-1})\). Off the critical charts one integration by parts in a nonstationary direction gives the same bound using the weak first derivatives. The trivial bound suffices for \(\lambda<1\). Compactness in the direction and fixed strict curvature give uniform charts. The Kirchhoff remainder costs \(O(k^{2/3}/r)\) by absolute integration. This proves (1).

Every native zero at \(r/k^{2/3}\to\infty\) therefore lies in a fixed forward strip \(|b|\le C_D\), \(z=r+O(1/r)\): otherwise \(r|d-N|\) is large, whereas \(|w|=1\) and (1) bound that quantity. The same conclusion is uniform at \(r\ge A'_D k^{2/3}\) on increasing \(A'_D\). A far rival boundary point is a native zero by equality in the unbounded common exterior. The union of two intersecting convex solids has connected exterior, and disjoint solids cannot match. For an entire section of \(K\) by a plane of large fixed \(z\), take the maximal transverse radius in that same section to bound the whole section from its boundary, which is in \(\partial K\).

## An actual nonzero lower mass inside a section of a long tail

Suppose \(L_j=\max_{x\in K_j}|x|\) satisfies \(L_j/k_j^{7/9}\to\infty\). Write \(H_j=\max_{x\in K_j}z\sim L_j\); by (1) its maximizing point has bounded \(b\). The [earlier Fresnel-distance result](convex-rivals-are-shorter-than-the-fresnel-distance.md) gives \(L_j=o(k_j)\). We also use the following qualitative fact proved in the [local shadow-limit theorem](unbounded-convex-rivals-and-the-incident-shadow.md): a local limit along such an escaping sequence contains the full grazing rim plus all its downstream translates and their convex hull. The rim projects onto \(\partial P\) for \(P=\operatorname{proj}_{d^\perp}D\) at the limiting orientation. Hence the limit contains an ordinary open downstream cylinder above every compact interior subdisk of \(P\). By convexity an interior compact subset persists inside \(K_j\) (approximate vertices of a slightly larger polytope). In particular there is a fixed transverse disk of positive radius at one fixed height \(z_0\) in \(K_j\). Interpolate it with the bounded transverse tip at \(H_j\): for some small fixed \(s>0\), the actual section \(S_j\) at \(z=sH_j\) contains a common open disk \(J\Subset\operatorname{int}P\). Indeed use a disk at \(z_0\) whose closure is inside a larger interior disk and choose \(s\) small enough to absorb the uniformly bounded transverse displacement. The entire section is bounded by (1).

Put \(\tau=z/k_j\), \(P_j\) for the actual rotated host projection, and \(V_{\rm ph}=e^{-ik_jz}U_{D_j}\). Uniformly on every fixed bounded transverse disk, with \(z\gg1\), one has
\[
 \begin{split}
 V_{\rm ph}(b,z)&=V_j(b,\tau)
             +O_D(k_j^{2/3}/z+k_j^2/z^3+k_j/z^2),\\
 V_j(b,\tau)&=1-\frac1{2\pi i\tau}\int_{P_j}
                         \exp(i|b-p|^2/(2\tau))\,dp .                   \tag{2}
 \end{split}
\]
Bounds in this display may depend on the transverse disk. In the leading layer expand
\(|x-y|=z-y_\parallel+|b-y_\perp|^2/(2z)+O(z^{-2})\) and \(1/|x-y|=z^{-1}+O(z^{-2})\). The phase error is \(O(k_j/z^2)\) and the prefactor is \(O(k_j/z)\). The illuminated surface projection is one-to-one over \(\operatorname{int}P_j\) with \(-d\cdot\nu\,dS=dp\). The remainder of the native wall pressure costs \(O_D(k_j^{2/3}/z)\). These steps prove (2) without replacing \(P_j\) by \(P\) in the rapidly varying exponential.

There is a cutoff \(0\le\chi\le1\), compactly supported in \(J\), such that
\[
                       \int\chi(b)|V_j(b,\tau)|^2\,db\ge c\tau          \tag{3}
\]
for all sufficiently large \(j\) along this sequence. To see this, for \(b\in J\) polar integration about \(b\) gives the exact identity
\[
       V_j(b,\tau)=\frac1{2\pi}\int_{\partial P_j}
       e^{i|b-y|^2/(2\tau)}
       \frac{(y-b)\cdot\nu_j(y)}{|y-b|^2}\,d\sigma_y .
\]
The amplitude is strictly positive, being the angular Jacobian about the interior point. The projected ovals have smooth positive curvature and converge smoothly. For example, their support functions are precisely the restrictions of the rotated smooth host support functions to the transverse unit circle; their curvature radii are uniformly positive. Choose \(b_0\in J\) a regular value for the normal map \((y,t)\mapsto y+t\nu(y)\) of \(\partial P\); its critical values have area zero by Sard's theorem. All the stationary points of the boundary phase at \(b_0\) are then nondegenerate. Their set is finite by compactness and at least one exists. On a smaller disk about \(b_0\), they persist as disjoint smooth branches, also for \(P_j\), with no extra stationary point. This follows by covering the other compact arcs by patches where the tangent derivative is bounded away from zero.

Stationary phase on this smaller disk gives \(V_j=\sqrt\tau\sum_h a_{j,h}(b)e^{i\phi_{j,h}(b)/\tau}+O(\tau^{3/2})\) uniformly. The branch coefficients are uniformly smooth and bounded away from zero on the disk; each \(\phi_{j,h}\) has gradient \(b-y_{j,h}(b)\). Distinct branches have uniformly separated gradients. For a fixed smooth cutoff \(\chi\) supported there, positive on an open subset, integrating by parts in \(b\) makes the off-diagonal products \(o(1)\) after the factor \(\tau\) is removed. The diagonal contribution is bounded below by a fixed positive number. This proves (3), including for varying projection without any shape-convergence rate relative to \(\tau\).

## Conservation on the physical convex cap

At the chosen \(z\), the error in (2) is \(o(\sqrt\tau)\). The three error ratios are \(k_j^{7/6}/z^{3/2}\), \(k_j^{5/2}/z^{7/2}\) and \(k_j^{3/2}/z^{5/2}\), all tending to zero for \(z/k_j^{7/9}\to\infty\). Thus \(\|V_{\rm ph}\|_{L^2(S_j)}\ge c'\sqrt\tau\).

On the other hand integrate the physical current \(\operatorname{Im}(\bar U_{D_j}\nabla U_{D_j})\) over the boundary of \(K_j\cap\{x_\parallel\ge z\}\), a bounded Lipschitz convex cap disjoint from the host. Its divergence is zero and its native values on the rival wall are zero. The entire flux across \(S_j\) consequently vanishes. Substitution \(U=e^{ik_jz}V_{\rm ph}\) and Cauchy–Schwarz yield
\[
            \|V_{\rm ph}\|_{L^2(S_j)}
                 \le |S_j|^{1/2}\sup_{S_j}|\partial_z V_{\rm ph}|/k_j .
\]
Direct differentiation of the physical layer gives
\(\sup_{S_j}|\partial_z V_{\rm ph}|/k_j\le C(k_j/z^3+1/z^2)\): the derivative of the demodulated Green kernel costs
\(C[k_j|1-(z-y_\parallel)/|x-y||/z+z^{-2}]
 \le C(k_j/z^3+z^{-2})\) before pairing with \(\|q\|_1/k_j=O(1)\). Here all \(b\in S_j\) stay bounded. The area of \(S_j\) is bounded as well. This upper bound is \(o(\sqrt\tau)\), contrary to (3). Exclusion of every sequence with diverging \(L_j/k_j^{7/9}\) gives the asserted \(O_D(k^{7/9})\).

## Circular projected silhouette

Let \(b_*\) be the center of the projected disk of radius \(a\) for the fixed incidence. At \(b_*\), (2) has the explicit Fresnel term \(V(b_*,\tau)=e^{ia^2/(2\tau)}\) by radial integration. If \(L_j/k_j^{2/3}\to\infty\), the tip again has bounded transverse coordinate by (1). A positive-radius horizontal disk around \(b_*\) at fixed downstream \(z_0\) lies in \(K_j\) as above, so convex interpolation gives points on the line \(b=b_*\) at heights \(\gtrsim L_j\). Its final intersection with \(K_j\) is an actual rival wall point. Applying (2) there incurs \(o(1)\) error, since \(z/k_j^{2/3}\to\infty\). The true field cannot vanish on that line there, a contradiction.

**Experiment outcome.** The ordinary Kirchhoff error provides the \(7/9\) threshold after comparison with a local Fresnel mass of order \(\tau\). A definite two-dimensional stationary point handles the nonsmooth illuminated-side cutoff using just one integration in the squared radial coordinate. Conservation is imposed on the genuine physical cap at each \(k\); it does not require convergence of cap derivatives. Circular projection leaves a nonzero forward spot of exact unit Fresnel modulus. A general projected oval can have destructive interference at particular transverse points, so the \(7/9\) proof averages over a physical disk inside its section. The earlier [planar confinement theorem](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/fresnel-confinement-of-planar-rivals.md) gives \(O(\sqrt k)\) in two spatial dimensions, by a different one-dimensional endpoint calculation.
