# One calibrated reading controls the full pressure difference of ordered small-capacity obstacles

Consider 3D nested admissible sound-soft solids \(K\subset D\) at a single \(k>0,d\). Write \(\sigma_J=(\partial_{\nu_J}U_J)\,dS\) as a complex distribution in physical space, \(\delta=\sigma_D-\sigma_K\), \(\Delta=F_D(\cdot,d)-F_K(\cdot,d)\), and \(a=\operatorname{cap}(D)/(4\pi)\). Let \(N\) be Newton convolution, \(S_k\) outgoing Helmholtz convolution, and \(\|\delta\|_N^2=\int\bar\delta\,N\delta=\int|\nabla N\delta|^2\). For \(ka<\log(3/2)\) one **real** statistic of the measured column satisfies
\[
 (3e^{-ka}-2)\|\delta\|_N^2
 \ \le\
 \Re\left[-4\pi\Delta(d)+2ik\int_{S^2}\Delta(\omega)\overline{F_D(\omega,d)}\,d\omega\right]
 \ \le (2e^{ka}-1)\|\delta\|_N^2 .
\]
The same real number results on substituting \(F_K\) for \(F_D\) in the angular weight. Thus the reference may be either endpoint; calibration is fixed before testing unknown buried rivals of a given outer wall. This is one forward point and one smooth angular receiver of *one* illumination. There is no diameter, projection width or component-count assumption.

## Exact identity and uniform energy bounds

First take disjoint walls. The native single-layer representation is \(I-S_k\sigma_J=U_J\) in the exterior and is identically zero throughout \(J\), by applying Green's formula to the incident entire field; equivalently use the distributional equation for the total field extended by zero. Therefore \(S_k\delta\) vanishes on \(\partial K\), and its trace on \(\partial D\) is \(U_K\). In the convention antilinear in the first entry,
\[
 \int\bar\delta\, S_k\delta=\int_{\partial D}\overline{\partial_\nu U_D}\,U_K.
\]
The Green flux on the exterior of \(D\), or the relative optical functional in the [conormal Born identity](conormal-rank-one-born-endpoint.md), expresses this as the bracketed complex statistic above. For an independent algebra check, \(\int\bar I\delta=-4\pi\Delta(d)\). If \(B=\Im S_k\) denotes the real sine-kernel operator, then
\(\int\bar\delta B\sigma_D=k\int_{S^2}\overline\Delta F_D\) by Fourier transformation of the sine kernel. Use \(S_k\sigma_D=I\) on both walls and \(\int\bar\sigma_D S_k\delta=\int\bar\delta S_k\delta\); conjugation gives the displayed bracket and its imaginary part is \(k\|\Delta\|_2^2\).

On the union of the two disjoint compact smooth surfaces the static equilibrium charge is precisely that of the outer solid, since its potential equals one on both. The [screened energy comparison](prolate-capacity-born-all-foci.md) applies verbatim: take the Yukawa lift in every complementary component with its specified trace, including the annulus, and let \(Y\) be the Yukawa single layer at mass \(k\). Its compact selfadjoint real correction on the trace Hilbert space satisfies
\[
 (1-\rho)Y\preceq\Re S_k\preceq(1+\rho)Y,\qquad
 Y\preceq N\preceq e^{ka}Y,\qquad \rho=2(e^{ka}-1).
\]
For the upper comparison \(Y\preceq N\) one can also compare the positive Fourier multipliers. Smooth disjoint surfaces suffice for compactness and the lift maximum principle; constants use only the equilibrium mass. Thus \((3e^{-ka}-2)N\preceq\Re S_k\preceq(2e^{ka}-1)N\). A positive mass optimized separately from \(k\) in the cited proof also yields positivity up to \(ka=.41216\). For contacts, approximate the inner solid from inside by smooth inward wall offsets inside \(D\). For \(C^2\) walls these are small diffeomorphic perturbations. Physical Dirichlet fields, extended by zero, converge in \(H^1\) on each containing ball by pullback to a fixed domain and the continuity of translations/diffeomorphisms on \(H^1\). Their distributional wall loads thus converge in \(H^{-1}\) on a fixed larger ball, which controls the Newton energy for compactly supported loads in 3D by Sobolev and cutoff. The measured columns converge as well. No uniform separation constant was used.

## Excluding a patch, and localization from noisy data

For \(K\subset P\subset D\), any \(v\in C^\infty_c(\mathbb R^3\setminus P)\) gives a directly computable lower estimate
\[
 \Re P_D(\Delta)\ \ge (3e^{-ka}-2)
 \frac{|\int_{\partial D}\overline{\partial_\nu U_D}\,v\,dS|^2}
      {\int_{\mathbb R^3}|\nabla v|^2}.
\]
The denominator is the dual Newton energy. A free patch of \(\partial D\) away from \(P\) always has some nonzero such test, by boundary uniqueness. The bound holds simultaneously for all buried candidates inside \(P\), however irregularly they approach the rest of the comparison wall.

For a fixed \(C^\infty\) outer wall put \(p\) equal to a uniform finite tangential vanishing order of its native conormal over a compact set of frequencies and directions; the [finite order argument](ordered-shape-volume-one-aperture.md) establishes existence. On that compact set assume \(ka\) remains strictly below \(\log(3/2)\). There exist \(c,r_0>0\) such that whenever \(\operatorname{dist}(x,K)\ge r\) for \(x\in\partial D,\ 0<r\le r_0\),
\[
       \Re P_D(\Delta)\ge c\, r^{2p+3}.
\]
In a uniform wall chart in \(B_r(x)\) take the degree-\(p\) Taylor polynomial of \(q_D\) in rescaled tangential variables. Its normalized coefficient vector has Euclidean norm at least \(c_0r^p\) before normalization, from the finite derivative cover. Multiply the polynomial normalized to unit coefficient norm by a fixed smooth nonnegative cutoff in a small rescaled chart square, and extend as the product with a bounded smooth normal cutoff. The fixed weighted polynomial Gram matrix is positive definite. Hence its pairing with \(q_D\) has modulus at least \(c' r^{p+2}\) after the Taylor remainder \(O(r^{p+1})\) and the surface Jacobian are included. The extension has \(\int|\nabla v|^2\le C r\), and its support misses \(K\). This proves the power bound including at a pressure zero. The smooth chart cutoff need only be in the homogeneous energy space; smooth ambient approximation in the free patch suffices.

**What worked.** In an ordered pair the source difference produces zero trace on the inner wall. Its outgoing self-energy therefore has an exact expression in the one measured column. Small Newtonian capacity controls the real part of the outgoing energy on both walls together, even for very distant components. The resulting patch estimates cover buried rivals with no graph or curvature bounds of their own.

**Where the result stops.** The localization bound concerns distance from the known outer wall to the inner material. It does not bound the volume of fluid hidden deep in a finely perforated inner configuration. The signed statistic includes a reference-calibrated angular integral; an uncalibrated point receiver alone is covered by the separate slab or small-ball tests.
