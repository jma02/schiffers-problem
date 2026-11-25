# A second direction on any meridian identifies the obstacle even after an unknown translation

Fix \(k>0\), \(n\ge2\), and two nonempty bounded admissible \(C^2\) sound-soft obstacles \(D,K\) with connected exteriors. Their material may be disconnected. Suppose they are not translates of each other. On any prescribed real great circle of incident directions, **only finitely many directions \(d\)** can give identical full complex far fields for \(D\) and \(K+a\), even allowing a different arbitrary real translation \(a\) at each direction. The same conclusion holds on the real points of any fixed complex algebraic curve in the incidence quadric.

In particular, given any attainable first pattern at any prescribed \(d_0\), choose any great circle for the second incidence. Outside a finite exceptional subset of that circle, the two exact measurements identify the obstacle at the first measurement and the arbitrary translation made before the second one. On each great circle containing \(d_0\), **every sufficiently close distinct second direction works**, with a threshold depending on the first pattern and the circle. The wavenumber stays fixed. No bound on the displacement is assumed. The planar result with moving rigid rivals already allows rotations as well. The argument here treats higher-dimensional incidence curves with an arbitrary transverse translation and arbitrary component counts. [Planar rigid-motion theorem](../Schiffer_Ansh/scratchpad/soft-rigid-rivals-varying-incidence.md)

## A uniform bound on a complex translation determined by one complex column

Write \(A_D(\omega,z)\) for the continued far-field kernel at \(z\cdot z=\omega\cdot\omega=1\), using the complex bilinear dot product. For each fixed complex \(z\) this is the far field of the physical boundary problem for the incident exponential \(e^{ikz\cdot x}\). It is not identically zero on the real receiver sphere, since Rellich would then force the nonvanishing exponential to satisfy the sound-soft wall condition. If \(\bar D\subset B_{R_D}(0)\), the layer representation on the physical wall gives
\[
      |A_D(\omega,z)|\le C_D(z)(1+|\omega|)^M
                           e^{kR_D|\Im\omega|}.
\]
The exponential type in the receiver is independent of \(z\). The incident boundary trace, the fixed-domain solution operator, and the layer formula give joint holomorphy. The physical translation law for real \(a\) is \(A_{K+a}(\omega,z)=e^{ik(z-\omega)\cdot a}A_K(\omega,z)\). [Compact-source estimate](../Schiffer_Ansh/scratchpad/soft-rigid-rivals-varying-incidence.md) · [Translation law in acoustic scattering](https://arxiv.org/abs/1610.05879)

In fact if for some \(a\in\mathbb C^n,\ C_0\ne0\) and fixed complex \(z\) one has
\[
        A_D(\omega,z)=C_0 e^{-ik\omega\cdot a} A_K(\omega,z)
                    \quad\text{on the receiver sphere},
\]
then
\[
                   |a|\ \le\ \sqrt2\,\pi(R_D+R_K).
\]
Here the left hand side is the complex Euclidean norm. The assertion is about column functions and requires no physical interpretation of a complex translation.

For real orthonormal \(u,v\) use the complex receiver circle
\[
  \omega(\zeta)=\tfrac12(\zeta+\zeta^{-1})u+
                     \tfrac1{2i}(\zeta-\zeta^{-1})v,\qquad \zeta\in\mathbb C^*.
\]
The two restricted functions \(f_1,f_2\) of \(\zeta\) are holomorphic. Start with planes on which they are not identically zero. On \(|\zeta|=r\ge1\) one has \(|\Im\omega|=(r-r^{-1})/2\). The circular mean of \(\log|f_i|\) is convex in \(\log r\), since \(\log|f_i|\) is subharmonic (averaging its distributional Laplacian in logarithmic polar coordinates gives a nonnegative second derivative). It is finite even on circles with zeros. Hence this mean is bounded below by \(-O_{z,u,v}(1+\log r)\) for \(r\ge2\), by a supporting affine function. The mean of \(\log^+|f_i|\) is at most \(kR_i r/2+O_{z,u,v}(\log r+1)\). Writing \(\log^-|f_2|=\log^+|f_2|-\log|f_2|\), the mean of \(\log^+|f_1/f_2|\) is at most
\[
                  \tfrac{k}{2}(R_D+R_K)r+O_{z,u,v}(\log r+1).
\]
The exact exponential quotient gives the limit of this same mean divided by \(r\) as \(k|(u-iv)\cdot a|/(2\pi)\), using the mean of \(\max(0,\cos\theta)\). The nonzero constant \(C_0\) drops out. Thus \(|(u-iv)\cdot a|\le\pi(R_D+R_K)\). Nonzero receiver restrictions are dense among the frames, since the real receiver pattern is nonzero and real analytic. The estimate therefore holds for all frames, including after replacing \(v\) by \(-v\). Averaging gives \(|u\cdot a|\le\pi(R_D+R_K)\) for every real unit \(u\). Taking \(u\) along the real and imaginary parts of \(a\) proves the asserted bound.

## Continued shifts on the normalization of an incidence curve

Let \(\mathcal C\) be an irreducible complex algebraic curve in \(Q=\{z:z\cdot z=1\}\), and normalize its projective closure to a compact connected Riemann surface \(M\). Outside finitely many points the coordinate functions give its holomorphic affine parametrization \(z(\lambda)\), allowing branching and self-intersections. If infinitely many distinct real directions on \(\mathcal C\) admit real shifts, their lifts have an accumulation point \(\lambda_*\) with finite \(z_*=z(\lambda_*)\). Indeed the real directions lie on a compact real sphere, and a pole of an affine coordinate cannot have such a convergent subsequence. By the uniform bound the corresponding shifts also have a convergent subsequence. Thus at \(\lambda_*\) the columns agree with a real shift.

Choose real receiver points \(\omega_j\) where both columns at \(z_*\) are nonzero and tangent vectors \(h_j\in T_{\omega_j}S^{n-1}\), \(1\le j\le n\), spanning \(\mathbb R^n\). These can be chosen in a single open receiver patch, because the tangent spaces of any open spherical patch span the ambient space. The following logarithmic receiver derivatives define a meromorphic vector \(b(\lambda)\) on the connected affine part of \(M\) by
\[
 -ik\, h_j\cdot b(\lambda)=
 \frac{\partial_{h_j}A_D(\omega_j,z(\lambda))}{A_D(\omega_j,z(\lambda))}
 -
 \frac{\partial_{h_j}A_K(\omega_j,z(\lambda))}{A_K(\omega_j,z(\lambda))}.
\]
Every matching shift at a direction near \(\lambda_*\) is exactly this vector. Hence for each receiver the identity theorem gives
\[
 A_D(\omega,z(\lambda))=
       e^{ik(z(\lambda)-\omega)\cdot b(\lambda)}
       A_K(\omega,z(\lambda))
\]
on the entire affine normalization away from the discrete poles of \(b\). This punctured Riemann surface is connected. For every such \(\lambda\) the translation bound from the preceding section applies, with \(C_0=\exp(ikz(\lambda)\cdot b(\lambda))\). Therefore \(b\) is bounded independently of \(\lambda\). All its interior poles and then the finitely many projective punctures are removable. A holomorphic vector on a compact Riemann surface is constant. Its value \(a\) is real because it equals a physical shift on the accumulating sequence.

Now the fixed pair \(D,K+a\) shares columns at infinitely many distinct real directions. The discrepancy-chamber eigenspace bound makes this impossible for distinct obstacles. Therefore \(D=K+a\), contrary to the hypothesis. Reducible algebraic curves have only finitely many components, and every real great circle belongs to one such curve. [Fixed-pair direction bound and chamber proof](../Schiffer_Ansh/two_wave.tex)

## The two measurements and uniformity over the circle family

Only finitely many actual obstacles realize the prescribed first column by the one-pattern catalogue theorem. Distinct members are never translates because, for a single incidence, the translation phase can be one on an open patch of nonzero receivers only for zero displacement. Apply the curve theorem to every pair in the catalogue and take the finite union of exceptional sets on the chosen circle. An observed second pattern allowing an unknown translation then selects at most one catalogue member. Its shift is unique by the same single-column phase argument. The true member and shift provide existence. [One-pattern catalogue](../Schiffer_Ansh/two_wave.tex)

For each such finite catalogue the number of exceptional points on a great circle is bounded uniformly over all great circles. To see this for a pair, impose the translation formula as the vanishing of the squared \(L^2\) norm of the receiver mismatch on the compact real parameter set of directions and bounded shifts. This norm is real analytic on a neighborhood, by local joint holomorphy and compact integration. The shift bound allows a compact ball independent of the direction. Project to the directions to obtain a compact subanalytic set \(B\). The incidence set \(\{(P,d):P\in\mathrm{Gr}(2,n),\ d\in B\cap P\}\) is compact subanalytic and has finite fibers by the theorem. Subanalytic stratification, or cell decomposition on compact charts, gives a uniform bound on their sizes. Also \(B\) has dimension at most \(n-2\), since a relatively open spherical patch would intersect some great circle in an arc. This argument does not assert that a positive-dimensional compact subanalytic set must contain an algebraic arc. Accordingly finiteness here is on each prescribed curve, including the whole circle in dimension two.

For the original experiment the translation between measurements is zero. The theorem allows a larger class of matching second patterns and still permits isolated exceptional directions, including a prescribed one.
