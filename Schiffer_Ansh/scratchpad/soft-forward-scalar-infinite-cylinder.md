# A single forward value bounds every containing infinite cylinder

In three dimensions use \(w(r\omega)=e^{ikr}F(\omega)/r+O(r^{-2})\). Suppose a nonempty, compact sound-soft obstacle, with any finite number of smooth components and connected fluid exterior, realizes the complex forward value \(F(d)\) of one prescribed incident plane \(I=e^{ikd\cdot x}\). Let \(x_F\) be the unique root
\[
  \frac{Y_0(x_F)}{J_0(x_F)}=\frac{\Re F(d)}{\Im F(d)},\qquad 0<x_F<j_{0,1}.
\]
Then the radius \(b\) of every infinite circular cylinder containing any such realization satisfies **\(kb>x_F\)**. The axis, its position, the total length, component count and electrically large diameters of the candidates are unrestricted. This rules out a family with the same nonzero prescribed complex forward amplitude and tube radii tending to zero. Here \(J_m,Y_m\) are the ordinary cylindrical Bessel functions.

## Experiment 1. Transform the compact physical charge

With \(\Phi_k(x)=e^{ik|x|}/(4\pi|x|)\), use the actual compact distribution \(\sigma\) such that \(w=\Phi_k*\sigma\) outside and \(w=-I\) in the zero-filled solid. It is a surface single-layer charge, equivalently the jump in the exterior normal derivative; this follows by applying \(-\Delta-k^2\) to the continuous zero-filled total field minus the incident plane. Its far pattern is \(\widehat\sigma(k\omega)/(4\pi)\) for the Fourier transform with negative exponential phase. Consequently
\[
 \langle\sigma,(\Re\Phi_k)*\sigma\rangle=-4\pi\Re F(d),
 \qquad
 \langle\sigma,(\Im\Phi_k)*\sigma\rangle=4\pi\Im F(d)>0.                       \tag{1}
\]
Indeed the complex pairing against the full single layer is \(-\int \overline\sigma I=-4\pi\overline{F(d)}\). Positivity of the imaginary part follows from the plane-wave formula for \(\sin(kr)/(4\pi r)\) and nonvanishing of the physical column. A vanishing column would leave the incident plane unchanged on a nonempty soft wall. No Fourier transform of the incident plane on an infinite boundary occurs in this proof.

Choose the cylinder axis as the \(z\) direction. In the axial Fourier variable \(\zeta\), the outgoing Green function becomes \((i/4)H_0^{(1)}(\kappa|y|)\) in the transverse plane for \(|\zeta|<k,\ \kappa=(k^2-\zeta^2)^{1/2}\). For \(|\zeta|>k\) it is the positive definite real modified Helmholtz kernel \(K_0((\zeta^2-k^2)^{1/2}|y|)/(2\pi)\). This follows by taking the partial Fourier transform of the resolvent equation first at positive imaginary spectral parameter and selecting the decaying two-dimensional fundamental solution. The thresholds \(\zeta=\pm k\) give only locally integrable logarithms. This decomposition separates the Hermitian real and imaginary kernels because the axial kernel is even. [Partial Fourier reduction of the three-dimensional Helmholtz Green function](https://academic.oup.com/gji/article/135/3/1028/623013)

## Experiment 2. A sharp transverse source inequality

Fix \(0<\kappa b<j_{0,1}\) and let \(\mu\) be a smooth complex planar charge supported in the disk of radius \(b\). Write \(G_2=(i/4)H_0^{(1)}(\kappa|\cdot|)\). Then
\[
 \langle\mu,(\Re G_2)*\mu\rangle
 \ge -\frac{Y_0(\kappa b)}{J_0(\kappa b)}
                 \langle\mu,(\Im G_2)*\mu\rangle.                             \tag{2}
\]
Put \(a=Y_0(\kappa b)/J_0(\kappa b)\). For a real number \(M>a\), add \(M\Im G_2\) to \(\Re G_2\). The exterior radial factor of its standing potential in angular mode \(m\) is a multiple of \(M J_{|m|}-Y_{|m|}\), by the Bessel addition theorem. Every \(J_{|m|}\) is strictly positive up to \(\kappa b\): no disk eigenfrequency in any azimuth can occur below the first disk eigenvalue, and the functions start with a positive leading coefficient. The adjacent-order Wronskian gives
\[
 \frac{Y_m(x)}{J_m(x)}-\frac{Y_{m+1}(x)}{J_{m+1}(x)}
           =\frac{2}{\pi xJ_m(x)J_{m+1}(x)}>0 \quad
       (0<x<j_{0,1},\ m\ge0).
\]
Therefore \(M J_{|m|}-Y_{|m|}\) is positive at \(\kappa b\). Integrate the potential against its own source on the transverse disk. Writing its radial part as \(J_{|m|}(\kappa r)v(r)\) transforms the interior form into a nonnegative \(\int_0^b |v'|^2 J_{|m|}(\kappa r)^2r\,dr\) and an outer term. The latter's coefficient on its boundary squared amplitude is
\[
 b\kappa\left[\frac{J'}{J}-\frac{MJ'-Y'}{MJ-Y}\right](\kappa b)
       =\frac{2}{\pi J(\kappa b)(MJ(\kappa b)-Y(\kappa b))}>0 .
\]
Summing angular modes and sending \(M\downarrow a\) proves (2). Each imaginary form is nonnegative, by its angular plane-wave integral. [Bessel Wronskians](https://dlmf.nist.gov/10.5) · [Addition theorems](https://dlmf.nist.gov/10.23)

The factor in (2) is sharp for general planar sources supported in the *closed* disk. A constant density on its boundary circle produces precisely the two diagonal coefficients proportional to \(-J_0(\kappa b)Y_0(\kappa b)\) and \(J_0(\kappa b)^2\). As a three-dimensional layer inequality the same sharp constant is approached by these circular sources multiplied by a smooth axial cutoff \(L^{-1/2}\chi(z/L)\) and sent to \(L\to\infty\). Their axial Fourier energy concentrates near \(\zeta=0\), where the real and imaginary channel forms are continuous and the imaginary value is nonzero. These are prescribed charges. The sharpness assertion does not supply impenetrable bodies realizing their pressure under one traveling plane wave.

## Experiment 3. Integrate the propagating and evanescent channels

Suppose first that a test charge is smooth and compactly supported strictly inside the infinite tube. The partial Fourier transform has a compactly supported transverse charge at each \(\zeta\). If \(kb<j_{0,1}\), the same-order Wronskian gives \((Y_0/J_0)'(x)=2/(\pi x J_0(x)^2)>0\). Thus the right side of (2) is at least \([-Y_0(kb)/J_0(kb)]\) times the imaginary channel form, with a strictly larger coefficient for \(0<|\zeta|<k\). The evanescent channel has nonnegative real form by the positive Fourier multiplier \(1/(|p|^2+\zeta^2-k^2)\), and has zero imaginary part. Integrate these inequalities with \(d\zeta/(2\pi)\). Plancherel gives the corresponding quadratic inequality for the three-dimensional charge, including a strictly positive surplus if its on-shell Fourier transform is nonzero away from \(\zeta=0,\pm k\).

For the physical surface charge, regularize in all spatial variables by a compact mollifier supported in radius \(\epsilon\). Its support lies inside the enlarged tube \(b+2\epsilon\). The local real layer energy converges because the mollified charges converge in \(H^{-1}\) and the real resolvent sends compactly supported \(H^{-1}\) continuously to \(H^1_{\rm loc}\). For instance split off the coercive Yukawa potential and use local elliptic regularity of the difference. The imaginary convergence also follows directly by uniform convergence of the charge's Fourier transform on the frequency sphere. Keep a compact propagating subband \(0<\delta<|\zeta|<k-\delta\) on which the physical column has positive \(L^2\) norm. Such a band exists since the column is a nonzero continuous function. The strict gap of the two Bessel coefficients is uniform on this subband and persists in the mollification limit. This retains strictness even if the physical wall touches the cylinder. At \(kb\ge j_{0,1}\) the stated bound holds immediately. The ratio \(Y_0/J_0\) increases from \(-\infty\) to \(+\infty\) on the indicated interval by its logarithmic origin behavior, first simple zero of \(J_0\), and Wronskian. Equation (1) now gives the claimed unique positive lower radius.

For the unit ball at \(k=1\), its one-plane forward phase is \(-\Re F(d)/\Im F(d)=1.3821428434434781688504708\) within \(1.8\,10^{-26}\). The Bessel root lies between **0.12755453313626** and **0.12755453313627**. This bound applies to every pose of every infinite cylinder and uses no other receiving direction. [Directed-interval calculation](soft-forward-cylinder-ball.py)

**What worked.** Every positive propagating axial channel obeys a common real/imaginary inequality on a narrow cross section. The compact physical source transfers that inequality directly to the forward scalar, even when the incident wave points along the tube. **Scope.** The forward value supplies a universal positive thickness obstruction. It does not reconstruct the obstacle or imply equality in the source-space sharpness example.
