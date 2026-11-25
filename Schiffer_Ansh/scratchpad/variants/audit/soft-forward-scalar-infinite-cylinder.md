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

For the unit ball at \(k=1\), its one-plane forward phase is \(-\Re F(d)/\Im F(d)=1.3821428434434781688504708\) within \(1.8\,10^{-26}\). The Bessel root lies between **0.12755453313626** and **0.12755453313627**. This bound applies to every pose of every infinite cylinder and uses no other receiving direction. [Directed-interval calculation](../../soft-forward-cylinder-ball.py)

Six additional real intensity moments optionally strengthen the bound for all axes. Let \(S=\int |F|^2\) and \(M=\int\omega\omega^{\mathsf T}|F(\omega)|^2\,d\omega\). For a proposed axis \(e\), the imaginary-channel spectral measure is proportional to \(|F(\omega)|^2d\omega\), with \(\zeta=k e\cdot\omega\). This follows by the plane-wave expression of each two-dimensional imaginary kernel and \(d\omega=d\zeta\,d\phi/k\). Since \(|J_0(v)|\le1\), integrating the Wronskian shows
\[
 \frac{Y_0(x)}{J_0(x)}-\frac{Y_0(x\sqrt{1-u^2})}{J_0(x\sqrt{1-u^2})}
     \ge -\frac1\pi\log(1-u^2).
\]
Consequently Jensen's inequality for \(u=e\cdot\omega\) improves the required lower ratio \(Y_0(kb)/J_0(kb)\) by at least \(-\pi^{-1}\log(1-e^{\mathsf T}Me/S)\). Replacing the quadratic form by \(\lambda_{\min}(M)\) makes this improved condition independent of axis. For the same ball data the directed lower bound for \(\lambda_{\min}(M)/S\) exceeds \(0.30522227\), and the improved all-poses tube radius exceeds **\(0.15275701\)**. The complex forward value alone still gives the first number.

## Experiment 4. Exact physical counterfamilies for individual real forward measurements

Fix \(k>0\) and any prescribed plane-wave direction \(d\). For each \(A>0\), there are smooth, compact sound-soft obstacles in cylinders of radii tending to zero whose **real forward amplitude equals \(-A\)** for every member. There are separate such families with **forward modulus exactly \(A\)**, and, for each \(B>0\), with **imaginary forward amplitude exactly \(B\)**. The last case fixes the total scattering cross section by the optical theorem. The experiments use the same incidence throughout. The full complex value is allowed to change in these constructions.

Put \(N\) balls of a common radius \(a\) on a fixed straight line, with adjacent center separation \(L\). Let \(F_a^{\rm ball}\) be the centered single-ball forward value. The spherical partial-wave formula yields
\[
 F_a^{\rm ball}=-a+ika^2+O_k(a^3)\quad (a\downarrow0).
\]
The monopole supplies the two displayed terms and the sum of the higher partial waves starts at order \(a^3\); this also follows from the real spherical Bessel small-argument bounds in the [unit-ball calculation](../../prolate-forward-waist-ball.py).

For fixed \(N\) and a compact radius interval \(J\subset(0,\infty)\), the array forward value satisfies
\[
 \sup_{a\in J}|F_{N,L,a}(d)-N F_a^{\rm ball}|\longrightarrow0\qquad(L\to\infty).
\]
To see the uniformity, pull every boundary to the unit sphere and let \(W_i[g_i]\) be the outgoing isolated-ball Dirichlet lift. Its boundary-to-far map and Cauchy traces are bounded uniformly over \(a\in J\) by continuity of the smooth family of exterior Dirichlet problems. The cross operator sending \(g_j\) to \(W_j[g_j]|_{\partial B_i}\) has \(H^{1/2}\)-to-\(H^{1/2}\) norm \(O_{J,k}(L^{-1})\) for \(i\ne j\). In the Green representation both source and target derivatives of the off-diagonal kernels up to each fixed order satisfy this bound, while the paired boundary traces have the preceding uniform Sobolev bounds. The block equation for the \(g_i\) has diagonal identity and off-diagonal sum norm \(O_{N,J,k}(L^{-1})\). Its Neumann inverse converges uniformly to the identity. The sum of the isolated lifts with those corrected data solves the physical exterior problem by outgoing uniqueness. At the forward receiver the isolated incident translation factor \(e^{ikd\cdot c_i}\) cancels \(e^{-ikd\cdot c_i}\); the small correction remains uniformly small under the far maps. Continuity in \(a\) follows from the same block equation. Uniformity is used only at **fixed \(N,J\)**. A new sufficiently large \(L_N\) is selected at each \(N\).

For the real or modulus target take \(J_N=[A/(2N),2A/N]\). Uniformly on \(J_N\), \(N F_a^{\rm ball}=-Na+O(N^{-1})\), so the chosen measurement brackets the target with a fixed strict margin at the two endpoints. Choose \(L_N\) large enough that the interaction error tends to zero. The intermediate value theorem yields an exact radius \(a_N\in J_N\) for each sufficiently large \(N\). For the imaginary target take \(J_N=[\tfrac12\sqrt{B/(kN)},\,2\sqrt{B/(kN)}]\). Then \(N\Im F_a^{\rm ball}=Nk a^2+O_k(Na^3)\), with uniform error tending to zero, so the endpoint limits are \(B/4\) and \(4B\) and the same argument applies. In all cases the entire obstacle fits in a cylinder of radius \(\max J_N\to0\); the unbounded axial span is permitted.

The examples can also be made **connected**. For each fixed \(N,L_N\), join neighboring balls along their common central line by smooth solid tubes of radius \(\delta\). The construction can depend continuously on \(a\in J_N\): on the facing ball hemispheres smoothly replace the spherical profile squared \(a^2-(z-c_i)^2\) by its regularized maximum with \(\delta^2\), agreeing exactly with the maximum whenever its arguments differ by more than \(\delta^2/4\). Keep the outermost free caps and poles unchanged. This gives a smooth body enclosing the balls and connecting segments, inside an \(O(\delta)\)-neighborhood of their union, with maximum radius \(a\) when \(\delta\ll\min J_N\). At fixed \(a,N,L_N\), its exterior Dirichlet fields and far fields converge as \(\delta\downarrow0\) to the disconnected balls' fields. Indeed each of the finitely many finite line segments has zero Newton capacity in three dimensions (use a cylindrical logarithmic cutoff with rounded ends). The connected approximants are squeezed between this compact union and its shrinking parallel neighborhoods, so the zero-trace \(H^1\) exterior spaces converge in the Mosco sense to those for the balls. The usual truncated exterior problem with outgoing spherical Dirichlet-to-Neumann boundary gives solution convergence by compactness of the embedding in \(L^2\), uniform Gårding inequality, and outgoing uniqueness of the connected limiting exterior. Equivalently in the recovery half of the space convergence approximate test functions by smooth functions supported away from both the limiting balls and the polar segments; in the weak half use zero extension across each fixed ball. Only the two already-strictly-bracketing endpoint shapes require this \(\delta\)-limit. Choose a single \(\delta_N>0\) preserving both endpoint signs, then vary \(a\) continuously in the connected smooth family and apply the intermediate value theorem once more.

The **sign** of a single real quadrature matters. If \(g=u\Re F(d)+v\Im F(d)\) is specified, \(u\ne0\), and \(g/u\ge0\), positivity of \(\Im F(d)\) implies \(\Re F(d)/\Im F(d)\ge-v/u\). Thus \(kb\) must exceed the unique root of \(Y_0(x)/J_0(x)=-v/u\) on \((0,j_{0,1})\). In particular knowing just \(\Re F(d)\ge0\) forces \(kb>y_{0,1}\), the first positive zero of \(Y_0\). Conversely every fixed \(g\) with \(g/u<0\) is realizable by configurations of shrinking tube radius by the construction above, taking \(A=-g/u\) and using the endpoints \(A/(2N),2A/N\). This conditional sign result makes no assertion that every prescribed positive quadrature value itself is attained by a solid.

**What worked.** Every propagating axial channel obeys a common real/imaginary inequality on a narrow cross section. The compact physical charge transfers it directly to the forward scalar, even for axial incidence. In contrast, increasingly distant small balls allow either real quadrature or the modulus to be fixed exactly while the tube radius tends to zero. **Scope.** The complex forward value supplies a universal positive thickness obstruction. It does not reconstruct the obstacle or imply equality in the source-space sharpness example.
