# One measured monopole controls missing hard volume

Use the three-dimensional convention \(U_J=I+e^{ikr}F_J(\omega,d)/r+O(r^{-2})\), \(I=e^{ikd\cdot x}\), and normals pointing from each obstacle into its fluid. Take one prescribed plane wave. In §§1–3 the reference is the sound-hard ball \(D=B_R(c)\), and the unknown \(K\subset D\) has only sound-hard walls. The number of connected components plays no role in the identities.

## 1. Exactly one angular mean

Define the measured scalar and its calibration by
\[
 m=\frac1{4\pi}\int_{S^2} e^{ik\omega\cdot c}
                 (F_K-F_D)(\omega,d)\,d\omega,\qquad
 M=\frac{4\pi(1-ikR)e^{ikR}}{k^2}\,m .
\]
Then
\[
                         M=\int_{D\setminus K}U_K(x)\,dx . \tag{1}
\]
Indeed the spherical mean about \(c\) of the outgoing difference \(w=U_K-U_D\) is \(m e^{ikr}/r\) at radius \(r\ge R\). Its derivative integrated over \(\partial D\) equals \(4\pi(ikR-1)e^{ikR}m\). The outer reference conormal is zero. The divergence theorem in the shell, where \(U_K\) solves Helmholtz and has zero inner conormal, therefore gives (1). Contacts are allowed by integrating the distributional divergence of the zero-extended *gradient* of \(U_K\) on \(D\); its inner wall flux measure is zero. Equivalently enlarge the test radius and let it decrease to \(R\), retaining the known scattered difference and the reference's zero limiting conormal. This proves (1) even when a positive-area portion of the walls coincides.

For any other known hard outer shape \(D\), the same moment is \(-k^{-2}\int_{\partial D}\partial_\nu w\), computable by Cauchy continuation of the measured column to its known reference wall. This computation need not be a bounded observable on noisy angular data; the sphere formula is a bounded angular integral. If the inner obstacle has a soft part \(\Gamma_K^s\), the measured value instead equals \(\int_{D\setminus K}U_K-k^{-2}\int_{\Gamma_K^s}\partial_\nu U_K\) for strictly enclosed walls.

## 2. A quantitative missing-volume test from one real quadrature

Suppose \(K\) is star-shaped about \(c\), \(t=kR\le5/8\). Then
\[
 .00532\,|D\setminus K|\le\Re(e^{-ikd\cdot c}M)
               \le 1.824\,|D\setminus K| . \tag{2}
\]
The [fixed-sphere hard trace estimate](hard-enclosing-radius-certificate.md) bounds the scattered field on radius \(L=8R/5\) by .534334 and the centered real total field from below there by .005321. To carry the actual lower constant through the shell, use the constant .005321 as a subsolution of \(-\Delta-k^2\) with zero inner conormal. The mixed comparison principle holds because the positive decreasing radial \(p(r)=j_0(kr)\) solves the equation and has nonnegative fluid-outward derivative at the star-shaped hard wall. The associated ground-state identity is strictly positive on nonzero tests vanishing on the outer sphere. For the upper bound use \((1+.534334)p(r)/p(L)\) as a supersolution with nonnegative fluid-outward conormal. Since \(kL\le1\) and \(j_0(1)=\sin(1)\), its maximum is below 1.824. The same upper argument for every rotated real phase bounds \(|U_K|\) by 1.824. Integrating gives (2); the explicit constants do not depend on the inner shape, its curvature or clearance.

If \(K\) is star-shaped about an unknown point \(p\in K\), take \(2R\) as the radius of a ball centered at \(p\) enclosing \(D\). The same proof gives
\[
 .00532\,|D\setminus K|\le |M|\le1.824\,|D\setminus K|,
 \qquad kR\le5/16.
\]
This includes every smooth convex inner obstacle with any translation in \(D\). A vanishing monopole difference is excluded outright for proper nesting in these classes, whatever the other angular coefficients do.

There is also a data-dependent test without requiring a priori small scattered fields. If for some measured phase \(\theta\) the native boundary reading satisfies \(\Re(e^{-i\theta}U_K)\ge b>0\) on \(\partial D\), then \(\Re(e^{-i\theta}M)\ge b|D\setminus K|\) whenever the shell's first Dirichlet-outer, Neumann-inner eigenvalue exceeds \(k^2\), by the same constant subsolution. For centered star-shaped \(K\), \(j_0(kr)>0\) through \(R\) proves this gap for \(kR<\pi\). For up to three convex hard components in arbitrary positions, the [convex slicing inequality](weak-hard-against-soft.md) gives the gap when \(kR<\pi/4\). Hence a violation of this volume or sign bound forces either a lower shell eigenvalue or failure of the tested inner label/geometry prior. Knowledge of the boundary-sector bound uses the original column or a separate a priori estimate.

**What worked.** Averaging the data of one plane wave selects the radial outgoing mode on the *receiver* side. The exact homogeneous Neumann condition removes all unknown inner boundary loads when testing against the constant. The normalization tends to a real physical volume increment even though the native far field itself vanishes to second order in frequency.

## 3. Uniform relative quadratic accuracy at small size

Under the common star-center hypothesis in §2,
\[
 \left|\Re(e^{-ikd\cdot c}M)-|D\setminus K|\right|
                 \le 242 (kR)^2 |D\setminus K|\qquad (0< kR\le1/20). \tag{3}
\]
Here is a direct analytic bound uniform even for oscillatory star-shaped walls. Recenter, normalize the plane phase and scale \(R\) to one. First use obstacles strictly inside this sphere. On \(B_1\setminus K\), define the static energy
\[
 \|v\|_X^2=(4\pi)^{-1}\int|\nabla v|^2+
                  \sum_{lm}(l+1)|v_{lm}(1)|^2
\]
using harmonics orthonormal for normalized area. The star-shaped ground-state calculation with \(j_0(\pi r/2)\) in the referenced trace estimate gives \((4\pi)^{-1}\int |v|^2\le 4\|v\|_X^2/\pi^2\).
For complex scaled wavenumber \(|z|\le r=.3\), the outgoing correction to static sphere DtN has multipliers \(d_0=iz,\ d_l=z^2/(2l-1-d_{l-1})\), all of modulus at most \(r\). Thus the analytic truncated operator differs from the static Riesz map by norm at most \(r+4r^2/\pi^2\). Its boundary input \(g=(\partial_r-\Lambda_z) I\) has \(\|g\|_\infty<3.45\), since its Legendre-majorant terms are bounded by \(e^r(2l+1)r^l/\prod_{j=1}^l(2j-1-r)\) as in the [sphere guard calculation](ordered-capacity-spherical-guard.md). In particular \(\|U(z)\|_X\le3.45/(1-r-4r^2/\pi^2)<5.21\) and the scattered boundary \(L^2\) norm is \(<5.21+e^r<6.57\).

At radius 2 each continued scattered harmonic has relative multiplier \(2^{-l-1}e^{iz}P_l^{\rm H}(2z)/P_l^{\rm H}(z)\), with \(P_l^{\rm H}(0)=1\) and normalized Hankel polynomial coefficients of absolute value \(\le1/j!\) at degree \(j\). Thus its modulus is bounded by \(2^{-l-1}e^{3r}/(2-e^r)\). The addition theorem and \(\sum_{l\ge0}(2l+1)2^{-2l-2}=5/9\) bound \(|U(z,2\omega)|\) by \(e^{2r}+6.57(\sqrt5/3)e^{3r}/(2-e^r)<21\). The map is analytic on this disk and at \(z=0\) gives the constant one. Frequency conjugation makes all odd Taylor coefficients imaginary. Consequently for real \(t\le.05\),
\[
 |\Re U(t,2\omega)-1|\le21t^2/(.3^2-t^2)\le240t^2 .
\]
The same constant lower subsolution and the upper comparison by \(j_0(tr)/j_0(2t)\) transfer this to \(1-240t^2\le\Re U\le1+242t^2\) throughout the physical shell, using \(j_0(2t)\ge1-2t^2/3\). Enlarging the artificial scale slightly before taking a limit handles wall contact with the unit sphere. Keeping \(t\) in the Cauchy denominator until that limit gives both displayed endpoints.

For two arbitrary known-or-unknown hard shapes \(K,D\) star-shaped about the same center in \(B=B_R(c)\), form the same calibrated mean \(M_{KD}\) of \(F_K-F_D\). Subtracting the two estimates with mathematical ball reference cancels its response exactly and gives
\[
 \left|\Re(e^{-ikd\cdot c}M_{KD})-(|D|-|K|)\right|
 \le242(kR)^2(|B\setminus K|+|B\setminus D|).
\]
This consequence allows nonnested shapes. In a nested pair it distinguishes any volume gap larger than the explicit right side, and its relative error is small if the outer body nearly fills its guard on the scale of the missing volume.

**What worked.** The static Neumann ground-state estimate controls the complex-frequency solution on a free sphere, and conjugation cancels the linear error in the single calibrated real reading. The proof controls relative error even if the missing volume is arbitrarily small. The numerical coefficient 242 is an explicit bound; its optimum has not been determined.

The [interval checker](check-hard-monopole-volume.py) gives a complex guard bound \(20.290141\). On exact concentric balls it encloses the measured-to-physical volume ratio in \((.9987770793,.9987770794)\) for \(kR=.05,\ a/R=.99\), and in \((.9398586019,.9398586020)\) for \(kR=.625,\ a/R=.5\).

**Physical sharpness and a high-frequency collision.** At a concentric hard inner ball of radius \(a<R\), the mean of its centered physical field in the shell at radius \(r\) equals \(j_0(kr)-[j_0'(ka)/h_0'(ka)]h_0(kr)\). Its real part starts with \(1-k^2[r^2/6+a^3/(3r)]+O(k^4)\) at fixed radii. Thus a uniform \(o((kR)^2)\) relative volume error in (3) is impossible; as \(a\uparrow R\) the necessary second-order constant tends to \(1/2\). The complex monopole of any centered ball is a fixed nonzero multiple of \(j_1(ka)/h_1(ka)\), since \(j_0'=-j_1,\ h_0'=-h_1\). Two radii give exactly the same complex monopole precisely when \(x-\arctan x\) differs by an integer multiple of \(\pi\) at their scaled radii. Indeed \(h_1(x)=-(x+i)e^{ix}/x^2\) and \(j_1/h_1=(1+\bar h_1/h_1)/2\). This phase is strictly increasing; consequently the monopole alone distinguishes all positive concentric radii up through the first positive root \(x_1\) of \(\tan x=x\). For every outer \(kR>x_1\), an exact smaller positive concentric radius has its same complex monopole. This gives a physical high-frequency counterexample to unrestricted one-monopole recovery even with perfectly smooth convex walls.

## 4. What the calibrated dipole energy itself measures

For strictly nested smooth obstacles, allow both bodies to have components labeled hard or soft. Extend their total fields by zero in the respective solids. Define a source distribution by its action on smooth probes,
\[
 \sigma_J(\phi)=\int_{\Gamma_J^s}q_J\phi
                    -\int_{\Gamma_J^h}U_J\,\partial_\nu\phi,\qquad
 q_J=\partial_\nu U_J .
\]
Then \(\widetilde U_J=I-G_k*\sigma_J\) and \(F_J=-\sigma_J(e^{-ik\omega\cdot x})/(4\pi)\). Put \(\delta=\sigma_D-\sigma_K,\ \Delta=F_D-F_K\). The trace action \(\overline\delta(G_k*\delta)\) uses the single-layer value on soft walls and the double-layer normal derivative on hard walls; these particular traces are continuous from both sides. Convolution with another disjoint wall causes no singularity. The relative optical identity reads
\[
 P=-4\pi\Delta(d)+2ik\int_{S^2}\Delta\,\overline{F_D}\,d\omega
 =\overline\delta(G_k*\delta)
 =\int_{\Gamma_D^s}\bar q_D U_K-\int_{\Gamma_D^h}\overline{U_D}\partial_\nu U_K .
 \tag{4}
\]
Indeed \(G_k*\delta=\widetilde U_K-\widetilde U_D\), whose selected traces vanish on the inner walls. On every soft test wall \(G_k*\sigma_D=I\), and on every hard test wall its normal derivative agrees with \(\partial_\nu I\). For the outer wall these equalities use precisely its imposed physical condition, and on every inner wall they hold since the outer field was extended by zero. Reciprocity of the symmetric single/double-layer pairing and \(\Im G_k(x)=k(4\pi)^{-2}\int e^{ik\omega\cdot x}\,d\omega\) now give the same complex statistic as in the [soft calculation](calibrated-capacity-pressure-difference.md). In particular \(\Im P=k\|\Delta\|_2^2\). The hypersingular diagonal in (4) is a trace-duality action. The raw static dipole distribution generally has infinite whole-space Newton energy.

For a hard outer sphere, pure hard inner \(K\), and \(\Omega=D\setminus K\) connected, let \(w=U_K-U_D\), \(\Lambda^{\rm out}\) the outgoing sphere DtN and \(T=-\Re\langle w,\Lambda^{\rm out}w\rangle_{\partial D}\). All data determining \(T\) are on the same measured difference column and \(T\ge0\) by the decreasing modulus of each spherical Hankel function; its evaluation by inward radial continuation can amplify high-mode errors. If the first nonconstant Neumann eigenvalue \(\lambda_2^N(\Omega)\ge k^2\), then
\[
 -\Re P + k^2|M|^2/|\Omega|
 \ \ge\ T+(\lambda_2^N(\Omega)-k^2)\,
                  \|U_K-M/|\Omega|\|_{L^2(\Omega)}^2 . \tag{5}
\]
In fact \(-\Re P-T=\int_\Omega(|\nabla U_K|^2-k^2|U_K|^2)\) by (4), the hard wall traces and Green's identity. Subtract the measured complex mean (1) before applying the Neumann gap. For inner mixed labels the same energy equality holds, and if the shell with Neumann outer wall and Dirichlet restriction on its soft inner wall has first eigenvalue \(\lambda_1^{\rm mix}>k^2\), it gives the strict uncorrected sign \(-\Re P>T\). These thresholds refer to different spectral problems from the Dirichlet-outer positivity test of §2.

**Where the uncorrected sign fails.** For any sufficiently small fixed \(t=kR>0\), the outer sphere admits strictly nested strictly convex smooth hard perturbations \(K\) with \(\Re P>0\), others with \(\Re P<0\), and still others with \(\Re P=0\). The sphere wall's physical trace is \(1+(3/2)it(d\cdot\nu)+O(t^2)\) in \(C^1(S^2)\), by the regular incident dipole plus its decaying exterior Neumann correction \( (d\cdot x)/(2|x|^3)\) at first order. The shape derivative on moving the inner wall inward with speed \(h>0\) gives
\[
 \Re P=\epsilon\int_{\partial D}h\big(k^2|U_D|^2-
                         |\nabla_\Gamma U_D|^2\big)\,dS+o(\epsilon).
\]
This sign follows by differentiating the hard conormal and applying tangential integration by parts in (4). The integrand divided by \(k^2\) converges uniformly to \(1-(9/4)[1-(d\cdot\nu)^2]\), which is positive at a pole and negative at the equator. Analytic positive speeds concentrated at the respective points select either sign. At sufficiently small fixed positive displacement the two inward perturbations retain convexity; interpolation of the two positive speeds preserves strict nesting and convexity and yields the exact zero by continuity. Every shape remains a genuine one-wave scatterer. The monopole in (2) still distinguishes it from the reference. Thus replacing the soft monopole by a dipole in its self-energy preserves the measured identity but loses a uniform sign, even arbitrarily deep in the Rayleigh regime.
