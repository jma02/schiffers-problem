# An exterior collar test that subtracts the known obstacle

Let a planar admissible sound-soft solid \(D\) be contained in a closed disk of radius \(10/k\). If the missing area is at most \(1/(400k^2)\), then **every admissible rival for one prescribed traveling plane wave is contained in \(D\)**. The location, size and number of components of the rival are unrestricted. If every connected wall component of \(D\) has a nonanalytic point, that wave identifies \(D\) uniquely. In particular one nonanalytic point suffices for a Jordan solid. All statements hold for each individual direction.

The previous radius-three numerical result proved full uniqueness there by also counting modes inside the material. At radius ten the present exterior estimate allows the native material to have many low modes. Containment and exclusion of buried obstacles require separate arguments. Qualitative marked inward-volume neighborhoods were already established on every bounded frequency band. The tolerance above is explicit. [Radius-three estimate](167-disk-fill.md) · [Earlier inward-volume and marking theorem](../one-isolated-finite-regularity-mark.md) · [Interval verifier](174-native-collar.py)

## Which part of a common enclosure to count

Let \(D\) be a verified closed solid in any dimension, and suppose a bounded open enclosure \(P\) with connected exterior contains the materials of all matching candidates in its closure. For example, measured support contacts bound the convex hull, and contact-free far half-spaces give a polyhedral \(P\). Use a Lipschitz or convex enclosure so its closed complement of the outside is \(\bar P\). If
\[
                     \lambda_3^D(P\setminus D)>k^2,                    \tag{1}
\]
every matching candidate is contained in \(D\). In particular (1) excludes both strictly enclosing and unordered rivals. No part of \(D\) has to have been proved common to all candidates.

Indeed, if \(K\not\subset D\), regular closedness gives a material ball of \(K\) in \(E_D=\mathbb R^n\setminus D\). Let \(G\) be the unbounded common exterior of \(D,K\), and let \(C\) be the component of \(E_D\setminus\bar G\) containing the ball. It is bounded and lies in \(P\setminus D\). Its native total is zero on its frontier, either by the native wall condition or by equality on \(G\) at a rival wall. The two real quadratures belong to \(H^1_0(C)\) by level truncation and are independent by traveling incidence at infinity and continuation. The simple ground state of the connected component lies strictly lower. Thus \(\lambda_3(C)\le k^2\), contradicting (1). The same proof removes any additional open source-free set reached from infinity through verified nonzero native pressure, since first contact with a rival would require zero pressure. A strictly contained rival has no material ball in the native fluid. [Discrepancy proof](../../Schiffer_Ansh/scratchpad/soft-hollow-enclosure-spectral-count.md) · [Supporting-contact enclosures](172-walls.md)

Here is one diameter-independent way to evaluate (1) for a convex \(C^2\) native solid. Suppose the enclosure fits in its outer parallel body of width \(h\). The first Dirichlet eigenvalue of this exterior layer is at least \(j_{0,1}^2/h^2\) in all dimensions \(n\ge2\). In outward normal coordinates the volume Jacobian is \(\prod_i(1+t\kappa_i)\), a nonnegative linear combination of \(t^j\), \(0\le j\le n-1\). Drop the nonnegative tangential energy. For the constant weight use the Dirichlet interval inequality with both ends zero, giving \(\pi^2/h^2\). For \(j\ge1\) regard the fiber as a radial trial on the \((j+1)\)-dimensional ball of radius \(h\). Each such ball lies in a product of a two-dimensional radius-\(h\) disk and Euclidean space, so slice integration gives the claimed constant. Apply the argument to compactly supported smooth trials and pass to the closure. In the plane the small concentric inner-disk limit approaches the stated lower bound, since a point has zero Dirichlet capacity.

In the plane, if all native curvatures are at most \(1/\rho\), the same layer also has
\[
                   \lambda_1\ \ge\ \pi^2/h^2-1/(4\rho^2).              \tag{2}
\]
Conjugating the fiber trial by \(\sqrt{1+t\kappa}\) gives the ordinary interval energy with potential \(-\kappa^2/[4(1+t\kappa)^2]\). Both endpoint values vanish. This gives a usable thickness approaching \(\pi/k\) for curvature radii large in wavelength units. The needed upper enclosure can come from any valid support test on the measured column. These bounds concern the enclosure of the fiber relative to the verified native solid.

## A Robin estimate when only native material area is known

Set \(a>0\), \(D\subset\bar B_a\), \(m=|B_a\setminus D|\), and \(P=B_{a+h}\). Convexity of \(D\) is unnecessary. With \(C_0=17/(\pi j_{0,1}^2)\), assume \(32C_0m<a^2\) and put
\[
 d_m=\frac{3C_0m}{1-32C_0m/a^2},\qquad s_m=2d_m/a+2\sqrt{d_m},\qquad
 L_m=\frac{1-k^2d_m}{s_m}.
\]
Assume \(m>0\) and \(k^2d_m<1\). A sufficient test for (1) is
\[
             \frac{\pi^2}{[h+(L_m+1/(2a))^{-1}]^2}
                  -\frac{1}{4a^2}>k^2.                                \tag{3}
\]
For \(m=0\) use (2) on the circular annulus. The quantity on the left of (3) bounds the auxiliary Robin annular eigenvalue at the specified \(k\).

Take any trial \(u\in H^1_0(P\setminus D)\), extended by zero through \(D\). Write \(M_i,E_i\) for its squared norm and gradient integral in \(B_a\), and \(g\) for its trace at \(a\). The inversion extension and Faber–Krahn inequality in note 167 apply to arbitrary such functions and give \(M_i\le d_m E_i\), \(\|g\|_2^2\le s_m E_i\). Therefore \(E_i-k^2M_i\ge L_m\|g\|_2^2\). For a smooth trial in the exterior collar set \(v(r,\theta)=\sqrt r\,u(r,\theta)\). Its radial integral per angle is
\[
 \int_a^{a+h}r|u_r|^2dr
   =\int_a^{a+h}\!\left(|v_r|^2-\frac{|v|^2}{4r^2}\right)dr
       +\frac{|v(a)|^2}{2a}.
\]
The inner rim energy contributes another \(L_m|v(a)|^2\). Put \(b=(L_m+1/(2a))^{-1}\) and extend \(v\) linearly from zero at \(a-b\) to its value at \(a\). The additional one-dimensional energy is precisely \(|v(a)|^2/b\). Dirichlet Poincaré on the length-\(h+b\) interval, dropping its extra mass and bounding the potential below, gives (3) as a lower bound for the annular Rayleigh quotient including the inner penalty. Density and angular integration give positivity of the full Helmholtz quadratic form on every trial with positive annular mass. Trials supported in the inner disk alone have positive form by \(k^2d_m<1\). Bounded-domain compactness now gives \(\lambda_1(P\setminus D)>k^2\). For a fixed allowed \(kh<\pi\), (3) accepts a positive \(k^2m\) uniformly as \(ka\to\infty\), conditional on obtaining that outer enclosure. [Inversion and inner trace estimates](167-disk-fill.md)

## Explicit example at electrical radius ten

Scale to \(k=1\), let \(a=10\), \(h=5/2\), and \(m\le1/400\). The comparison disk total \(U_a\) satisfies \(|U_a|>1/160\) on \(r\ge25/2\). The verifier computes the far scattered bound \(<15/16\) on \(r\ge160\). Between \(25/2\) and \(160\) it uses the fixed radius and the outward-rounded pressure-and-derivative estimates in the existing disk verifier. Angular reflection symmetry reduces the reference computation to \([0,\pi]\), and simultaneous rotation covers every illumination. There are 155,050 tested polar boxes. For the orders above 20 in the pressure Taylor estimate the ratio of consecutive factorial terms times even a quadratic order factor is bounded by \((5/(n+1))((n+1)/n)^2<1/2\) for \(n\ge21\). Thus the original twofold geometric tail majorant still applies at this larger disk. [Disk interval arithmetic and Taylor bounds](../soft_disk_cert.py)

Write \(H_n=H_n^{(1)}\). The two positive series in the uniform exterior perturbation bound of note 167 have product
\[
   \frac1{(\pi a)^2}\left(\sum_{n\in\mathbb Z}\frac1{|H_{|n|}(a)|}\right)
         \left(\sum_{n\in\mathbb Z}\frac{|H_{|n|}(a+h)|}{|H_{|n|}(a)|}\right)
       <1.80751.
\]
The verifier encloses orders through 64. Above order 64 the two next-term ratios are bounded by \(u=(128/a-1)^{-1}<1\) and \(v=(128/(a+h)+1)u<1\), by the adjacent-order recurrence and increase of Hankel modulus with order. The total pressure error bound is this product times \(m(1+2\sqrt{d_m}/a)^2/(1-d_m)\). With the conservative \(C_0<9/8\) the error is below \(0.004727<1/160\), while the Robin collar bound (3) exceeds \(1.366\). Both estimates hold for all smaller missing areas by monotonicity. The physical field therefore has no zeros outside the guard. Any rival leaving the guard would have a first wall contact there along an inward ray from infinity, where both fields agree. This proves the common enclosure and hence containment by (3).

For the final uniqueness claim, same-side contact of nested walls propagates to their full component. A native wall component missed by the contained rival lies in its open exterior, where its analytic field supplies a nontrivial real Helmholtz quadrature vanishing on that wall. A planar \(C^1\) graph in such a nodal set is analytic, including at critical zeros by the distinct tangent lines of the harmonic leading term. A nonanalytic point on each wall component excludes every omission. There is no assumption on rival wall analyticity. For a fully analytic native wall the collar result still proves containment and leaves the strictly buried case to an independent test. [Nested contacts and planar nodal branches](../one-isolated-finite-regularity-mark.md)

## A terminating search for a positive tolerance at any specified disk size

The protection argument also yields a computable positive missing-area tolerance at every specified computable \(ka>0\), even if uniform nonvanishing beyond a selected guard cannot be certified. In scaled units choose a large rational \(F>a\) with disk scattered modulus \(<1/2\) on \(r\ge F\), using the absolutely convergent outgoing series and radial Hankel monotonicity. Enumerate a smaller positive rational stand-off \(g\), a positive rational pressure margin \(\eta<1/2\), and finite covers by rational closed rectangles in \(r>a+g\). Retain rectangles with a certified disk pressure greater in modulus than \(\eta\), connected by overlapping such rectangles to the region \(r\ge F\). If the area in \(B_F\setminus B_a\) outside these protected rectangles is below half the Faber–Krahn disk area \(\pi j_{0,1}^2\), reduce positive rational \(m\) until the note 167 pressure error at \(a+g\) is below \(\eta\) and \(m<\pi j_{0,1}^2/2\). The resulting \(m\) is certified for every direction. Indeed each selected path remains in the native nonzero set, so a protruding rival would force a native discrepancy of area strictly below the Faber–Krahn minimum. Bounds on rectangle unions, circles and Bessel series can be refined at arbitrary precision, and every comparison used for acceptance is strict.

Such a finite certificate exists. The disk's exterior nonzero set is connected at every positive frequency and its complement in the fluid has area zero. Each nonzero point has a compact path of positive pressure and wall clearance to the far region. Finitely many compact rectangles with these paths protect all but less than half a Faber–Krahn disk area in the bounded search region, by inner regularity and a finite subcover. Choose a common smaller positive stand-off and margin after selecting the finite paths. On each certified compact cover the Hankel expansion and its derivatives have effective uniform geometric order tails, and the perturbation estimate tends to zero with \(m\). Dovetailing rectangle, stand-off and error precisions therefore terminates. This argument does not supply one size-independent missing-area constant for the physical propagation step. [Disk exterior zero-set theorem](../../Schiffer_Ansh/scratchpad/soft-disk-angular-fibers.md) · [Qualitative protected-path argument](../../Schiffer_Ansh/scratchpad/soft-compact-band-exterior-access.md)
