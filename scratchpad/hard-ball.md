# Test the actual Neumann field, not just its eigenvalue

**Follow-up:** the [equatorial disk argument](hard-sphere-equator.md) removes
the inner-core hypothesis and reaches \(0<ka\le1\) against arbitrary rivals.

**One-wave result in 3D.** Let the data be those of a sound-hard ball
\(B_a(0)\) at \(0<ka\le 1/10\). Every matching sound-hard obstacle of
the class in the PDF is contained in \(B_a(0)\). If it also contains the
open concentric core \(B_{a/2}(0)\), it **equals** \(B_a(0)\). No upper
size, symmetry, convexity, or spectral simplicity of the competitor is
assumed. The center is used for stating the conclusion, not supplied as
extra measurement data. Translations give the corresponding centered result.

Thus any different hard rival would have to reach *inward past the
half-radius*, without protruding even a little outside the original ball.
This handles small smooth deformations, including nonsymmetric ones.
It does not exclude every possible inward rival.

The outer-containment part also holds at sufficiently low frequency for
any fixed 3D hard reference, not just a sphere; see the
[single-layer proof](low-frequency.md). The inward part below uses the
special continuation estimate for the sphere.

## 1. A sign condition on a hypothetical discrepancy

For equal data, let \(\Omega\) be a bounded discrepancy component as in
[the comparison argument](angular-obstruction.md). Test its weak Neumann
identity with the constant \(1\):
\[
                         \int_\Omega u\,dx=0 .
\]
Here \(u\) is the total field of the obstacle whose exterior contains
\(\Omega\). That note's collar cutoff justifies the test even at a rough
seam. In particular, \(\Re u>0\) throughout \(\Omega\) is impossible.
This condition uses the exterior continuation of the specified wave,
unlike the multiplicity obstruction.

## 2. Bounds for a hard ball, including *inside* its boundary

Scale to \(k=1\), write \(z=ka\) for the new ball radius and
\(\rho=|x|/z\). Use spherical Bessel functions and the outgoing
\(h_\ell=j_\ell+i y_\ell\). The scattered field is
\[
 s=\sum_{\ell\ge0}(2\ell+1)i^\ell c_\ell(z)h_\ell(z\rho)
                         P_\ell(\hat x\cdot d),\qquad
 c_\ell(z)=-j_\ell'(z)/h_\ell'(z).
\]
The positive finite sum for \(|x h_\ell(x)|^2\) in [the first-pattern
note](first-pattern.md) does double duty. Its highest inverse power is
\(x^{-2\ell}\), so for \(0<\rho\le1\),
\(|h_\ell(z\rho)|\le \rho^{-\ell-1}|h_\ell(z)|\); for \(\rho\ge1\)
the bound is \(\rho^{-1}|h_\ell(z)|\). Also logarithmic differentiation
gives \(|h_\ell'(z)|\ge |h_\ell(z)|/z\). The Poisson bound and
\(j_\ell'=\ell j_\ell/z-j_{\ell+1}\) give
\[
 (2\ell+1)z|j'_\ell(z)|
 \le \frac{z^\ell}{(2\ell-1)!!}
                 \left(\ell+\frac{z^2}{2\ell+3}\right).
\]
Taking \(|P_\ell|\le1\), \((2\ell-1)!!\ge\ell!\), and summing, for
every \(0<\eta\le1\) we get
\[
 \sup_{\rho\ge\eta}|s|
 \ \le\ \eta^{-1} e^{z/\eta}(z/\eta+z^2/3). \tag{1}
\]
This also proves convergence of the physical series on compact subsets
of the *punctured* space: its sum solves Helmholtz distributionally there
and hence analytically. No extension through the center is being used.

For controlling phase, only a slab is needed. At trial radius \(R=1\),
the [gradient certificate](hard-support.md) for these ball data obeys
\[
 \delta_A(1)\le
 z\sum_{\ell\ge0}(4\ell+3)(\ell+z^2/3)\frac{z^\ell}{\ell!}
 =z e^z(7z+5z^2+4z^3/3)<0.084,\qquad 0<z\le 1/10 .
\]
Indeed \(|h_\ell(1)|\le z|h_\ell(z)|\) and
\(|h_{\ell+1}(1)|\le(2\ell+2)|h_\ell(1)|\), as in that certificate.
Testing the support normals \(d,-d\) puts *all* competitors in
\(|x\cdot d|\le1\). The reference ball is there too. Both halfspaces
outside the slab lie in the common unbounded exterior.

On this slab the incident real part is at least \(\cos 1\). With
\(\eta=1/2,\ z\le1/10\), the right side of (1) is at most
\(2e^{1/5}(1/5+1/300)<0.497<\cos 1\). Thus
\[
        \Re(e^{ix\cdot d}+s)>0
        \quad\text{if } |x|\ge z/2\ \text{and } |x\cdot d|\le1 . \tag{2}
\]
The constants are conservative and explicit. In general (1) also
permits cores of relative radius \(C\sqrt{z}\) as \(z\downarrow0\)
for any fixed \(C>1/\sqrt{\cos 1}\).

## 3. Apply the comparison in the correct direction

If a competitor protrudes outside the ball, take the nonempty discrepancy
component in the exterior of the **ball** containing some of that protrusion.
It is in the slab and satisfies \(|x|>z\). Equation (2) contradicts the
zero-mean identity. This proves the outer containment with **no core
assumption**.

Now suppose a strictly smaller competitor contains \(B_{z/2}\). Its
exterior misses the center, so the ball's continued field agrees there
with the competitor's total field by connectedness and unique continuation
from infinity. Take a discrepancy component in the **competitor's**
exterior, inside \(B_z\). It satisfies \(|x|\ge z/2\), and (2) again
contradicts zero mean. This proves the claimed equality.

In particular the small 3D scaled, convex, necked pairs constructed in
[the spectral test](hard-support.md) are distinguished by a plane wave
when the inner graph contains this core, **even when** the gap has a
multiple Neumann eigenvalue at precisely the chosen frequency.

## Direct numerical check

`ball_compatibility.py` integrates the continued complex field over a
sphere minus a triaxial ellipsoid with relative semiaxes
\((0.90,0.75,0.60)\), at \(ka=0.1,\ d=(2,-1,3)/\sqrt{14}\). It refines
both the harmonic cutoff and the volume quadrature, checking the latter
against the exact volume. The computed mean is a diagnostic; the uniform
bound (2), not a sampled minimum, proves exclusion.

**Worked:** the refined volume mean is \(0.9946631081-0.0003296567i\),
whereas a matching inner obstacle would require exactly zero. **What
failed:** the same sign majorant grows as the excluded core shrinks; it
does not establish positivity down to the point singularity.
