# A centered far field characterizes a sound-soft ball in every dimension

Fix a center \(c\), one incident traveling plane wave, and \(k>0\). In coordinates centered at \(c\), write the scattered far field of any bounded admissible nonempty sound-soft obstacle in an orthonormal spherical harmonic basis. In dimension two this is the Fourier expansion on the circle. The obstacle is a ball centered at \(c\) if and only if for some finite \(M\)

\[
 |F_{nm}|\le M^{n+1}/(n!)^2 \qquad (n\ge0,\ \text{all }m).
\]

This combines the meridian-plane argument in [the odd-dimensional proof](angular-decay-characterizes-ball.md) with the log-radius angular traces in [the all-dimensional soft-ball proof](soft-disk-angular-fibers.md). Here is how the two angular sheets and arbitrary boundary geometry enter the extension.

## Experiment 1. Descend the angular estimates to one complex plane

Translate, scale and rephase so that \(c=0,k=1\). For a unit vector \(v\perp d\) use directions \(bd+uv\) on the complex conic \(b^2+u^2=1\), and use \(\ell=\log r\) on the radial cover. Each normalized spherical harmonic of degree \(n\) restricted to the real circle is a trigonometric polynomial of degree at most \(n\). Its Fourier coefficients are polynomially bounded in \(n+1\) by the addition theorem. Since both roots of \(z^2-2bz+1=0\) have modulus at most \(2(1+|b|)\) and are mutual inverses, each restriction on either sheet is bounded by \(C^{n+1}(1+|b|)^n\), uniformly in \(v\).

The coefficient multiplying the radial outgoing Hankel wave in each degree equals its far-field coefficient up to a phase and a fixed normalization in dimension and wavenumber. One factorial in the hypothesis absorbs the uniform Hankel bound from Experiment 1 of the log-radius proof. The other factorial sums the angular series. Thus the total field and its conjugate reflection are analytic throughout the log plane times the angular conic. They continue the physical solution to every real point except the center, by normal convergence of the full spherical expansion and uniqueness of continuation. On \(x=\Re\ell\gg1, |\Im\ell|<\pi/4\), the two normalized fields on either sheet have the form

\[
 e^{\pm i r(b-1)}+e^{-(N-1)\ell/2} A_\pm(\ell,b,u),
 \qquad |A_\pm|\le C\exp(C(1+|b|)).
\]

Let \(H_+\) be the product of the two normalized outgoing total fields over the two sheets, and let \(H_-\) be the analogous product for the conjugate field. As symmetric products these are entire in \((\ell,b)\), including at \(b=\pm1\). On compact log-radius sets their growth is of finite exponential type in \(b\). Also \(H_+(\ell,1)=1+O(e^{-(N-1)x/2})\) on the far strip. At any common zero of \(H_+,H_-\) there is one vanishing factor of each sign. The sheets selected by the two factors can differ. Either choice gives the same incident phases and the same amplitude bound. In particular

\[
 |b|\ge c_1x,\qquad
 |\Im(r(b-1))|/|r(b-1)|\le C e^{-x}.
\]

The Jensen bound for the normalized product in an angular disk of radius \(R\ge1\) centered at 1 is \(O(e^x R)\). The trace proof therefore applies verbatim to any nonvertical irreducible common-zero curve. The sum of \((r(b-1))^{-2}\) over its angular fibers has argument \(O(e^{-x})\) and modulus \(O(e^{-x}/x)\). The harmonic gradient estimate forces this trace to vanish on the far strip, where its summands have strictly positive real part. The higher even traces and their meromorphic generating function force the entire curve to be empty. Every one-dimensional common-zero component is consequently at a fixed radius. The radius is locally constant on the entire common-zero set by local finiteness of its analytic components.

**What worked.** Taking products before tracing preserves a single angular base variable and the far-strip estimate even for nonzonal fields. **What failed in radial coordinates.** The even-dimensional outgoing modes acquire logarithmic monodromy about zero, which prevents the previous reciprocal-radius compactification.

## Experiment 2. Recover a common radius from the real wall

For \(N=2\), the entire physical boundary lies in the chosen meridian plane. Every local curve of wall points away from the center has locally constant radius by the preceding argument. Its constant-radius open subarc extends to a full circle of zeros by real analyticity in the angular variable at that radius.

For \(N>2\), at a point away from the incidence axis take the unique meridian plane through it. Points where this plane meets the wall transversely are dense there. Indeed, on any open set of failures both the incidence direction and the transverse meridian direction would be everywhere tangent to the wall. Their flows sweep out an open piece of the meridian plane in the wall. Planar continuation would make the total field zero on that whole punctured real plane, contradicting its nonzero incident field at infinity. At a transverse point a local wall intersection is a curve, so the radius is locally constant there. Its open subarc extends to a whole meridian circle of zeros. In particular the radius belongs to \(\{r>0: U(rd)=0\}\), a discrete subset of \((0,\infty)\) common to all these planes, since on the axis at large positive radius the incident wave has modulus one and the scattered wave tends to zero. By continuity the same holds at every wall point of positive radius. In dimension two this discrete-set argument applies to every constant-radius subarc obtained directly.

On each connected component of the physical wall the continuous radius now lies in a countable subset of \([0,\infty)\). It must be constant and positive. Each such component is therefore an entire centered sphere by the local manifold property and compactness. Connected exterior and one-sided boundary regularity give precisely a centered ball. Conversely the explicit sphere coefficients are bounded by a fixed exponential divided by two factorials using the fixed-argument regular/outgoing Bessel ratios in every dimension.

**What worked.** Every meridian circle meets the same incident axis, so its possible radii are constrained by one discrete zero set. **Remaining question.** Weaker coefficient decay can lose the uniform exponential-type angular bound. The actual Helmholtz mode recurrence supplies additional constraints whose full scope is under study.
