# The outward bend of a competing wall raises planar one-wave uniqueness to \(kR=2.05\)

Let \(D\) be a bounded planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) boundary, and let \(k>0\). If \(D\) fits in a closed disk of radius \(41/(20k)\), its full complex far field for any one prescribed plane wave identifies it among all obstacles in the class. The rival can have any size, position, and number of components. This increases the earlier universal radius from \(1.90/k\) to \(2.05/k\). The new measurement constraint comes from the sign of the bend at a supporting point. [Earlier tangent test](165-wall-support.md) · [First derivatives through 1.97](170-wall-support.md) · [A reflected phase test through 1.985](171-odd-support.md)

## What the rival would have to do

Use units \(k=1\), center the native disk at zero and take incident field \(p=e^{ix}\). At a rival point maximizing \(v\cdot X\) outside the native disk on a supporting half-plane disjoint from that disk, the native total \(U\) vanishes along the competing wall near the point. Indeed the open half-plane beyond the rival's supporting line is connected to infinity and misses both obstacles. The exterior side of the local rival graph is connected and meets this half-plane. Equality of the two fields extends to that side, and the rival has zero wall pressure.

Take \(\tau=(v_y,-v_x)\). At this point,
\[
 U=0,\qquad U_\tau=0,\qquad U_{\tau\tau}=s U_v \quad\text{for some real }s\ge0 .
\]
In coordinates with **unit** tangent and normal the rival graph is \(z=f(t)\), with \(f(0)=f'(0)=0,\ f(t)\le0\). If \(\nabla U\ne0\), some real quadrature of \(U\) has nonzero normal derivative. Its zero set is an analytic graph by the implicit function theorem, hence so is the arc of the rival wall lying on it. Differentiating the complex pressure along the arc twice gives \(U_{tt}=-f''(0)U_z\) and \(f''(0)\le0\). Restoring the lengths of \(v,\tau\) changes the nonnegative factor. If \(\nabla U=0\), Taylor's formula along the \(C^1\) graph gives \(U_{\tau\tau}=0\); take \(s=0\).

The [combined certificate](172-walls.py) rules out such supporting points and places both candidates in the open hexagon
\[
  -9/2 < x < 45/8,\qquad x/4+|y|<61/16,\qquad -3x/8+|y|<27/8.
\]
All half-planes checked have positive clearance from the native disk. The last pair uses just \(U,U_\tau\); the first four sides also use the bend. Reflecting the entire experiment across the incidence axis gives the lower oblique sides. None of these tests assumes symmetry of the obstacle.

## How the certificate covers every possible curvature

The [trace comparison](165-wall-support.md) puts the sequence of outgoing Fourier coefficients in a weighted ball. For each positive weight choice write the four physical readings \((U,U_\tau,U_{\tau\tau},U_v)\) as \(m+A\delta\), where the Hilbert norm satisfies \(\|\delta\|^2\le B\). Concretely define \(H_n=H_{|n|}^{(1)}\), \(q_n=J_{|n|}(a)/(\lambda J_{|n|}(a)-Y_{|n|}(a))\), \(T_0=\sum_{n\in\mathbb Z}q_n\), with \(a=41/20\). The outgoing coefficient of \(H_n(r)e^{in\theta}\) is
\(-i^{|n|}(\lambda+i)q_n/2+\sqrt{q_n}\,\delta_n\),
and \(B=(1+\lambda^2)T_0/4\). The mean \(m\) includes the plane wave. The regular filled-disk comparison applies: \(J_1(t)\ge(t/2)(1-t^2/8)>0\) up to \(12/5\), so \(J_0\) decreases and its certified value at \(12/5\) is positive. This rules out the first disk resonance throughout the required interval.

For clarity, let \(A_0\) be the first two rows and \(m_0\) their mean. At contact \(A_0\delta=-m_0\). For any complex two-vector \(z\), introduce \(\delta'=\delta+A_0^*z\). Its squared radius is at most
\[
 B'=B-2\Re(z^*m_0)+\|A_0^*z\|^2.
\]
Negative \(B'\) already excludes the contact. On the imposed zero readings one can subtract any fixed linear combination of the two vanishing rows from either of the other readings. In the recentered coordinates the latter therefore have the form \(h+D_h\delta'\), \(v_0+D_v\delta'\), with explicitly computed means and rows. The bend relation requires
\[
 |h-sv_0|^2\le B'\|D_h-sD_v\|^2,\qquad s\ge0 .
\]
Set \(d_h=|h|^2-B'\|D_h\|^2,\ d_v=|v_0|^2-B'\|D_v\|^2\) and \(c=\Re(v_0\bar h - B'D_vD_h^*)\). If \(d_h,d_v>0\) and \(c<\sqrt{d_hd_v}\), the polynomial \(d_h-2cs+d_vs^2\) is strictly positive on the entire nonnegative ray. This excludes even arbitrarily sharply curved walls. Approximate linear solves select \(z\), the two row combinations, and the multiplier. The proof only uses the subsequent outward-rounded inequalities for the selected numerical constants.

To check the second derivative, put \(\beta=\tau\cdot e_r,\ \eta=\tau\cdot e_\theta\). Its multiplier for each signed order \(n\), after removing \(e^{in\theta}\), is
\[
 \left[(\beta^2-\eta^2)n^2/r^2-\beta^2\right]H_n
 +(\eta^2-\beta^2)H_n'/r+
 2i\beta\eta n(H_n'/r-H_n/r^2).
\]
This follows by differentiating in Cartesian direction \(\tau\) and using the radial Bessel equation. Multiplying all readings by \(e^{-ir}\) after differentiation improves interval bounds without affecting the zero tests. With \(b=e^{-ir}H_n,\ e=e^{-ir}(H_n'-iH_n)\), their radial derivatives satisfy \(b'=e,\ e'=-(2i+1/r)e+(n^2/r^2-i/r)b\). The [interval calculation](172-jet-cert.py) checks both real components of every needed mean and Gram entry on closed polar boxes. The first 17 absolute orders use rational Bessel enclosures; the remaining infinite tail uses the geometric estimate in [162-trace.py](162-trace.py) with polynomial moments through degree four. For \(r\le5/2\) every tested half-plane is empty. For \(r\ge32\) the certified scattered modulus is below \(0.95921\). Intermediate boxes pass the curvature test for the positive horizontal normal, negative horizontal normal and upper oblique normal \((1/4,1)\) after at most 6, 8 and 10 subdivisions, respectively. The tangent-only test clears in six. Each certificate has a strict margin on its closed boxes. Dilation from strictly enclosed obstacles preserves these bounds up to second derivative at every point of a box by continuity of native scattering with respect to positive frequency.

## Why the enclosure implies uniqueness

Any distinct rival would produce a bounded disagreement inside this hexagon where the two real quadratures of a single native total are independent Dirichlet eigenfunctions at one. Their independence follows by continuation to the traveling wave at infinity. The connected disagreement also has a simple ground state strictly below one. The [variational grid certificate](163-grid.py) covers the hexagon with 3,768 square cells of side \(1/8\). Its integer residual bound proves it has at most two Dirichlet eigenvalues at or below one. Zero-extending the three disagreement modes to the hexagon contradicts that bound.

The full check uses Python and NumPy. The same driver also certifies the intermediate endpoint \(kR=2\) when called with argument 2.

~~~sh
uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/172-walls.py
~~~

## Distance to the unrestricted problem

The wall condition holds at any wavelength. The proof that no such contact is possible in the six half-planes uses the positive filled-disk energy and the particular value \(kR=2.05\). The value is a certified sufficient bound; there is no example of nonuniqueness immediately above it. The [floating-point search](172-jet-search.py) studies higher radii without supplying a proof. At \(kR\ge j_{0,1}\simeq2.4048\) the filled-disk coercivity argument underlying this particular coefficient ball reaches its first resonance. Moreover, for a sufficiently large obstacle even the native disk already has three Dirichlet modes below \(k^2\). A proof at arbitrary size must control the actual disagreement, or impose an additional restriction on the fields those modes can carry.
