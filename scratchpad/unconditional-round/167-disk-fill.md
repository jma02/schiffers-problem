# An explicit one-wave uniqueness test beyond the first disk resonance using the missing material area

At wavenumber \(k>0\), suppose an admissible planar sound-soft solid \(D\) is contained in a closed disk of radius \(3/k\) and its complement inside that disk has area at most \(1/(100k^2)\). Every prescribed traveling plane identifies \(D\) against all admissible sound-soft rivals. The true solid can have arbitrarily many components and need not contain a specified core. The small area here is the **missing material** of the reference. Both the location and the size of the rival are unrestricted. The [numerical certificate](167-disk-fill.py) uses 6,954 polar boxes.

The same trace estimate at arbitrary electrical radius controls every exterior angular mode in terms of the missing area. A separate construction at the end explains why the scattering phases of the enclosing disk alone cannot supply these bounds. A previous neighborhood theorem around a solid ball gives qualitative stability for one prescribed wave through the same spectral range. A prior single-ground-mode argument gives qualitative uniform exterior trace control for every obstacle in a disk below the *second* disk threshold, including obstacles of small volume. [Torsion neighborhoods](../robust-fixed-solid-illumination-bank.md) · [Uniform second-threshold estimate](../../Schiffer_Ansh/scratchpad/one-wave-second-guard-threshold.md)

## Comparing the physical pressure to the full disk

Center the disk \(B_a\) at zero. Write \(m=|B_a\setminus D|\), \(C=17/(\pi j_{0,1}^2)\), and define

\[
 d_m=\frac{3Cm}{1-32Cm/a^2},\qquad
 s_m=2d_m/a+2\sqrt{d_m}.
\]

Assume \(32Cm<a^2\) and \(k^2d_m<1\). Let \(U_a\) be the native total for the full disk, \(q_a=\partial_r U_a|_{r=a}\) its exterior derivative and \(U\) the native total for \(D\) with the same illumination. If \(g=U|_{r=a}\), then

\[
 \|g\|_{L^2(\partial B_a)}
 \le \frac{s_m}{1-k^2d_m}\,\|q_a\|_{L^2(\partial B_a)}.                 \tag{1}
\]

For the proof first take a strict containing disk. Extend \(U\) by zero through the sound-soft material. Set \(E=\int_{B_a}|\nabla U|^2\) and \(M=\int_{B_a}|U|^2\). Extend it further to \(a<|x|<2a\) by \((2-|x|/a)U(a^2x/|x|^2)\), and by zero beyond. Inversion preserves the planar Dirichlet energy and its inverse Jacobian on the reflected annulus is at most 16. The squared gradient integral of the extension is at most \(3E+32M/a^2\), and its nonzero set has area at most \(17m\). The functional Faber–Krahn inequality applied to its modulus therefore gives \(M\le Cm(3E+32M/a^2)\), or \(M\le d_m E\). Equivalently one can apply the usual open-set inequality to the level truncations \((|U_{\rm ext}|-\epsilon)_+\). The divergence theorem with \(x/a\) gives \(\|g\|_2^2\le 2M/a+2\sqrt{ME}\le s_m E\).

Outside the disk, \(U-U_a\) is the outgoing solution of trace \(g\). Consequently \(\partial_r U=q_a+Tg\), with \(T\) the free circular outgoing Dirichlet-to-Neumann map. The real part of \(T\) is nonpositive by the radial decrease of each Hankel modulus. Green's identity on the native fluid now gives

\[
 (1-k^2d_m)E\le E-k^2M
 =\Re\langle q_a+Tg,g\rangle\le\|q_a\|_2\|g\|_2.
\]

This proves (1). If the containing disk allows wall contact, take disks of radii decreasing to \(a\). Their missing areas converge to \(m\), the disk fields and conormals depend continuously on radius and the zero-extended native trace converges in \(L^2\) by its \(H^1\) regularity on a neighborhood of the circle. The outgoing representation can likewise be passed to the limit at any strictly exterior point.

For \(P>a\), Cauchy–Schwarz and radial monotonicity give the explicit propagation estimate

\[
 \sup_{r\ge P,\,\theta}|U-U_a|
 \le \frac{s_m}{1-k^2d_m}\,
 \frac{\|q_a\|_{L^2(\partial B_a)}}{\sqrt{2\pi a}}
 \left(\sum_{n\in\mathbb Z}
       \left|\frac{H_{|n|}^{(1)}(kP)}{H_{|n|}^{(1)}(ka)}\right|^2\right)^{1/2}.       \tag{2}
\]

Indeed the outgoing difference has coefficients \(g_n/H_{|n|}^{(1)}(ka)\) in the unnormalized exponential basis. The order series converges geometrically, by the large-order Hankel asymptotic or the adjacent-order recurrence used below. For a plane wave the squared conormal norm divided by \(2\pi a\) is \(\sum_n4/(\pi^2a^2|H_{|n|}^{(1)}(ka)|^2)\) by the Wronskian. The constants are independent of the incident angle. [Hankel monotonicity integral](https://dlmf.nist.gov/10.9.E30) · [Wronskian](https://dlmf.nist.gov/10.5.E2)

There is a stronger bound for far propagation in the missing-area limit. Applying the divergence theorem to \((x/a)|U|\) and Cauchy–Schwarz on the fluid of area \(m\) gives
\[
 \|g\|_{L^1(\partial B_a)}\le\sqrt m\,(1+2\sqrt{d_m}/a)\sqrt E .
\]
The modulus is Sobolev, its weak gradient is bounded by \(|\nabla U|\), and its signed radial derivative vanishes almost everywhere on the zero set. Green's estimate above with \(\|q_a\|_\infty\|g\|_1\) now gives
\[
 \|g\|_1\le\frac{m(1+2\sqrt{d_m}/a)^2}{1-k^2d_m}\,\|q_a\|_\infty.              \tag{3}
\]
Each \(|g_n|\le \|g\|_1/(2\pi a)\). For plane illumination, bounding the conormal and outer field by their absolutely convergent order sums therefore gives
\[
 \sup_{r\ge P,\,\theta}|U-U_a|\le\frac{m(1+2\sqrt{d_m}/a)^2}{1-k^2d_m}
 \frac1{(\pi a)^2}
 \left(\sum_{n\in\mathbb Z}\frac1{|H_{|n|}^{(1)}(ka)|}\right)
 \left(\sum_{n\in\mathbb Z}\frac{|H_{|n|}^{(1)}(kP)|}{|H_{|n|}^{(1)}(ka)|}\right).         \tag{4}
\]

## Verifying the example

Work in units \(k=1\), with \(a=3\), \(P=15/4\). The [disk verifier](167-disk-fill.py) proves \(|U_a|>1/32\) for \(r\ge P\). For \(P\le r\le32\), it calls the existing [disk interval verifier](../soft_disk_cert.py) with the radius of the solid fixed exactly at three. It subdivides the two other variables until the lower modulus bound on every cell exceeds the prescribed threshold. Radial decay of Hankel moduli yields \(|U_a-e^{id\cdot x}|<15/16\) on \(r\ge32\). The incident angle can be fixed in this calculation by rotation of the comparison disk.

For the two positive series in (4) the computation encloses orders through 20. Beyond order \(N=20\) an upper bound for the ratio of successive \(1/|H_n(a)|\) is \(u=(2N/a-1)^{-1}\), and for successive \(|H_n(P)/H_n(a)|\) it is \(v=(2N/P+1)u<1\). Here and below \(H_n=H_n^{(1)}\). These follow from \(H_{n+1}=(2n/r)H_n-H_{n-1}\) and the monotonicity in order of the modulus. Both bounds decrease as the starting order increases. The program sums the two geometric tails and verifies that the product of the two sums divided by \((\pi a)^2\) is below 2.31. It uses the conservative rational \(C<9/8\), from \(\pi>3\) and \(j_{0,1}>9/4\). The latter follows by bounding \(J_0(9/4)\) below by its first four alternating terms and using \(J_0'=-J_1<0\) on \((0,9/4]\), from the first two alternating terms of \(J_1\). At \(m=1/100\) the error in (4) is below \(0.030302<1/32\). All smaller missing areas satisfy the same strict estimate by monotonicity of the formulas. Thus the true total has no zero on \(r\ge15/4\). Run from the repository root with

```sh
uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/167-disk-fill.py
```

If a matching rival reached this region, an outermost wall point would be approached by its outward ray in the unbounded common exterior. Exterior agreement and the rival's zero trace would force a zero of the true total there. Both obstacles thus fit in the guard of radius \(15/4<j_{1,1}\). A distinct pair supplies two independent Dirichlet eigenfunctions of eigenvalue one on a bounded discrepancy component inside that guard. Its second Dirichlet eigenvalue is strictly above one by zero extension to the guard, a contradiction. [Discrepancy construction](../angular-obstruction.md) · [Rational check that \(j_{1,1}>19/5\)](161-shifted-enclosure.md)

## Limit of an argument using scattering phase ordering alone

Fix \(j_{0,1}<a<j_{1,1}\), still at unit wavenumber. Use the constant and the real orthonormal circular harmonics \(\sqrt2\cos n\theta,\sqrt2\sin n\theta\) in normalized angular measure. Take the same radial order \(n\) for incoming and outgoing Hankel coordinates. In this basis reciprocity means transposition symmetry, and the disk scattering operator has entries \(-\overline{H_n(a)}/H_n(a)\). Its continuous clockwise angle along the path of growing concentric disks is

\[
 b_n(a)=2\big(\arg H_n(a)+\pi/2\big),\qquad
 b_n'(a)=4/(\pi a|H_n(a)|^2)>0,\qquad b_n(0+)=0 .
\]

Each zero of \(J_n\) completes a turn. Only \(b_0\) has completed one in the specified interval. Let \(B\) be the diagonal operator with entries \(b_n\) reduced to \((0,2\pi)\). Its entries decay faster than any inverse power in angular order by the fixed-argument Bessel estimates. For a real orthogonal rank-one projection \(P_f\) onto a finite combination of harmonics and \(0\le t\le1\), put

\[
 E(t)=e^{-itB/2},\qquad S(t)=E(t)e^{-2\pi itP_f}E(t).
\]

This real-analytic path has exactly the disk path's endpoints, unitary reciprocity, and the same lifted determinant angle at the endpoint, \(\operatorname{tr}B+2\pi\) clockwise. Its angular kernels for \(S-I\) are real analytic in both direction variables, since the entries of \(B\) have factorial decay and the correction uses finitely many harmonics. Its clockwise generator \(iS^*S'\) is a sum of unitary conjugates of the positive generators \(B/2,2\pi P_f,B/2\), hence has strictly positive pairing with every nonzero vector at every time. Unitarity gives the entire optical identity, including evaluation on one incoming plane by smoothness of the correction.

For the prescribed plane \(e^{ix_1}\), let \(A\) denote its regular incident coefficient vector. Its \(\sqrt2\cos n\theta\) entry is \(\sqrt2 i^n\), and the outgoing scattered coefficients are \((S-I)A/2\). Take \(f=\sqrt2\cos n\theta\). At \(t=1/2\) the modulus of its scattered coefficient tends to \(\sqrt2\) as \(n\to\infty\), since the corresponding \(B\)-entry tends to zero. On any fixed radius \(r>a\) the angular pressure norm is therefore unbounded along this family, by \(|H_n(r)|\to\infty\).

Even the far-field norm for the prescribed plane can be made unbounded with one turn. Choose \(f\) as the normalized sum of \(N\) distinct cosine harmonics of orders divisible by four, all sufficiently large that the entries of \(E(1/2)\) on their span lie within \(1/4\) of one. At the midpoint the outgoing coefficient vector is \((E^2-I)A/2-EP_fEA\). The first term has a fixed finite norm independent of \(f\). The second has norm at least \((3/4)\sqrt{2N}\), since all the selected incident coefficients equal \(\sqrt2\). Far-field angular norm is a fixed multiple of outgoing coefficient norm.

These are operator paths. They show which inference from the soft-disk endpoint, one lifted winding, monotonicity, reciprocity and the optical identity fails. Actual obstacles below the second threshold obey the uniform trace bound from their positive ground mode on a free collar. Which high-order responses a planar Dirichlet obstacle can realize beyond that second threshold requires additional geometric information. In three dimensions a physical construction at the second threshold uses alternating small openings. [Positive ground mode](../../Schiffer_Ansh/scratchpad/one-wave-second-guard-threshold.md) · [Three-dimensional aperture construction](../../Schiffer_Ansh/scratchpad/sharp-second-threshold-superdirectivity.md)
