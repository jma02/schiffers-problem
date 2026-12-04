# One plane confines every planar rival to radius \(O(k^{1/3})\)

Fix a bounded smooth strictly positively curved sound-soft planar host \(D\) and an origin. There are \(k_D,C_D<\infty\) so that for every \(k\ge k_D\), every incident direction, and every bounded admissible \(C^2\) sound-soft rival \(K\) matching the host's full complex column for that single plane,
\[
                           K\subset B(0,C_D k^{1/3}).
\]
The rival need not be convex or connected. Its wall may cross the host or contain a copy of it. The earlier general planar bound is \(O(\sqrt k)\); the improvement here uses the curved physical face at transverse offsets approaching either endpoint of the projected host. [Earlier planar estimate](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/fresnel-confinement-of-planar-rivals.md) · [Curved-face calculation for convex rivals](convex-rival-confinement-at-the-glancing-scale.md)

Suppose \(k\to\infty\) and the rival radius \(L/k^{1/3}\to\infty\). Rotate along a subsequence so the incidence is the common positive \(z\)-direction and the hosts converge by rigid rotations. Write \(b\) for the one transverse coordinate. The farthest rival point is outside the bounded host and accessible along its radial supporting ray. Thus the true total \(U\) vanishes there. The earlier native strip estimate puts every exterior zero at large radius into \(|b|\le B_D\), \(z>0\), uniformly in incident direction for the fixed host. Its proof uses the joint smooth illumination charts, uniform positive curvature and the two simple moving grazing points. Hence a rival point of maximal \(z\) has \(z=(1-o(1))L\) and is also a native zero in this strip. Above it the half-plane is free of both obstacles. At that highest point \(U=\partial_b U=0\): its tangent is transverse to the incidence, and \(U\) vanishes along the accessible local wall arc by Rellich uniqueness from the free half-plane. Even for a nonconvex rival a small fluid neighborhood of this smooth supporting point connects locally to that half-plane. [Native planar strip and highest-point test](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/fresnel-confinement-of-planar-rivals.md)

Put \(X=z/k\). The absolute outgoing kernel and integrated physical pressure bound give \(z=O(k)\). In fact \(X\to0\): on a subsequence with \(X\to X_*>0\), the bounded-offset limit is the usual Fresnel complement of the projected interval at \(X_*\). The interval profile has no real zero at any positive parameter, as proved by the rotated Fresnel-tail integral. The argument holds for an arbitrary limiting direction, as the projections converge and the host charts vary by rotations. Alternatively use the earlier planar confinement. In particular
\[
                X\to0,\qquad z\to\infty,\qquad z^{-1}=o(\sqrt X).
\]
The centered projected interval and all its geometric parameters below may vary smoothly along the rotation sequence.

## The physical-optics field, including its tangential derivative

Let the illuminated wall lift at transverse coordinate \(w\) have height \(a(w)\). Write \(R=((z-a(w))^2+(w-b)^2)^{1/2}\) and \(P=[A,B]\) for its projection. Up to a uniform \(o(\sqrt X)\) in value **and** in \(X\partial_b\), the demodulated field is
\[
 V_{\rm po}=1-\frac{e^{-i\pi/4}}{\sqrt{2\pi X}}
       \int_A^B \left(\frac zR\right)^{1/2} e^{i\Phi_z/X}\,dw,
 \qquad \Phi_z=z(R-z+a)=\frac{z|w-b|^2}{R+z-a}.                  \tag{1}
\]
Indeed the demodulated pressure has integrated error \(O(k^{1/3})\) in the leading illuminated approximation. Its Hankel-layer field at bounded offsets is \(O(k^{1/3}/\sqrt{kz})=o(\sqrt X)\); this also bounds its weighted transverse derivative since \(Xk|\partial_b R|\le C\) and the differentiated radial amplitude costs less. The relative differentiated Hankel symbol error in (1) is \(O((kz)^{-1})\), producing weighted absolute error \(O(X^{-1/2}/(kz))=o(\sqrt X)\). These estimates use only the fixed true host. [Planar pressure integral and differentiated Hankel expansion](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/fresnel-confinement-of-planar-rivals.md)

If \(b\) stays in a compact subinterval of \((A,B)\), stationary phase in the interior of (1) cancels the incident plane. At each endpoint, using \(w=A+t^2\) or \(w=B-t^2\), the measure is \(2t\,dt\), the height is smooth, the endpoint slope of \(\Phi_z\) is \(O(z^{-1})\), and its second derivative is bounded away from zero near \(t=0\). Thus (1) has the two-term leading trace
\[
 \sqrt X\sum_{e=A,B}c_e(b,z)e^{i\phi_e(b,z)/X}+O(X+z^{-1}),
 \qquad \phi_e=\Phi_z(e,b),\qquad |c_e|\ge c>0 .
\]
For \(X\partial_b V_{\rm po}\), the same integral computation multiplies the two leading endpoint coefficients by \(i\partial_b\phi_e\). The amplitude produced by differentiating the old amplitude is \(O(X)\) at fixed charts. At the central stationary point the derivative phase factor is zero, so its stationary contribution is \(O(X)\). This derivative estimate differentiates the original integral, avoiding any differentiated remainder. The endpoint gradients tend to \(b-A\) and \(b-B\); they stay separated. The two-by-two matrix with rows \((1,1)\) and \((i\partial_b\phi_A,i\partial_b\phi_B)\) has a uniformly bounded inverse. Both value and weighted derivative therefore cannot vanish together. For \(b\) in a bounded closed set a positive distance exterior to \(P\), there is no interior stationary point, each endpoint is \(O(\sqrt X)\), and the plane survives in the value. [Fold endpoint expansion](convex-rival-confinement-at-the-glancing-scale.md)

## Observations approaching a projected endpoint

Translate the nearer endpoint to zero and reflect the transverse variable if necessary, so the projected interval is \([0,B]\), with \(B\) bounded below. Write \(\delta=b\to0\), signed positive toward the interior. The remote endpoint stays uniformly separated and contributes \(O(\sqrt X)\) to the integral with its prefactor, using its usual fold expansion. Fixed interior pieces away from zero and \(B\) are nonstationary. The near-endpoint wall height is smooth in \(\sqrt w\), uniformly over converging rotations.

First suppose \(\delta/\sqrt X\to h\in\mathbb R\). Rescale \(w=\sqrt X\,v\). With \(v\) in a compact set the phase quotient tends to \((v-h)^2/2\) and the amplitude to one in (1). The tail \(v\ge M\) up to a fixed small projected neighborhood contributes \(O(1/M)\) uniformly as \(M\to\infty\). To see this, on a dyadic shell \(w\asymp\ell\ge M\sqrt X\) use \(w=\ell v'\), where \(v'\) ranges in a compact positive annulus. All fixed derivatives of \(a(\ell v')\) are bounded there by smoothness in \(\sqrt w\); those of \(z/(R+z-a)\) are \(O(z^{-1})\) beyond the constant leading term. The phase divided by \(\ell^2\) has nonzero first \(v'\)-derivative, uniformly for large \(M\) compared with \(|h|+1\). A smooth dyadic partition and one integration by parts bound each normalized shell by \(C\sqrt X/\ell\); their geometric sum proves the assertion. Using a smooth initial truncation gives the identical oscillatory tail bound for the limiting integral.

Hence the value tends to
\[
     1-\frac{e^{-i\pi/4}}{\sqrt{2\pi}}
                           \int_0^\infty e^{i(v-h)^2/2}\,dv .
\]
It never vanishes at real \(h\). For \(h\ge0\) it is a nonzero multiple of the oscillatory tail \(\int_h^\infty e^{it^2/2}dt\), whose dephased real and imaginary parts are strictly positive. For \(h<0\) the omitted integral has modulus at most half the full Gaussian oscillatory integral, by contour rotation. [Fresnel tail formulas and strict positivity](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/fresnel-confinement-of-planar-rivals.md)

It remains to take \(D_0=|\delta|\to0\) with \(D_0/\sqrt X\to\infty\), and \(\Lambda=D_0^2/X\to\infty\). Cut the near region smoothly at \(w=3D_0\), equal to one on \([0,2D_0]\), and write \(w=D_0t^2\). With \(e=\operatorname{sgn}\delta\) the scaled phase is exactly
\[
 f(t)=\Phi_z/D_0^2=(t^2-e)^2\frac{z}{R+z-a}.
\]
The amplitude is a smooth cutoff times \(2t(z/R)^{1/2}\) and the prefactor is a constant times \(\sqrt\Lambda\). All its fixed derivatives after removal of \(t\), and those of \(f\), are uniformly bounded in \(t\le\sqrt3\). In particular \(|f'(0)|\le C\sqrt{D_0}/z\), since the physical height is smooth in \(\sqrt{D_0}\,t\). The limit phase \((t^2-e)^2/2\) has nonzero second derivative at zero. On a fixed small endpoint neighborhood, the substitution \(t=(f'(t)-f'(0))/g(t)\), \(|g|\ge c\), and a single integration by parts as in the prior fold calculation give
\[
       c_z\Lambda^{-1/2}e^{i\Lambda f(0)}
                       +O(\Lambda^{-1}+\sqrt{D_0}/z),
                 \qquad |c_z|\ge c>0 .                               \tag{2}
\]
The remainder is \(o(\Lambda^{-1/2})\) because \(D_0^{3/2}/(z\sqrt X)\to0\). For \(e=+1\), the one interior stationary point is \(t=1\) and nondegenerate. Its stationary contribution is exactly \(-1+O(\Lambda^{-1})\): in transverse coordinate \(v=w/D_0\) the Hessian is \(z/(z-a)\) at \(v=1\), its square root equals the amplitude, and the cutoff is one. For \(e=-1\) there is no such stationary point. Other pieces of this fixed scaled patch are nonstationary.

For the remaining near-endpoint dyadic shells \(\ell\ge2D_0\), two integrations by parts in \(w/\ell\) give a total \(O(\Lambda^{-3/2})\), since each costs at most \(C(\ell/\sqrt X)(X/\ell^2)^2\). Smooth overlaps, including the derivative of the \(3D_0\) cutoff, have the same bounds on their own scale. The far-endpoint and physical-pressure errors are \(O(\sqrt X)=o(\Lambda^{-1/2})\) because \(D_0\to0\). If \(e=+1\), (2) is consequently a nonzero dominant term in the total. If \(e=-1\), the unit incident contribution dominates. In both cases the value is nonzero.

The preceding cases exhaust all bounded transverse offsets along any contrary sequence. They exclude the simultaneous wall value and its transverse derivative at the maximal axial point, proving the asserted radius bound.

## Location of any individual far zero and number of detached components

Even an isolated zero at \(z/k^{1/3}\to\infty\) must approach the centerline of the projected interval. In the above notation, uniformly along all such zero sequences,
\[
 \left|b-\tfrac{A+B}{2}\right|
       \le C_D\big(\sqrt{z/k}+k^{1/3}/z\big),\qquad
                    |\partial_b U(b,z)|\ge c_D\sqrt{k/z}.
\]
Indeed the bounded and intermediate endpoint scalings ruled out **value** zeros, as did the exterior. Within a compact interior interval the two endpoint magnitudes in the expansion are \(1/(\sqrt{2\pi}|b-e|)+O_D(z^{-1})\), for \(e=A,B\). This follows by inserting the Jacobian \(2t\), the amplitude \((z/R)^{1/2}\), and the endpoint second derivative of \(\Phi_z\) into the integration-by-parts coefficient. Subtracting the magnitudes at a value zero costs at most \(C(\sqrt X+1/(z\sqrt X)+k^{1/3}/z)\); the middle summand equals \((k^{1/3}/z)^{3/2}\). Equal limiting magnitudes require the midpoint, and their difference grows at least linearly with distance from it on a compact interior interval. The previously computed transverse derivative has two unequal limiting phase slopes, separated by \(B-A\). At a zero the value cancellation therefore makes that derivative bounded below after multiplication by \(\sqrt X\). Individual zero locations beyond the confinement radius need not themselves be rival walls.

Under the additional hypothesis that every matching rival contains \(D\) as a material component, the earlier detached-chamber counting argument now gives at most \(C_Dk^{7/3}\) usable native chambers and at most \(2^{C_D k^{7/3}}\) distinct rivals altogether. Indeed all detached material lies in a fixed-width strip of longitudinal extent \(O(k^{1/3})\) together with a fixed ball. Every usable chamber occupies area at least \(\pi j_{0,1}^2/k^2\) by the Dirichlet Faber–Krahn bound, and selecting its occupied chambers determines the detached material by closure. This replaces the earlier exponent \(5/2\) under the same component-retention hypothesis. [Original count and chamber encoding](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/fresnel-confinement-of-planar-rivals.md)

**What worked.** Two endpoint phases with different transverse gradients rule out the required highest-point Cauchy data in the middle of the projected silhouette. Near its endpoints, one edge dominates or the field has a nonzero half-line transition value. This needs neither a lower bound for the rival's width nor a connected material cap.

**Where it stops.** At longitudinal distances comparable to \(k^{1/3}\), the integrated true-pressure error can be as large as the two diffracted endpoint contributions. The proof bounds the extent of any hypothetical rival; it does not exclude every distinct bounded rival.
