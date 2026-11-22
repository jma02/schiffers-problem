# Testing a possible planar crossing from one obstacle's normal trace

Fix a planar sound-soft obstacle with smooth wall, one prescribed incident plane wave, and $k>0$. Let $U$ be its physical total field and let $Q(s)=\partial_\nu U(\gamma(s))$ denote its normal trace in signed arclength about a point $p=\gamma(0)$. The normal points into the exterior. Orient $s$ and choose orthonormal planar coordinates so the tangent is the positive real axis, the normal is the positive imaginary axis, and $p=0$. The tests below use only this obstacle and its field. They apply to every exposed transverse intersection with any admissible rival having the same far field. An exposed crossing means that the local common exterior sector belongs to the unbounded component of the common exterior.

## 1. The order and rate of turning of the normal trace

At an exposed transverse crossing the total field vanishes on its physical wall and on the rival ray entering its exterior. The latter follows by continuity from equality throughout the unbounded common exterior. Thus $Q(0)=0$. Write

$$Q(s)=s^{n-1}a(s)e^{\mathrm i\phi(s)},\qquad a(0)>0,$$

with positive smooth amplitude, locally smooth argument, and integer $n\ge2$. Write $\phi(s)=\phi(0)+P s^h+H s^{h+1}+O(s^{h+2})$ with $P\ne0$. Both $n$ and $h$ are finite. Then every possible crossing angle must satisfy

$$
\beta=\frac{j\pi}{\gcd(n,h)},\quad 1\le j<\gcd(n,h),\qquad
\frac{H}{P}=\frac{h}{n+1}\frac{a'(0)}{a(0)}.
$$

In particular, a nonzero ordinary phase derivative at a zero of the normal trace excludes all transverse rivals there. When the first phase change occurs at a higher order the amplitude relation can still exclude every crossing angle.

To verify finiteness and the geometry, take the real projections $v=\Re(e^{-\mathrm i\phi(0)}U)$ and $w=\Im(e^{-\mathrm i\phi(0)}U)$. All nonzero real projections have finite vanishing order at a smooth Dirichlet boundary point by boundary strong unique continuation. Their independence follows by propagation to the incident plane wave at infinity. Each first nonzero homogeneous Taylor term is harmonic and vanishes on the horizontal tangent, hence has angular part proportional to $\sin(\ell\theta)$. Its normal derivative on the physical wall starts in order $\ell-1$ with nonzero coefficient. This proves first the finite order of $Q$, then the finite order of the renormalized projected imaginary trace, which yields finiteness of $h$. The orders of $v,w$ are $n$ and $m=n+h$. Each leading sine must vanish on every common transverse direction, yielding the stated angle list. [Boundary vanishing order theorem](https://arxiv.org/abs/1605.02363)

For a real projection of order $\ell$, normalize the leading term to $r^\ell\sin(\ell\theta)$ and write its next term as $r^{\ell+1}[A_\ell\cos((\ell+1)\theta)+B_\ell\sin((\ell+1)\theta)]$. This term is harmonic because the Helmholtz potential first enters at relative degree two. Let $\kappa$ be the signed curvature of the true wall at zero. Its forward ray has polar angle $\kappa r/2+O(r^2)$, so $A_\ell=-\ell\kappa/2$. The normal trace on the wall is

$$\ell s^{\ell-1}+(\ell+1)B_\ell s^\ell+O(s^{\ell+1}).$$

Indeed arclength and the signed distance along the tangent agree through order two. In taking the normal derivative, the $O(s)$ radial component of the normal multiplies the radial derivative of the leading sine, which itself vanishes to order $\ell$ on the wall. The change of the angular leading cosine also begins at relative order two. These terms do not enter the displayed coefficient.

If $c_\ell s^{\ell-1}(1+H_\ell s+O(s^2))$ denotes the unnormalized real normal trace, then $B_\ell/\ell=H_\ell/(\ell+1)$. Angular implicit differentiation of the real nodal ray at $\beta$ gives its signed curvature

$$\kappa_\ell(\beta)=\kappa\cos\beta-\frac{2H_\ell}{\ell+1}\sin\beta.$$

For instance, divide the projection by $r^\ell$ and differentiate its zero angle at $r=0$; the nonzero angular derivative is $\ell\cos(\ell\beta)$. At a common ray both projections must give the same signed curvature. For $0<\beta<\pi$ this forces $H_n/(n+1)=H_m/(m+1)$. The amplitude and phase expansions of $Q$ give

$$H_n=\frac{a'(0)}{a(0)},\qquad H_m=\frac{a'(0)}{a(0)}+\frac{H}{P}.$$

Substitution proves the claim. The identities are independent of either real projection's normalization.

**What worked.** Two distinct vanishing orders restrict the tangent, and compatibility between the bending of their nodal rays tests all surviving directions at once. This condition is available even when the rival and its entire Taylor series are unknown. **Where it stops.** Divisible orders with the requisite trace coefficients can occur for exact local Helmholtz germs.

## 2. A further derivative that leaves only a right angle

Suppose a transverse crossing remains possible after the previous tests. Normalize the leading Taylor terms of the two real projections to $\Im z^n,\Im z^m$. The following operation uses their one-sided derivatives on the known obstacle. At relative degree one write the homogeneous terms as $\Im(c_{1,\ell}z^{\ell+1})$. The true-wall trace fixes the imaginary parts of $c_{1,\ell}/\ell$ to $-\kappa/2$, and the curvature test in section 1 fixes the real parts to be the same for $\ell=n,m$. Hence there is a common holomorphic quadratic coordinate

$$z=F(\zeta)=\zeta+b\zeta^2,\qquad b=-c_{1,n}/n=-c_{1,m}/m,$$

in which both projections' relative-degree-one terms vanish identically. In this coordinate the order-$\ell+2$ term is

$$\Im(c_{2,\ell}\zeta^{\ell+2})-\frac{k^2}{4(\ell+1)}|\zeta|^2\Im(\zeta^\ell).$$

Indeed the datum of the transformed potential at zero is $k^2$ and $\Delta(|\zeta|^2\Im(\zeta^\ell))=4(\ell+1)\Im(\zeta^\ell)$. At every leading common nodal angle $\beta$, the second summand vanishes. The first angular variation of each ray is zero in the normalized chart. Its angular quadratic coefficient is $-\Im((c_{2,\ell}/\ell)e^{2\mathrm i\beta})$. Define

$$D=\frac{c_{2,n}}n-\frac{c_{2,m}}m.$$

The true wall at $\beta=0$ forces $\Im D=0$. Thus a nonzero $D$ forces every remaining transverse crossing to satisfy $\sin(2\beta)=0$. Only the right angle remains, and it too is excluded if $\gcd(n,h)$ is odd. In the original coordinates a rival's tangent angle is the same, since $F'(0)=1$.

All coefficients are available from the known Cauchy trace and wall if desired. In signed boundary normal coordinates the second normal derivative follows from the Helmholtz equation, the tangential derivatives and the first normal derivative. Repeated differentiation obtains the higher normal derivatives recursively. Only finite Taylor jets are needed at a point. For the tests themselves the rival may have only $C^2$ regularity. Indeed in the physical exterior its arc is contained in a single real projection's smooth nodal ray, obtained by applying the implicit function theorem to the radially divided equation at the simple leading angular zero. Both projections then define the same smooth ray for positive radius, and their one-sided expansions must match.

**What worked.** The radial Helmholtz correction disappears on the leading nodal lines. The next transverse constraint is a single real scalar with the explicit multiplier $\sin(2\beta)$. **Where it stops.** If this scalar vanishes, the first two shape tests do not exhaust the allowable angles.

## 3. An obstruction to all nonnested planar Jordan rivals

For a smooth true Jordan obstacle there are only finitely many zeros of $Q$ along the wall. At a zero the finite-order expansion above isolates it, and compactness precludes an infinite set of isolated zeros without a nonisolated zero. Discard all points that fail section 1 or have no crossing direction left after section 2. If at most one point survives, every admissible $C^2$ Jordan rival with the same data is comparable to the true obstacle by inclusion. Thus prescribing the area gives full uniqueness against Jordan rivals of that area, even with arbitrarily many initial zeros of the normal trace.

Indeed distinct nonnested Jordan candidates must have at least two exposed transverse switching points. The exposed boundary subset of the true Jordan wall is closed, away from switches it is relatively open, and on the two sides of a transverse switch one portion is exposed and the other is hidden. Tangential exposed contact propagates along the boundary. One point cannot disconnect the circle. The full global topological statement and the tangency argument are in [the fixed-data common core proof](fiber-extrema.md). Strictly nested regular open Jordan domains have strictly different areas.

As explicit tests of the separate criteria, the exact entire Helmholtz fields

$$
J_2(kr)\sin2\theta+\mathrm i[J_4(kr)\sin4\theta+\varepsilon J_5(kr)\sin5\theta],
\qquad
J_3(kr)\sin3\theta+\mathrm i[J_6(kr)\sin6\theta+\varepsilon J_8(kr)\sin8\theta]
$$

both vanish along the whole horizontal line, with $\varepsilon\ne0$. In the first field the order test admits a right angle and the curvature test discards it. In the second the curvature test passes and the third-order test discards the two oblique directions. These examples illustrate the local independence of the tests; neither example enforces plane-wave scattering at infinity.

**What worked.** This excludes nonnested rivals using measurements of a single true wall, even when the complex wall trace has many critical points. **Where it stops.** No conclusion about strictly nested rivals of unknown area follows.
