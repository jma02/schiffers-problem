# A three-dimensional sound-soft ball against every competitor through \(ka=5\)

**Theorem.** Suppose one candidate is a ball of radius \(a\) in three dimensions. If \(0<ka\le5\), its full complex far field for one prescribed incident plane wave determines it among all bounded \(C^2\) sound-soft obstacles with connected exterior. The other obstacle can be disconnected and its location and size are unrestricted. The estimate of the field outside a shell uses the reproducible interval certificate [soft_sphere_outer.py](soft_sphere_outer.py). The remaining steps are analytic.

Translate the true center to zero, normalize the incident phase and scale to wavenumber one. Write \(x=ka,\ y=k|p|,\ \mu=(p\cdot d)/|p|\), with \(p\) in the original spatial coordinates after translation. Let \(j_l,n_l,h_l=j_l+i n_l\) be the spherical Bessel, Neumann and outgoing Hankel functions. The continued field of the ball is
\[
U=e^{iy\mu}
 -\sum_{l\ge0}(2l+1)i^l P_l(\mu)\,j_l(x)\frac{h_l(y)}{h_l(x)} .
\]
This is a real-analytic Helmholtz solution throughout punctured space. For verification, fixed-argument large-order estimates give a bound \(C(1+l)^m C_1^l/(2l+1)!!\) on the terms on any compact annulus, including any fixed number of derivatives with changed constants. Its field and the physical field of a rival agree on the rival exterior with the center removed, by Rellich and unique continuation; this punctured exterior remains connected. Balls have a nonremovable singularity at the center since an entire outgoing scattered part vanishes. [Large-order Bessel formulas](https://dlmf.nist.gov/10.19)

## Experiment 1. Exclude all walls outside the shell \(y<x+\pi\)

For \(y\ge x\), \(|h_l(y)/h_l(x)|\le x/y\). In fact
\[
h_l(z)=(-i)^{l+1}\frac{e^{iz}}{z}p_l(i/z),\quad
p_l(w)=\sum_{m=0}^l\frac{(l+m)!}{2^m m!(l-m)!}w^m.
\]
The squared factor \(|p_l(i/z)|^2=\sum_{m=0}^l b_m z^{-2m}\) has \(b_0=1,\ b_{m+1}=b_m(2m+1)(l(l+1)-m(m+1))/(2m+2)>0\) for \(m<l\), as obtained by inserting the polynomial in the radial equation for the squared modulus. This gives the ratio bound. Also \(|P_l|\le1,\ |j_l(x)|\le x^l/(2l+1)!!\) by the Poisson integral. [Spherical Bessel formulas](https://dlmf.nist.gov/10.49) · [Poisson integral](https://dlmf.nist.gov/10.9)

When \(0<x\le1\), \(\sum_l(2l+1)|j_l(x)|\le1+x+x^2/[3(1-x/5)]\le29/12\). Hence \(|U-e^{iy\mu}|<1\) whenever \(y\ge x+\pi\). For all \(x\le5\) the range \(y\ge40\) is likewise free of zeros. Orthogonality of the plane-wave expansion gives \(\sum_l(2l+1)|j_l(x)|^2=1\). By Cauchy–Schwarz the first seven absolute terms in \(\sum_l(2l+1)|j_l|\) sum to at most 7. The remaining terms sum to at most \(x^7/[13!!(1-x/15)]\). Multiplication by \(x/y\) gives a bound less than \(39.34/y\).

The finite computation covers \(1\le x\le5,\ 4\le y\le40,\ y\ge x+3,\ -1\le\mu\le1\). This includes the remaining range \(y\ge x+\pi\). After multiplication by \(e^{-i(y-x)}\), the comparison is between \(e^{i(x-y(1-\mu))}\) and
\[
C=\frac{x}{y}\sum_{l=0}^{11}(2l+1)i^l P_l(\mu)j_l(x)
  \frac{p_l(i/y)\overline{p_l(i/x)}}{|p_l(i/x)|^2}.
\]
The omitted complex tail has modulus at most \(5^{12}/[23!!(1-5/25)]<1/512\). A box passes if \(|C|<1-1/512\) throughout, or if either component of \(e^{i(x-y(1-\mu))}-C\) stays outside \([-1/512,1/512]\). The certificate uses interval addition, multiplication and positive-denominator division; each elementary binary64 result is expanded by one adjacent representable number in the proper direction. All grid endpoints and bisections are exact dyadics. The script uses polynomial formulas for the Hankel factors (with a positive denominator) and the three-term Legendre recurrence. It evaluates \(j_l\) by its alternating power series through term \(m=10\), adding an interval bounding the first omitted term; the absolute terms decrease from that point throughout the parameter range. Sines and cosines use Taylor bounds after division by 128, seven applications of the double-angle identities and the Lipschitz constant one for the box radius. Thus there is no reliance on a sampled sign or the library accuracy of a transcendental function.

| Bisection level | Boxes tested | Still undecided |
|---:|---:|---:|
| 0 | 559584 | 8175 |
| 1 | 63884 | 17911 |
| 2 | 140826 | 38991 |
| 3 | 308528 | 45165 |
| 4 | 357432 | 5002 |
| 5 | 39144 | 0 |

Children disjoint from \(y\ge x+3\) are skipped. These tests and the tail bounds prove that \(U\ne0\) at every \(y\ge x+\pi\).

**What worked.** Both the exact angular dependence and the phase relative to the incident wave matter. Checking the two components of the total field retains cancellations that absolute modal bounds lose. **Where the simpler test failed.** For \(ka=2\) and larger the scattered modulus can exceed one on the forward axis near the true wall in floating-point tests. Requiring a uniform global bound below one for the scattered modulus discards the phase and is stronger than the exterior-shell exclusion needed here.

## Experiment 2. Can the rival protrude into the shell?

No rival can reach \(y\ge x+\pi\): at its farthest point beyond the true ball, continuity along the exterior radial ray would force a zero of \(U\). In the scaled coordinates put \(E=\mathbb R^3\setminus\overline B_x\) and let \(G\) be the unbounded common exterior. If the rival protrudes beyond the true ball, \(E\setminus\overline G\) has a nonempty open component \(C\) in \(x<y<x+\pi\). Indeed the protruding obstacle has an open subset in this set, and outside the enclosing ball all points belong to \(G\).

The real and imaginary parts of \(U\) vanish on \(\partial C\), using the true sphere condition or exterior traces from \(G\). They belong to \(H^1_0(C)\): truncate their positive and negative parts below height \(\epsilon\), mollify the compactly supported truncations and pass to the limit. They are linearly independent on every open set in \(E\) by continuation and the traveling-wave asymptotic. Thus eigenvalue 1 on \(C\) has multiplicity at least two and \(\lambda_1(C)<1\). But the concentric shell \(x<y<x+\pi\) has first Dirichlet eigenvalue exactly 1, with positive eigenfunction \(\sin(y-x)/y\). Domain monotonicity contradicts this. Consequently the rival is contained in the true ball. For \(x<\pi\), a discrepancy within \(B_x\) already contradicts \(\lambda_1(B_x)>1\). The argument below handles all \(x\le5\).

**What worked.** Exterior control is needed only a half-wavelength away from the wall. Applying the spectral argument in a shell establishes inclusion without any regularity assumption on its intersection with the rival. **Where it stops.** At larger sizes, a strictly smaller obstacle still has enough space to support a repeated shell eigenvalue.

## Experiment 3. Inside the ball, force the rival to touch the equator

The weights \(w_l=(2l+1)i^lP_l(0)\) at the equator are zero for odd \(l\) and positive real for even \(l\), with \(w_0=1,\ w_2=5/2\). Define
\[
V_l(y)=xy\,[j_l(x)n_l(y)-n_l(x)j_l(y)].
\]
It solves \(V_l''+(1-l(l+1)/y^2)V_l=0\), with \(V_l(x)=0,\ V_l'(x)=1\) by the Wronskian. The equatorial imaginary trace has the form
\[
\Im U(y,0)=-\frac1{xy}\sum_{l\ {\rm even}}w_l
    \frac{j_l(x)}{|h_l(x)|^2} V_l(y).
\tag{1}
\]

For \(0<x\le5,\ l\ge2\), the regular solution \(f_l(y)=y j_l(y)\) is positive on \(0<y\le x\). For \(l=2\) this follows on \((0,\pi]\) from centrifugal Sturm comparison with \(f_0=\sin y\) (equivalently, the positive angular potential increases the first Dirichlet eigenvalue in a ball). On \([\pi,5]\) it follows from the bounds below. Larger angular orders further increase the radial first eigenvalue. Therefore \(V_l(y)=f_l(x)f_l(y)\int_x^y f_l(s)^{-2}\,ds<0\) on \(0<y<x\). For \(0<x-y\le\pi\), putting \(\psi(s)=-V_l(x-s)>0\) in its ODE gives
\[
\psi(s)=\sin s+\int_0^s \sin(s-v)\frac{l(l+1)}{(x-v)^2}\psi(v)\,dv \ \ge\sin s.
\]
In particular \(-V_2(y)\ge\sin(x-y)\) in this range.

The monopole is \(V_0(y)=-\sin(x-y)\). At \(x\le\pi\) it has \(j_0(x)\ge0\) and contributes nonnegatively to (1). For \(\pi<x\le5\), where \(j_0(x)<0\), the following inequality handles the opposite sign:
\[
\tfrac52 j_2(x) >
 |j_0(x)|(1+3/x^2+9/x^4)
 =|j_0(x)|\, |h_2(x)/h_0(x)|^2.
\tag{2}
\]
Indeed \(j_2/|j_0|=1-3/x^2+3\cos x/(x\sin x)\). For \(x\) between \(\pi\) and \(3\pi/2\) the last quotient is nonnegative, giving \(j_2/|j_0|\ge1-3/\pi^2> (2/5)(1+3/\pi^2+9/\pi^4)\). For \(3\pi/2\le x\le5\), use \(x>4.5,\ 0\le\cos x<0.3,\ -\sin x>0.95\). The resulting lower bound \(1-3/4.5^2-0.9/(4.5\cdot0.95)>0.64\) exceeds \((2/5)(1+3/4.5^2+9/4.5^4)\). This also proves positivity of \(j_2\) beyond \(\pi\), including \(j_2(\pi)=3/\pi^2\).

If \(x-y\le\pi\), (2) and the bound on \(-V_2\) show that the quadrupole dominates any adverse monopole. If \(\pi<x-y<5\), the monopole sign itself is favorable. Consequently \(\Im U(y,0)>0\) everywhere on the punctured inner equatorial disk at every \(x\le5\). At \(y\downarrow0\) it tends to \(+\infty\): the strictly positive quadrupole contribution is asymptotic to a positive constant times \(y^{-3}\) since \(j_2(x)>0\); the monopole is \(O(y^{-1})\) and all higher terms are nonnegative.

No rival wall can cut the interior of that punctured disk since it would require \(U=0\) there. The connected disk must lie in the rival or entirely in its exterior. The latter is impossible by the blowup just proved, since the physical field is bounded on compact parts of its closed exterior. Combined with the inclusion from Experiment 2, the rival boundary must contain the true equator.

**What worked.** All high even modes have the same sign in the relevant component. The sign remains valid below the smallest radii despite the singular continuation. **Where it stops.** The quadrupole inequality and positivity of the regular radial wave have finite frequency ranges. An extrapolation to arbitrary \(ka\) would need additional control of the lower modes.

## Experiment 4. Propagate the equator without assuming the rival is symmetric

The ball continuation is axisymmetric. Away from its center it satisfies the Dirichlet condition on every rival boundary by taking exterior traces. If at any off-axis point the azimuthal direction were transverse to the rival boundary, projection of that boundary patch to the two meridian variables \((\rho,z)\), with \(\rho\) the distance from the axis and \(z\) axial distance, would contain an open set by the inverse function theorem. There \(U\) would vanish, contrary to unique continuation. Hence the azimuthal rotation field is tangent everywhere off the axis and vanishes on the axis. Its flow preserves the rival boundary. The local meridian profile at every positive \(\rho\) is a \(C^2\) curve.

At any common point of the true spherical meridian and the rival profile away from the axis, the profiles are tangent because the rival lies inside the ball. The real scalar \(v=\Re U\) is analytic there, vanishes on both profiles, and is nontrivial by continuation to infinity. It solves \(\Delta_{\rho,z}v+\rho^{-1}v_\rho+v=0\). Its leading Taylor term at the point is a nonzero homogeneous harmonic polynomial of degree \(n\ge1\). With tangent coordinate \(s\) and normal coordinate \(t\), its vanishing along the true meridian forces this term to be \(c\,\Im(s+it)^n,\ c\ne0\). In the gap between two tangent graphs \(t=o(|s|)\), the normal derivative has magnitude \((n|c|+o(1))|s|^{n-1}\) and a fixed sign on each side of \(s=0\). A nonzero gap would give two zeros on the same normal segment, contrary to Rolle's theorem. The profiles coincide locally.

The common-point set on the open spherical meridian joining the poles is therefore open as well as closed. It contains the equator, hence all of that meridian; rotation and closure give the whole true sphere in the rival boundary. Its connected exterior cannot reach an interior point of this sphere. Since the rival is contained in the ball and is the interior of its closure, it equals the ball.

**What worked.** The known analytic continuation makes the meridian contact local and excludes branching at critical zeros. Connectedness of the exterior settles the possible internal geometry of a disconnected competitor after inclusion. **Where it stops.** For an unstructured true shape a meridional scalar equation and a punctured-space continuation need not exist.

## Experiment 5. Preserve uniqueness under nonspherical perturbations

**Corollary.** Fix \(0<x<j_{3/2,1}=4.493409\ldots\), where \(j_{3/2,1}\) is the first positive zero of \(J_{3/2}\), and use the same scaled coordinates and incident wave. Every true obstacle in a sufficiently small \(C^2\) normal-graph neighborhood of \(B_x\) is identified among **all** admissible sound-soft obstacles by this wave. Through \(x=5\) every such perturbed obstacle still contains every matching rival. In the latter range, if the perturbed true boundary has no relatively open real-analytic patch, the result remains uniqueness against all rivals.

Experiment 1 actually shows \(\inf_{y\ge x+3,\mu}|U(y,\mu)|>0\): the interval test starts at \(y=x+3\), and for \(0<x\le1\) the elementary \(29/12\) estimate applies there as well. Strict positivity becomes a uniform lower bound by compactness and the plane-wave asymptotic. For a \(C^2\)-small normal-graph perturbation the physical total field is uniformly close to \(U\) on that fixed outer region. To see the required continuity, extend the boundary perturbation to a diffeomorphism supported in a small tube, truncated on a fixed sphere outside \(B_{x+2}\). Pull back the Dirichlet variational problem with the exact exterior outgoing Dirichlet-to-Neumann boundary term. The volume coefficient matrix and volume density converge uniformly to the unperturbed ones. The exterior term, forcing at the outer sphere, and zero-Dirichlet inner trace space are fixed. The truncated operator is invertible by direct-problem well-posedness, so the pulled-back fields converge in \(H^1\). In particular their difference \(w\) tends to zero in \(H^1\) on \(x+1/2<y<x+1\), where the change of variables is the identity. Choose a smooth cutoff supported outside the inner face and equal to one beyond the outer face. The outgoing Green representation applied to the product bounds \(|w|\) uniformly at \(y\ge x+3\) by a constant times this annular \(H^1\) norm (the kernel is uniformly bounded for separations at least two). This proves the asserted persistence of nonvanishing.

Every competitor is now confined inside \(B_{x+3}\) by its farthest point. The perturbed true obstacle \(D\) contains \(B_{x-\epsilon}\) and is contained in \(B_{x+\epsilon}\) for arbitrarily small fixed \(\epsilon>0\) if the neighborhood is chosen accordingly. If a rival protruded outside \(D\), a discrepancy component in its true exterior would lie in the concentric shell of width \(3+\epsilon<\pi\), which contradicts the same Dirichlet eigenvalue argument as Experiment 2. Thus every rival is contained in \(D\). When \(x<j_{3/2,1}\), take \(\epsilon\) so that \(x+\epsilon<j_{3/2,1}\) as well. The ball \(B_{x+\epsilon}\) then has its third Dirichlet eigenvalue above 1, whereas a discrepancy would provide two real independent eigenfunctions at 1 on a connected domain where the first eigenvalue is strictly smaller. Min–max excludes the discrepancy.

For the alternative condition, a protrusion of \(D\) outside a rival would supply an exposed patch of \(\partial D\) where the rival field is analytic and vanishes. Indeed connect an interior point of \(D\) outside the rival to infinity in the rival exterior and take the first contact from infinity. Work on the resulting chart. A nonzero analytic real component vanishes on its boundary patch. Choose a point of least vanishing order on that patch and take a derivative of one order less that has nonzero gradient at this point. This derivative vanishes everywhere on the patch, so its regular level set gives a relatively open analytic hypersurface there by equal dimension. This is excluded by the stated boundary condition.

**What worked.** The enclosure has a strict margin in shell width. Its stability yields uniqueness for an open family of nonspherical shapes, including analytic ones, without prescribing the rival's location or size. **Where it stops.** For \(x\ge j_{3/2,1}\), inclusion still holds locally in shape. Finishing the argument for all analytic perturbations in that range would need a substitute for the exact sphere's equatorial modal signs.
