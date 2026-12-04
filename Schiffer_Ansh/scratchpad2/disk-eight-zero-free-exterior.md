# The traveling-plane total has no exterior zeros for the disk at \(kR=8\)

For the unit sound-soft disk, a unit-amplitude traveling plane at \(k=8\) produces a total field satisfying

\[
 |U(r,\theta)|>0.045\min\{1,r-1\}\quad(r>1),\qquad
 |\partial_rU(1,\theta)|>0.045 .
\]

The bounds hold for every incidence by rotation. If a smooth rival has the same full column, it must lie in the closed disk. Otherwise its radially farthest point lies in the open disk exterior and is accessible by a radial ray from infinity. The two total fields agree on the ray by Rellich and continuation. The rival's zero boundary trace would force an exterior zero of the disk total.

## Verification

Write \(x=8r\) and let \(\theta\) be the angle from the incident direction. The exact field is \(U=e^{ix\cos\theta}+S\), where

\[
 S=\sum_{n\ge0}c_n H_n^{(1)}(x)\cos(n\theta),\qquad
 c_n=-(2-\mathbf1_{n=0}) i^n J_n(8)/H_n^{(1)}(8).
\]

For \(x\ge8\), Nicholson's integral makes the Hankel modulus decreasing in its argument and increasing in nonnegative integer order. Thus the absolute value of each scattered coefficient is bounded by \(A_n=(2-\mathbf1_{n=0})|J_n(8)|\). Its first radial derivative is bounded by \(D_nA_n\), where \(D_n=1+n/8\) for \(n\ge1\). The order-zero derivative uses \(D_0=2\), checked at \(x=8\) by the same monotonicity and \(H_0'=-H_1\). The radial Bessel equation and its derivative bound the second and third radial derivatives. Sonine's inequality and a geometric series give \(\sum_{n\ge36}2(1+n)^4 4^n/n!<10^{-9}\), covering the omitted values and the derivative bounds used below. [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Bessel recurrence](https://dlmf.nist.gov/10.6) · [Poisson integral for Bessel functions](https://dlmf.nist.gov/10.9.E4)

On \(8\le x\le16\) the checker uses \(W=U/(x-8)\), extended by \(U_x(8,\theta)\) at the wall. Since \(U(8,\theta)=0\), it can write \(W=\int_0^1 U_x(8+t(x-8),\theta)\,dt\). Bounding the first 36 modes with Arb and adding the tail gives \(|W_{xx}|\le5\) and \(|W_{\theta\theta}|\le590\). For \(x\ge16\) it gives \(|S_{xx}|\le8\) and \(|S_{\theta\theta}|\le147\), with the incident plane differentiated directly. On a rectangle in \((x,\theta)\), bilinear interpolation from four corner evaluations has error at most \((\Delta x)^2\sup|U_{xx}|/8+(\Delta\theta)^2\sup|U_{\theta\theta}|/8\). This follows by applying one-dimensional linear interpolation in each variable and using the fact that its weights are nonnegative and sum to one. The same estimate applies to \(W\) and \(S\).

On each rectangle the code proves either that \(|S|<1-0.045\) or that all four values of \(U\) (of \(W\) at the wall) have a common real projection greater than the interpolation error, the modal tail error, and the requested margin combined. This margin is \(0.045/8\) for \(W\) and \(0.045\) for \(U\). It uses symmetry to check \(0\le\theta\le\pi\). On \(x\ge112\), bounding the first 36 scattered modes by their Hankel moduli at 112 and adding the uniform tail gives \(|S|<1-0.045\) all the way to infinity. The 160-bit certificate completed with 52,026 collar rectangles and 9,636 rectangles on \([16,112]\). [Reproducible Arb calculation](disk_eight_exterior_check.py)

## Transfer to nearby shapes and frequencies

For all sufficiently small \(C^{2,\alpha}\) normal graphs over the unit disk and all \(k\) sufficiently close to 8, the native total remains zero-free in the open exterior for every incident direction. To see this, pull the problem back by a collar diffeomorphism that is the identity outside a fixed reporting disk. The fixed outgoing exterior inverse and local boundary estimates give convergence in \(C^1\) on a compact collar and uniform \(C^{1,\alpha}\) bounds there, uniformly in incidence by compactness. The perturbed complex conormal is bounded away from zero. Integrate along a short outward normal segment, projecting onto the phase of the conormal at its own starting point. The Hölder bound gives a uniformly positive projected derivative in that collar. On each fixed remaining compact exterior annulus ordinary uniform convergence preserves the disk margin. The scattered field on the unbounded remainder is \(O(r^{-1/2})\) uniformly, by Green representation from the fixed reporting circle with bounded Cauchy data. This includes ellipses of sufficiently small positive eccentricity and gives no numerical eccentricity threshold.

For any of these nearby shapes \(W\), every equal-data rival \(K\) must be contained in \(W\). If a point of \(K\) were in the open exterior of \(W\), join it to infinity by a path in that exterior. The first contact with \(K\), approached through the unbounded common exterior, would force the native total to vanish. This containment argument uses only connectedness of the reference exterior. Applied to the analytic near-disk perturbations with the [marked depth-strip capacity obstruction](pole-box-branch-capacity.md), the outer and inner exclusions apply simultaneously. The marked family excludes strictly buried rivals on a compact positive band chosen inside the neighborhood of 8. The [contact theorem](../scratchpad/contact-audit.md) handles a contained rival meeting the rim.

**What worked.** Dividing the field by its boundary distance keeps the collar estimate uniform all the way to the native wall. Interpolating the scattered part separately makes the large exterior inexpensive to verify. **Where it stops.** The radial derivative estimate concerns the modulus of the complex conormal. The disk estimate by itself allows strictly buried rivals.
