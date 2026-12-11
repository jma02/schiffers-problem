# One prescribed traveling wave identifies every planar Jordan solid without an analytic wall arc

Let \(K\) be a bounded filled planar \(C^2\) Jordan solid with **no nonempty real analytic open subarc** on its wall. At every prescribed \(k>0\) and direction \(d\), its full complex sound-soft far field for that single traveling plane wave identifies \(K\) against every admissible planar sound-soft competitor, including disconnected competitors. There is no size condition and no choice of direction after seeing the obstacle.

In fact **the physical exterior contains no common real zero arc of the two quadratures**. The proof uses the [finite-wall characteristic theorem](finite-wall-free-characteristic.md), a disk uniformization, and the following growth argument. No meromorphic extension of either wall and no assumption of finite covering degree is made.

## 1. Two singular harmonic functions and the traveling-wave bound

Suppose \(u,v\) are holomorphic in the unit disk with \(H=\Re u>0,\ J=\Re v>0\), both with radial limits zero almost everywhere. Let \(a,b\ne0\) be complex constants. Suppose throughout the disk
\[
   |\Im(ae^u+be^v)|
       \le C\big( e^{(H+J)/2}+\log(2+|u|+|v|)\big).          \tag{1}
\]
Then \(H=J\).

Indeed let \(P=\log|1+u|+\log|1+v|\). This is positive harmonic and has an absolutely continuous representing measure. Each logarithm is the real part of a holomorphic logarithm with bounded imaginary part. The nonconstant real and imaginary Fourier parts have identical mean squares on concentric circles, so their \(L^2\) means stay bounded. The assertion follows from the Poisson representation, or by weak \(L^2\) convergence of the radial densities.

For a large constant \(A>0\) let \(h=H-J-P-A\). On \(h>0\), divide (1) by \(|a|e^H\). Since \(\log(2+|u|+|v|)\le C_0+P\), we obtain
\[
 |\sin(\Im u+\arg a)|
  \le C_1(e^{J-H}+e^{(J-H)/2}+(1+P)e^{-H})<1/2
\]
by choosing \(A\) large enough. On each connected component \(O\) of \(h>0\), \(|\Im u-c|\le\pi\) for some real constant \(c\). For \(\epsilon>0\) form on \(O\)
\[
          \left[h-\epsilon\{\Re((u-ic)^2)+\pi^2\}\right]_+
\]
and put it equal to zero elsewhere. This is subharmonic on the disk by pasting, since its limit is zero on the interior boundary of \(O\). It is bounded above by \(1/(4\epsilon)\), because the expression inside the positive part is at most \(H-\epsilon H^2\). It is also bounded by \(H\), so its radial limits are zero almost everywhere. The submean inequality on concentric disks and dominated convergence force it to vanish. Sending \(\epsilon\) to zero rules out such a component. Reversing \(u,v\) gives \(|H-J|\le P+A'\).

The positive harmonic functions \(H,J\) have singular representing measures by their zero almost-everywhere radial limits. Passing to boundary measures in the last inequalities shows that their difference is dominated in both signs by an absolutely continuous measure. Hence it is zero. This proves (1)'s consequence, including \(u-v\) constant purely imaginary.

## 2. Uniformize the common curve

Let \(E=\mathbb C\setminus K\), \(E^*=\{\bar z:z\in E\}\). Let \(f\) map the exterior of the unit disk conformally onto \(E\), with \(f(t)=c t+O(1)\) at infinity, \(c>0\). It extends homeomorphically to the boundary. Use independent characteristics \(z=x+iy,\ w=x-iy\), with logarithmic coordinates
\[
         z=f(e^u),\qquad w=f^\#(e^v),
       \qquad f^\#(t)=\overline{f(\bar t)},\qquad
         \Re u,\Re v>0 .
\]
The physical diagonal lifts to \(v=\bar u\). The two real quadratures extend as single-valued holomorphic functions on this product of right half-planes by the single-layer kernel, with the logarithms fixed on the physical diagonal.

Suppose there is a physical common zero arc. It suffices to take a regular real analytic subarc. Indeed any nonzero real quadrature has locally finitely many analytic nodal branches with distinct tangents by the leading harmonic polynomial in polar coordinates. An arc of joint zeros contains an open ordinary part of one branch. Complexifying gives a nonconstant holomorphic arc of joint zeros. Take an irreducible one-dimensional component of the joint analytic set carrying this germ. Neither quadrature vanishes identically. Normalize the component as a Riemann surface and take its universal cover. These steps use the standard normalization theorem for analytic curves (the map to the component is finite over small neighborhoods, proper and with finite fibers) and uniformization of simply connected Riemann surfaces. The universal cover is the disk, since a coordinate mapped to a half-plane gives a nonconstant bounded holomorphic function after a Cayley transform. Write \(u,v\) also for the resulting holomorphic functions on that disk.

Both have finite radial limits almost everywhere. For instance the Cayley transforms have radial limits by Fatou's theorem, and the exceptional boundary value representing infinity occurs on a null set by boundary uniqueness. On a radius with finite limits, the two endpoints cannot both be interior to the right half-plane. Otherwise the projected path converges in the closed analytic component. Its normalized lift converges by local properness, connectedness of its tail cluster set and finiteness of the fiber. Over a small evenly covered neighborhood the final lifted radius would then converge to an interior point of the universal cover, which is impossible.

If exactly one limit is on the imaginary axis, the corresponding physical coordinate reaches \(\partial K\) or its conjugate and the other coordinate has a free finite limit. The [finite-wall theorem](finite-wall-free-characteristic.md) forces an analytic wall subarc. This is excluded by hypothesis. Thus
\[
            \Re u\longrightarrow0,\qquad \Re v\longrightarrow0
              \quad\text{radially almost everywhere}.            \tag{2}
\]
This reasoning makes no assertion about how many times either projection of the zero curve covers its image.

## 3. The physical growth estimate on all sheets

Put \(\delta=d_1+i d_2\). The two joint zero identities give
\[
  e^{ik(\bar\delta z+\delta w)/2}=-W,\qquad
  e^{-ik(\bar\delta z+\delta w)/2}=-\widetilde W ,
\]
where \(W\) is the continued outgoing scattered wave and \(\widetilde W\) the continued conjugate. On the product of the two half-planes,
\[
         |W|+|\widetilde W|
           \le C(1+|u|+|v|)\exp\{C e^{(H+J)/2}\}.               \tag{3}
\]
Here is a uniform check near the wall and through all winding numbers. The source kernel is an entire Bessel series in \((z-y)(w-\bar y)\) plus a second such series multiplied by \(\log(z-y)+\log(w-\bar y)\), where \(y\in\partial K\). Absolute summation, using the factorial-squared denominators and at most harmonic-number coefficients, gives the exponential in (3), since \(|z-y|\le C e^H,\ |w-\bar y|\le C e^J\). The conormal densities of the physical layers are bounded.

Write \(y=f(\eta)\), \(|\eta|=1\). Factor
\[
 z-y=e^u(1-\eta e^{-u})
            \frac{f(e^u)-f(\eta)}{e^u-\eta}.
\]
The last quotient is continuous and nonzero on the compactified closed exterior times the unit circle, with diagonal value \(f'(\eta)\) by the \(C^{1,\alpha}\) boundary regularity of the conformal map and its inverse. Its logarithm is bounded there: contract the first argument to infinity, where the quotient is the same positive constant \(c\) for all \(\eta\). The principal logarithm of \(1-\eta e^{-u}\) has bounded imaginary part and uniformly bounded integral of its absolute value in \(\eta\), by the integrable logarithmic singularity on the circle. The boundary Jacobian is bounded. The conjugate factor uses the corresponding conjugate branches, so on the physical diagonal the logarithm sum is the real logarithm of the squared distance. These estimates give (3), with exactly the linear sheet factors displayed there.

Taking the larger modulus of the two incident terms gives (1) for \(a=c\bar\delta,\ b=c\delta\), since \(f(e^u)-ce^u\) and its reflected counterpart are bounded throughout. By (2) and Section 1, \(u-v\) is constant imaginary. On the original lifted real arc \(v=\bar u\), so \(\Im u\) is constant. That arc therefore lies on a single conformal radius \(z=f(r e^{i\theta_0})\), \(r>1\). The physical field is real analytic along the entire radius. Vanishing on an open interval forces vanishing out to infinity, contradicting the unit-modulus incident plane and decaying scattered wave. This proves the claimed absence of common exterior arcs.

## 4. From the arc exclusion to all rivals

Let \(D\) be any matching admissible filled solid. If some point of \(D\) lies in \(E\), join such a point to infinity in \(E\). The last hit of \(D\) has a one-sided exterior neighborhood in the unbounded common fluid, by the local \(C^2\) graph and the final exiting path. Rellich equality and zero trace give an open common zero arc of the field for \(K\) in \(E\), impossible. Thus \(D\subset K\). If the containment is proper, part of \(\partial K\) lies outside \(D\), since otherwise any point of \(K^\circ\setminus D\) could not reach infinity in the connected exterior of \(D\). The field for \(D\) then extends through an open patch of \(\partial K\) on which it vanishes. The planar nodal branch argument gives an analytic subarc of \(\partial K\), again impossible. Hence \(D=K\).

**Limit.** The almost-everywhere boundary step currently uses the absence of every open analytic wall arc. A single nonanalytic marker rules out strict burial but alone does not supply (2). The proof does not decide the case of two arbitrary nested analytic walls.
