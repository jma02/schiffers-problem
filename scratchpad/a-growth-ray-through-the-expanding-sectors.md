# A growth ray through the expanding two-sector host

The four finite decay ends of the exponential-curvature insert are shielded in the [selected expanding sectors](counterexample_expanding_sectors.json). A ray in a growth sector nevertheless excludes an exactly silent insert for every incident traveling plane at every positive frequency. The insert here is the exact exponential-curvature wall with zero first Fourier coefficients of the curvature radius, and its remaining controls may range throughout the [specified coefficient box](counterexample_exponential_end_access.py). This exclusion is independent of double eigenvalue accuracy or any boundary sampling used for the physical trial.

Use the unrotated, unscaled insert of the stored host. Write
\[
 \phi=27\pi/16-0.015,\quad v=e^{i\phi},\quad
 t=vr,\quad h(r)=g(vr),\qquad 1\le r<\infty.
\]
On this straight ray the two physical projections \(z(vr)\) and \(\overline{w(vr)}\) avoid both owners and escape to infinity. Their moduli are highly unequal.

## Access and tail bounds

The [interval witness](counterexample_expanding_growth_access.py) covers \(1\le r\le4\) with 768 closed boxes. It uses the physical unit-circle anchor and the coefficient intervals of the finite-decay-end check. On each radial subinterval it encloses both entire coordinate arcs with their first derivatives and advances the endpoint by midpoint integration with the second derivative remainder. To check each owner, the actual material is contained in its rectangle in radius and unwrapped polar angle. The witness certifies that each projected box stays outside each rectangle. The greatest owner radius is below \(4.1\).

For \(F=z(vr),w(vr)\), respectively, write \(F'=b e^h\) with \(b=v,-\bar v/r^2\), put \(\ell=0,-2\), and define
\[
 B=be^h/h',\qquad E=F/B-1,\qquad
 D=h'+\ell/r-h''/h'.
\]
Direct differentiation gives \(E'=-DE+h''/h'-\ell/r\). The interval bounds at four are
\[
 |E_z(4)|<0.056,\quad |E_w(4)|<0.097,\qquad
 |B_z(4)|>545770,\quad |B_w(4)|>34100 .
\]
For every \(r\ge4\), bounding the lower powers by their values relative to the leading power at four gives \(\operatorname{Re}h'>0.17r^3\) and \(|h''/h'|<5/r\). In particular \(\operatorname{Re}D\ge 0.17r^3-7/r>14/r\) and the disturbance has modulus at most \(7/r\). The disk \(|E|\le1/2\) is forward invariant by differentiating \(|E|^2\) on its boundary. Also \((\log|B|)'=\operatorname{Re}D>0\). Both moduli \(|F|\ge |B|/2\) therefore exceed the outer owner radius for the whole remaining ray. The same scalar differential inequality gives \(E=O(r^{-4})\): on sufficiently large \(r\), a barrier \(M r^{-4}\) has inward derivative larger in magnitude than its own rate of decrease at its boundary, for \(M\) chosen large enough to include the initial error and dominate the disturbance. Equivalently integrate the damped equation using \(\operatorname{Re}D\ge c r^3\).

## The plane and the compact boundary layer on that determination

In particular, on this growth ray,
\[
 z\sim v e^h/h',\qquad
 w\sim-\bar v e^h/(r^2h'),\qquad |w|/|z|\sim r^{-2}.
\]
The continuous phase of \(z\) is \(\operatorname{Im}h+O(1)\), because \(h'\) stays in the right half-plane and \(|E|<1/2\). Here the coefficient of \(r^4\) in \(\operatorname{Im}h\) is strictly below \(-0.003\). Thus for any incident direction \(|d|=1\) there is a sequence tending to infinity with \(\arg z=\arg d-\pi/2\pmod {2\pi}\). On it the continued incident field obeys
\[
 \left|\exp\{ik(\bar d z+d w)/2\}\right|
   \ge \exp\{k(|z|-|w|)/2\}.
\]

The scattered field has a single-layer representation on the compact native boundary, with density given up to sign by the native total conormal. Its kernel is a constant multiple of \(H_0^{(1)}(\xi_y)\), where \(\xi_y=k\sqrt{D_y}\) and \(D_y=(z-y)(w-\bar y)\). Follow the logarithm of \(D_y\) from the physical wall along the certified path. On the finite access it exists and is uniformly bounded in the source \(y\) by compactness and separation. On the infinite tail, \(z-y=z(1-y/z)\) and \(w-\bar y=w(1-\bar y/w)\), with the factors in parentheses close to one. Their continuous logarithms are thus uniformly bounded up to the determinations fixed on the finite access. The formulas above imply
\[
 |\log D_y|=O(1+r^4),\qquad |\xi_y|=O(k|z|/r)
\]
uniformly on the source. The first bound includes all windings.

On any such logarithm sheet, the convergent integer-order Bessel series bounds the kernel by \(C(1+|\log \xi_y|+|\xi_y|)e^{|\xi_y|}\). Indeed the absolute series for \(J_0\) is bounded by \(\cosh|\xi_y|\), the logarithmic term multiplies \(J_0\), and the remaining series has harmonic-number coefficients bounded by the summation index. Integration over the compact source gives \(|u^{\rm sc}|\le\exp(o(|z|))\) for each fixed \(k>0\). [Integer-order Bessel series](https://dlmf.nist.gov/10.8) · [Defining series of the first kind](https://dlmf.nist.gov/10.2)

The physical layer continues along the indicated pair of paths because neither projected coordinate touches a source. If the native total vanished on the insert, the complexified wall identity would continue along this ray. The exponential lower bound for the plane contradicts the layer bound on the selected sequence. Covering the finite decay ends therefore leaves this specific native geometry excluded.

~~~sh
python scratchpad/counterexample_expanding_growth_access.py
~~~
