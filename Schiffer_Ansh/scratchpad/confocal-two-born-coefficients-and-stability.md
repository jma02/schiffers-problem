# The first Born coefficient determines the full confocal channel, with a sharp noise exponent

Choose two confocal smooth three-dimensional prolate Dirichlet walls. The outer one at \(r=a\) and both foci and their frame are fixed. The inner radius is \(b<a\). Select an angular spheroidal mode excited by the one prescribed incident plane wave at the one measured \(k>0\). One receiver projects the complex outgoing column onto that mode. Put a model surface interaction of strength \(tq\) on the outer wall, with \(q=1/h_r\) where \(h_r\) is the metric scale factor of the chosen radial coordinate on that wall. This makes the jump of the coordinate derivative equal to \(t\) times the field. On concentric spheres in ordinary radial coordinates the weight is constant. The input coefficients below are derivatives of that trial model at zero coupling; one unmodified physical experiment returns only its actual far field.

## The quadratic and cubic coefficients

Let \(J,O\) be regular and outgoing radial solutions, \(T(r)=J(r)/O(r)\). The native radial field in the inner background is proportional to \(J(r)-T(b)O(r)\). The scalar Green trace eigenvalue in the outer jump equation is
\[
 z=c_a O(a)[J(a)-T(b)O(a)]=c_a O(a)^2[T(a)-T(b)].
\]
The jump normalization \(c_a\ne0\) is independent of \(b\), since the Wronskian of \(J-T(b)O\) and \(O\) is the Wronskian of \(J,O\). The endpoint column difference \(\delta=F_{D,j}-F_{K,j}\) is another known nonzero constant times \(T(a)-T(b)\). Thus \(\delta=\beta z\) with a fixed \(\beta\ne0\), independent of the inner radius. The outer weighted layer is diagonal in this calibrated angular channel. Its far-field change and all positive-order coefficients are
\[
 F_{t,j}-F_{0,j}=\frac{\beta t z^2}{1+t z},\qquad
 b_n=(-1)^{n-1}\beta z^{n+1}\quad(n\ge1).
\]
In particular a noise-free two-term reconstruction is \(\delta=-b_1^2/b_2\) when \(b_1\ne0\); the silent case \(b_1=0\) gives \(\delta=0\). These identities apply to each active mode separately. A silent single channel permits genuinely different inner and outer walls. [Separated surface-layer calculation](delta-wall-born-cayley-summation.md)

## One coefficient suffices on the physical circle

Choose the outgoing radial normalization \(p(r)\operatorname{Im}(\bar O O')=1\), where \(p>0\) is the separated radial flux factor. The derivative jump gives \(c_a=i p(a)\) in this normalization. Since \(T=(1+\bar O/O)/2\),
\[
 z=\frac{i p(a)}2\left[|O(a)|^2-O(a)^2\frac{\bar O(b)}{O(b)}\right],
 \qquad \operatorname{Im}z=\frac{|z|^2}{p(a)|O(a)|^2}.
\]
Among the two square roots of \(b_1/\beta\), exactly one has positive imaginary part whenever \(b_1\ne0\). It is the physical \(z\). The vanishing case recovers \(z=0\). Thus a single complex distorted first Born coefficient determines the exact endpoint amplitude of that mode and its entire finite-coupling response. Applied mode by mode this recovers the full difference column from the full first-coefficient column. The constants depend only on the known outer spheroid, the chosen radial and angular normalizations, the frequency and the prescribed direction. If the buried obstacle's radius is unknown within the given confocal family, the known outer radius also provides a size bound. The [bounded-prior modal theorem](all-dimensional-ellipsoid-adaptive-receivers.md) permits a high active mode that recovers that entire inner radius range from the recovered endpoint amplitude.

For any two physically allowed \(z,w\) the same circle directly gives
\[
 |z^2-w^2|\ \ge\ |z-w|(\operatorname{Im}z+\operatorname{Im}w)
 \ \ge\ |z-w|^3/[2p(a)|O(a)|^2].
\]
The single complex first coefficient already attains the pairwise one-third stability exponent. Only the complex signal has this property throughout the circle: whenever the radius crosses an interior silent mode, one can choose radii producing \(z=x+iy,\ w=-x+iy\) locally. They have identical magnitudes for all positive-order coefficients and different endpoint phases.

## Inner wall laws and local separated outer interfaces

The soft outer-coating formula requires only that the tested angular mode of the inner background be uncoupled and lossless. For example a real coordinate Robin law at \(b\) gives \(T_b=(c_b J+s_b J')/(c_b O+s_b O')\), with real coefficients, and still \(T_b=(1+\overline{c_b O+s_b O'}/(c_b O+s_b O'))/2\). Thus the first complex coefficient recovers the endpoint channel even if the inner homogeneous soft/hard law is unknown; in a known bounded confocal pencil, select the high mode from the cited size-and-label theorem to distinguish them.

More generally choose any fixed rotation of the two radial boundary traces at \(a\), \(R[f]=c f+s f'\), \(S[f]=-s f+c f'\), \(c^2+s^2=1\). At zero model strength impose continuity of both. At finite strength keep \(R\) continuous and impose \([S]=tR\); this pointwise real transmission law preserves flux and angular separation. For the hard endpoint \(R=f'\), this convention gives \([f]=-t f'\). Its infinite-strength endpoint is \(R=0\) on the tested plane. The two linear matching equations for the outgoing change and the interior multiplier have their original Wronskian, since the trace rotation has determinant one. Consequently all soft formulas hold with \(O(a)\) replaced by \((RO)(a)\) and \(T(a)\) by \((RJ)(a)/(RO)(a)\). The real Wronskian ensures \(R[O]\ne0\). The same local interaction permits the exact single-coefficient channel recovery at a real coordinate Robin or Neumann outer endpoint. A coordinate Robin law can have a spatially varying coefficient in physical unit-normal coordinates. This does not identify the internal profile of a lossless multilayer from that recovered single mode.

## Pairwise stability and its limit at a resonant wall

After fixed calibration the first two signals are \(z^2,z^3\). If \(|z-w|=s\le1\), either \(|z+w|\ge s/4\) and \(|z^2-w^2|\ge s^2/4\), or
\[
 |z^3-w^3|=\tfrac{s}{4}|3(z+w)^2+(z-w)^2|\ge 13s^3/64.
\]
Thus the maximum discrepancy of those two readings bounds the endpoint discrepancy with Hölder exponent \(1/3\). One can fit the two numbers jointly to their calibrated curve, including when a noisy denominator is near zero.

Suppose an admissible interior radius \(b_*\) gives an exact shell resonance of the chosen radial mode, \(T(b_*)=T(a)\). The real-axis radial Wronskian and \(O(b_*)\ne0\) give \(T'(b_*)\ne0\). For \(b=b_*\pm h\), write \(z_\pm=\pm c h+O(h^2)\), \(c\ne0\). The endpoint difference is of order \(h\). The quadratic readings differ by \(O(h^3)\), and every positive-order coefficient from the cubic signal onward has magnitude bounded by \(C(C'h)^{n+1}\). Even the supremum of the discrepancies in **all** positive-order coefficients of this channel is \(O(h^3)\). Therefore no pairwise stability exponent above \(1/3\) is possible across that resonance. Comparing a single displaced wall to the exactly silent one gives a different, square-root scale. The statement concerns recovery from positive-order single-channel coefficients. A known inner radius or its separately supplied uncoated zeroth-order reading carries additional information.

## Physical check

For the monopole channel of the unit-wavenumber plane, choose outer radius \(1+\pi\) and inner radii \(1\mp h\). The channel transfer parameter is \(z_\pm=\pm e^{\pm ih}\sin h\), and \(|\beta|=1\). The exact endpoint separation is \(\sin(2h)\), while the first-coefficient separation is \(2\sin^2(h)\sin(2h)\). The largest possible difference at orders \(n\ge2\) is at most \(2\sin^3 h\), so the stated first coefficient attains the supremum for small \(h>0\). At \(h=.01\) the endpoint separation exceeds .019998, while every positive-order coefficient differs by less than .000004. At \(h=.001\) the corresponding numbers are greater than .00199999 and less than \(4\,10^{-9}\). The exact sines and monotonicity give these inequalities directly.

For genuinely prolate foci with \(kf=1\), take semimajor coordinate \(a=8\), angular \(m=n=1\) and one nonaxial plane wave. An independent numerical calculation solves the two interface matching equations at complex trial couplings on a circle, then extracts the first derivative by Cauchy quadrature. The positive-imaginary root of that derivative recovered the physical endpoint at \(b=2.8,4.2,6.75,7.99\) with absolute errors below \(4.3\,10^{-14}\). It located a silent inner mode at \(b_*\simeq4.8091067539\). For \(h=.04,.02,.01,.005\), the endpoint discrepancy divided by \(h\) went from 1.94677 to 1.94872, while the first-coefficient discrepancy divided by \(h^3\) went from 3.72944 to 3.73504. These independent numerical ratios test the proved one-third pairwise exponent. The same matching code repeated the reconstruction for soft–hard, hard–soft and two coordinate Robin walls, in each case with absolute error below \(8\,10^{-16}\). [Prolate radial matching test](confocal-first-born-channel-check.py)

**A physical test with angular coupling.** Keep the resonant concentric radii above and replace the constant positive coating by the smooth positive local weight \(q(\theta)=1+\epsilon\cos\theta\). The ordinary Dirichlet endpoints are unchanged. In the ordinary Legendre basis, let \(g\) be the trace of the inner total plane-wave solution, and let \(M\) have the spherical layer eigenvalues \(M_l\). In each active mode the two-coefficient extrapolation \(-b_1^2/b_2\), divided by its actual endpoint, is
\[
 \frac{M_l\,[(qg)_l]^2}{g_l\, [qM(qg)]_l}.
\]
This is a finite exact calculation at \(l=1,2\), since multiplication by \(\cos\theta\) changes angular degree by at most one. With \(\epsilon=.1\), the verified relative errors are above 20.32% and 4.95%, respectively. At \(\epsilon=.7\) they exceed 70.09% and 32.67%. The radius, shape and illumination are unchanged throughout the test. The single-channel rational identity depends on the coating preserving that angular mode. [Interval countertest](confocal-local-coating-countertest.py)

**What worked.** Separability makes the ratio between the layer eigenvalue and the endpoint signal independent of the buried wall's radius. This gives a two-coefficient exact answer and its optimal stability exponent for a single channel. **What failed.** The resonant example keeps all positive-order coefficients nearly indistinguishable on opposite sides of the same radius. Adding higher Born orders to that channel cannot recover a uniform Lipschitz inverse. The method requires the geometry and weight that produce radial separation.
