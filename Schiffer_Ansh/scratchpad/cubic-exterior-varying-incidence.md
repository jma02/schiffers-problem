# Moving the incident direction on the unmodified cubic at frequency 16

Write \(d_\alpha=(\cos\alpha,\sin\alpha)\), keeping the exact cubic Laurent curve and \(k=16\) fixed. The [fixed-direction exterior certificate](cubic-oval-exterior-network.md) confines every equal-column sound-soft rival to this solid at \(\alpha=0\). The following separate computations extend the exterior statement to an interval and find an actual obstruction to using identical curves for the entire incident circle. Interior continuation has to be verified independently when claiming full uniqueness for a new direction.

## Experiment 1. Measure the angular variation where the field is small

Use the frozen 448 source positions, with one additional finite monopole sum \(S_j\) for each boundary incident Taylor coefficient. If \(\beta=100\alpha\), write
\[
 e^{16i(x\cos\alpha+y\sin\alpha)}=\sum_{j\ge0}\beta^j I_j(x,y).
\]
The first coefficient beyond the native wave is \(I_1=.16iyI_0\). For every degree use the identity \(jI_j=\sum_{\ell=1}^j\ell E_\ell I_{j-\ell}\), where \(E_\ell\) is the \(\beta^\ell\) coefficient of \(16i(x\cos(.01\beta)+y\sin(.01\beta))\). A single collocation matrix suffices to propose all the fitted source coefficients. Their exact dyadic values are subsequently treated as data. [Directional coefficients](cubic-angular-derivative-trials.json) · [Exploratory calculation](cubic-oval-angular-sensitivity.py)

The sums of source-coefficient magnitudes for orders zero through five are respectively below \(556,73,12,1,.07,.004\). On the original network the crude estimate that applies a single multiplier bound to the difference of incident planes fails to use an important cancellation: the physical total field and its directional derivative are both small in the deep forward shadow. At a sample where \(|U_0|\) is \(5.29\,10^{-5}\), the observed ratio \(|U_0|/|\partial_\alpha U_0|\) was \(5.5\,10^{-4}\) radians. Other parts of the original network tolerate appreciably larger changes. In the circular annuli \(r\ge6\), a preliminary sample scan returned positive magnitude margins for half-width \(0.003\) radians.

An initial degree-three interval run passed for every \(|\alpha|\le10^{-4}\) radians. On all inner loops the certified lower bound exceeded \(5.53\,10^{-6}\); the ordinary-circle bound exceeded \(1.70\,10^{-5}\), the common radial connector bound exceeded \(0.228\), and the far outgoing amplitude was below \(0.994\). This is more than a million times the half-width from a uniform shape-blind direction perturbation estimate. The [current verifier](certify-cubic-exterior-directions.py) uses degree five and independently tests a wider band.

For reproducibility, each normalized trial coefficient has wall RMS residual less than \(8.71\,10^{-11}\), with the \(16384\)-node geometry and kernel error allowances of the fixed-angle certificate. The residual quadrature uses every fourth node and the \(1/32\) analytic wall strip as before. The Taylor incident coefficients on this strip have modulus less than the original joint bound 520 with their corresponding much smaller monopole sums, as follows from the finite polynomial formula and bounded complex coordinates. The small additional degree-one through five roundoff is covered by \(8.7\,10^{-11}\) per sample. For half-width \(D\), at points of radius at most \(r\) the incident Taylor remainder is bounded by
\[
 E_r=\exp(16r\sinh a)\frac{(D/a)^6}{1-D/a},\qquad a=\min(.15,6/(16r)).
\]
This is the Cauchy remainder in actual angle \(\alpha\), using the real coordinates of each target. In particular the exact physical scattered field differs from its trial polynomial by at most
\[
 1340\left[E_{2.525}+\sum_{j=0}^5 (100D)^j\,\operatorname{RMS}(I_j-S_j)\right]
\]
at all network points. This is a single application of the point-source reciprocity estimate to the boundary residual at each \(\alpha\).

On each spatial cell choose a unit normal to project the complex chord of the *central* total field. For the \(j\)-th Taylor perturbation its two endpoint projections bound the possible change for \(|\beta|\le100D\); even powers are nonnegative. The spatial interpolation error uses the previously justified degree-nine estimate \(1.856\) times the local maximum of second differences, with the directional weights \((100D)^j\). The strip remainder is applied to the whole Taylor polynomial. Alternatively, any cell where the trial scattered amplitude alone is below \(1\) is automatically free of zeros after the physical error transfer. This second test eliminates a large phase-variation loss at large radius. The original radial Poincaré argument then confines *every* soft rival for each incidence in the verified continuum.

## Experiment 2. A certified direction that defeats the original radius-3 loop

The near-shadow complex zero moves with the incident angle. The command-line mode \(\texttt{--crossing}\) proves that at some
\[
 \alpha\in[-.001287419,-.000987419],\qquad
 \theta\in[.0556315,.0563315],
 \qquad U_{d_\alpha}(3e^{i\theta})=0.
\]
Take the two independent real projections of the total field in directions \(0.9117+0.4108i\) and \(0.8833+0.4688i\). They have opposite strict signs on the pairs of faces \(\theta=\theta_\pm\) and \(\alpha=\alpha_\pm\), respectively, of this rectangle. For the four face comparisons the positive certified margins are greater than \(6.88,6.67,1.98,1.87\), in units of \(10^{-6}\). Poincaré–Miranda therefore proves a simultaneous zero of the **physical field**. These computations do not use unvalidated spatial derivatives to locate it.

In detail, evaluate all six monopole moments at 257 values of \(\theta\) in Arb, combining the exact incident plane with the degree-five outgoing trial. On each \(\theta\) edge the complex strip of half-width .03 has supremum below 150: the source displacement is at most \(2.273(e^{.03}-1)\), and the trial charge sum is below 566 on the incident rectangle. Cauchy gives a second derivative bound \(2(150)/.03^2\). On each real \(\alpha\) edge, directly differentiating the incident plane and monopole polynomial gives the bound 20000: multiply \(10^4\sum_{j=2}^5 j(j-1)c_j(.129)^{j-2}\) by \(\sqrt{2/(\pi\,16(3-2.273))}/4\) and add \(48^2+48\). Linear interpolation loses at most one eighth times the squared spacing times the appropriate second derivative bound. The physical residual correction is \(<3.71\,10^{-7}\) by the wall estimate above. The two projection lengths are \(<1.001\), included in these error budgets.

**What worked.** This proves that one of the original barriers really meets a zero as incidence changes. Failure of a lower-bound estimate alone would not distinguish an actual crossing from an overly conservative estimate. A zero at a point of this fixed artificial circle makes no assertion about a competing obstacle.

## Experiment 3. A finite incident basis for testing every angle

On the wall \(k|x|/2\le20.2\). Truncate the ordinary Jacobi–Anger angular expansion of the incident wave to \(|\ell|\le78\). The absolute discarded trace, uniformly in incident angle, is at most
\[
 2(20.2)^{79}/79!\;\big/\big(1-20.2/80\big)<3.97\,10^{-14},
\]
by the real-axis Bessel bound. Thus 157 incident angular columns suffice to represent the **outgoing response** up to \(5.32\,10^{-11}\) at the network, plus \(1340\) times the sum of the verified wall residuals of the 157 finite mode fits. Keep the direct incident term exact outside the wall. This is a deterministic forward computation for each possible incident direction and does not supply extra measurements in the inverse problem.

For a finite all-angle test allow two or more loop radii in each radial band, with every permitted adjacent pair separated by less than the radial Poincaré threshold. Certify, for each radial band separately, that the sets of incident angles on which its individual alternatives are zero-free cover the whole angular circle. Connecting paths may also be selected locally between consecutive bands. They may be checked with a small family of transversal segments; one universal radial direction through every band is unnecessary. The complex functions to be bounded are the exactly evaluated incident plane plus finite Fourier polynomials in \(\alpha\) of the 157 outgoing columns, with the above uniform residual. Two-variable interval subdivision or Fourier interpolation on angular rectangles then supplies a finite certificate if the proposed alternatives pass.

**What remains.** The double-parameter root certifies why alternative loops or locally deformed arcs are needed. The proposed 157-column representation has a proved truncation tolerance. The angular-coverage tests for all bands, all incident angles and all connecting pieces have not been carried out.
