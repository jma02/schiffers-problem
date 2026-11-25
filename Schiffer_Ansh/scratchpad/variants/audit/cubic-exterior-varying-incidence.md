# Moving the incident direction on the unmodified cubic at frequency 16

Fix the cubic Laurent obstacle and \(k=16\). For every prescribed incident direction \(d_\alpha=(\cos\alpha,\sin\alpha)\) with \(|\alpha|\le0.00135\) radians, the exterior barrier network forces every equal-column sound-soft rival to lie within the true solid. The independent all-incidence inward certificate then gives full uniqueness for each of these individual plane waves. The total angular interval is \(0.1547^\circ\). [Fixed-direction exterior proof](../../cubic-oval-exterior-network.md) · [Varying-direction verifier](../../certify-cubic-exterior-directions.py)

## Experiment 1. Measure the angular variation where the field is small

Use the frozen 448 source positions, with one additional finite monopole sum \(S_j\) for each boundary incident Taylor coefficient. If \(\beta=100\alpha\), write
\[
 e^{16i(x\cos\alpha+y\sin\alpha)}=\sum_{j\ge0}\beta^j I_j(x,y).
\]
The first coefficient beyond the native wave is \(I_1=.16iyI_0\). For every degree use the identity \(jI_j=\sum_{\ell=1}^j\ell E_\ell I_{j-\ell}\), where \(E_\ell\) is the \(\beta^\ell\) coefficient of \(16i(x\cos(.01\beta)+y\sin(.01\beta))\). A single collocation matrix suffices to propose all the fitted source coefficients. Their exact dyadic values are subsequently treated as data. [Directional coefficients](../../cubic-angular-derivative-trials.json) · [Exploratory calculation](../../cubic-oval-angular-sensitivity.py)

The sums of source-coefficient magnitudes for orders zero through five are respectively below \(556,73,12,1,.07,.004\). On the original network the crude estimate that applies a single multiplier bound to the difference of incident planes fails to use an important cancellation: the physical total field and its directional derivative are both small in the deep forward shadow. At a sample where \(|U_0|\) is \(5.29\,10^{-5}\), the observed ratio \(|U_0|/|\partial_\alpha U_0|\) was \(5.5\,10^{-4}\) radians. Other parts of the original network tolerate appreciably larger changes. In the circular annuli \(r\ge6\), a preliminary sample scan returned positive magnitude margins for half-width \(0.003\) radians.

An initial degree-three interval run passed for every \(|\alpha|\le10^{-4}\) radians. On all inner loops the certified lower bound exceeded \(5.53\,10^{-6}\); the ordinary-circle bound exceeded \(1.70\,10^{-5}\), the common radial connector bound exceeded \(0.228\), and the far outgoing amplitude was below \(0.994\). This is more than a million times the half-width from a uniform shape-blind direction perturbation estimate. The [current verifier](../../certify-cubic-exterior-directions.py) uses degree five and independently tests a wider band.

For reproducibility, each normalized trial coefficient has wall RMS residual less than \(8.71\,10^{-11}\), with the \(16384\)-node geometry and kernel error allowances of the fixed-angle certificate. The residual quadrature uses every fourth node and the \(1/32\) analytic wall strip as before. The Taylor incident coefficients on this strip have modulus less than the original joint bound 520 with their corresponding much smaller monopole sums, as follows from the finite polynomial formula and bounded complex coordinates. The small additional degree-one through five roundoff is covered by \(8.7\,10^{-11}\) per sample. For half-width \(D\), at points of radius at most \(r\) the incident Taylor remainder is bounded by
\[
 E_r=\frac{D^6}{720}(x+31x^2+90x^3+65x^4+15x^5+x^6),\qquad x=16r.
\]
This is Taylor's theorem in the real angle. Every positive-order derivative of the phase is bounded by \(x\) and the undifferentiated plane wave has magnitude one. The sixth complete Bell polynomial gives the displayed bound on its sixth derivative. The crossing check below instead uses the independent complex Cauchy remainder \(e^{16r\sinh(a)}(D/a)^6/(1-D/a)\). The exact physical scattered field differs from its trial polynomial by at most
\[
 1340\left[E_{2.525}+\sum_{j=0}^5 (100D)^j\,\operatorname{RMS}(I_j-S_j)\right]
\]
at all network points. This is a single application of the point-source reciprocity estimate to the boundary residual at each \(\alpha\).

On each spatial cell choose a unit normal to project the complex chord of the *central* total field. For the \(j\)-th Taylor perturbation its two endpoint projections bound the possible change for \(|\beta|\le100D\); even powers are nonnegative. The spatial interpolation error uses the previously justified degree-nine estimate \(1.856\) times the local maximum of second differences, with the directional weights \((100D)^j\). The strip remainder is applied to the whole Taylor polynomial. Alternatively, any cell where the trial scattered amplitude alone is below \(1\) is automatically free of zeros after the physical error transfer. This second test eliminates a large phase-variation loss at large radius. The original radial Poincaré argument then confines *every* soft rival for each incidence in the verified continuum.

The original radii passed on \(|\alpha|\le0.0007\) with certified circle lower bound \(1.4473\,10^{-6}\). Moving the radius \(3\) to \(3.03\) and running the angular estimate on smaller subintervals increased the half-width to \(0.00135\). Only the gap from \(2.85\) to \(3.03\) grows to \(0.18\), and \((2.85/3.03)(\pi/.18)^2>256\) still verifies its Dirichlet spectral bound. The final radius is \(85.05\). The verified physical error there and throughout the network is below \(2.04\,10^{-7}\). The ten inner barriers have physical magnitude exceeding \(4.7207\,10^{-6}\). On the 550 circles the physical magnitude exceeds \(1.4520\,10^{-5}\), with the weakest computed lower bound at \(3.03\). The connector has physical magnitude greater than \(0.3956\), and the far scattered field has magnitude below \(0.9271\).

For each spatial circle failing the centered test, translate the degree-five polynomial by the binomial theorem onto 64 equal parameter subintervals before taking the projection. Errors at their numerical endpoints and the final recombination fit within the stated node allowance. The radial connector uses 32 angular subintervals and the same degree-nine spatial interpolation. On the circular spatial strips of width \(a=\min(.06,8/(16r))\), the sum of moduli of the weighted incident Taylor coefficients is bounded by \(\exp(16r\sinh a+16r\cosh(a)(e^D-1))\). Adding the outgoing contribution gives a strip bound of 26000. The separate outgoing-only strip bound is 800 at width .06, the inner-loop bound is 550 at width \(1/128\), and the radial connector bound is 350 at width .06. The command-line option `--original` verifies the unmodified radii and smaller half-width. The `--connector` option reruns the connector independently with the physical error rounded upward to \(2.05\,10^{-7}\).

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

A separate frozen mode calculation now supplies 225 columns, with all-angle measured wall RMS residual below \(3.403\,10^{-12}\), so the exterior pointwise physical error of that model on these networks is below \(4.57\,10^{-9}\) for every angle. In particular future angular tests can reuse this model without new forward solves.

**What remains.** The double-parameter root certifies why a fixed radius can fail. Moving just one loop has already bridged that crossing. Extending the exterior result around the entire angular circle requires verifying angular coverage in every radial band and across the connecting pieces. A finite local alternative at any problematic crossing is to take two real projections \(t,v\) of the total field and \(X=(-\partial_y t,\partial_x t)\). Where \(\nabla t\ne0\), a nonzero derivative \(X^jv\) for any fixed \(j\ge1\) makes the common zero isolated on the local level set of \(t\). Small loop deformations can then bypass the isolated zero while retaining the spectral gap.
