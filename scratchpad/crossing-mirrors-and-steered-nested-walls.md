# Shooting for two walls with the prescribed plane wave

We tested two ways to reach a pair of distinct connected obstacles at wavenumber one. One search kept the incident plane wave fixed throughout and allowed the two boundaries to intersect. The other started from concentric Bessel zero circles, gave the optimizer additional control over the incident angular components, and required precisely the traveling plane wave at the endpoint. Neither produced equal far fields. The saved shapes permit an independent forward check of these outcomes.

## Crossing at a right angle

Take a real polar graph and its reflection in the axis of the plane wave \(e^{ix_1}\). Their far fields agree exactly when the far field of the first graph is even in observation angle. We prescribed
\[
 \log(r/R)=E(\theta)+\frac{\sin\theta}{1+1.5\sin^2\theta}
                 \exp\{\sin^2\theta\,A(\theta)\},
\]
where \(E,A\) are even real trigonometric polynomials. The reflected graph reverses the sign of the second term. Its sign in each open half-plane forces two crossings, precisely at angles zero and \(\pi\). There the logarithmic radial slopes are \(+1,-1\) for the original graph and their opposites for its mirror. The tangent lines cross orthogonally. This prevents the optimizer from settling on a symmetric obstacle or producing an additional small crossing. Each closed solid is a topological disk.

An exact match would force the original wave to vanish along the exposed half of its rival. Its gradient would also vanish at both crossings, where the two boundary tangents are independent. In the fit we minimized the complex values on the exposed arc and the odd part of the full far field. The fit used six even shape harmonics, six modulating harmonics plus a constant, and separate trials at radii \(R=12\) and 18. The source equations and all source velocities entered the shape derivative. A directional finite-difference test gave relative Jacobian discrepancy \(3.7\times10^{-9}\) at step \(5\times10^{-6}\).

Of six starts at \(R=12\) the best relative far-field difference was 0.66034. The original gradient magnitudes at the downstream and upstream crossings were 0.0153 and 1.425. At \(R=18\) the best of five starts gave relative difference 0.74844 and gradients 0.00805 and 1.437. The strong upstream gradient survived the shape fit in both examples. [Search](counterexample_crossing_mirrors.py)

## Steering the incident wave between two nested walls

We started from the first two zeros of \(J_1\). At parameter \(t\) the illumination is
\[
 t e^{ix_1}+(1-t)J_1(r)\big[(1+iv)e^{i\theta}+(p+iq)e^{-i\theta}\big].
\]
The optimizer can vary the three real quantities \(v,p,q\) in \([-1,1]\) along with both real radial graphs. Every choice has the exact target illumination at \(t=1\). At each trial geometry we solved the inner obstacle's scattering problem and tested the resulting wave on the entire outer wall. We imposed a radial separation of at least 0.9. The relative far-field difference of the endpoint selected by its native wall RMS was 0.61965 among four starts at shape degree four, and 0.52676 among three at degree seven. Both endpoint fields plainly distinguish the walls. [Search](counterexample_steered_incidence.py)

The four relative differences above were checked with 256 and 512 combined-layer nodes per boundary. The first five significant figures agreed at both resolutions. To reproduce them run
```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_combined_layer_check.py --wall-fits scratchpad/counterexample_boundary_fit_endpoints.json --nodes 256 512
```
For the mirror search the denominator is the native far-field norm. For the nested search it is the larger of the two far-field norms. These are measured values for the stored candidates. The search provides no positive lower bound over either family.
