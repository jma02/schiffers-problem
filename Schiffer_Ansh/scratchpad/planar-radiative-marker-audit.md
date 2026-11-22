# Independent check of the outgoing asymmetric Laurent marker

Use the single prescribed plane wave and the logarithmic layer convention in [the physical Laurent recovery](phaseless-asymmetric-laurent-markers.md). Write \(Z=g(t)=at+\sum c_m t^{-m}\), \(a>0,\ |t|=1\), and let \(\rho=d\theta/(2\pi)\). The normalized physical charge in that proof and its real first correction have the stated sign.

Indeed the exterior linear-incident, grounded static field pulled back to \(|t|>1\) is exactly \(\Re(a\bar d\,t-ad/t)\). It vanishes on the circle, and its discrepancy from \(\Re(\bar d\,g(t))\) decays at infinity. The radial derivative at the circle is \(\chi_d=a(\bar d\,t+d/t)\). Multiplying the physical exterior conormal by physical arclength cancels the conformal metric, so the wall measure solving the zero-mass static single-layer equation for datum \(d\cdot Z\) is exactly \(2\pi\chi_d\rho\). This is the induced measure for a *linear potential*; it includes both components of \(d\).

For the outgoing kernel \((i/4)H_0^{(1)}(k|x-y|)\), the spatially constant part is \((L+i\pi/2)/(2\pi)\) with \(L=\log(2/k)-\gamma\). The static equilibrium trace is \(-\log a/(2\pi)\), hence the leading mass \(Q_0=2\pi/(L-\log a+i\pi/2)\). The normalized first-order perturbation is \(2\pi ik\chi_d\rho/Q_0=k[i(L-\log a)-\pi/2]\chi_d\rho\). At an even highest angular order, passing to the real log modulus annihilates an imaginary perturbation of a real measure, leaving the real \(-\pi k/2\) coefficient. In particular \(\operatorname{CT}(\chi_d Z^2)=2a^2\bar d\,c_2\) in the \(c_2,c_4\) model, and the sign of its second log-modulus harmonic is positive:
\[
 [\log |F|]_{-2}=(\pi/8)k^3a^2\bar d\,c_2+O(k^4(1+L)^C).
\]
The fourth-order cumulant derivative is \(4a^4(\bar d\,c_4-2d c_2)\); the second term includes subtraction of \(4(\int Z\chi_d\,d\rho)(\int Z^3\,d\rho)\). Raw moments alone would give a different coefficient. All these logarithmic harmonics discard the common normalization of the far-field amplitude.

## One fewer receiver without changing the observable

If \(R\) is the highest requested even harmonic, a \(2R+1\)-point equispaced grid already preserves the first radiative coefficient. For \(r<R\) every alias lies beyond \(r+1\). For \(r=R\), the nearest alias is the *opposite* order \(r+1\), which is odd. Its leading receiver Taylor term would have order \(k^{r+1}\), but the whole real log of the characteristic function of a real measure is invariant under \(\omega\mapsto-\omega\). For the normalized true charge, the difference from its real equilibrium measure is \(O_{C^1_A}(k(1+L)^C)\); applying the analytic cumulant functional to this difference controls the homogeneous degree \(r+1\) term by \(O_{C^1_A}(k^{r+2}(1+L)^C)\). Higher Taylor terms satisfy the same general remainder bound. Thus discrete Fourier extraction preserves the error used by the physical inversion, including its differentiated estimate. This gives five exact point magnitudes in the unrestricted \(a,c_2\) model and nine in the \(a,c_2,c_4\) model on each compact admissible class at sufficiently small \(k\).

## Nonlinear numerical test

The [NumPy boundary solver](check-planar-radiative-marker.py) solves the actual single-layer equation on the two asymmetric walls with \(a=1,\ (c_2,c_4)=\pm(.07+.04i,-.017+.013i)\), and fixed incident direction \(d=e^{.58i}\). It uses the analytic Bessel series of the outgoing Green function, Kress Fourier weights for its singular logarithm, and 128 collocation points. The two walls are related by inversion; half their difference cancels the common even terms in this check of the coefficient. This subtraction is only for numerical validation. The recovery theorem requires measurements on one wall only.

| \(k\) | Half-difference of second log harmonics divided by \(k^3\) | Relative error to \(\pi c_2\bar d/8\) |
| --- | --- | --- |
| .16 | .0313149097 − .0019265089i | .009062 |
| .08 | .0315262275 − .0019256478i | .002387 |
| .04 | .0315821826 − .0019254869i | .000620 |
| .02 | .0315968140 − .0019254702i | .000158 |
| .005 | .0316014928 − .0019254700i | .00000996 |

The analytic prediction is \(.0316018079-.0019254702i\). Doubling the spatial and angular grid at \(k=.02\) changes the individual normalized harmonic by less than \(3\cdot10^{-9}\). These are floating-point comparisons. The symbolic first-order calculation establishes the sign independently.

**What worked.** The boundary metric cancels from the physical static charge, while the imaginary constant of the outgoing Hankel kernel supplies a real correction after multiplication by the incident factor \(ik\). The paired numerical test resolves the orientation-sensitive term much more rapidly than the raw, single-body normalized harmonic at the same wavenumbers.
