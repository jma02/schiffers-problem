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

## Three physical magnitudes for three real parameters

For \(g(t)=at+c_2/t^2\), take exactly the forward, backward and perpendicular receiver directions \(d,-d,id\). Their three ordinary physical magnitudes determine \(a>0\) and complex \(c_2\) on every fixed compact admissible coefficient class at every sufficiently small positive frequency, uniformly in \(d\). Translation remains arbitrary. Three real observations are minimal on an open subset of this three-real-dimensional shape family by invariance of domain.

Here is a verification of the required full angular expansion, beyond the single Fourier harmonic. Put \(T=S_k^{-1}\) and use the symmetric bilinear pairing
\[
 B_k(f,g)=\langle f,Tg\rangle/\langle1,T1\rangle .
\]
The normalized amplitude is \(B_k(e^{-ik\omega\cdot Z},e^{ikd\cdot Z})\). Its denominator, and the omitted free constant, are independent of both directions. The kernel and its inverse commute with the threefold rotation. All linear moments \(B_k(1,v\cdot Z)\) therefore vanish exactly. The quadratic pure moments \(B_k(1,(v\cdot Z)^2)\) are independent of unit \(v\), since their symmetric rank-two tensor commutes with a rotation through \(2\pi/3\). The mixed quadratic term is \(+k^2 B_k(\omega\cdot Z,d\cdot Z)\).

For every zero-equilibrium-mean linear trace \(D=d\cdot Z\), the split layer inversion gives
\[
 TD=2\pi\chi_d\rho+O_{C^1}(k^2(1+L)^C),\quad
 \langle1,T1\rangle^{-1}
   =(L-\log a+i\pi/2)/(2\pi)+O_{C^1}(k^2(1+L)^C).
\]
These remainders follow from the same projected inverse on the fixed compact shape set. In particular the real mixed quadratic term is
\(k^2 a^2(L-\log a)(d\cdot\omega)+O_{C^1}(k^4(1+L)^C)\), because \(\int(\omega\cdot Z)\chi_d\,d\rho=a^2(d\cdot\omega)\).

The two mixed cubic terms are \((-i/2)k^3 B_k((\omega\cdot Z)^2,d\cdot Z)\) and the reversed term with \(+i/2\). Their real parts see precisely the \(+\pi/2\) imaginary term of the inverse mass. Since \(\int(\omega\cdot Z)^2\chi_d\,d\rho=a^2\Re(c_2\bar d\,\bar\omega^2)\), these give the two opposite signed cubic terms below. The pure cubic terms have imaginary coefficients multiplying equilibrium moments of real powers; the normalized constant-source charge differs from equilibrium by only \(O_{C^1}(k^2(1+L)^C)\). The log has no additional term through cubic order, since the normalized amplitude starts with one and has no first-order receiver/incident terms. The joint Taylor remainder is \(O_{C^1}(k^4(1+L)^C)\) by boundedness of \(B_k\) on smooth test traces up to an allowed power of \(1+L\). Hence, with \(C_0\) independent of \(\omega\),
\[
 \log|F(\omega,d)|= C_0+k^2a^2(L-\log a)(d\cdot\omega)
  +\frac{\pi k^3 a^2}4\Re\{c_2(\bar d\,\bar\omega^2-\bar d^2\bar\omega)\}
  +O_{C^1}(k^4(1+L)^C).
\]
This formula is also consistent with exact reciprocity \(F(\omega,d)=F(-d,-\omega)\).

First form
\[
 b=L-\sqrt{(2\pi|\gamma_k|/|F(d,d)|)^2-(\pi/2)^2},\qquad \hat a=e^b ,
\]
where \(\gamma_k\) is the known point-source far coefficient. The leading constant-source mass and absence of linear angular terms imply \(b=\log a+O_{C^1}(k^2(1+L)^C)\): inversion of the square root loses only additional powers of \(1+L\). Subtract the forward log and the predicted drift \(k^2\hat a^2(L-b)(d\cdot\omega-1)\) from each of the other two logs, then multiply by \(4/(\pi k^3\hat a^2)\). At \(\omega=-d\) and \(id\) these converge in \(C^1\) to \(2\Re(c_2\bar d^3)\) and \(\Re[(-1+i)c_2\bar d^3]\), respectively, with error \(O(k(1+L)^C)\). Together with \(b\) they give an injective nonsingular limiting coordinate map with a uniformly bounded inverse derivative on the compact class. Near-diagonal perturbation and compact separation of the rest of the pairs prove the fixed-frequency assertion.

**Numerical check and limitation.** The same boundary solver generated the three individual magnitudes on a 192-node mesh at \(k=.1\), with true \((a,\Re c_2,\Im c_2)=(1,.07,.04)\). Newton iteration on a separate 96-node mesh from \((1.02,.03,.02)\) recovered all three parameters within \(10^{-7}\). This checks a local nonlinear inversion on this particular input. The leading asymptotic inverse alone converges slowly: its logarithmic error remains visible even at \(k=.0005\). The injectivity theorem concerns the exact forward map; it does not promise small noise amplification or a good finite-frequency approximation by simply dropping its remainder.
