# A triaxial ellipsoid from nine amplitudes of one plane wave

Let \(E(c,A)=c+A^{1/2}B_1\) in three dimensions, with \(A\) a real positive definite symmetric matrix. Its eigenvalues are the squared semiaxes. Fix an aspect ratio bound \(M\). There is an \(\epsilon_M>0\) such that **nine ordinary far-field magnitudes of one fixed incident plane determine \(A\) for every sound-soft ellipsoid of aspect ratio at most \(M\) and \(k\sqrt{\lambda_{\max}(A)}<\epsilon_M\)**. This includes prolate bodies of unknown foci, axis direction and elongation, and triaxial bodies with repeated or nearly repeated axes. Only the position is undetectable by these magnitudes. Keeping the phases of the same nine readings recovers even an unbounded translation, with exact data.

## The measurements

Use the two antipodes of each of \(e_1,e_2,e_3,(e_1+e_2)/\sqrt2,(e_1+e_3)/\sqrt2,(e_2+e_3)/\sqrt2\). Incidence \(d\) is prescribed independently. In the \(e^{ikr}F/r\) convention form \(L_u=\tfrac12\log(|F(u,d)||F(-u,d)|)\), \(\bar L=\tfrac13\sum_i L_{e_i}\). Set
\[
 T_{ii}=-2(L_{e_i}-\bar L)/k^2,\qquad
 T_{ij}=-2\big[L_{(e_i+e_j)/\sqrt2}-(L_{e_i}+L_{e_j})/2\big]/k^2 .
\]
All entries are usable at every translation. Only six real combinations of these twelve amplitudes enter this symmetric version of the inversion. The nine-point version below drops three of the detectors. Absolute amplitude calibration supplies the size coordinate. The general [equilibrium moment comparison](phaseless-equilibrium-covariance.md) explains the same measurements for a nonellipsoidal body.

## The physical map has an invertible static limit

Set \(c=0\) and for now restrict to a dimensionless compact convex set \(a^2I\preceq A\preceq I\), \(a>0\). Write \(r(A)=\mathrm{cap}(E)/(4\pi)\) and \(\operatorname{dev}A=A-(\mathrm{tr}A)I/3\). The map on that box satisfies
\[
 G_k(A)=(\bar L,3T)=(\log r(A),\operatorname{dev}A)+O_{C^1}(k^2).
 \tag{1}
\]
Uniformity includes \(d\in S^2\). Here is a direct boundary Born expansion giving the parameter derivative as well as the value. Pull the outgoing single layer with a density per sphere measure back by \(A^{1/2}\). Its kernel is \(e^{ik|A^{1/2}(\theta-\eta)|}/(4\pi|A^{1/2}(\theta-\eta)|)\). At zero it is the invertible static single layer from \(H^{-1/2}\) to \(H^{1/2}\). In smooth ellipsoid charts it and its inverse vary smoothly in \(A\), analytically in \(k\) near zero. For example pull back the static operator by a linear ambient transformation to the fixed sphere, where it is the single layer of a constant uniformly elliptic operator, whose inverse depends smoothly by the interior and exterior energy forms and their conormal jumps. The positive powers of \(k\) in the kernel are smoother weakly singular integral operators, and the differentiated exponential series converges in the stated operator norms on the compact box. Consequently the native charge \(\sigma_k\), solving \(S_k\sigma_k=e^{ikd\cdot y}\) on the wall, and its angular integrals have uniform differentiated expansions. At zero its mass is \(4\pi r(A)>0\).

Writing \(F=-\int e^{-iku\cdot y}d\sigma_k/(4\pi)\), expand the logarithm around the nonzero mass. Averaging the two antipodes cancels every term odd in the observation direction. The first direction-dependent term of the real log is \(-k^2 u^\top\Sigma_0u/2\), where \(\Sigma_0\) is the covariance of normalized equilibrium charge. All cubic terms in the real log vanish because the solution at \(-k\) is the complex conjugate of the one at \(k\), with conjugated incident and fundamental solutions. The remaining errors are \(O_{C^1}(k^4)\) in the directional log differences. The equilibrium probability is the image of uniform probability on \(S^2\) under \(A^{1/2}\). Thus \(\Sigma_0=A/3\), also at repeated axes. A confocal-potential calculation gives
\[
 r(A)=2\left(\int_0^\infty\det(A+sI)^{-1/2}\,ds\right)^{-1}.
\]
[Equilibrium measure and capacity derivation](off-axis-singular-sphere-gram.md)

Suppose two matrices give the same static map. Their difference is \(hI\), and increasing \(h\) strictly increases \(r(A+hI)\) by the integral, proving equality. The derivative of \(\log r\) along \(I\) is strictly positive uniformly on the box, so the derivative of the whole static map has smallest singular value bounded below there. This and compactness give \(b_a>0\) with \(|G_0(A)-G_0(B)|\ge b_a\|A-B\|\). Indeed near the diagonal integrate the derivative and use its uniform continuity, and away from it use injectivity on the compact secant set. Equation (1) and convexity then yield the lower constant \(b_a/2\) for the measured map at sufficiently small positive \(k\). This is exact injectivity of the physical amplitudes at the prescribed frequency. The static inversion is an initial approximation. The inverse of the exact calibrated map is locally real analytic at all interior parameters, so its Taylor corrections form a local inverse Born expansion in the six processed observations.

## Dropping the three negative diagonal detectors

Put \(\ell(u)=\log|F(u,d)|\), and use the same six axial angles plus only the three positive diagonal directions. The expansion of the actual wall Fourier integral gives
\[
 \ell(u)=C(A,k,d)+k^2[p(A,d)\cdot u-u^\top A u/6]+O_{C^1}(k^4)
\]
uniformly on the unit sphere. The real vector \(p\) contains the first frequency correction to the normalized conormal mean. Indeed the term in the complex log linear in \(u\) is \(-ik\) times that mean, the term quadratic in \(u\) to this order is minus half the static covariance times \(k^2\), and all odd powers of \(k\) drop out of the real log. Compute \(H_i=(\ell(e_i)-\ell(-e_i))/2\). For each missing diagonal mean substitute \(\ell(e_{ij})-(H_i+H_j)/\sqrt2\), where \(e_{ij}=(e_i+e_j)/\sqrt2\). This cancels the unknown linear term through order two. Its \(O_{C^1}(k^4)\) error preserves (1) for the rescaled measured map and hence preserves exact injectivity with nine readings. No inversion of a measured coating derivative occurs.

## Removing the lower size bound and recovering position

Take two candidate ellipsoids with equal readings and set \(s_j=\sqrt{\lambda_{\max}(A_j)}\). Scaling the unit-size forward problem gives \(|F_j|=s_j[r(A_j/s_j^2)+O_M((ks_j)^2)]\), uniformly at all receivers. The normalized static capacity radius lies in \([1/M,1]\) by inclusion between balls. Hence for sufficiently small electrical size the two radii differ in ratio by at most \(4M\). Rescale both by the larger \(s_j\). Both normalized matrices now lie in the fixed box \((4M^2)^{-2}I\preceq A\preceq I\). Equation (1) gives equality of the normalized shape matrices and therefore of the original ones. The argument does not require the inverse algorithm to know the common scaling in advance.

If the complex values are retained, after recovery of \(A\) divide each value by the corresponding nonzero centered prediction. The ratios are exactly \(e^{ik(d-u)\cdot c}\). Two candidate centers with difference \(h\) would have \(kh_i=\pi m_i\), \(m_i\in\mathbb Z\), by dividing antipodal ratios. Either axial member also gives \(k d\cdot h/\pi\in\mathbb Z\). The three single positive diagonal directions then require \((m_i+m_j)/\sqrt2\in\mathbb Z\). Irrationality and all three pair sums force \(m=0\). Translational recovery on an unbounded region is exact and can be arbitrarily ill-conditioned because the phases recur. For example almost common periods occur along a coordinate axis by rational approximation to \(\sqrt2\) together with the single incident phase. Magnitudes alone are exactly translation invariant.

**What worked.** Positive-frequency departures from the six static shape coordinates are small in their derivatives. This excludes exact aliases between even very close ellipsoids, which a uniform error on individual reconstructions alone cannot do. **Limitations.** The threshold depends on the aspect bound and is not made numerical here. The scalar moments are six shape coordinates only on the specified model. Recovering fine departures from an ellipsoid, or an axis direction near a repeated eigenvalue under noise, requires separate information.


**Numerical comparison.** A rotated triaxial body with semiaxes \(1,.84,.70\), oblique incidence \((1,-3,2)/\sqrt{14}\), and nine laboratory-frame receivers gave Frobenius errors .045163, .014183 and .003741 in the reconstructed traceless shape matrix as \(k\) decreased from .32 to .16 and .08. Halving \(k\) reduced the last error by a factor of 3.79. Refining the independent collocation/source grid changed those estimates by less than \(4\times10^{-7}\); withheld boundary residuals on the fine grid were at most \(1.50\times10^{-4}\). This experiment tests the static approximation, not a numerical value of the injectivity threshold. [Test script](phaseless-ellipsoid-nine-points.py)

**Fewer detectors.** Eight individual magnitudes in an arbitrary prescribed open aperture suffice on the full bounded-aspect class; six suffice locally near every fixed ellipsoid and suffice uniformly for a sufficiently nearly round class. The eight-point construction removes a single known angular quadratic whose linear coefficient dominates the physically possible coupling. [Eight-point construction](eight-ellipsoid-amplitudes.md) · [Independent nine- and six-point proofs](ellipsoid-nine-physical-amplitudes.md)


The eight directions can also be given three suitably incommensurate baselines. With the phases retained this recovers arbitrary translations and gives a quantitative branch-separation bound proportional to the reciprocal of the location range in wavelength units. Equal spacings between detector latitudes can give exact translation aliases, so this conclusion uses the refined placement. [Explicit arithmetic construction, §5](eight-ellipsoid-amplitudes.md)
