# New one-wave directions for the unmodified asymmetric cubic

The solid is bounded by \(f(e^{it})\), where \(f(z)=2z+.32e^{.22i}/z+.16e^{.85i}/z^2+.045e^{-.41i}/z^3\). Fix \(k=16\) and impose the sound-soft condition. The exterior of the true solid has connected complex nonzero set for each of the three incident azimuths \(-13\pi/64,\pi/2,\pi\). The inward critical-ray theorem applies to all three, giving full uniqueness against arbitrary admissible sound-soft rivals, including disconnected ones. Each uniqueness statement has a separate single incident wave. [Inward theorem](cubic-all-incidences-inward.md) · [Original exterior theorem](cubic-oval-exterior-network.md)

## Experiment 1. Where an angular receiver loses a barrier

The exploratory program takes 128 incident azimuths and 1,024 angular receivers. For each azimuth it constructs the single scattered column at radius 2.7 using the frozen 448-source bank. It propagates that column's ordinary Fourier coefficients by the Helmholtz outgoing Hankel ratios to the other radii. The pilot scores a ring by the closest approach of complex chords between consecutive samples. In the far region it also tests whether the outgoing magnitude is everywhere below one. The smallest sampled inner score was \(7.76\,10^{-9}\) on the first wall-adjacent loop at \(-13\pi/64\). The strongest outgoing magnitude persisted farthest at \(\pi/2\), exceeding .98 as far as the sampled radius 55.95. At the largest sampled radius the maximum over incidence of the outgoing Fourier coefficient absolute sum was below .948.

The exploratory chord scores need not have the same ordering as the exact continuous minima. In particular, an under-resolved direct plane oscillates rapidly around the distant circles. They selected two directions for rigorous testing. The opposite direction \(\pi\) supplied a third, geometrically different candidate. [Exploratory scan](cubic-exterior-modal-pilot.py)

## Experiment 2. Select a network from the actual measured column

For an exact angle \(2\pi j/J\) load the published bank with SHA256 `72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39`. The source strength at site \(s\) is \(C_s=\sum_{|\ell|\le112}c_{s\ell} e^{-2\pi i\ell j/J}\). Evaluate the finite sums in Arb; round each to a complex binary64 number with error \(<2\,10^{-14}\). The actual monopole strength sums at the three centers are below 1,047, 2,672 and 560. The native field minus this original bank has modulus below \(4.57\,10^{-9}\) uniformly on the tested barriers, by the all-angle wall residual and the physical reciprocity estimate. A certified discrepancy of the native *one-column* field accounts for all unretained angular modes. [Frozen bank certificate](cubic-incidence-native-residual.md)

Nine inner loops use fractions \(j/10+s_j/1000\) in the interpolation from the physical wall to radius 2.7 along physical rays. The first fraction selected in each case is .15. Following this are 730 circular bands, with \(r_j=2.7+.15j+s_j/1000\), \(0\le j\le729, |s_j|\le16\). The chosen angular samples on each ring are processed in two ways. Project each complex chord in its own unit direction and subtract the interval interpolation error of the total field. Alternatively, use one minus the local upper bound of the outgoing amplitude alone. The maximum of these two lower bounds is taken **on each angular interval** before minimizing around the whole circle. This lets different sectors use different estimates on the same measured column. The angular Fourier propagation includes modes \(|m|\le320\) and the analytic tail of the outgoing scattered field.

Let \(\sigma=1,2,3\) according as the certified strength sum is below \(1100,2200,3300\). Scale the established strip and node bounds by this factor. For the inner loops the strip has half-width \(1/128\) and modulus bound \(1100\sigma\); their combined physical-target evaluation error is below \(1.9\,10^{-10}\sigma\) per node, before the separate physical discrepancy. In particular rounding the 448 strengths contributes at most \(448(2\,10^{-14})(.25)\). The outward mode extraction has uniform node allowance \(1.5\,10^{-7}\sigma\), including the 641 Fourier coefficients and their propagated errors. For the two polar interpolation tests use strip bounds \(12000\sigma\) at width \(\min(.06,8/(16r))\) and \(1600\sigma\) at width .06. The first includes the direct exponential and the second includes only scattering. The old spatial interpolation error formulas and the binary butterfly estimate apply unchanged. The real last-circle coefficient absolute sum, with tail, numerical error and physical discrepancy, is below .99 for each run, so every point farther away is nonzero by outgoing Hankel monotonicity.

The selected shared connector extends beyond radius 112.08. Its minimum depth exceeds four interpolation grid spacings from the true wall; the program checks five. Adding the three certified losses from the kernel, interpolation and physical response gives the following rounded-down results.

| Incident angle | Inner wall-to-circle loops | 730 circular barriers | Radial connector |
|---|---:|---:|---:|
| \(-13\pi/64\) | \(6.80\,10^{-7}\) | .0005257 | .3071 |
| \(\pi/2\) | .00006297 | .00001941 | .2901 |
| \(\pi\) | .00009525 | .00003869 | .2393 |

The innermost radial gap is at most \(.15(2.7-1.5)=.18\). The remaining inner gaps are at most \(.124(2.7-1.5)=.1488\), including the possible shifts, except for the final transition, which is below .151. The ordinary circle gaps are at most .182 with inner radius at least 2.7. In all cases \((1+w/r_{\min})^{-1}(\pi/w)^2>256\). A disconnected component of the true nonzero set would lie between two consecutive barriers and would supply a nonzero Dirichlet eigenfunction there at 256, contrary to that one-dimensional radial Poincaré bound. The asymptotic field is nonzero beyond the last loop. The containment argument for any soft rival follows by taking the first wall contact along a nonzero path from infinity. The all-incidence inward result then gives equality.

Run `python cubic-exterior-selected-columns.py -13 128`, `python cubic-exterior-selected-columns.py 1 4` and `python cubic-exterior-selected-columns.py 1 2` from this directory. The dependencies are NumPy, python-flint, the geometry, the frozen trial and the audited original radial-network evaluator. [Verifier](cubic-exterior-selected-columns.py)

**What worked.** At the first selected direction the new innermost loop passes after moving from 10% to 15% of the radial gap. In the \(\pi/2\) test moving the sixth outer radius by .016 raised the usable bound. **What failed.** The narrower set of initial shifts tested at the first direction, from 8.8% to 11.2%, gave a negative interpolated bound even at its best choice. The pilot alone cannot establish an actual zero there. A positive bound based on only a single angular projection of the outgoing wave was unnecessary; the sectorwise full complex test uses the actual column.

## Experiment 3. Incidence intervals about each difficult center

The entire two-sided interval \(|\alpha-\alpha_0|\le2\,10^{-5}\) radians works around **each** of the three centers above. The weaker of the three spatial tests on those intervals exceeds \(4.79\,10^{-7}\), \(1.50\,10^{-5}\) and \(3.60\,10^{-5}\), respectively.

Set \(\delta=2\,10^{-5}\) and \(\beta=(\alpha-\alpha_0)/\delta\). Expand the known bank through order two in \(\beta\). The complex source strengths for power \(p\) get the extra multiplier \((-i\ell\delta)^p/p!\). Before evaluating the fields, the program checks that the sum of absolute strengths over all three rows and 448 sources remains below \(1100\sigma\). The outgoing Taylor remainder on every real path, including the far exterior, is bounded by
\[
  \tfrac14\sum_{s,\ell}|c_{s\ell}|(|\ell|\delta)^3/6<1.467\,10^{-7}.
\]
This is real-parameter Taylor interpolation combined with the real exterior point-source kernel bound \( |\Phi|<1/4\) at arguments above 2. The native-vs-bank error is uniformly \(4.57\,10^{-9}\) for the actual angle, so differentiating a measured quantity is unnecessary. For the plane term at radius \(r\) use its exact first two derivatives and the real third derivative bound \(x^3+3x^2+x\) with \(x=16r\). This extra plane remainder only enters the total-field estimate. It disappears from the independent outgoing-amplitude test.

At a spatial interpolation chord let \(a_p,b_p\) denote projections of the Taylor coefficient endpoints on the central unit normal. The joint lower bound before subtracting the spatial remainder is \(\min(a_0,b_0)-\max(|a_1|,|b_1|)-\max(0,-\min(a_2,b_2))\). The second-difference error uses the sum over the three rows of the absolute second differences. The analytic input to the spatial interpolation is the actual weighted Taylor polynomial. Its source-strength sum is already checked. On the polar strip the weighted incident Taylor polynomial has norm at most \(e^{16r\sinh(a)}[1+x\cosh(a)\delta+(x\cosh(a)+x^2\cosh^2(a))\delta^2/2]\), which fits the enlarged bound in the checker. The per-node and post-FFT numerical reserves have been increased for the three evaluations. Separate verification of each perturbed physical subangle then uses exactly the same nonzero barriers and radial spectral gaps as its center.

Run the [interval verifier](cubic-exterior-selected-intervals.py) with the three parameter triples shown below.

    python cubic-exterior-selected-intervals.py -13 128 0.00002
    python cubic-exterior-selected-intervals.py 1 4 0.00002
    python cubic-exterior-selected-intervals.py 1 2 0.00002

**What worked.** The angular derivative of the summed field retains a small projected effect on the limiting near-wall segments. The native bounds remain positive for every angle in the three intervals. **What still limits these intervals.** A global absolute sum for the third-order source remainder already costs \(1.47\,10^{-7}\) at the stated halfwidth, comparable to the weakest margin. Extending the directional range demands sharper angular interpolation or a co-moving choice of receiver position.

## Experiment 4. A continuous exterior enclosure for every incident azimuth

**Theorem.** For the unmodified cubic at \(k=16\), take *any* one plane wave with unit direction \(d\). Every admissible sound-soft rival having its column satisfies
\[
 K\cap\{|x|\ge2.7\}\ \subset\
 \{x\cdot d>0,\quad |x\cdot d^\perp|<2.1,\quad |x|<65\}.
\]
All points of the complementary angular sectors listed below belong to the nonzero exterior component reaching infinity. For \(\varphi\) the absolute angle between \(x\) and \(d\), each row is uniform over the full incidence circle, every \(r\) above the indicated radius, and the full indicated sector.

| Minimum \(r\) | Minimum \(\varphi\) | Certified upper bound for \(|U^{sc}|\) |
|---:|---:|---:|
| 2.7 | \(60^\circ\) | .896 |
| 3.5 | \(45^\circ\) | .830 |
| 4.5 | \(30^\circ\) | .772 |
| 6 | \(20^\circ\) | .844 |
| 8 | \(15^\circ\) | .794 |
| 10 | \(10^\circ\) | .924 |
| 20 | \(5^\circ\) | .834 |
| 65 | zero | .990 |

For the joint curvilinear region \(r\ge2.7,\ \varphi\ge\arcsin(2.1/r)\), the native scattered amplitude is below .99644. Each radial ray from any point of one of these regions remains in that region out to infinity. The direct plane has modulus one, so the total stays nonzero on the ray. At a first soft rival wall one would have zero total field on the exterior side, a contradiction. This proves the geometric inclusion even for disconnected competitors. [Sector verifier](cubic-corotating-sectors-certificate.py)

### Angular coefficients and native error

Let \(B_{m\ell}\) be the binary64 angular coefficients extracted from the frozen bank on \(R_0=2.7\). On the \(2048\) equally spaced anchor points, use the audited Hankel evaluation table and sum 448 terms by a fixed binary tree, simultaneously for all \(\ell\). The combined kernel-error cost at any anchor, summed over the incident orders, is less than \(5\,10^{-14}\sum|c_{s\ell}|<5.71\,10^{-10}\). Rounding of the multiplications and tree summations contributes less than \(10^{-11}\), since the weighted absolute sample sum is below \(0.25(11417)\). The eleven-stage normalized spatial butterfly contributes at most \(((1+12\cdot 2^{-53})^{11}-1)\,0.25(11417)<4.3\,10^{-11}\) per extracted \(m\) after summing over \(\ell\). Thus the extraction error summed over \(|m|\le320\) is below \(5\,10^{-7}\). The angular strip at width \(1/8\) has combined scattered-column bound less than \(4\,10^5\) by the same source rotation estimate as the original network. This costs less than \(4\,10^{-11}\) in the tail \(|m|>320\), and the 2048-point aliases on the retained indices cost less than \(10^{-75}\). The computed absolute sum of orders \(100<|m|\le320\) is less than \(3.68\,10^{-7}\); the checker requires \(<2\,10^{-6}\). Radial propagation multiplies each spatial coefficient by a Hankel ratio of modulus at most one for \(r\ge R_0\). Adding the \(4.57\,10^{-9}\) native error proves the conservative bound
\[
 \left|U^{sc}+
 \sum_{|m|\le100,|\ell|\le112} B_{m\ell}
 \frac{H^{(1)}_{|m|}(16r)}{H^{(1)}_{|m|}(16R_0)}
 e^{im\phi+i(m-\ell)\alpha}\right|<4\,10^{-6}
\]
throughout that radial region. The sign follows the bank convention \(U=I-S\); write \(S_P\) for the finite sum. Here \(\phi=\arg x-\alpha\) is the *signed* relative receiver angle. This change of variables absorbs most of the angular motion of the scattering pattern. All interval derivative calculations below are applied only to the finite polynomial with exactly the stored binary coefficients.

### Inverse radius up to infinity

Put \(t=R_0/r,\ q=(16R_0)^{-1}\). After dropping the common unit factor \(e^{16ir}\), write \(S_P=\sqrt{qt}\,P(t)\). For \(n=|m|\), its radial factor in \(P\) is, up to a constant of modulus \(\sqrt{2/\pi}/|H_n^{(1)}(16R_0)|\),
\[
 h_n(t)=\mathbb E[(1+iXqt/2)^{n-1/2}],\qquad X\sim\operatorname{Gamma}(n+1/2,1).
\]
This expectation denotes a definite positive-weight integral and supplies a deterministic inequality. To derive it, substitute \(s=z(u-1)\) in the real-positive \(K_n(z)\) integral over \(u\in[1,\infty)\), then extend the resulting gamma integral to \(z=-i/(qt)\) using its principal powers and the connection to \(H_n^{(1)}\). [NIST integral for \(K_n\)](https://dlmf.nist.gov/10.32.E8) · [NIST connection formula](https://dlmf.nist.gov/10.27.E8)

On the padded grid \(0\le t\le T=(512+6)/512\), a majorant for \(|h_n^{(j)}|\) is
\[
 |(n-\tfrac12)_{\underline j}|(qT/2)^j
 \mathbb E[X^j(1+X^2(qT/2)^2)^{\max(0,\lceil(n-1/2-j)/2\rceil)}].
\]
The quantity inside the expectation is a finite polynomial after the leading \(X^j\). Evaluate its moments by the rising factorial of \(n+1/2\). The bound uses \(qT\ge q\) also in the differentiation prefactor. The weighted sums over all \(m,\ell\) give bounds for each \(P^{(j)}\). Leibniz' identity then bounds the twelfth derivative of \(A(t,\phi,\alpha)=qt|P(t)|^2=|S_P|^2\), which extends continuously and twelve times differentiably to zero. For pure angular derivatives use the powers of \(m\) or \(m-\ell\); at padded radii up to \(T\) use the monotone Hankel majorant at \(R_0/T\), also computed in Arb. These give pure interpolation remainder estimates below .001303, .000319 and \(1.96\,10^{-11}\) in receiver angle, incident angle and scaled inverse radius, respectively.

### Tensor interpolation with checked local curvature

Sample \(512\) angles in each variable and inverse radii \(j/512\), \(0\le j\le518\). At \(j=0\) set \(A=0\). Every other radial ratio through order 100 has binary approximation error less than \(10^{-15}\), certified at 448 bits in Arb. The sum of absolute angular coefficients at each evaluated radius is below 60. The two nine-stage inverse butterflies and the radial-ratio rounding therefore cost less than \(10^{-10}\) in complex value. Elementary arithmetic gives less than \(2\,10^{-8}\) error in each squared amplitude; the checker uses \(5\,10^{-8}\) on the corresponding second differences, justified also directly by the sharper value error below \(2\,10^{-12}\) from the two butterflies and the \(<38\) anchor-coefficient sum. For \(r\ge276.48\), summing the absolute spatial coefficients at that radius and interpolating \(2048\) incident angles with the coefficient second-derivative bound yields \(|U^{sc}|<.606\) for all larger radii by Hankel monotonicity.

On each unit interval use the degree-eleven interpolant on indices \(-5,\ldots,6\). The product of the twelve distances is at most \(\prod_{i=0}^5(i+1/2)^2\), by pairing \(t+i\) and \(1+i-t\) for \(0\le t\le1\). Its Lebesgue norm \(L\) is below 1.633. The difference from the linear interpolant is bounded by \(C\max|\Delta^2 A|\), \(C<.718\), because the departure of node \(j\) from the extended chord is at most \(|j(j-1)|\max|\Delta^2 A|/2\). Both constants are checked by bounding the Lagrange basis polynomials in Arb on 512 parameter subintervals. For the three-dimensional tensor, decompose its difference from trilinear interpolation one coordinate at a time; apply the bounds \(C[1,L,L^2]\) to the three maximum second differences, assigning largest to smallest weight. Independently sum the three pure interpolation remainders with the same weights in their best order. The trilinear value is bounded by the maximum at its eight corners.

Every sector bound is evaluated radial cell by radial cell. For the variable aperture \(\arcsin(2.1/r)\) use its smaller value at the cell's smaller \(t\). Neighboring angular and radial stencil indices are explicitly included in the second-difference maxima. This needs no multidimensional mixed derivatives. The standalone reproduction is:

    python cubic-corotating-sectors-certificate.py

**What worked.** Squaring the outgoing amplitude removed the large common radial oscillation. The gamma integral gave finite derivative control in inverse radius, and the angular receiver frame made a global tensor certificate inexpensive. **What failed.** The outgoing-amplitude-only criterion with transverse half-widths 1.6 through 2.0 produced upper bounds exceeding one. The computed bound for 2.0 was 1.041, compared with .99644 for 2.1. Two-dimensional sampling of the full relative forward field suggests much smaller amplitudes near its interference minima; it does not supply a continuum lower bound. A degree-five fixed-direction experiment at half-width .0005 also failed at one near-wall contour or one of the ordinary rings for each of the three centers in Experiment 3, despite reducing its global outgoing Taylor tail to \(1.67\,10^{-10}\).
