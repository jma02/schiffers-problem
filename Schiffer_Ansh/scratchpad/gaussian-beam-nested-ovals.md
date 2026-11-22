# Can a Gaussian receiver separate two strictly nested sound-soft walls?

Yes for this explicit eccentric, asymmetric planar pair. With one traveling incident plane wave at \(k=16\), an exact Gaussian receiver gives an outer normalized magnitude above **24.56**. The inner wall has an all-phase upper bound of **3.44**. A separate experiment finds an exact scalar coincidence on a different nested pair even when the beam axis misses the inner wall by almost five waist widths. Both the size of the missed field and the phase of the surviving surface integral matter.

![Exact Helmholtz beam and the angular concentration sweep](gaussian-beam-nested-ovals.png)

## 1. Design the waist before solving the wave equation

Use complex coordinates. The two analytic walls are images of \(|t|=1\) by \(z(t)=c+Rt+\sum_j a_jt^{-j}\).

| Wall | \(c\) | \(R\) | \(a_1,a_2,a_3\) |
|---|---|---:|---|
| Outer \(D\) | \(0\) | \(2\) | \(0.32e^{0.22i},\ 0.16e^{0.85i},\ 0.045e^{-0.41i}\) |
| Inner \(K\) | \(0.10-0.57i\) | \(0.66\) | \(0.10e^{-0.45i},\ 0.038e^{1.1i}\) |

Each map is injective on the closed exterior because \(R>\sum j|a_j|\), using the difference of two inverse powers. Winding number shows that \(D\) contains the open disk \(B(0,1.475)\). The entire inner solid lies within radius \(1.378\) of the origin. Uniqueness of the normalized exterior conformal map makes its constant term the center fixed by any symmetry. A rotation requires both its second and third powers to be one. A reflection requires \(3\arg a_1-2\arg a_2\in\pi\mathbb Z\), which fails on both walls. Thus each obstacle is individually asymmetric.

The original plane is \(e^{16ix}\). Put the waist at \(p=z_D(e^{2.12i})=(-1.26278561,1.42135103)\), on the illuminated upper wall, and use the horizontal receiver axis \(d=(1,0)\). Write \(s=x-p_x,\ y'=y-p_y\). Approximating the unit receiver direction by \((1-\theta^2/2,\theta)\) gives the paraxial field
\[
 e^{-iks}(1-iks/\kappa)^{-1/2}
       \exp\!\left[-\frac{k^2 {y'}^2}{2(\kappa-iks)}\right].
\]
Its transverse amplitude standard deviation is \(\sigma(s)=\sqrt{\kappa/k^2+s^2/\kappa}\). For \(|s|\le Z\), the smallest possible worst width occurs at \(\kappa=kZ\). The containing disk for \(K\) gives \(Z<2.163\); this predicts \(\kappa\approx34.6\). We used **36**, giving waist width **0.375** and Rayleigh length **2.25**. The wavelength is \(2\pi/16=0.39270\).

## 2. Apply the exact test to one measured column

Use \(\omega(\theta)=(\cos\theta,\sin\theta)\), with nonnegative angular weight \(w_\kappa(\theta)\propto e^{\kappa(\cos\theta-1)}\) of total mass one. With integration against this weight, the exact wave and normalized observable are
\[
 W(x)=\int w_\kappa(\theta)e^{-ik\omega(\theta)\cdot(x-p)}\,d\theta,\qquad
 A_D=-c_k^{-1}\int w_\kappa(\theta)e^{ik\omega(\theta)\cdot p}F_D(\omega(\theta),d)\,d\theta,
 \qquad c_k=\frac{e^{i\pi/4}}{\sqrt{8\pi k}}.
\]
Here \(F_D\) is the coefficient of \(e^{ikr}/\sqrt r\) in the scattered field. The sound-soft representation gives the exact identity \(A_D=\int_{\partial D}(\partial_\nu U_D)W\,ds\). Replacing both integrals by identically normalized weights at 96 equally spaced angles gives another exact Helmholtz wave and uses only those 96 values of the same far-field column. There is no need to illuminate from those angles. All comparisons use the same phase origin and scale; a receiverwise far-field error bounded by \(\epsilon\) changes \(A_D\) by at most \(\epsilon/|c_k|\).

## 3. What survived diffraction and phase cancellation

The physical wall calculation integrates the complex conormal against the **exact** finite angular sum. Row entries are numerical. The last column is a ceiling conditional on equal full data, computed independently of the inner conormal. The figure uses the same normalization.

| \(\kappa\) | \(|A_D|\) | \(|A_K|\) | Outer fraction surviving cancellation | Inner ceiling under equal full data |
|---:|---:|---:|---:|---:|
| 2 | 9.186 | 0.6005 | .445 | 18.740 |
| 13 | 17.725 | .02370 | .827 | 2.707 |
| **36** | **24.5792** | **.01620** | **.909** | **.4890** |
| 80 | 32.396 | .3549 | .937 | 4.072 |
| 600 | 70.011 | 18.345 | .966 | 94.029 |

At the design waist the 96-receiver outer pairing is \(-21.53637-11.84583i\). Its magnitude is 24.5792 while integrating the absolute value gives 27.0301. Hence about **91%** survives coherent summation. The largest sampled inner field is only **0.005305** of unit focus amplitude. The same complex pairing results from directly weighting the far-field receivers. A separate interior-monopole calculation converges to the same two complex values. The sweep uses 256 receiver angles for width comparison, with spatial quadrature up to 384 boundary nodes.

The conditional ceiling follows by applying the dilation Rellich identity to the Dirichlet eigenfield in the intervening layer under the equal-data hypothesis. For \(h=(x-c_K)\cdot\nu\) and \(P_E=\int_{\partial E}h|\partial_\nu U_E|^2\,ds\),
\[
 P_K+2k^2\int_{D\setminus\bar K}|U_K|^2=P_D,\qquad
 |A_K|\le \sqrt{P_D}\left(\int_{\partial K}|W|^2/h\,ds\right)^{1/2}.
\]
The numerical values in the highlighted row use \(P_D=6010.416\) and weighted inner trace norm \(0.00630693\). Both walls have positive support about \(c_K\).

**What worked.** Choosing the waist for the axial extent kept the field small along the whole inner wall and left a large coherent outer pairing. **What failed.** At \(\kappa=2\), strong spreading and outer cancellation defeat this sufficient test. At \(\kappa=600\) the wide waist puts too much field on the inner wall. The increasing outer signal alone would give a misleading choice.

## 4. Independent all-phase certificate at the measured frequency

For a star-shaped planar \(E\) about \(c\), let \(h=(x-c)\cdot\nu>0\), \(r=|x-c|\) and \(q_b=\partial_\nu U_E\) for a unit-amplitude incident plane from \(b\). The outgoing Morawetz–Ludwig identity gives
\[
 \|\sqrt h\,q_b\|_2
 \ \le\ 2\left(\int_{\partial E}
        \frac{1/4+k^2(r-(x-c)\cdot b)^2}{h}\,ds\right)^{1/2}.
\]
For a wall parametrized on \([0,2\pi]\), put \(S=\sup|z'|\), \(R=\sup r\), \(h_0=\inf h\) and \(C=2(2\pi S/h_0)\sqrt{1/4+4k^2R^2}\). Cauchy–Schwarz implies \(|A_K|\le C_K\sup_{\partial K}|W|\) regardless of the inner conormal's phase. Reciprocity bounds the error in a normalized positive-weight outer far-field reading by \(C_D\|f\|_{\mathrm{rms}}\), where \(f\) is the boundary error of any outgoing approximation with the correct incident wave and rms is with respect to the parameter. The [residual proof](mfs-beam-residual-validation.md) derives both estimates.

The approximation places 192 interior monopoles at \(0.9z_D(e^{2\pi i j/192})\). Least squares proposes coefficients, which the verifier treats as exact dyadic numbers. It bounds the wall geometry on interval panels, evaluates the boundary error with Arb at 4,096 nodes, and accounts for unresolved Fourier modes by a strip estimate. In detail, the outer wall has support \(>1.50\) about the origin. Its star kernel contains \(B(0,1.50)\), so each contracted source has wall distance at least \(0.15\). On the complex parameter strip of half-width \(1/80\), both \(z\) and its Schwarz-conjugate extension move less than \(0.036\) from their real-parameter values. Continuing the squared distance as their shifted product gives a Hankel argument displacement \(<1.30\) and keeps its real part above \(1\). For the real argument \(t\ge2\), the Bessel ODE makes \(|H_0^{(1)}(t)|^2+|(H_0^{(1)})'(t)|^2\) decreasing, and its value at 2 is below 1. Along the complex displacement the first-order ODE norm is bounded by 2, so the Hankel magnitude is at most \(e^{2(1.30)}\). The coefficient absolute sum is below 600 and the strip bound is below 3,500. Exponential Fourier decay then bounds the difference between true rms and sampled rms by \(4M e^{-Nu/2}/(1-e^{-u})\) at strip width \(u\) and sample count \(N\). This follows by splitting out frequencies \(|n|\ge N/2\) before applying discrete Parseval. The inner trace uses 1,024 interval nodes and the analytic second-derivative interpolation remainder.

| Certified quantity, 96 exact receiver directions | Enclosure consequence |
|---|---:|
| Outer scalar approximation error | \(<0.01033\) |
| Physical outer scalar magnitude | \(>24.56890\) |
| Physical inner scalar magnitude, allowing all phases | \(<3.43299\) |
| Distance between the two complex scalar readings | **\(>21.1359\)** |

The same verifier separately covers the **continuous angular Gaussian**. It evaluates a 256-direction sum in ball arithmetic. On the angular strip \(|\Im\theta|\le1\), the unnormalized numerator has supremum at most \(\exp[\kappa(\cosh1-1)+5k\sinh1]\) for all source and inner-wall points. The normalized quadrature error is below \(10^{-55}\), using the positive real normalization and exponential trapezoid convergence. The continuous outer lower bound is \(24.5689084\) to the shown precision, and its inner ceiling is below \(3.43299\). For the 96-receiver wave a separate, coarser implementation of the conditional pressure estimate also rigorously gives a ceiling below \(17.696\).

**What worked.** This last gap is independent of the accuracy of the inner scattering solver. The outer certificate bounds its own continuous boundary error, including sampling error. **What failed.** A line missing an obstacle, or very small pressure residuals only at collocation nodes, gives neither certificate on its own.

## 5. Wider scope and negative controls

- **An unknown wall in a region.** The same unfiltered 96-receiver reading excludes all smooth convex \(K\) between \(B(c_K,0.25)\) and \(B(c_K,0.8)\). An interval enclosure gives \(\sup_{B(c_K,0.8)}|W|<0.028623\) and \(\sqrt{P_D(c_K)}<177.469\). Convexity bounds the perimeter by \(2\pi(0.8)\) and \(h\ge0.25\), leading to a conditional inner ceiling below 22.78. The gap applies to the entire family even when its members have different shapes. [Disk envelope calculation](beam_disk_envelope.py)
- **Every star-shaped inner solid in the disk, including arbitrarily thin ones.** Let \(K\subset B(c_K,0.8)\) have any star center \(b\). Under equal full data the shell identity at \(b\) bounds \(\|U_K\|_{L^2(D\setminus K)}<10.348\). Choose a cubic radial cutoff \(\chi\) equal to one through radius \(0.8\), vanishing from radius \(1.05\) about \(c_K\). Green's identity against \(\chi W\) and interval integration give \(\|(\Delta+k^2)(\chi W)\|_2<2.072\). Thus a putative matching obstacle has \(|A_K|<21.439\), contradicting \(|A_D|>24.56890\) with the **original unfiltered Gaussian**. Separately, retaining angular modes 34 through 42 in its 96 recentered receiver weights yields a second exact test with an **unconditional** physical outer magnitude above \(7.03608\) and physical inner magnitude below \(0.042807\) for every one of these rivals. Both tests use the same measured receivers and illumination. [Unfiltered cutoff proof and interval audit](gaussian-oval-unfiltered-star-audit.md) · [Filter, input weights and uniform resolvent proof](beam-finite-grid-and-hidden-geometries.md)
  The same **unfiltered scalar** admits an unconditional bound for the entire star-shaped class. Split its cylindrical modes about \(c_K\) at \(|m|=21\). The outgoing coefficients of the physical single-plane scattering have \(\ell^2\) norm below 7.811310, by flux unitarity for the incident modes \(|m|\le 30\) and a forced exterior estimate for the factorially small incident tail. The low receiver coefficients have norm below 0.464743. The remaining receiver modes have annular cutoff-force norm below 0.036791, and the same uniform star-shaped estimate gives a field norm below 140. With the exact, unrounded bounds the total is **\(|A_K|<19.671689\)**. Compared with the certified outer lower bound, the actual unfiltered scalar gap exceeds **4.8972 for every star-shaped \(K\subset B(c_K,0.8)\)**, allowing arbitrary star centers, inradii and wall curvatures. The cutoff calculation in the preceding paragraph gives a separate equal-data exclusion.
- **Trapping without a known location in three dimensions.** In a separate \(k=1\) example a Gaussian tangent to the true radius-seven ball gives a normalized magnitude above \(23.3\). Every soft rival that fits in *any* radius-three ball gives a value below \(20.6\), even with arbitrarily intricate cavities. The proof uses the spherical scattering operator and a uniform trace bound. [Example and proof](nonstar-beam-supercritical-guards.md) · [Rational check](beam_guard_forward_check.py)
- **Unmodified outer oval beyond the core.** Two independent single-wave computations find a nonzero path to a compulsory critical point of its conformal map at \(k=16\). A continuum bound on this path would exclude all strictly buried soft rivals of the oval. [Experiment and failed low-resolution controls](soft-cubic-return-experiments.md)
- **Allowing arbitrary trapping in this core.** The particular outer wall is a Laurent polynomial. On a positive parameter ray both characteristic coordinates avoid the entire inner core; continuing the zero boundary value along that ray forces the incident exponential to grow faster than any layer supported inside the core. Thus even a disconnected, non-star-shaped rival in this disk cannot match the full column at any positive frequency or direction. This separate analytic proof gives a full-column exclusion. The quantitative scalar margins above use the stated geometric classes. [Complex continuation and critical-value test](beam-finite-grid-and-hidden-geometries.md)
- **Every fixed positively curved smooth pair in three dimensions at sufficiently high frequency.** Choose a parallel ray inside the outer projected shadow and outside the inner shadow. With fixed Rayleigh length \(L\), the outer exact receiver tends to \(iL\) in the three-dimensional convention of the proof. The missed inner response decays exponentially up to a polynomial factor. The uniform physical-current error and the illuminated projection Jacobian control phase cancellation on the outer wall. Each conclusion uses one incident direction at one frequency, and the threshold can depend on the pair. [Derivation and grazing limit](soft-gaussian-receiver-beam.md)
- **A single scalar can agree exactly.** At \(k=16,\ \kappa=13\), a separate receiver with axis opposite the illumination admits strictly nested, eccentric analytic obstacles for which its two complex values are equal. A validated zero persists after small asymmetric perturbations. Here the axis cuts the outer solid and clears the inner wall by more than 4.98 waist standard deviations for the disks and more than 4.97 after perturbation, yet other receivers from the same column distinguish the two. The back-facing disk example still has more than 4.27 widths of clearance if each width is enlarged by the paraxial spreading across the full axial extent of the inner disk. There is also a **forward-facing** counterexample: the same \(k=16,\kappa=13\) give a simple exact match for eccentric disks with scaled radii 32 and 8 and inner center \(k c_{\rm in}=(-22,-6)\). The waist is near \(kp=(-398.91957915,-31.35100014)\). The inner clearance exceeds 4.81 waist widths. At the inner center, axial propagation has broadened the predicted width so far that this clearance is only about 0.166 of the **local** width. The normalized forward real parts are independently enclosed near 33.57740 and 8.98895. [Forward interval certificate](gaussian_forward_fresnel_certificate.py) · [Interval zero check](gaussian_scan_zero_certificate.py) · [Related fixed-scalar constructions](gaussian-scalar-nested-and-scans.md)
- **One real scalar for every small nested pair.** In three dimensions, if \(K\Subset D\subset B_R(c)\) and \(kR\le 1/12\), each viewing angle, after the phase correction at \(c\), has a real difference of one strict sign. Its lower bound in the proof's normalization is \(10^{-4}\) times the difference of the two condenser capacities in \(B_{4R}(c)\). Every centered positive Gaussian average inherits the bound. Small-size uniqueness was already known; the additional conclusion here concerns a single real measurement and the size of its gap. [Finite-displacement proof](nested-gaussian-pressure.md)
- **A genuinely resonant shell.** A separate three-dimensional example has a threefold Dirichlet eigenvalue at the test frequency. A tangent-waist Gaussian separates its two physical walls, with outer squared magnitude \(>36\), inner squared magnitude \(<2.5\), and squared difference \(>20\) in that experiment's normalization. The difference persists for a suitably chosen nonsymmetric, eccentrically perturbed pair with the same exact triple resonance. [Resonant example, proof and interval bounds](soft-gaussian-shell-angle-at-a-triple.md)
- **Which grazing receivers collectively retain the data?** Fix any positive Gaussian width. Along every line parallel to the incident direction that grazes the outer silhouette, slide the waist over an open interval. In all dimensions these readings uniquely encode the whole one-wave column. Equivalently, fix the waist at each actual tangency and vary the width in an open interval. Inverting the axial Fourier or width Laplace transform isolates each angular latitude; its transverse Helmholtz field is determined by the boundary samples outside a discrete set of Dirichlet energies. Exact column recovery gives a way to avoid accidental scalar cancellation whenever the columns differ. [Grazing-receiver equivalence](soft-complete-grazing-gaussian-receivers.md)
- **Why the incident wave matters.** Any Dirichlet eigenmode of the intervening shell has equal outer and inner boundary pairings with every entire Helmholtz test, by the second Green identity. A separation proof must also use a property of the actual incident wave or its measured response. [Shell countercheck](gaussian-shell-countercontrol.md)

Run the [numerical wall and waist experiment](gaussian-beam-nested-ovals.py) with Python and NumPy. The [interval verifier](gaussian-beam-certified-ovals.py) additionally needs python-flint. Running the [figure script](gaussian-beam-figure.py) with Matplotlib regenerates the illustration. Each script runs directly as a Python file from the scratchpad.
