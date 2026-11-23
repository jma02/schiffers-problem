# A fixed Gaussian separates the eccentric ovals for every incident direction

Keep both physical walls, \(k=16\), and the 96 observation directions from the [original experiment](gaussian-beam-nested-ovals.md). For **each** possible incident direction \(d\), take only the column measured using that one illumination. The very same horizontal Gaussian focused at \(f_D(e^{2.12i})\), with the original concentration \(\kappa=36\), separates the two walls for every \(d\):
\[
       |A_D(d)-A_K(d)|>0.0028267 .
\]
Even measuring only the magnitude of the coherently formed scalar distinguishes the pair at every angle:
\[
 |A_D(d)|-|A_K(d)|>0.0026103,\qquad |A_K(d)|<0.042527\,|A_D(d)|.
\]
These are magnitudes *after* summing the 96 complex samples. The original horizontal illumination has the much larger certified gap \(>21.13\). Two suitably placed Gaussian presets suffice for a margin \(>2.3364\) uniformly in \(d\), even if the inner wall is granted arbitrary phase cancellation consistent with the conormal estimate. Three presets raise the corresponding rigorous gap above \(8.6272\). All presets are deterministic linear combinations of the same 96 measured complex numbers.

## One reciprocal calculation for infinitely many possible single incidences

For fixed observation weights \(\beta_j=w_j e^{ik\omega_j\cdot p}\), the usual acoustic reciprocity \(F(\omega,d)=F(-d,-\omega)\) expresses the scalar \(A_D(d)\) as the normalized far amplitude in direction \(-d\) of the *computational* incident field \(J(x)=\sum_j\beta_j e^{-ik\omega_j\cdot x}\). In a physical experiment the reported scalar is computed exclusively from \(F(\omega_j,d)\). Reciprocity lets us certify every such individual experiment through one auxiliary boundary solve per obstacle and preset. A trial with sources \(p_\ell\) and coefficients \(c_\ell\) predicts \(\sum_\ell c_\ell e^{ikd\cdot p_\ell}\). For all \(d\) its physical error is bounded by the star-shaped plane-wave pressure constant times the neglected boundary trace RMS. This error bound applies equally to complex \(J\), since only the error's boundary trace and the adjoint testing plane enter.

For the original Gaussian use 320 interior monopoles on each wall. The continuous RMS bounds are \(4.510\,10^{-11}\) and \(3.941\,10^{-14}\) on the two reciprocal trials. Evaluating the difference as a trigonometric series uses \(J_n(k|p_\ell|)\) with exact complex source phases. Its factorial tail is below \(10^{-40}\). On 65,536 incidence intervals, each chord of the truncated complex difference curve stays at distance at least \(0.00286416\) from zero. The linear interpolation remainder is below \(0.000037362\) by the verified second derivative bound; both native field errors sum to less than \(8.51\,10^{-8}\). Subtraction gives the claimed lower bound through every incidence, including directions close to cancellation. A separate pair of Fourier enclosures bounds the outer magnitude from below by chord distance and the inner from above by the larger endpoint modulus, with their own curvature and physical errors. This yields the magnitude gap and modulus ratio above. [All-incidence verifier](gaussian-fixed-receiver-all-incidences-certified.py) · [Exploratory script](gaussian-fixed-receiver-all-incidences.py)

**What worked.** A single selected beam distinguishes the actual pair for all directions. **What failed.** Its margin can change by four orders of magnitude. At an incident angle near \(1.4933\) radians the sampled difference is only \(0.0028991\). The bound \(3.433\) on all possible inner phases is too large for that outer reading. The single-preset all-angle argument uses the actual calculated complex inner field.

## Two or three presets with a phase-independent inner ceiling

A preset \((b,j)\) has axis angle \(2\pi b/24\) and waist at \(p=f_D(e^{2\pi i j/96})\). Each has \(\kappa=36\) and the same 96 observation directions and positive angular weights reoriented to its own axis. For these tests bound the magnitude of the inner-wall scalar by \(C_K\sup_{\partial K}|W|\), using \(C_K=2(2\pi S/h_0)\sqrt{1/4+4k^2R^2}\) with \(S=.84,\ h_0=.49,\ R=.80\). This budget grants the worst possible inner phase and holds for every \(d\). The beam traces use 4,096 wall intervals with the second derivative remainder; the outer reciprocal fields use single-layer trial residuals and 8,192 incidence intervals. The five choices were found in a numerical search and then fixed before the interval calculation.

| Bank | Presets | Certified ceiling on each inner reading | Uniform margin of at least one preset |
|---|---|---|---:|
| Two | \((22,21),(7,52)\) | \(1.38054,\ 0.54412\) | \(>2.3364\) |
| Three | \((6,2),(5,38),(14,28)\) | \(0.26520,\ 0.46028,\ 0.22641\) | \(>8.6272\) |

For each incidence interval take the largest of the lower bounds for its presets, then minimize over all intervals. In particular, one can evaluate all the presets on the measured column without choosing one before illumination. For the three-preset bank the actual outer magnitude exceeds the corresponding unconditional inner ceiling by \(8.6272\) at every \(d\). The bound concerns the specified inner wall; replacing it requires a new beam-trace or domain budget. [Continuous bank verifier](gaussian-all-incidences-bank-certified.py) · [Preset selection experiment](gaussian-all-incidences-bank-search.py)

**What worked.** Changing just the waist and angular weights recovers a sizeable uniform gap with two or three postprocessings of one illumination. **What failed.** Among the 2,304 width-36 presets screened, no individual preset achieved a positive sampled worst-direction margin using this coarse, phase-independent inner bound. This search gives no impossibility claim for another beam design.

[General deterministic two-waist argument for any fixed comparison pair](gaussian-two-waists-all-incidences.md)
