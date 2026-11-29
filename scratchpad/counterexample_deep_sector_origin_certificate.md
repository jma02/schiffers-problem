# Two finite sectors isolating every complex origin of the ninefold insert

The two native Dirichlet obstacles in `counterexample_deep_sector_candidate.json` have connected exterior with and without the central insert. Their interiors reach all nine valley rays and their union isolates all 18 complex origins of the insert from its physical oval. The inclusion and separation tests below are interval certified. The forward scattering solve gives a nonzero complex trace.

## Physical measurements

The insert is the polar graph \(r=1+0.05\cos(9\theta)\). The calculation used its dipole resonance \(k=3.8723265864956673\) and a unit incident traveling plane wave at angle \(4.328656527718086\). The guard is the total-field RMS on the circle of radius \(1.84/k\). The quadrature ratio is the smaller-to-larger singular value ratio of the sampled real and imaginary parts.

| Geometry | Nodes per owner | Wall RMS | Wall maximum | Guard | Quadrature ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original sectors, same incidence | 1000 | 0.231447 | 0.435034 | 2.08128 | 0.40682 |
| Deep faces | 1100 | 0.0292275 | 0.132530 | 0.149974 | 0.27504 |
| Deep faces | 1600 | 0.0292169 | 0.132431 | 0.150101 | 0.27379 |

Both validation solves use 997 fresh angular samples and 12-fold trigonometric upsampling of geometry and CFIE density when evaluating the near-wall potential. The design used 113 angular samples and a different native quadrature. The two meshes agree to about 0.04% on full wall RMS. At this incidence, deformation reduces the wall RMS by a factor of 7.92 and reduces the illumination by a factor of 13.87. The wall-to-guard RMS ratio increases from 0.1112 to 0.1946. The candidate supports two measurable independent quadratures and gives a substantially weaker field inside the insert.

## Construction

Start from the two power-24 sectors of `protected_layout(1.8,21,.21)` with zero channel twist. Their initial inner-face angular centers are 60 and 240 degrees. Within each old inner angular range write \(\theta=c+H y\), \(-1\le y\le1\). Introduce the angular map
\[
F(\theta)=c+H'\tanh(2y)/\tanh 2,
\]
with \(H'=20^\circ-0.21\) or \(160^\circ-0.21\), interpreting all angles in radians for arithmetic. At the new innermost radii the slot centers are 40 and 80 degrees, both with half-width 0.21.

Write \(P_{a,b}(r)=(1-p)^4(1+4p+10p^2+20p^3)\), where \(p\) is \((r-a)/(b-a)\) clipped to \([0,1]\). First map the old radius to
\[
 r'=r+P_{1.93,2.12}(r)f(F(\theta)).
\]
The function \(f\) blends a bounded six-harmonic design and the displacement \(r_{\rm insert}+.004-1.8\) with respective weights \(1-W,W\). Here \(W=\exp[-2(1+\cos9F)]\). The exact formula and six cosine and six sine coefficients are in the Python model and JSON record. The new angle is \(\theta+P_{1.11,1.66}(r')[F(\theta)-\theta]\). The physical obstacle is unchanged beyond radius 2.12. Its two pieces remain disjoint. The radial map is strictly increasing since \(f\le0.065\) and \(0.065\cdot(2.1875/0.19)<1\). Angular maps on each circle are increasing and preserve the separating slots. The piecewise joins are \(C^3\), as in the native model.

At a valley angle \(v=20^\circ+40^\circ j\), \(W=1\). On the appropriate old sector set
\[
y=\tfrac12\operatorname{atanh}\!\left(\tanh(2)\,\operatorname{wrap}(v-c)/H'\right).
\]
Its inner face attains physical radius \(11.4-9.6(1-y^{24})^{1/24}-0.846\), between 0.95400000 and 0.95475519 at all nine rays. The fixed central radius there is 0.95. This ray test alone would allow a complex path to pass around a tip.

## Certified component test

Put \(R(t)=1+(t^9+t^{-9})/40\). An admissible parameter must have both physical projections \(z=tR(t)\) and \(g=\overline{R(t)/t}\) outside the native obstacles. The physical real oval is \(|t|=1\). The nine outer complex origins have arguments \(20^\circ+40^\circ j\) and log radius \(\operatorname{acosh}(20)/9\).

The certificate splits \(0\le\log|t|\le\log 1.8\) into 600 intervals and the angular circle into 3,000 intervals. It first proposes blocked cells using the geometry. It flood-fills unblocked cells from the physical oval, permitting all eight neighbors and wrapping in angle. The resulting region contains the full bottom row. It misses the outer row and every cell incident to an outer root. All 7,490 cells touching its exterior frontier are then replayed using 27-decimal-place mpmath interval arithmetic. Only these frontier cells are needed to establish the separation.

For each frontier rectangle the verifier chooses one projection and one physical owner. It encloses the projected cell in a disk using the center value and the supremum of the absolute log-parameter derivative. For example, one may bound the derivative of \(z=e^u+(e^{10u}+e^{-8u})/40\) on a rectangle by the sum of the three exponential absolute values multiplied by 1, 10/40 and 8/40, respectively. The disk yields radial and angular intervals.

* Above radius 2.12 a superellipse inequality for the reference owner contains the entire projected rectangle.
* In the near zone the verifier brackets the inverse angular coordinate \(y\). It checks both angular endpoints at both extreme mixing weights since the angular map is affine in that weight and strictly increasing in \(y\). It bounds the trigonometric design on this bracket and verifies that the physical radial interval lies beyond the shifted inner face and below 3.4. The outer face here lies beyond 11.4.

For the near-zone upper shift, write \(L=1.8-r_{\rm insert}-0.012\in[0.738,0.838]\), \(u=0.065\), and \(S\) for the design trigonometric polynomial. Before blending by \(W\), the displaced value is \(uL(E-1)/(u+LE)\) with \(E=\exp(4S/(u+L))\). The certificate uses \(u\) when the enclosure of \(S\) reaches zero. For \(S\le S_{\max}<0\) it uses \(E_{\max}=\exp(2S_{\max}/0.4515)\) and the upper bound \(u\cdot0.738(E_{\max}-1)/(u+0.838 E_{\max})\).

Every continuous exit path must meet a verified frontier cell. Conjugate reciprocity \(t\mapsto1/\bar t\) interchanges \(z\) and \(g\), proving the exclusion for all nine inner roots as well. The certificate concerns this origin-access test. The measured forward trace remains positive.

From the repository root, run the two checks with

```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_deep_sector_origin_cells.py --n 600 --verify
OPENBLAS_NUM_THREADS=2 python scratchpad/counterexample_protected_sector_shape_control.py --resume scratchpad/counterexample_deep_sector_candidate.json --degree 6 --verify 1100 1600 --upsample 12
```
