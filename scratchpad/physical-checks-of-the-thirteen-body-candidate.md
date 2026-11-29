# Checking the thirteen-body candidate against the actual one-wave data

Take thirteen smooth obstacles surrounding an empty central region in the plane. Illuminate them with a traveling plane wave of unit amplitude, wavenumber 12.092744389588 and direction angle \(0.38\pi/13\). Add a detached solid of area 0.3154 in the middle. Exact equality of the far fields requires that the original total field vanish everywhere on this solid's boundary. Conversely, an exact zero there makes the original field solve both scattering problems. This gives a direct test on a specified curve.

Adjusting the thirteen surrounding walls and the central boundary reduced the RMS field on the inserted wall from \(9.23\times10^{-6}\) to \(3.73\times10^{-12}\). The original field still has RMS 2.994 on a circle inside the insert. Both quadratures remain appreciable. The computed zeros near the wall are isolated. [Geometry and boundary traces](single-wave-fitted-wall.pdf) · [Fitted boundary coefficients](counterexample_peripheral_band20_304_fit40.json)

| Angular orders targeted on the surrounding obstacles | Original field RMS on the stored insert | Relative change of the far field |
| --- | ---: | ---: |
| Initial dipole tuning | \(9.23\times10^{-6}\) | \(7.11\times10^{-10}\) |
| Current harmonics 1–13 | \(1.33\times10^{-8}\) | \(2.43\times10^{-11}\) |
| Current harmonics 1–16 | \(6.93\times10^{-11}\) | At numerical precision |
| Current harmonics 1–18, degree-18 insert | \(9.78\times10^{-12}\) | At numerical precision |
| Same thirteen walls, degree-40 insert | \(5.48\times10^{-12}\) | At numerical precision |
| Current harmonics 1–20, degree-40 insert | \(3.73\times10^{-12}\) | At numerical precision |

We sought the radius minimizing the magnitude of the complex total field separately on each ray. The degree-40 inserts represent that graph more accurately. With orders 1–18 targeted, the signed error on the graph crossed zero 44 times. With orders 1–20 targeted, independent 304- and 348-node meshes located 52 zeros and found a nonzero Jacobian determinant of the real and imaginary field at every one. Harmonic 26 carries 99.43% of the remaining normal-current power. Targeting harmonic 26 on its own reduces its coefficient to numerical precision while raising the full complex wall RMS to 0.00110. At every stage the exterior remains connected and every component is separated by positive distance. [Angular checks and continuation records](counterexample_peripheral_shape_search.md)

For the best printed wall, a rational spectral certificate puts the second Dirichlet eigenvalue strictly below \(k^2\) and the third strictly above. This rules out exact invisibility for that wall even if one changes all thirteen disjoint surrounding obstacles. Nevertheless, an exact double eigenvalue at \(k^2\) occurs on a smooth wall within physical Hausdorff distance \(5.319\times10^{-17}\) of it. That nearby wall supplies two interior modes at the required frequency. The [joint continuation certificate](complex-wall-escape-for-the-band20-doublets.md) proves that none of these exact doublets gives equal far fields with the surrounding obstacles in their thirteen stated disks. The preceding order-18 fit gives the same strict exclusion and has a doublet within \(1.2931\times10^{-16}\). [Proof and rational certificate](exact-doublets-near-the-band16-and-band18-insertions.md)

In a separate model we added 1,015 positive point scatterers near the central boundary. The RMS on its fitted curve fell to \(7.12\times10^{-15}\), comparable with numerical uncertainty. Each point models the leading response of a tiny sound-soft disk. A [separate winding certificate](one-accessible-satellite-excludes-the-explicit-dipole-insertion.md) proves that the corresponding positive-radius disks give different far fields. [Point-scatterer model and checks](passive-satellite-collars-and-an-explicit-insertion.md)

## Two independent forward solvers

The search and its first verification represented the scattered fields by outgoing interior sources. For an independent check we solved the Dirichlet problem on the actual boundaries by a combined double- and single-layer potential \(D\mu-ikS\mu\). On each component we split off the logarithmic kernel and integrated it with its Fourier coefficients. Smooth interactions between different components used the periodic trapezoid rule. The computation solves the original and augmented problems independently from their common incident plane wave. On a single disk an analytic partial-wave expansion reproduced the computed far field to \(7.3\times10^{-15}\) and the exterior total field to \(1.9\times10^{-15}\). [Kress's acoustic scattering quadrature](https://users.flatironinstitute.org/~ahb/m126w12/public_html/Kress1991MCM_BIE_acoustic_scatt_numerics_review.pdf) · [Solver](counterexample_combined_layer_check.py)

The relative difference divides the angular \(L^2\) norm of the full complex far-field change by the original far-field norm. The wall RMS uses the original total field sampled at equal polar angles on the added boundary. The interior RMS uses a circle \(kr=1.84\) around the origin. On that circle the ratio of the smaller to larger singular values of the two real quadratures is 0.495 for the last two rows. The field in the cavity is appreciable in both quadratures.

| Stored geometry | Relative far-field difference | Original RMS on added wall | Original peak on added wall | Interior RMS |
| --- | ---: | ---: | ---: | ---: |
| First shape fit | \(2.056\times10^{-8}\) | \(1.692\times10^{-5}\) | \(2.743\times10^{-5}\) | 4.950 |
| Second shape fit | \(6.429\times10^{-9}\) | \(9.229\times10^{-6}\) | \(1.387\times10^{-5}\) | 3.003 |
| Second fit after dipole tuning | \(7.113\times10^{-10}\) | \(9.229\times10^{-6}\) | \(1.387\times10^{-5}\) | 3.003 |

The third row changes three coefficients of the central radius to tune both interior dipole modes to the prescribed frequency. The maximum physical displacement from the second row is about \(4.15\times10^{-10}\). All scattering values in the table refer to the **stored numerical shapes**. The spectral tuning alone supplies no identity between either pair of physical fields. [Two original shapes](counterexample_peripheral_shape_candidates.json) · [Tuned shape](counterexample_peripheral_exact_doublet_candidate.json)

There is a separate rigorous result for this particular geometry. Within physical Hausdorff distance \(1.86\times10^{-14}\) of the stored tuned insert, a smooth wall exists whose second and third Dirichlet eigenvalues are both exactly \(k^2\). The proof bounds a continuous boundary residual by rational arithmetic, varies two second harmonics around a small loop, and uses the sign change of a real eigenfunction to force an eigenvalue crossing. A mean-radius adjustment sets its frequency. The rigorous enclosure locates such a wall; the far-field table evaluates the printed coefficients. [Local existence proof and certificate](exact-doublet-within-the-peripheral-candidate.md)

On the tuned shape, using 72, 96, 128 and 160 nodes per peripheral component, twice as many on the insert, and a different offset on each mesh gave relative differences \(7.113237,7.113235,7.113235,7.113237\) in units of \(10^{-10}\). A separate oversampled point-source solve with 112 sources per peripheral component gave \(7.11326\times10^{-10}\). These digits measure numerical reproducibility. No scattering error enclosure in interval arithmetic is asserted.

In the second shape fit about 95% of the squared signed error after radial minimization was in harmonic 13. This motivated using the surrounding obstacles to cancel successive angular harmonics of the normal current of the native wave. [Initial geometry and measured residual](thirteen-body-counterexample-search.pdf)

For tiny far-field changes the solver also solves a separate outgoing problem forced by minus the native total on the inserted boundary and zero on all original boundaries. This avoids subtracting two order-one far fields. Evaluation of the native trace still carries numerical uncertainty. At order 18, both methods return relative differences of order \(10^{-15}\). The boundary traces in the table remain well above that scale.

The following commands repeat the boundary integral checks from the repository root. Each uses one thread for the dense linear algebra.

```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_combined_layer_check.py scratchpad/counterexample_peripheral_shape_candidates.json --index 0
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_combined_layer_check.py scratchpad/counterexample_peripheral_shape_candidates.json --index 1
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_combined_layer_check.py scratchpad/counterexample_peripheral_exact_doublet_candidate.json --nodes 72 96 128 160
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_combined_layer_check.py scratchpad/counterexample_peripheral_band18_320_fit40.json --nodes 352 --current --current-order 18
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_combined_layer_check.py scratchpad/counterexample_peripheral_band20_304_fit40.json --nodes 368 --current --current-order 20
```
