# Checking the thirteen-body candidate against the actual one-wave data

Take thirteen smooth obstacles surrounding an empty central region in the plane. Illuminate the assembly with one traveling plane wave of unit amplitude, wavenumber 12.092744389588 and direction angle \(0.38\pi/13\). The proposed competitor adds a detached central solid. All components have positive separation and the exteriors are connected. In this configuration the far field can change by only about **seven parts in ten billion**, even when the original total field has readily resolved nonzero values on the proposed surface.

The [geometry and field plot](thirteen-body-counterexample-search.pdf) shows why this particular insertion fails. Even after choosing the radius separately on each ray, an oscillating component of the original complex field remains.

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

For an exact match, Rellich's lemma and continuation through the connected common exterior would force the original total to vanish everywhere on the added wall. The first two stored shapes were optimized by moving the peripheral walls as well as the added wall. In the second fit the remaining signed error after radial minimization has about 95% of its squared norm in angular harmonic 13. The scattered wave and its prospective wall meet at isolated transverse zeros. Those observations motivate controlling that harmonic directly and checking what remains at other orders.

We then changed the surrounding shapes to cancel successive angular harmonics of the normal current. With orders 1–13 controlled, separate refinement gave a wall RMS of \(1.33\times10^{-8}\) and a relative far-field difference of \(2.43\times10^{-11}\). With orders 1–16 controlled, the wall RMS fell to about \(6.9\times10^{-11}\). For these tiny differences the solver also solves a separate outgoing problem forced by minus the native total on the inserted boundary and zero on all original boundaries. This avoids subtracting two order-one far fields. Evaluation of the native trace still carries numerical uncertainty. [Finite-band experiments and candidate coefficients](counterexample_peripheral_shape_search.md)

The following commands repeat the boundary integral checks from the repository root. Each uses one thread for the dense linear algebra.

```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_combined_layer_check.py scratchpad/counterexample_peripheral_shape_candidates.json --index 0
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_combined_layer_check.py scratchpad/counterexample_peripheral_shape_candidates.json --index 1
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_combined_layer_check.py scratchpad/counterexample_peripheral_exact_doublet_candidate.json --nodes 72 96 128 160
```
