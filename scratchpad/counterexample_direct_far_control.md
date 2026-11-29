# Direct far-field fit for one symmetry-free resonant insert

For a fixed incident plane wave, optimizing the two surrounding solids reduced the relative RMS change of the complete complex far-field pattern from \(7.51\times10^{-4}\) to about **\(4.53\times10^{-6}\)**. The physical incident amplitude is one. The final chamber RMS is 1.263, with a smaller-to-larger singular value ratio of 0.277 for its real and imaginary quadratures. The native trace on the prospective insert *increased* from 0.0229 to 0.0426. The far-field fit cancels the two strongly transmitting components of that trace. Two accessible complex ends also exclude an exactly silent insert for the saved original host. [Initial configuration](nonvanishing-curvature-resonant-insert.md) · [Frozen parameters](counterexample_direct_far_candidate.json)

Both compared objects have the same two native sound-soft sectors. The second object also includes the exponential-curvature oval. We kept its scale, orientation and location fixed and varied the native solids and the incidence angle. The final angle is 4.062205344896772 radians at physical wavenumber 3.8317059702665555. The inner sector deformation bounds, protected bands and outer apertures are those of the [two-sector construction](counterexample_product_gap_control.md).

| Nodes per sector | Full two-configuration solve | Schur complement | Wall RMS, full solve | Chamber RMS, full solve |
| ---: | ---: | ---: | ---: | ---: |
| 1,400 | \(3.48\times10^{-6}\) | \(3.86\times10^{-6}\) | 0.04283 | 1.26355 |
| 1,900 | \(4.28\times10^{-6}\) | \(4.28\times10^{-6}\) | 0.04263 | 1.26287 |
| 2,400 | \(4.54\times10^{-6}\) | \(4.54\times10^{-6}\) | 0.04265 | 1.26262 |

The two middle columns report the angular RMS of the far-field difference divided by the RMS of the native far field. Direct subtraction of the two independently solved patterns and the solution driven by the negative native wall trace agree within \(7\times10^{-14}\) in absolute far-field units on each mesh. A separate geometry-adapted parametrization gave \(4.52\times10^{-6}\) and \(4.53\times10^{-6}\) at 2,100 and 2,580 nodes per sector. All these checks fix the geometry and incidence. The \(1.33\times10^{-9}\) residual at 1,170 design nodes reflects discretization-specific cancellation.

For combined-field blocks \(A,B,C,D\) on the native surfaces and the insert, and corresponding radiation operators \(F_N,F_I\), the outgoing far-field change due to a native insert trace \(g\) is

\[
 -(F_I-F_NA^{-1}B)(D-CA^{-1}B)^{-1}g.
\]

This calculation uses only layer potentials on the two or three physical surfaces. The first two singular values of this map in angular RMS norms were 4.189 and 2.858 at 2,400 nodes. The third computed value was \(3.2\times10^{-8}\), with substantial relative variation across meshes. The optimization minimized the full complex pattern difference vector while imposing lower bounds on chamber amplitude and quadrature rank. The final optimization differentiated the discretized forward solves with finite differences. The continuous shape derivative was inaccurate on the coarser warm-start mesh.

The accessible-end test applies interval bounds to the complete two characteristic tracks of each ray, using the frozen sector parameters. Rays 0 and 3 and their limits lie in the native exterior. The first-coordinate endpoints for rays 1 and 2 lie in native material. Thus the [finite-end theorem](finite-decay-ends-of-exponential-curvature-walls.md) rules out exact silence for each exactly closed exponential-curvature curve in the checked coefficient, orientation and scale box, independently of exact spectral multiplicity. The numerical solver uses a truncated Fourier representation of the oval. [Interval bounds](counterexample_exponential_end_access.py)

```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_direct_far_control.py --record scratchpad/counterexample_direct_far_candidate.json --verify --nodes 1400 1900 2400 --angles 901 --wall 152 --spectrum --independent
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_direct_far_control.py --record scratchpad/counterexample_direct_far_candidate.json --verify --nodes 1680 2100 2580 --angles 651 --wall 130 --adapt
python scratchpad/counterexample_direct_far_control.py --record scratchpad/counterexample_direct_far_candidate.json --end-certificate
```
