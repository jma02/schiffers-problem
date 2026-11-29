# Fitting the outer mouths to the two interior eigenfunctions

For one unit plane wave, changing the outer mouths of the fitted inward-face pair reduced the relative interior matching error to **1.3095%**. The best incidence found with the mouths unchanged gave **1.3115%** at the same lower bounds of 0.5 on chamber RMS and 0.12 on quadrature ratio. The original angle 3.764389 gave 1.3366%. Most of the gain came from choosing the incidence. [Reference pair](two-inward-faces-on-the-asymmetric-resonant-insert.md) · [Saved controls](counterexample_outer_match_candidate.json)

The criterion is \(\|(I-QQ^*)u\|_2/\|u\|_2\) on the circle \(kr=1.84\). The columns of \(Q\) are orthonormalized traces of the two real interior trial functions on the fixed exponential-curvature insert. The incident angle of the saved pair is 3.7622587915083265 radians. The native exterior solution illuminates the chamber with RMS about 1.0584 and a smaller-to-larger quadrature singular value ratio about 0.124. The fit used 1,480 boundary nodes per surrounding solid. [Trial eigenfunctions and incidence calculation](counterexample_two_inward_incidence.py)

| Holdout nodes per surrounding solid | Interior mismatch | Chamber RMS | Quadrature ratio |
| ---: | ---: | ---: | ---: |
| 1,690 | 1.30947% | 1.05838 | 0.12339 |
| 1,930 | 1.30934% | 1.05816 | 0.12169 |
| 2,200 | 1.30949% | 1.05842 | 0.12375 |
| 2,540 | 1.30951% | 1.05842 | 0.12378 |

The angular minimization on the unchanged pair used 256 incident directions, Fourier interpolation, and continuous refinement of the local minima and amplitude/rank crossings. At 2,170 boundary nodes it attained 1.311517% at angle 3.7637701 with chamber RMS 1.063 and quadrature ratio 0.120001. For the fitted pair an independent two-configuration solve at 2,540 nodes gave a wall RMS of 0.07001 and a relative RMS change of \(7.90\times 10^{-4}\) across the full far-field pattern. The two patterns are distinct.

## Limits of the outer controls

For the unchanged pair at 2,170 nodes, the three largest singular values of the incident-direction to chamber-trace matrix, divided by the first, were \(1,0.6993,1.8\times10^{-7}\). The sines of the principal angles from its dominant two-dimensional output space to the desired trial space were 0.03010 and 0.01266. Among the sampled fields meeting both guard constraints, the largest relative trace outside that output space was \(4.2\times10^{-7}\). Choosing the best two complex modal coefficients at quadrature ratio 0.1235 predicted a matching error of 1.3095% on the design mesh. The six outer controls and incidence were then adjusted to realize that mixture with a single plane wave.

Three finite changes tested the sensitivity of the output space at 1,560 nodes. The tests applied opposite steering coefficients of magnitude 0.10 radians, opposite width coefficients of magnitude 0.35, and opposite tip displacements of magnitude 0.30. The largest sine of a principal angle between the changed and unchanged dominant output spaces was \(2.2\times10^{-7}\) across these tests. The numerical sensitivity estimate applies to the tested deformations.

## Preservation of the certified geometry

The deformation fixes every point of radius at most 18.6, in each solid and in the exterior. It therefore preserves the material witnesses below radius 18.020 and both winding marks at 18.1. The deformation acts on the whole plane by a composition of increasing angular maps and an increasing radial map, which also preserves connectivity. [Material and winding certificate](counterexample_inward_parameter_barrier.md)

Write \(S(r)=p^4(35-84p+70p^2-20p^3)\), with \(p=\operatorname{clip}((r-18.6)/2.4,0,1)\), and take \(\sigma=0.20\), \(c_1=4.5^\circ\), \(c_2=85.5^\circ\). The outer controls are \((t_1,t_2,v_1,v_2,h_1,h_2)\). At fixed radius, sequentially apply \(\theta\mapsto\theta+S(r)v_j\sin(\theta-c_j)e^{-(1-\cos(\theta-c_j))/\sigma^2}\), then \(\theta\mapsto\theta+S(r)(t_1\cos\theta+t_2\sin\theta)\). At the resulting angle apply \(r\mapsto r+S(r)\sum_j h_j e^{-(1-\cos(\theta-c_j))/\sigma^2}\). The bounds \(|v_j|\le0.50\), \(|t_j|\le0.18\), and \(|h_j|\le0.40\) suffice. The angular derivative of the localized sine factor has absolute value at most \(1+2/e\), and the final angular turn has derivative at least \(1-\sqrt 2(0.18)\). The radial derivative is at least \(1-(2.1875/2.4)\,0.8>0\).

`native(record,n,offset)` reconstructs the two physical solids. `outer_incidence` is the fitted incidence angle. The fit, holdouts and finite perturbation checks can be reproduced from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_outer_match.py --nodes 1480 --steps 7 --output /tmp/outer-match-replay.json
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_outer_match.py --record scratchpad/counterexample_outer_match_candidate.json --verify --nodes 1690 2200 2540 --far
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_outer_match.py --verify --nodes 2170 --scan
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_outer_match.py --range-check --nodes 1560
```
