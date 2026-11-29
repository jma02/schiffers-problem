# Joint search over seven disk radii, incident direction and central wall

At fixed $k=8.9427588342$ and with a unit traveling plane wave, two searches reduced the native complex field on a detached trial wall. The best absolute RMS found was $0.04750551$. A separate minimax fit gave a maximum of $0.08737711$ on 1001 fresh angles. The native field had 12 isolated zeros near each trial wall. Neither fitted wall produced equal far fields.

The disk centers are $e^{2\pi ij/7}$ and their radii are $0.68\sin(\pi/7)(1+\delta_j)$. Every $\delta_j$ was independently adjustable in $[-0.19,0.19]$. The constraints $\delta_0\ge0.04$ and $\delta_2\le-0.04$ retained two marked defects. The illumination angle and the constant and all real sine and cosine coefficients of the polar wall were free. At degree $L$ the wall is
\[
 kr(\theta)=j_{1,1}+h_0+
   \sum_{m=1}^L\big(h_m^c\cos(m\theta)+h_m^s\sin(m\theta)\big).
\]
The search kept its sampled radial graph in $0.84j_{1,1}\le kr\le1.16j_{1,1}$. Both final graphs stayed far from those endpoints and from every disk.

We evaluated the field of the disks alone at the trial wall. On the interior guard circle $kr=1.84$, the angular RMS of the complex field was constrained to be at least $3.01$ in the final fits. The ratio of the two singular values of the matrix of its real and imaginary samples was constrained to be at least $0.352$. The requirements on the two independent phases are active at both reported solutions.

Three deterministic banks tested 180, 260 and 800 distinctly asymmetric initial geometries, with 28 incidence directions per geometry. The initial screen admitted arrays with guard RMS above $2.8$ and ratio above $0.30$, then 33 geometry/direction starts went into joint least squares. Local disk orders were 11 or 13, initial wall degrees were 7 or 10. Gradients of all seven radii and the direction were obtained by differentiating the native linear system and solving with the same factorization. The derivatives of wall heights used radial Bessel derivatives. A centered directional finite-difference check of the full residual gave relative Jacobian discrepancy $2.6\times10^{-9}$ at step $10^{-7}$.

Further local constrained minimization used absolute RMS and pointwise upper-bound objectives. The final walls had degree 18, the disk order was 16, and the fit used respectively 112 or 360 angles. For the maximum objective the optimized scalar bounded the squared modulus pointwise at the training angles. The two cases have different illumination directions and different radii. The [stored parameters](counterexample_seven_radius_candidates.json) give full precision for both. The native disk layout respects no nonidentity isometry in either case. The circumcenters of the regular heptagon force any preserving isometry to be dihedral. Every nontrivial rotation would require all seven radii equal, and the minimum Euclidean norm of the vector of fractional radius differences under the seven reflections was $0.04976$ and $0.04858$, respectively.

| Independent validation | RMS fit | Minimax fit |
|---|---:|---:|
| Native wall RMS | 0.04750551 | 0.06132483 |
| Native wall maximum | 0.13819639 | 0.08737711 |
| RMS after optimizing each ray independently | 0.04750064 | 0.05247020 |
| Maximum after optimizing each ray independently | 0.13818614 | 0.08735044 |
| Guard RMS | 3.01000 | 3.01000 |
| Guard phase singular-value ratio | 0.35200 | 0.35200 |
| Range of physical wall radii | 0.40549–0.45597 | 0.39835–0.46035 |
| Detected positive / negative vortices | 6 / 6 | 6 / 6 |
| Relative $L^2$ change of the full computed far field on adding the wall | 0.02636131 | 0.02628319 |

The first four rows use 1001 new shifted angles. Each independently movable radius was minimized within $0.85j_{1,1}\le kr\le1.15j_{1,1}$ by grid bracketing followed by scalar minimization and Newton refinement. Direct sums of outgoing cylindrical waves and a regular central Bessel expansion agreed to $8\times10^{-15}$ on these walls. Disk orders 18, 26 and 34 gave the same displayed digits. The maximum native Dirichlet residual on fresh disk-boundary samples was below $1.6\times10^{-14}$ at order 34.

Vortex searches with 384, 768 and 1536 angular brackets returned the same twelve roots for each array. The smallest measured transversality $|\Im(\overline{U_{kr}}U_\theta)|/(|U_{kr}||U_\theta|)$ was 0.4502 for the RMS fit and 0.1984 for the minimax fit. These nonzero determinants distinguish ordinary isolated zeros from a sampled segment of a joint zero wall.

A separate solver used ordinary outgoing point sources inside each disk and within the trial wall, with no symmetry reduction and no cylindrical-wave translation operators. The native wall RMS and maximum agreed with the multipole check within $10^{-13}$. Adding the wall, solving the augmented geometry anew, and comparing on 1800 observation angles gave the final table row. Increasing the source counts from 48 per disk and 132 in the insert to 64 per disk and 188 in the insert changed that relative far-field difference by less than $7.1\times10^{-10}$. The finer maximum sampled residual on the augmented insert was $8.2\times10^{-9}$ for the RMS wall and $8.3\times10^{-7}$ for the minimax wall. The corresponding disk residuals were below $2.6\times10^{-11}$. The relative far-field norm uses the native disk-array far field as its denominator.

These computations find local optima in a specified band of star-shaped walls. The angular checks and vortex searches are numerical. They give neither a universal lower bound for the trace nor a proof that every zero in the fluid was sampled.

## Reproduction

The [joint-search script](counterexample_all_radius_wall_search.py) depends on NumPy, SciPy and the two neighboring ring scripts. From the repository root the following two commands reproduce the validations without repeating the optimization.

```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_all_radius_wall_search.py --verify scratchpad/counterexample_seven_radius_candidates.json --point-sources
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_all_radius_wall_search.py --verify scratchpad/counterexample_seven_radius_candidates.json --maximum --point-sources
```

To run a new search, call the script with `--output /tmp/ring-search.json`. The three starting banks used seeds 19421, 2135 and 72924, with 8, 9 and 16 starts. The `--polish` option reads one or several such result files and enforces the guard inequalities explicitly. Adding `--maximum` changes that polishing objective to the maximum on the angular sample.
