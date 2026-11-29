# Positive satellite controls and an explicit near-nodal insertion

The [explicit configuration](counterexample_passive_band18_explicit.json) places 1,015 passive monopoles outside the [thirteen original owners' central candidate](counterexample_peripheral_band18_320.json). The incident plane wave and the thirteen native shapes are fixed. The stored, strictly convex Fourier wall gives a complex native trace RMS of $7.12\times10^{-15}$ at 6,571 fresh angles with 496 quadrature nodes per owner. Its peak is $2.35\times10^{-14}$. The RMS discrepancy between two field evaluations at the radially minimized locations is $2.09\times10^{-15}$. The physical far-field equality and a counterpart with exact finite disks remain open.

## The positive model and the wall

Let $U$ be the native one-plane-wave field of the thirteen owners, $G_D$ their outgoing Dirichlet Green function, and $\Phi=(i/4)H_0^{(1)}(k|x-z|)$. A single combined-field factorization on the native walls gives $U$ and all the regular perturbations $G_D-\Phi$ at the same time. For satellite sites $z_j$ the interaction matrix has off-diagonal entries $G_D(z_j,z_l)$ and diagonal entries $(G_D-\Phi)(z_j,z_j)+i/4$. Given positive real strengths $\beta_j$, the satellite charges solve
\[
 (I+\operatorname{diag}(\beta)H)w=-\operatorname{diag}(\beta)U(z).
\]
The measured field is $U(x)+\sum_j G_D(x,z_j)w_j$. A sound-soft disk with small radius $a$ has the monopole parameter $\beta=-4J_0(ka)/Y_0(ka)$. Thus $\log a=\log(2/k)-\gamma-2\pi/\beta+O((ka)^2)$ as $a$ tends to zero. The computation solves the monopole system. Results for the corresponding finite disks would also require a bound on the higher multipoles. [Positive-control solver](counterexample_peripheral_passive_satellites.py) · [Small-disk analysis](passive-small-disks-and-positive-wall-moment-control.md)

The field on each ray is minimized in the dimensionless radius $R=k|x|$ near the supplied wall. Write $v=\partial_R u$, and $q=\operatorname{Im}(\bar v u)/|v|$ there. At a nondegenerate radial minimum the absolute value of $q$ is the full complex trace magnitude. For a Fourier test on the normal current times arclength, the real density used by the solver is
\[
 (R+R'^2/R)|v|q+(R'/R)\operatorname{Im}(v'/v)q^2,
\]
where primes are angular derivatives along the minimizing wall. The total current has zero angular mean by conservation. The current tests in the table use real sines and cosines of orders one through 26. The second-stage checker evaluates the free monopole kernels at each current radial location, treats the smooth native solution and reflected Green fields by regular Bessel expansion, and checks the combined native density independently with Graf addition. [Independent minimization and field check](counterexample_passive_satellite_moments.py)

In the explicit record, `owner` identifies the native shape archive and `positions` are the satellite centers in physical Cartesian coordinates. The central wall has dimensionless radius equal to that documented for `owner`, plus `wall_correction[0]`, plus a real Fourier series. The next 3,072 coefficients multiply $\cos(m\theta)$ and the last 3,072 multiply $\sin(m\theta)$ for $m=1,\ldots,3072$. The printed Fourier wall defines a distinct smooth compact obstacle independently of the radial minimizer. The maximum physical movement implied by summing its Fourier amplitudes is $2.87\times10^{-11}$. The sites lie on two outward normal offsets 0.00085 and 0.0014 of the original wall. Their minimum mutual separation is 0.001554. The native wall and the Fourier correction have radial second-derivative bounds 0.000500 and $1.34\times10^{-7}$, respectively, in physical units, much smaller than their radius near 0.317. The polar curvature formula gives strict convexity. Consequently each satellite has positive distance from the inserted wall.

## Held-out numerical results

| Native geometry and control | Positive sites | RMS on radially minimized wall | Peak on that wall | Interior RMS, quadrature ratio |
|---|---:|---:|---:|---:|
| Original tuned insertion, signed orders 1 through 13 | 26 | $3.2624\times10^{-6}$ | $1.212\times10^{-5}$ | 3.57538, 0.42758 |
| Original tuned insertion, full signed trace | 1,013 | $3.2023\times10^{-9}$ | $1.0653\times10^{-8}$ | 3.56730, 0.42835 |
| 224-node owner design, full signed trace | 563 | $3.0451\times10^{-14}$ | $1.08\times10^{-13}$ | 2.99383, 0.49595 |
| 224-node owner design, true flux orders 1 through 26 | 52 | $2.0611\times10^{-12}$ | $7.35\times10^{-12}$ | 2.99382, 0.49595 |
| 320-node owner design, full signed trace | 1,015 | $6.7867\times10^{-15}$ | $2.342\times10^{-14}$ | 2.99383, 0.49595 |

The names of the 224- and 320-node designs identify the optimization records. The checks used higher-order boundary quadrature. The 26 positive controls on the first row have strengths between 0.00148944 and 0.0155022. The 52 controls on the fourth row give a combined norm $5.2\times10^{-15}$ for the 52 flux moments at 448 native quadrature nodes and 3,072 angular samples. The original tuned wall before satellite control had radially relaxed RMS approximately $9.22\times10^{-6}$. The high-order owner records already gave a relaxed RMS near $6\times10^{-12}$. [26-site record](counterexample_passive_signed13.json) · [1,013-site record](counterexample_passive_base_dense.json) · [563-site record](counterexample_passive_band18_signed.json) · [52-site flux record](counterexample_passive_band18_flux26.json)

For the 1,015-source case, the positive strengths are $1.048\times10^{-10}$ to $6.623\times10^{-9}$ and sum to $3.218\times10^{-6}$. The associated base-ten logarithms of physical disk radii run from approximately $-2.604\times10^{10}$ to $-4.120\times10^8$. The radially minimized trace has RMS $6.750\times10^{-15}$ at 448 nodes and 8,192 rays and $6.787\times10^{-15}$ at 496 nodes and 6,571 fresh rays. Direct Graf evaluation of the combined field on the latter locations gives $6.955\times10^{-15}$. The explicit degree-3,072 curve gives $6.775\times10^{-15}$ and $7.118\times10^{-15}$ in those two calculations. The unchanged printed wall from the native owner record gives RMS $1.791\times10^{-10}$ after adding the satellites. The minimum observed $|v|$ is 1.302 and the quadratic radial minimization stays on a closed near-circular branch. The residual scale is close to the accuracy of the forward calculations.

A difference-field CFIE imposes the computed small native trace on the explicit insertion and homogeneous correction data on the original owners. For central quadrature sizes 768, 1,280 and 1,800, at 384 nodes per original owner, the relative far-field discrepancies are $1.31\times10^{-15}$, $9.54\times10^{-16}$ and $9.58\times10^{-16}$. The native trace itself has intermethod uncertainty at this scale, so these values do not resolve a nonzero far-field difference. [Difference-field calculation](counterexample_passive_farcheck.py)

## Where positivity constrains the search

With 72 sites on each of the three physical circles of radii 0.345, 0.39 and 0.46, the initial signed-trace tangent cone leaves $0.99996$ of the residual in modes 1 through 13. For the 26 true normal-current moments the baseline unit residual itself is a separating vector. Its dot products with all 216 unit column directions are between 0.001599 and 0.06958 at 96 native nodes and 401 angular samples. Their positivity means the linearized squared error increases along every nonzero positive combination on these particular orbits. The [stored dual vectors](counterexample_passive_positive_cone_witness.json) give a discrete numerical witness. The choice of nearby normal-offset collars changes the available positive responses. On the original tuned insertion, for example, the tangent-cone residual for signed moments 1 through 13 was below $2\times10^{-14}$ relative, before any multiple-scattering correction. The close-collar nonlinear examples above retain two substantial real field quadratures.

On the three original circles, adding eight signed low-order directions of the native owners leaves a degree-13 linearized residual fraction 0.9999535 and a directly recomputed nonlinear fraction 0.9999535. Twelve remote directions reduce the linearized fraction through order 13, including the constant, to 0.00475. That least-norm correction requires native coefficients as large as 0.134 and satellite strengths up to 0.211. Physical re-evaluation takes the bulk amplitude below 0.06 already at a quarter step. The successful collar records keep the native owners fixed. [Mixed-constraint test](counterexample_passive_remote_cone.py)

The dense search used 512 sites on each of the two offset curves, 416 native quadrature nodes, 1,531 angular tests and the full signed residual. It recorded the guard without a hard minimum of 3 because the native seed starts at RMS 2.993815. The guard after optimization is 2.993827.

```sh
OPENBLAS_NUM_THREADS=2 python scratchpad/counterexample_peripheral_passive_satellites.py --record scratchpad/counterexample_peripheral_band18_320.json --nodes 416 --count 512 --radii --collars .00085 .0014 --modes s --steps 6 --angles 1531 --allow-any-guard --output /tmp/passive-band-320.json
OPENBLAS_NUM_THREADS=2 python scratchpad/counterexample_passive_satellite_moments.py scratchpad/counterexample_passive_band18_explicit.json --mode s --nodes 496 --angles 6571 --graf-check
OPENBLAS_NUM_THREADS=2 python scratchpad/counterexample_passive_satellite_moments.py scratchpad/counterexample_passive_band18_flux26.json --mode f1-26 --nodes 448 --angles 3072
```
