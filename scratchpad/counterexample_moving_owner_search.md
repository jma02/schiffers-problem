# Seventeen macroscopic obstacles and a fitted interior wall

Seventeen disjoint, analytic sound-soft solids scatter one plane wave at wavenumber \(k=15.15242348805328\) and angle \(0.38\pi/17\). On an additional explicit degree-45 wall of area 0.2008954, the original wave has computed RMS between \(2.5\times10^{-15}\) and \(2.8\times10^{-15}\). The interior guard circle \(kr=1.84\) has RMS 2.97832. The smaller and larger singular values of its real and imaginary traces have ratio 0.76428. These native-wall and far-field discrepancies are at the measured accuracy of ordinary double-precision forward evaluation. A separate Fourier calculation consistently detects a surviving 27th current harmonic. A separate analytic continuation certificate proves that the reported 26-band pair has different full far fields for every incident direction and positive frequency. [Exact geometric exclusion](separate-characteristic-tracks-exclude-the-moving-seventeen-wall.md) [Final geometry](counterexample_moving_seventeen_physical26.json) · [Alternative geometry](counterexample_moving_seventeen_physical24.json)

## Geometry and computation

The reference centers are the 17th roots of unity and the base radius is \(a=0.8\sin(\pi/17)\). For each shape, the record gives a Cartesian translation \(d_x+id_y\), angle \(\gamma\), log-scale \(s\) and a real trigonometric polynomial \(H\). The native boundary is parametrized by

\[
 z(t)=c+d_x+id_y+a e^{s+i(t+\gamma)}[1+0.2\tanh(H(t)/0.2)].
\]

`outer` stores the constant followed by interleaved cosine and sine coefficients. `wall` stores a constant, all cosine coefficients, and all sine coefficients. It defines the inserted radius \((j_{1,1}+W(t))/k\). For the final 26-band design the largest center displacement is 0.00933, the largest rotation is 0.00129 radians and the largest absolute log-scale is 0.0552. A center-line projection lower bound for the native pairwise gaps is 0.03667. The central wall is at least 0.5696 from every surrounding owner. The gap check uses 4,096 angular samples and subtracts the maximum possible between-sample change from the Fourier bound on each parametrization's first derivative. [Geometry, derivative and verification code](counterexample_moving_owner_control.py)

A circular 17-owner resonator was selected using a cylindrical-wave multiple-scattering solve. The frequency is slightly detuned from its second radial dipole peak. The optimizer then varies rigid translations, rotations, scale and Fourier shape parameters independently on the surrounding solids. Temporary point loads impose two complex dipole amplitudes when computing shape derivatives. A fresh physical combined-field solve using only the stated incident plane wave supplies each residual in the final low-mode corrections. Independent verification solves the ordinary physical Dirichlet boundary conditions on the 17 solids, then on all 18 after inserting the fitted wall. [Physical low-mode corrections](counterexample_moving_physical_polish.py)

| Independent check, final 26-band record | 316 owner nodes | 380 owner nodes |
|---|---:|---:|
| Radially minimized native trace RMS | \(1.47\times10^{-15}\) | \(1.64\times10^{-15}\) |
| Native trace RMS on the fixed degree-45 wall, 1,800 directions | \(2.76\times10^{-15}\) | \(2.52\times10^{-15}\) |
| Relative far change, directly subtracting the patterns | \(3.13\times10^{-15}\) | \(3.03\times10^{-15}\) |
| Relative far change, separate outgoing difference problem | \(3.11\times10^{-15}\) | \(2.97\times10^{-15}\) |
| Fresh direct potential versus regular expansion, maximum sampled difference | \(3.87\times10^{-15}\) | \(3.51\times10^{-15}\) |

The apparent number of signed zero crossings on the radially minimized loop changes from four to six between these meshes. The unpolished 24-band precursor had a larger RMS of \(4.9\times10^{-14}\), dominated by order four, with four isolated zeros of each sign on both meshes. [Resolved precursor](counterexample_moving_seventeen_band24_fit45.json)

## A surviving high angular harmonic

Write \(x=kr(\theta)\) on the radially minimizing graph, \(v=u_x\), \(s=\operatorname{Im}(\bar v u)/|v|\), and \(\phi=\arg v\). Define \(F=(x+x'^2/x)|v|s+(x'/x)\phi's^2\). The table uses the Fourier convention \(h_m=2\langle F e^{-im\theta}\rangle\). The regular polar field coefficients come from separately solved physical single-layer or combined-field integral equations in double precision. The radial Bessel series, polar phase, radial minimization, angular derivatives and moment projection use 80-bit extended arithmetic. The radial derivative of the minimizing graph comes from differentiating \(\operatorname{Re}(\bar u u_x)=0\). [High-harmonic audit](counterexample_moving_high_moments.py)

| Quantity, final 26-band geometry | Combined field, 272 nodes | Combined field, 336 nodes | Single layer, 296 nodes |
|---|---:|---:|---:|
| \(\operatorname{Re} h_{27}\) | \(1.69447\times10^{-17}\) | \(1.69449\times10^{-17}\) | \(1.69451\times10^{-17}\) |
| \(\operatorname{Im} h_{27}\) | \(1.75658\times10^{-16}\) | \(1.75659\times10^{-16}\) | \(1.75659\times10^{-16}\) |
| \(\operatorname{Im} h_{34}\) | \(3.35989\times10^{-18}\) | \(3.35950\times10^{-18}\) | \(3.36020\times10^{-18}\) |

The alternative 24-band design gives \(|h_{26}|=6.50\times10^{-16}\), versus \(1.05\times10^{-18}\) for the 26-band design. Lower modes vary by about \(10^{-14}\) between physical solves. The 27th and 34th Fourier components can be distinguished numerically because the smooth error in these solves is concentrated at much lower orders. Both representations use floating-point boundary data. Their agreement is an empirical spectral diagnostic and supplies no certified error bound for the exact PDE.

```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_moving_owner_control.py scratchpad/counterexample_moving_seventeen_physical26.json --audit 316 380 --low 26 --far
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_moving_high_moments.py scratchpad/counterexample_moving_seventeen_physical26.json --nodes 272 336 384
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_moving_high_moments.py scratchpad/counterexample_moving_seventeen_physical26.json --nodes 296 352 --single-layer --angles 691
```

## Moving the original thirteen owners

The original 20-band geometry has weighted order-26 amplitude \(3.7291\times10^{-11}\). A direct search with independent center, orientation and scale controls in addition to radial Fourier modes reduces it to approximately \(9.2\times10^{-17}\) on two independent high-resolution physical meshes. The largest center displacement is 0.00441, the largest absolute rotation is 0.00438 radians and the largest absolute log-scale is 0.0581. The owner gap is at least 0.03299 and the insertion clearance is at least 0.4318. At 424 and 464 nodes the signed RMS is \(1.718\times10^{-12}\), the peak is \(4.29\times10^{-12}\), the guard RMS is 2.99271 and the quadrature ratio is 0.49651. The largest moment among orders 1–20 is below \(2.18\times10^{-12}\). About 69.5%, 19.6% and 8.8% of the remaining flux power is in orders 21, 25 and 22. Both resolutions find 21 isolated zeros of each orientation. Some earlier coarse continuations leaked lower modes and gave unreliable guard values. All reported figures above use fresh single-plane-wave physical forward solutions. [Thirteen-owner comparison](counterexample_moving_thirteen_20plus26.json)

One final physical correction on the same branch gives a full 1–20 flux maximum of \(1.33\times10^{-13}\) and order-26 amplitude \(9.0\times10^{-17}\). At 452 and 488 fresh nodes the signed RMS is \(1.7011\times10^{-12}\), the guard is 2.9927 with quadrature ratio 0.4965, and 21 positive and 21 negative isolated zeros persist. The residual power fractions are now 70.75% in order 21, 19.94% in order 25 and 8.93% in order 22. [Final polished thirteen-owner geometry](counterexample_moving_thirteen_polished.json)

A separate 19-owner coarse training probe at \(k=14.949291954949336\) failed its higher-resolution interior-guard check. At 176 and 224 physical nodes the guard was 0.7403 and the signed RMS \(2.44\times10^{-6}\). Its training objective is excluded from the comparisons above.

The 17-body search can be repeated from its circular resonator using the following sequence. The last few digits depend on the numerical libraries and machine precision. The archived decimal obstacle parameters specify the fixed comparison independently of rerunning the optimization.

```sh
export OPENBLAS_NUM_THREADS=1
python scratchpad/counterexample_moving_owner_control.py --make-seed 17 --output /tmp/moving-ring17-seed.json
python scratchpad/counterexample_moving_owner_control.py /tmp/moving-ring17-seed.json --nodes 100 --low 18 --shape-degree 7 --low-homotopy --step .10 --output /tmp/moving-ring17-18.json
python scratchpad/counterexample_moving_owner_control.py /tmp/moving-ring17-18.json --nodes 208 --low 24 --shape-degree 10 --low-homotopy --step 1 --low-tol 7e-13 --output /tmp/moving-ring17-24.json
python scratchpad/counterexample_moving_owner_control.py /tmp/moving-ring17-24.json --nodes 272 --low 26 --shape-degree 10 --coordinate-tol 2e-14 --output /tmp/moving-ring17-26.json
python scratchpad/counterexample_moving_physical_polish.py /tmp/moving-ring17-26.json --nodes 280 324 368 --low 16 --output /tmp/moving-ring17-final.json
```

## Testing the native zero without prescribing a central shape

Write the regular Helmholtz field of the 17-owner configuration as \(U(z,t)=\sum_m c_mJ_m(z)t^m\), where the radial variable \(z=kr\) and angular variable \(t=e^{i\theta}\) are now complex. Set \(V(z,t)=\sum_m\bar c_mJ_m(z)t^{-m}\). On the real physical slice, \(V=\bar U\). A common real zero wall in the near-dipole region would give a local zero of both functions. At a simple radial zero, the analytic implicit-function theorem determines the root \(z(t)\) of \(U=0\) uniquely. Any common wall on this branch would force \(V(z(t),t)\) to vanish by analytic continuation. This test concerns the native field and its local radial-zero branch, independently of the finite Fourier fit for the inserted solid.

The numerical continuation starts at the complex zero of \(U(z,1)\) nearest \(j_{1,1}\). It follows this zero to \(t=2.3\) in steps of 0.025. The computed \(V\) on the positive parameter ray grows from floating-point uncertainty at \(t=1\) to approximately \(1.07\times10^{-9}-4.54\times10^{-9}i\) at \(t=2\), then \(9.29268\times10^{-8}-3.85118\times10^{-7}i\) at \(t=2.3\). The computed \(|U|\) stays below \(10^{-14}\). The minimum sampled radial derivative \(|U_z|\) on 37 tested rays and continuation nodes exceeds 1.77, and the largest step in \(z\) is below \(5.8\times10^{-5}\). The accompanying single-layer test evaluates the actual continued Hankel integral directly at each positive-ray comparison point. Both characteristic coordinates \(zt/k,z/(kt)\) stay inside 0.672 times the smallest owner radius from the origin on this ray. The direct layer, a 76th-order single-layer center expansion and an 86th-order independently solved combined-layer expansion give the displayed value of \(V\) within \(10^{-13}\) of each other. This is a numerical obstruction to a nearby arbitrary common wall on the tracked simple branch. A rigorous exclusion of that whole branch would require verified PDE and analytic-continuation error bounds. [Complex zero continuation](counterexample_moving_complex_zero.py)

```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_moving_complex_zero.py scratchpad/counterexample_moving_seventeen_physical26.json --single-layer --order 76 --nodes 268 340
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_moving_complex_zero.py scratchpad/counterexample_moving_seventeen_physical26.json --order 86 --nodes 284 356
```
