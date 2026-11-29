# Joint control of the scattering walls and a detached zero wall

Thirteen independently deformed sound-soft components and a detached trial wall yield a one-plane-wave relative full far-field difference of **\(6.43\times10^{-9}\)**. Changing three coefficients of the detached wall to tune its interior dipole gives **\(7.11\times10^{-10}\)**. In both forward experiments the known native field has trace RMS \(9.23\times10^{-6}\) on the inside wall and 26 resolved isolated simple zeros near it. Each number here uses a unit incident plane wave, all observation directions and the native far-field \(L^2\) norm as denominator. The spectral certificate below establishes exact inequality for the first shape. The three-control retune is a separate geometry. [Saved native and insert coefficients](counterexample_peripheral_shape_candidates.json) · [Retuned insert](counterexample_peripheral_exact_doublet_candidate.json)

The centers are the thirteenth roots of unity, the common base radius is \(a=0.8\sin(\pi/13)\), the incident angle is \(0.38\pi/13\), and \(k=12.092744389588\). The \(j\)-th owner's radius is \(a[1+0.12\tanh(H_j(\theta)/0.12)]\). Each \(H_j\) has its own constant and cosine/sine coefficients through degree five. The candidate's radius is \((j_{1,1}+W(\theta))/k\), with a real trigonometric polynomial \(W\) of degree 18. The coefficients in record 1 give variations of 2.0%–4.9% of the base radius within individual native walls. The insert spans radii 0.316666–0.317055. Even using the full allowed 12% peripheral radius increase gives positive gaps between every pair of native solids and between every owner and the insert.

## Native shape fit and independent checks

The search solves Dirichlet scattering with a fixed basis of interior point sources. Differentiating the owner boundary equations gives the shape Jacobian by backsolving all real radial boundary motions. Near a sharp dipole resonance, a bordered solve can hold the two complex guard dipole coefficients fixed using two auxiliary boundary loads during optimization. Four real corrections using the shape derivatives drive these loads below \(2\times10^{-13}\) before testing. Every reported physical verification solves the original plane-wave boundary equations afresh. The native guard is the circle \(kr=1.84\). The quadrature ratio is the smaller singular value divided by the larger for its real and imaginary field traces. [Physical solver](counterexample_peripheral_shapes.py) · [Bordered optimization](counterexample_resonant_shape_control.py)

| Search geometry | Owner harmonic degree | Held-out native trace RMS | Guard RMS | Quadrature ratio |
|---|---:|---:|---:|---:|
| Seven owners, initial radius-only fit | 0 | 0.0475 | 3.01 | 0.352 |
| Seven, per-owner radial allowance 16% | 1 | 0.0327 | 3.01 | 0.352 |
| Seven, same allowance | 2 | 0.0261 | 3.01 | 0.352 |
| Seven, same allowance | 3 | 0.0245 | 3.01 | 0.352 |
| Seven, radial allowance enlarged to 30% | 6 | 0.0220 | 3.01 | 0.352 |
| Thirteen, circular reference, fitted insert | 0 | 0.000357 | 4.95 | 0.611 |
| Thirteen, direct fit | 1 | 0.0000494 | 7.89 | 0.354 |
| Thirteen, direct fit | 2 | 0.0000454 | 6.58 | 0.353 |
| Thirteen, direct fit | 3 | 0.0000121 | 3.00 | 0.495 |
| Thirteen, bordered fit from the preceding branch | 3 | 0.00000965 | 3.00 | 0.495 |
| Thirteen, bordered fit, saved record 1 | 5 | 0.00000923 | 3.00 | 0.495 |

Record 0 preserves a different dipole target. Its guard RMS is 4.95 with ratio 0.611. Its native wall trace RMS is \(1.69\times10^{-5}\) and its relative far-field difference is \(2.06\times10^{-8}\). For record 1, oversampled source solves using 86 and 106 sources per owner yield relative differences of \(6.42878\times10^{-9}\) to six displayed significant figures. The finer solve attains maximum native and augmented boundary residuals of \(2.41\times10^{-10}\). For the dipole-retuned insert, 112 and 128 sources per owner give \(7.11326\times10^{-10}\), and the finer solve attains local boundary residuals below \(9.8\times10^{-13}\). These are numerical convergence checks. [Separate combined-layer forward check](counterexample_combined_layer_check.py)

Let \(u_r\) denote the native radial derivative. On each ray minimize \(|u|\) over \(0.85j_{1,1}\le kr\le1.15j_{1,1}\) and evaluate the signed remaining quadrature \(\Im(\overline{u_r}u)/|u_r|\). Its RMS is \(9.22\times10^{-6}\) for record 1. The thirteenth angular harmonic carries 95.13% of its squared norm. On the fixed inserted wall the complex trace has 49.97% of its power in angular order \(+12\) and 40.00% in order \(-14\). In record 0 the thirteenth signed harmonic carries 97.46%. On each branch we find thirteen positive and thirteen negative isolated simple zeros. For record 1 their smallest Cartesian Jacobian singular values range from \(4.93\times10^{-4}\) to \(6.05\times10^{-4}\); the magnitudes of their determinants range from 0.00932 to 0.01575. The weakest root is at \(r=0.31685679,\theta=2.17853577\). Refining the source resolution from 64 to 86 and the angular search from 512 to 1,024 changes the computed zero angles by less than \(7\times10^{-7}\) and radii by less than \(1.3\times10^{-10}\). [Fourier and Jacobian audit](counterexample_peripheral_trace_audit.py)

## Exact spectral exclusion for record 1

The following test concerns the original record 1. Set \(J=3.8317059702075125\) exactly and scale coordinates by \(k/J\), so the incident squared wavenumber is \(J^2\). The verifier first replaces \(j_{1,1}\) by \(J\) in the constant radius term. It checks \(|j_{1,1}-J|<10^{-14}\) by the rational Bessel series and monotonicity near its first zero. Dilations by \(1\pm10^{-13}\) consequently bound the change in the domain on returning to the exact radius. [Rational arithmetic verifier](counterexample_peripheral_spectral_certificate.py)

At each rational frequency \(q_-=3.83170596951537\) and \(q_+=3.831705973326205\), the verifier uses an entire real Helmholtz solution containing the sine and cosine modes through order 32. The radial factor for angular order \(m\) is \(r^{|m|}{}_0F_1(|m|+1;-q^2r^2/4)\). All trial coefficients are rational. After substituting the rational Fourier radius \(1+h\), expand the first 22 Bessel terms and each radial power through degree nine in \(h\). Summing absolute real and imaginary Fourier coefficients bounds the uniform boundary residual. The submultiplicative Fourier norm gives explicit tails for both expansions. The two resulting bounds are below \(1.07\times10^{-12}\) and \(1.38\times10^{-12}\).

On the full disk \(r<1/2\) the dipole radial factor is at least \(r/2\), and the sum of squares of its two coefficients exceeds 0.99. Angular orthogonality yields a trial \(L^2\) norm exceeding 0.1. Harmonic lifting of a trace of sup norm \(\epsilon\) costs at most \(2\epsilon\) in \(L^2\), since the domain area is below four. Subtracting the lift gives a Dirichlet trial and puts an eigenvalue within \(2q^2\epsilon/(0.1-2\epsilon)\) of each \(q^2\). The rational bounds are \(3.14\times10^{-10}\) and \(4.05\times10^{-10}\). After the dilation correction the intervals remain strictly on opposite sides of \(J^2\). The domain contains the centered square of half-side 0.69 and lies in the square of half-side 1.01. The square eigenvalues give \(\lambda_1<12\) and \(\lambda_4>18\). Hence these two distinct intervals contain the simple second and third Dirichlet eigenvalues, respectively, and \(J^2\) lies outside the spectrum. A truly vanishing detached wall would give a nonzero Dirichlet eigenfunction there by unique continuation.

From the repository root the independent checks run as follows.

```sh
python scratchpad/counterexample_peripheral_spectral_certificate.py
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_peripheral_trace_audit.py
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_peripheral_shapes.py --audit scratchpad/counterexample_peripheral_shape_candidates.json --index 1 --source-counts 86 106
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_peripheral_shapes.py --audit scratchpad/counterexample_peripheral_exact_doublet_candidate.json --index 0 --source-counts 112 128
```

## Nulling the observed angular error directly

The six real equations fixing the two complex internal dipole amplitudes and cancelling the two signed order-13 coefficients have a regular numerical solution. Six smooth control directions are linear combinations of the means, first and second Fourier harmonics on the thirteen owners. The signed order-13 coefficient is below \(3\times10^{-13}\) in fresh source and layer evaluations. The remaining signed RMS grows to 0.00237 and order three carries 78.3% of its power. With a larger set of controls the raw signed moments of orders 0–7 and 13 all fall below \(1.3\times10^{-13}\) at both 96 and 144 held-out Kress nodes. The guard is 3.0035 with quadrature ratio 0.4951. The remaining signed RMS is 0.000202, with 96.6% of its power in order nine. [Single harmonic candidate](counterexample_peripheral_single_mode_null.json) · [Nine targeted orders](counterexample_peripheral_low_and_thirteenth_null.json) · [Moment equations](counterexample_peripheral_mode_null.py)

For the entire low band use the outward probability current of the native field on its radially minimizing graph. Put \(x=kr(\theta)\), \(v=\partial_x u\), \(s=\Im(\bar v u)/|v|\), and \(\phi=\arg v\). The signed flux density per unit polar angle is, up to an overall sign,

\[
 F=(x+x'^2/x)|v|s+(x'/x)\phi' s^2.
\]

Its mean is identically zero by the divergence theorem. At a radial minimum the first variation of \(s\) is \(\Im(\bar v\,\delta u)/|v|\) with the evaluation point fixed. The continuation differentiates the weight and the minimizing radius as well. Removing the raw mean changes the initial row-normalized singular-value ratio from \(1.16\times10^{-9}\) to \(6.47\times10^{-4}\) for the raw signed problem. To control all nonconstant flux moments 1–13 we increased the independent owner bandwidth to eight and the radial allowance to 20%. The thirteen centers, incident wave, and base radius stayed fixed. The controlled single-layer representation uses the zero extension inside each sound-soft owner, giving exterior conormal minus the layer density \(q\). A real normal motion \(V_n\) therefore imposes Dirichlet data \(qV_n\) on the derivative field. [Single-layer shape solver](counterexample_peripheral_single_layer.py) · [Continuation](counterexample_peripheral_band_control.py)

A separate combined-field solve with fresh angles tests the 240-node record. At 280 nodes and 859 polar check rays the largest weighted harmonic amplitude among 1–13 is \(3.28\times10^{-12}\) and the absolute mean is below \(6\times10^{-20}\). The guard stays at 2.994 with quadrature ratio 0.496. The signed RMS on the free wall is \(1.33\times10^{-8}\). Of the remaining current power, 90.71% is in order 14 and 9.28% is in order 15. At 272 and 304 boundary nodes the independent native and augmented far-field discrepancy is \(2.43\times10^{-11}\) in relative \(L^2\). Very coarse source-only paths failed their physical guard checks and were discarded. All the low-band statements here describe finite-resolution numerical results. [176-node record](counterexample_peripheral_band13_176.json) · [240-node record](counterexample_peripheral_band13_240.json) · [Independent angular audit](counterexample_peripheral_band_audit.py)
