# Can the two zero circles of a Bessel wave survive a change to plane-wave incidence?

In two dimensions, set the wavenumber to one by scaling. The wave
\(iJ_1(r)e^{i\theta}\) vanishes on the circles of radii
\(a=3.83170597\ldots\) and \(b=7.01558667\ldots\). Either filled disk therefore has zero scattered field for this illumination. We tried to deform both boundaries while changing the illumination continuously to \(e^{ix_1}\). The unperturbed disks are separated by about 3.18, so this search starts with a genuine ambiguity of macroscopic size.

## A path whose endpoint is the prescribed plane wave

For \(0\le t<1\) take the following angular superposition of traveling waves,
\[
 I_t(r,\theta)=\int_{-\pi}^{\pi}
   e^{ir\cos(\theta-\alpha)}e^{i\alpha}
   \frac{1-t^2}{1-2t\cos\alpha+t^2}\,\frac{d\alpha}{2\pi}.
\]
The Poisson kernel concentrates at zero as \(t\uparrow1\). Hence \(I_t\to e^{ix_1}\) with every fixed number of spatial derivatives on compact sets. The Fourier coefficient at angular order \(m\) is
\(i^{|m|}J_{|m|}(r)t^{|m-1|}\). This identifies the field at \(t=0\) and gives a direct evaluation at every intermediate step. At the endpoint the numerical solver uses the plane wave itself. [Jacobi–Anger formulas](https://dlmf.nist.gov/10.12)

### Why nearly exact matches at the start are possible

For every finite \(L\), real radial wall perturbations polynomial in \(t\) through degree \(L\) can cancel the physical far-field difference through that order. The coefficient of the wall displacement at order \(s\le L\) can be chosen as a trigonometric polynomial of degree at most \(s\). Here are the details of the adaptation to this illumination.

Multiply all fields by \(-i\) so that the radial derivatives of the starting field on the two circles are \(q_a e^{i\theta}\) and \(q_b e^{i\theta}\) with \(q_a=J_1'(a)\), \(q_b=J_1'(b)\) real and nonzero. At order \(s\), the new forcing from the incident field has angular orders \(1-s\) and \(1+s\). Products in the Taylor expansion of the trace add Fourier indices. A radial derivative preserves the index. Thus if the earlier displacement coefficients at order \(j\) have degree at most \(j\), and the earlier outgoing coefficients at order \(j\) have indices in \([1-j,1+j]\), the new trace forcing lies in \([1-s,1+s]\).

Write \(Z_m=H_{|m|}^{(1)}(b)/H_{|m|}^{(1)}(a)\). Solving the inner-wall equation first gives the outgoing correction from its inner trace. For each \(1\le m\le s\), the two outer-wall equations at indices \(1\pm m\) determine the real walls' Fourier coefficients at \(\pm m\). The determinant is a nonzero real factor times \(Z_{1+m}-\overline{Z_{1-m}}\), since \(|Z_j|\) strictly decreases with \(|j|\). Set the inner wall's mean displacement to zero. The outer wall's real mean cancels one real component of the remaining trace. Flux conservation on the annulus cancels the other. Indeed, a remaining term \(i\gamma t^s e^{i\theta}\) on the outer circle contributes \(-2\pi b q_b\gamma\) to the flux coefficient, while the inner trace and all lower trace coefficients vanish to this order. This completes the induction with the stated finite Fourier support. The determinant calculation and the derivation of the flux identity appear in the [two-wall perturbation note](../Schiffer_Ansh/scratchpad/bifurcation.md).

At finite order the common scattered correction is a finite sum of outgoing Hankel modes. Taylor's theorem gives \(O_L(t^{L+1})\) residual traces in every fixed differentiability norm. The two exterior Dirichlet solution operators are uniformly bounded near their respective circles, so the difference between the physical far fields is \(O_L(t^{L+1})\) as well. The constants may grow with \(L\). An estimate uniform up to plane-wave incidence would require further control.

## What happens to the actual boundaries

We used radial graphs \(r_1=a e^{g(\theta)}\) and \(r_2=r_1+0.8+(b-a-0.8)e^{h(\theta)}\). Both heights contain eight sine and cosine harmonics, with a constant term permitted in \(h\). At each illumination we varied the two real shapes and 35 complex coefficients of one outgoing Hankel field (angular indices \(-16\) through 18). The least-squares fit used 109 matching angles per wall. The table gives the root-mean-square magnitude of the resulting total field across both walls at 377 different angles per wall. Incident plane-wave amplitude is one.

| Illumination parameter \(t\) | RMS boundary value |
|---:|---:|
| 0 | \(8.9\times10^{-17}\) |
| 0.10 | \(2.7\times10^{-9}\) |
| 0.20 | \(8.1\times10^{-7}\) |
| 0.36 | \(8.5\times10^{-5}\) |
| 0.50 | 0.00155 |
| 0.70 | 0.0337 |
| 0.90 | 0.169 |
| 1.00 | 0.369 |

At \(t=1\) we independently solved the two exterior Dirichlet problems on the fitted shapes. We used separate sets of interior point sources with no shared scattered coefficients. With 300 and 430 sources per obstacle the relative far-field differences were 0.5950744565 in both cases. The relative difference here is the angular \(L^2\) norm of the difference divided by the larger of the two far-field norms. The largest held-out Dirichlet error in the 430-source forward check was \(5.2\times10^{-9}\). The endpoint pair plainly scatters differently. Twenty-seven shape coefficients reached their search limits in the common-field fit, so this experiment gives no global obstruction to continuing some other pair.

Run `OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_bessel_to_plane.py` from the repository. The script prints the held-out boundary values, the count of active bounds and four independent forward-solve refinements.

We also took the endpoint coefficients as a new starting point, changed the training mesh to 149 angles and relaxed the coefficient limits from \((0.27,0.55)\) to \((0.36,0.72)\), then to \((0.48,0.90)\). After 85 evaluations at each stage, independent 400-source forward solves gave relative differences of 0.589 and 0.592. The largest held-out errors in the respective forward solves were \(1.3\times10^{-6}\) and \(2.9\times10^{-5}\).

Starting instead from large consecutive Bessel zeros changes the continuation equations. The [high-root calculation](high-dipole-roots-and-the-plane-wave-endpoint.md) derives the limiting perturbation coefficients and identifies where their expansion loses uniformity before the plane-wave endpoint.

## What would certify a successful continuation?

Suppose a sequence \(t_j\uparrow1\) produced two wall graphs converging in \(C^2\) to distinct smooth admissible obstacles. If their physical far-field differences tended to zero, continuity would give an exact plane-wave counterexample. One can prove the continuity by fixing an enclosing circle, using its outgoing Dirichlet-to-Neumann map and pulling each problem back to its limit domain. The coefficients converge in operator norm and the limiting exterior Dirichlet problems are invertible. One could also use one common outgoing ansatz with error estimates tending to zero in the full \(H^{1/2}\) trace norms of both walls. A small sampled residual at a single geometry supplies neither limit.
