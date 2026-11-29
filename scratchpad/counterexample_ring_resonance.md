# A resolved near-collision for one traveling plane wave

Fifteen closed disjoint disks have centers \(e^{2\pi i j/15}\) and common radius \(0.8\sin(\pi/15)\). Illuminate them with the unit plane wave at angle \(0.38\pi/15\) and wavenumber \(k_*=11.8105891266834\). Write \(b=j_{1,1}/k_*\), where \(j_{1,1}\) is the first positive root of \(J_1\). Add a detached solid with the analytic polar boundary

\[
 r=b(1+s+0.01\cos(15\theta)),\qquad s=-0.00069484176068195.
\]

The numerical full complex far fields differ by approximately **\(1.49\times10^{-7}\)** in relative angular \(L^2\), normalized by the field of the original ring. The field inside this almost hidden region is large. On the guard circle \(kr=1.84\), its RMS is 3846 and the ratio of the smaller to the larger singular value of its real and imaginary traces is 0.556. The native field reaches magnitude 135 on the proposed insertion. The exact spectral test below proves that this pair has different data. The computations concern disconnected solids with connected exteriors in two dimensions.

## Solving and checking the two exterior problems

A separate point-source solver reproduced the far-field difference and resolved a peak of 135.516 for the original field on the added boundary. Its verification includes a short exact exclusion based solely on rotational symmetry and the size of the insertion. [Geometry and fields](corrugated-ring-comparison.pdf) · [Independent calculation and exact exclusion](independent-point-source-check-of-the-corrugated-ring.md)

Each disk carries outgoing cylindrical harmonics, normalized by their Hankel values on that disk. Graf's addition formula gives the incident regular coefficients at every other center. The central noncircular wall equation is tested in Fourier modes of its polar angle. Both native and augmented problems use the original incoming plane wave. Direct sums of the outgoing waves check the wall traces at fresh angular nodes. The numerical search varied the mean radius first against the smallest singular value in the dipole symmetry sector, then against the full complex far-field difference. Here the geometry and wavenumber are frozen across the refinement rows. The 15 peripheral disks have local orders \(|m|\le44\).

| Central order | Relative far-field difference | Maximum tested trace on augmented insert |
|---:|---:|---:|
| 70 | \(1.4920\times10^{-7}\) | \(2.09\times10^{-2}\) |
| 100 | \(1.4877\times10^{-7}\) | \(5.57\times10^{-4}\) |
| 130 | \(1.4877\times10^{-7}\) | \(1.71\times10^{-5}\) |
| 160 | \(1.4877\times10^{-7}\) | \(5.52\times10^{-7}\) |
| 180 | \(1.4877\times10^{-7}\) | \(6.96\times10^{-8}\) |

The original ring wall residual is below \(9.5\times10^{-12}\). The augmented ring walls have residual below \(9.2\times10^{-12}\) in these runs. Solving the full coupled system at order 130 without using rotational symmetry, and sampling 2,048 observation angles in place of 1,024, gives \(1.4877\times10^{-7}\). These refinements check the calculation empirically. They give no rigorous error bound on the reported far-field norm.

The cancellation depends tightly on geometry. A change of \(\pm10^{-7}\) in \(s\) raises the relative difference to 0.351. At the same resonance a circular insert of radius \(b\) gives \(3.27\times10^{-5}\), while circular radii \(0.95b\) and \(1.05b\) give 0.354. At fixed circular radius \(b\), an increase of \(10^{-7}\) in frequency raises the difference to 0.0789. At \(k_*+0.03\) the guard RMS drops to 0.00714 and all three circular radii give differences below \(9\times10^{-7}\). This last experiment demonstrates shielding away from the narrow resonance.

## Searching for an actual zero wall in the native wave

We independently minimized \(|u(r,\theta)|\) in the band \(0.85j_{1,1}\le kr\le1.15j_{1,1}\) on each ray. For the 15 disks the largest sampled minimum was 0.00258, about \(6.7\times10^{-7}\) of the interior guard RMS. Fitting this optimal radial profile with a real trigonometric polynomial of degree 24 gave a trace maximum of 0.00257 on shifted test points. Placing that fitted wall in the augmented solve gave a relative far-field difference of 0.176. Thus minimizing the native wall trace and matching the far field lead to quite different fits at this resonance.

The apparent zero circle resolves into isolated zeros. Along the minimizing radial branch we bracketed sign changes in \(\Im(\overline{u_r}u)\), solved both real equations in \((kr,\theta)\), and evaluated \(\operatorname{sgn}\Im(\overline{u_r}u_\theta)\) at each zero. Both 384- and 768-angle searches returned 15 positive and 15 negative simple zeros. The smallest normalized absolute Jacobian \(|\Im(\overline{u_r}u_\theta)|/(|u_r||u_\theta|)\) was 0.52. In analogous seven- and thirteen-disk examples the searches found five and thirteen zeros of each sign. The seven-disk fitted radius varied between 0.422 and 0.441. These counts describe the tested annuli and have no claim of interval-certified completeness.

## Asymmetric reference geometry

A second search broke every nonidentity Euclidean symmetry of the seven-disk reference. Start with disk radius \(a=0.68\sin(\pi/7)\). Change the disks at angles zero and \(4\pi/7\) to \(a(1+e_0)\) and \(a(1+e_2)\), with \(e_0>0>e_2\). Both altered centers must be fixed by any symmetry, which rules out every nontrivial symmetry of the underlying regular heptagon. At fixed \(k=8.9427588342\), a grid of sixteen defect pairs and 64 incident angles gave 1,024 native fields. Twenty-one met both imposed guard thresholds, RMS at least 3 and quadrature ratio at least 0.35. The objective was the native absolute RMS trace after independent radial optimization in the same fixed band on every ray.

The best grid point had \((e_0,e_2)=(0.015,-0.02)\), incident angle 4.25784, guard RMS 4.308, trace RMS 0.09345, maximum 0.209, and five vortex pairs in the annulus. Local constrained refinement of the RMS gave \((e_0,e_2)\approx(0.03643345,-0.03356860)\), incident angle 4.237502, guard RMS 3.001 and quadrature ratio 0.3501. The optimal free radii ranged from 0.4076 to 0.4459. Absolute trace RMS remained 0.08368 and maximum 0.2370, respectively 0.0279 and 0.0790 of the guard RMS. Four positive and four negative simple zeros were detected. The search uses the RMS objective, so the refined maximum can increase. At orders 16, 24 and 32 the displayed digits agreed. Direct outgoing-wave evaluation and regular center expansion on 512 shifted rays agreed within \(8\times10^{-15}\), and the final native-wall residual was below \(6\times10^{-14}\). The constrained optimizer stopped at the imposed guard floors. These values do not establish a positive lower bound over all asymmetric arrays.

## Exact exclusion by the spectrum of the corrugated insertion

Let \(L\) be the region of radius \(1+s+0.01\cos15\theta\) in scaled coordinates. A detached exact zero wall would require \(j_{1,1}^2\) in the Dirichlet spectrum of \(L\), by restriction of the native field and unique continuation. In fact this number lies strictly below the doublet in question and strictly above the first eigenvalue.

Take the rational wavenumber \(q=3.837244\). The [exact-arithmetic verifier](counterexample_ring_spectral_certificate.py) uses an entire solution

\[
 \phi(r,\theta)=\sum_{\ell=-3}^3 a_\ell e^{i(1+15\ell)\theta}r^{p_\ell}
 {}_0F_1(p_\ell+1;-q^2r^2/4),\qquad p_\ell=|1+15\ell|,
\]

with the seven rational coefficients printed in the code and \(a_0=1\). Inserting the exact boundary radius gives a Fourier series in \(e^{15i\theta}\) after factoring out \(e^{i\theta}\). Exact rational arithmetic sums the absolute Laurent coefficients through 21 terms of each Bessel series. The geometric tail bound uses the Fourier \(\ell^1\) norm \(1+s+0.01\) of the radius. This proves \(\|\phi\|_{L^\infty(\partial L)}<1.12\times10^{-5}=:\epsilon\).

On \(0\le r\le1/2\) the alternating series for the fundamental angular mode is at least \(r(1-q^2r^2/8)>r/2\). The full circle is present there, so orthogonality gives \(\|\phi\|_{L^2(L)}^2\ge\pi/128>1/64\). Let \(h\) be the harmonic lift of the trace. By the maximum principle and \(|L|<4\), \(\|h\|_2\le2\epsilon\). The Dirichlet trial \(v=\phi-h\) satisfies \((-\Delta-q^2)v=q^2h\). Both functions transform under rotation by \(2\pi/15\) by the character of angular order one. The spectral theorem in that sector, using the verifier's unrounded trace bound, locates an eigenvalue within 0.00263 of \(q^2\). Its conjugate lies in the distinct order-minus-one sector with the same eigenvalue.

The scaled domain contains the square of half-side 0.69 and lies in the square of half-side 1.01. Dirichlet domain monotonicity and the explicit square eigenvalues give \(\lambda_1<12\) and \(\lambda_4>18\). This identifies the doublet as \(\lambda_2=\lambda_3\). Finally \(3.5<j_{1,1}<3.832\). For the lower bound write \(t=x^2/4\) and bound \(J_1(x)/(x/2)\) below by \(1-t/2+t^2/12-t^3/144\), which decreases and remains positive through \(x=3.5\). For the upper bound the verifier evaluates a negative even partial sum at 3.832. Hence \(12<j_{1,1}^2<3.832^2<q^2-0.00263\). The insert cannot be silent for any obstacle disjoint from it. The free-wall search elsewhere remains numerical.

## Reproduction

The [scattering script](counterexample_ring_doublet.py) uses NumPy and SciPy. Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_ring_doublet.py verify
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_ring_doublet.py traces
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_ring_doublet.py detune
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_ring_doublet.py optimize
python scratchpad/counterexample_ring_spectral_certificate.py
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_asymmetric_ring.py
```
