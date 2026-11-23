# Prolate receivers and an inverse shape Born series from one incident wave

All experiments keep the positive wavenumber and physical incident direction fixed. A receiver is a linear combination of the measured outgoing directions. A Dirichlet shape Born series below is the Taylor expansion of the exact obstacle map in a boundary displacement around a known obstacle.

## 1. What transfers from inverse medium scattering

Meng diagonalizes the finite Fourier transform of a penetrable contrast. In the full-aperture, fixed-frequency setting his data vary both incident and observation directions, filling the disk of Fourier differences. Cakoni, Meng and Zhou use two frequencies to recover two medium coefficients and give convergence/error estimates for a regularized, sufficiently small inverse Born approximation. Both the data and the unknown change when moving to a single incident plane and an impenetrable boundary. [Meng, 2023](https://doi.org/10.1137/23M1545409) · [Cakoni, Meng and Zhou, 2025](https://doi.org/10.1088/1361-6420/ade621)

One incidence samples the first medium Born term only on \(\xi=k(\omega-d)\). Its equation is \(|\xi|^2+2k\,d\cdot\xi=0\). For any real smooth compactly supported \(\phi\), the real contrast \((\Delta^2+4k^2(d\cdot\nabla)^2)\phi\) vanishes in this measurement. Its multiplier is \((|\xi|^2+2kd\cdot\xi)(|\xi|^2-2kd\cdot\xi)\). A smooth common positive background can be added to two contrasts to make both nonnegative. Under an actual pointwise order the forward first Born reading instead sees the mass difference. The [medium analysis](one-wave-born-nullspace-and-ordered-media.md) proves the converse kernel characterization on a support ball and treats nonlinear counterexamples and ordered contrasts. None of these volume perturbations represents a sound-soft obstacle.

## 2. A general local shape result in prolate measurements

Let a smooth, known sound-soft obstacle be the origin of a real \(p\)-parameter family of normal graphs with independent real initial speeds \(h_1,\ldots,h_p\). Assume the family depends analytically on the parameters in a smooth boundary chart, e.g. finite linear combinations of fixed smooth displacements. For each \(k>0\) and each individual \(d\), at most \(p\) suitably selected complex angular prolate receiver coefficients of the one column determine every sufficiently close member, and the inverse has a convergent shape Born series. In dimension three any fixed focal length and angular frame give the requisite complete basis.

For the total field \(U\), the derivative field has outgoing radiation and boundary value \(-h\partial_\nu U\). A zero measured derivative would, by Rellich uniqueness, force this trace to vanish. On an open patch where the continuous real \(h\) is nonzero, both Cauchy data of \(U\) would vanish. Boundary unique continuation then contradicts its incident wave. Thus the full derivative has real rank \(p\). Its real and imaginary prolate coefficient rows span the real dual of the tangent space by completeness; select \(p\) independent rows. The associated square real map \(G\) is analytic. For instance a fixed-domain pullback followed by the analytic inverse of its outgoing Helmholtz boundary value operator proves analyticity. The ordinary analytic inverse theorem supplies the series about \(G(0)\). Independent tangent directions and a reference chart are essential.

For a quantitative real neighborhood, put \(\sigma=s_{\min}(DG(0))>0\) and \(M=\sup_{\|x\|\le r}\|D^2G(x)\|\). On the ball of radius \(r\) the lower Lipschitz constant is at least \(\sigma-Mr\), by integration along the segment and comparison to the fixed matrix \(DG(0)\). For \(Mr<\sigma\), the iteration \(x\mapsto x+DG(0)^{-1}(y-G(x))\) is a contraction of the ball into itself whenever \(\|DG(0)^{-1}(y-G(0))\|\le(1-Mr/\sigma)r\). This is a finite-dimensional local result. Adding finer boundary modes can send \(\sigma\) to zero. The shape calculation in §3 gives explicit coefficient and convergence estimates without a singular value computation.

## 3. Explicit 3D inverse Born coefficients and a verified convergence radius

Take two known foci of half-separation \(f\), \(c=kf\), and unknown semimajor axis \(a\), \(z=ka>c\). In a physically excited angular mode of the confocal Dirichlet obstacle, the normalized single-column measurement is \(T(z)=J(z/c)/O(z/c)\), with regular radial \(J\) and outgoing radial \(O=J+iY\). Specifically \(F_{nm}=(4\pi i/k)\overline{\Phi_{nm}(d)}T\) for \(F\) normalized by \(e^{ikr}/r\). Put \(u=\sqrt{z^2-c^2}\,O(z/c)\). The real-axis Wronskian \(\operatorname{Im}(\bar u u')=1\) yields
\[
 T'(z)=-i/u(z)^2,\qquad \frac{dz}{dT}=i\,u(z)^2.
\]
In particular the first shape Born coefficient never vanishes in an excited mode. In a neighborhood of \(z_0\) the full convergent inverse is
\[
 z=z_0+\sum_{j\ge1}\frac{(T-T_0)^j}{j!}
   \left[(i\,u^2\partial_z)^{j-1}(i\,u^2)\right]\!(z_0).
\]
All coefficients are computed on the reference spheroid. The incident plane and projection are the same at every order. A single channel wraps in phase for large changes of radius. For nonaxial incidence, the [two-mode relative phase proof](prolate-two-mode-radius.md) resolves that global ambiguity. [NIST radial equations and Wronskians](https://dlmf.nist.gov/30.11)

For a numerical instance take \(c=1,z_0=4,n=m=1\), and any nonaxial incidence. The angular eigenvalue for \(-\Delta_{S^2}+\omega_3^2\) satisfies \(2\le\lambda\le3\). In \(u''+u=Vu\), \(V=(\lambda-1)/(z^2-1)\). The Jost integral from infinity with the free outgoing exponential and sine kernel gives
\[
  \max(|u(4)|,|u'(4)|)\le\exp\!\int_4^\infty 2/(t^2-1)\,dt=5/3.
\]
The derivative estimate follows by differentiating the same integral and bounding the cosine. On \(|z-4|\le1/2\), \(|V|\le8/45\); the first-order system gives \(\max(|u|,|u'|)\le(5/3)e^{53/90}\) by integration on a straight segment. Hence the analytic time equation \(dz/dt=i\,u(z)^2,\ z(0)=4\), has a holomorphic solution taking values in this disk for
\[
 |t|<\frac{1/2}{(25/9)e^{53/45}}>1/20.
\]
For detail, continue the local solution along radial time segments, using the displayed bound on \(|dz/dt|\) until a first exit. Uniform continuation inside each smaller time disk and uniqueness give a single analytic solution there (equivalently use complex Picard iteration with the uniform vector-field bound). Shrinking a disk and passing to its boundary gives the Cauchy coefficient bound \( |[t^j](z(t)-4)|\le \tfrac12\,20^j \). For \(q=20|T-T_0|<1\), truncation at order \(p\) therefore costs at most \(q^{p+1}/[2(1-q)]\) on the local branch. Far-away radii can give the same one-mode reading.

The numerical script computes \(\lambda=2.195548355413004\) using the angular Jacobi matrix and propagates the outgoing ODE from two distinct starting radii with different polynomial orders. The two reference jets agree to \(6.0\,10^{-15}\). It generates exact-model synthetic measurements by forward integration; the following errors are floating-point observations. The convergence-radius proof above is independent of the integration.

| True \(ka\) | \(|T-T_0|\) | Linear estimate error | Order 4 error | Order 8 error |
|---|---:|---:|---:|---:|
| 4.008 | 0.00770527 | \(6.17\,10^{-5}\) | \(8.97\,10^{-11}\) | \(3.55\,10^{-15}\) |
| 4.020 | 0.01926434 | \(3.85\,10^{-4}\) | \(8.77\,10^{-9}\) | \(1.87\,10^{-14}\) |
| 4.150 | 0.14415806 | \(2.17\,10^{-2}\) | \(2.07\,10^{-4}\) | \(7.88\,10^{-7}\) |

**What worked.** Expanding the actual Dirichlet boundary problem gives an invertible linear coefficient at every real reference radius and a measurable improvement at higher orders. **What failed.** The explicit sufficient convergence disk does not cover the last row. Its good numerical behavior does not enlarge the proved disk or resolve distant phase aliases. [Reproduction](prolate-shape-born-inversion.py)

## 4. Classical prolate receiver on the asymmetric strictly nested pair

At \(k=16\) keep the physical illumination \(e^{16ix_1}\) and the two [eccentric, nonsymmetric analytic walls](gaussian-beam-nested-ovals.md). Let \(p\) be the outer wall point at parameter \(2.12\), \(e=(\cos .1,\sin .1)\), \(v=(-\sin .1,\cos .1)\). For \(a=.48,\ c=12\), use the positive \(L^2(-1,1)\)-normalized principal even prolate eigenfunction \(S_c\) and
\[
 W(x)=\frac{\int_{-1}^1S_c(t)\exp[-ik(x-p)\cdot(e\sqrt{1-a^2t^2}+v a t)]\,dt}
                  {\int_{-1}^1S_c(t)\,dt}.
\]
Every integrand solves the physical Helmholtz equation exactly. Its transverse waist trace is a finite Fourier transform. For the fixed half-window \(L=c/(ka)=1.5625\), the density \(S_c\) maximizes the fraction of waist-line energy inside \([-L,L]\) over densities on this aperture. It has no automatic optimality for measurements on curved walls. Paired with the measured normalized far field the field gives \(\int_{\partial D}(\partial_\nu U)W\,ds\). [Slepian and Pollak's concentration theorem](https://doi.org/10.1002/j.1538-7305.1961.tb03976.x)

| Quantity | Continuous prolate receiver |
|---|---:|
| Fraction of transverse waist energy in the prescribed window | \(0.9999999991079907\) within \(6.3\,10^{-15}\) |
| Magnitude on outer wall, rigorously | \(>28.2329\) |
| Magnitude allowed on the inner wall using its pressure bound, all phases, rigorously | \(<2.9387\) |
| Lower bound on the difference of the complex readings | \(>25.2943\) |
| Inner magnitude from independent physical wall solve, numerical | \(0.0247020\) |
| Outer ratio of coherent to absolute integral, numerical | \(0.84645\) |

The certificate encloses the even angular eigenfunction by the residual of a degree-38 Legendre trial. Orthogonality to constants in the even space gives a lower bound of 17 on its second eigenvalue by the compressed Jacobi row sums and min–max. The \(L^2\) error is below \(3.12\,10^{-15}\). Degree-255 polynomial exactness of 128-node Gauss quadrature and holomorphy on the Bernstein ellipse of parameter 2 bound the continuous receiver error by \(8.78\,10^{-15}\) on all points used. The waist fraction is checked by the sinc quadratic form. The [frozen outgoing residual bound](soft-cubic-one-wave-full-uniqueness.md) controls the exterior solution error. A continuous second-derivative interpolation bound and the inner-wall conormal estimate allow fully arbitrary phase cancellation on that wall.

**What worked.** Steering the same high-concentration beam from angle 0 to .1 lowers the sampled inner ceiling from 7.59 to 2.81, at essentially the same outer magnitude. The certified margin exceeds the earlier fixed Gaussian's \(21.1\) bound on the same normalization. **What failed.** With \(a=.70,c=2\), the outer signal was 13.57 and the inner ceiling was 60.63. Even at \(a=.48,c=12\), the waist energy is identical at steering angles \(0,.1,.2\), while the outer signal changes by more than four units. Waist concentration alone cannot settle arbitrary nested pairs. [Sweep](prolate-receiver-ovals.py) · [Arb certificate](prolate-receiver-ovals-certified.py)

## 5. Spheroidal test regions for arbitrary soft rivals

The [single-column support test](prolate-one-column-support-budget.md) applies to arbitrary three-dimensional sound-soft obstacles that might fit inside a proposed spheroid. It uses either continuation or a comparison of the interior Dirichlet energies of the measured field and the unconstrained field in the test region. For \(kf<\pi/2\), set \(s_*=\pi/(2kf)\) and \(L(t,s_*)=(2kf)^{-1}\log[(s_*-1)(t+1)/((s_*+1)(t-1))]\). Any obstacle producing the measured column and contained in the test spheroid of semiaxes \(ft,f\sqrt{t^2-1},f\sqrt{t^2-1}\), with \(1<t<s_*\), must satisfy
\[
 L(t,s_*)\le-\operatorname{Re}F(d)/\operatorname{Im}F(d).
\]
Here \(F\) is the coefficient of \(e^{ikr}/r\). The forward value is invariant under translation of the coordinate origin. Finite angular measurements strengthen the bound for an individual choice of center and axis. A violated inequality disproves containment even for a nonspheroidal, multi-component rival. Satisfying it places no Dirichlet wall on the test surface.


The [long-foci estimate](prolate-long-guard-plancherel.md) combines a screened layer comparison with the one-dimensional finite Fourier transform along the spheroidal axis. For fixed measured data its all-center, all-axis waist bound is at least a positive constant times \(f/[(kf)^2\log(kf)]\) for sufficiently large \(kf\). The [screened boundary series](prolate-capacity-born-all-foci.md) and the [distorted first Born equivalence for arbitrary nested walls](soft-nested-distorted-born-and-single-wave-stopping.md) provide two ways to keep the impenetrable boundary in a Born calculation.

**A nonlinear experiment outside spheroidal symmetry.** On the perturbed unit disk at \(k=1\), angular orders 16 and 17 of amplitude .001 interact quadratically to create a low angular signal at their difference frequency. With an unknown radius offset and arbitrary common ripple phase, two low harmonics of the original column recover the relative phase to within 1.546 degrees at absolute noise \(10^{-8}\) per complex harmonic. The inverse assumes the given two-ripple shape model. [Proof and interval tests](shape-born-ripple-recovery.md)

The [infinite-tube theorem](forward-tube-bound-all-dimensions.md) removes the longitudinal extent altogether. One complex forward measurement imposes a positive radius for every circular infinite cylinder containing a possible three-dimensional sound-soft generator. For the unit-ball column at k=1 this radius exceeds 0.12755. A three-dimensional finite prolate guard still exploits its ends and the angular coefficients for sharper exclusions. The [single weighted receiver](prolate-single-weight.md) instead recovers the complete radius range when the generator is known to be a confocal soft spheroid.
