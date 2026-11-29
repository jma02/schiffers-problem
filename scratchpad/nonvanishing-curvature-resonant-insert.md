# Removing the accessible cusp from a symmetry-free resonant insert

The previous asymmetric wall developed a cusp in the complex continuation of its boundary. The acoustic field was analytic at the cusp, which ruled out the proposed insertion for every incident plane wave. Here we prescribe an analytic wall that has no cusp at any finite nonzero value of its complex parameter. We retain an exact double Dirichlet eigenvalue and remove all rigid symmetries for sufficiently small deformations. [Previous construction and cusp exclusion](asymmetric-resonant-insert-under-one-plane-wave.md)

Let \(\theta\) denote the outward normal angle and prescribe the **radius of curvature**, \(\rho=h+h''\), using
\[
 \log\rho=c\cos\theta+d\sin\theta
        -3[a\cos(2\theta)+b\sin(2\theta)]
        -\epsilon[8\cos(3\theta)+10.5\cos(4\theta+\pi/4)] .
\]
Here \(h\) is the support function. Choose \(c,d\) to make the first cosine and sine coefficients of \(\rho\) zero. At the disk the derivative of those two equations with respect to \(c,d\), using Fourier coefficients normalized by \(1/\pi\), is the identity. Thus near the disk these controls exist analytically for all sufficiently small \(a,b,\epsilon\). Solve \(h+h''=\rho\) by setting \(h_{\pm1}=0\) and \(h_m=\rho_m/(1-m^2)\) at the remaining harmonics. Positivity of \(\rho\) gives a regular strictly convex closed curve.

At first order the controls \(a,b\) change \(h\) by \(\cos2\theta,\sin2\theta\), respectively. The \(\epsilon\) variation has only the third and fourth harmonics. The two first-harmonic closure controls have zero first-order response to these variations. The disk calculation in the preceding note therefore gives an invertible derivative from \((a,b)\) to the two traceless entries of the dipole eigenvalue matrix. A second application of the implicit function theorem chooses \(a,b\) analytically to make \(\lambda_2=\lambda_3\). The incompatible third and fourth harmonics of \(\log\rho\) exclude every rotation and reflection at \(\epsilon\ne0\). This also excludes symmetries about displaced centers or axes: curvature as a function of outward normal angle is independent of translation. A bounded domain has no nontrivial translational symmetry.

With \(t=e^{i\theta}\), the finite Laurent polynomial \(\log\rho(t)\) defines \(\rho(t)\) as a holomorphic, nowhere-zero function on \(\mathbb C\setminus\{0\}\). The continued characteristic coordinates have derivatives
\[
 z'(t)=\rho(t),\qquad w'(t)=-\rho(t)/t^2 .
\]
The two zero first Fourier coefficients give zero residues to both derivatives, hence single-valued primitives there. Equivalently these are obtained by analytic continuation of \(e^{i\theta}(h+ih')\) and its physical conjugate. Neither coordinate derivative can vanish at a finite nonzero parameter. This rules out the cusp mechanism used on the previous fitted wall. It leaves open self-intersections, continuation toward either end of the parameter plane, and the global compatibility with a traveling plane wave.

A subsequent test rules out the recorded original host throughout a coefficient box about the numerical fit, conditional on exact closure of the wall. Along two decay rays both coordinates tend to finite points in the fluid. The way the wall approaches those points is incompatible with the zero set of any nonzero analytic field there. [Local proof and small-deformation theorem](finite-decay-ends-of-exponential-curvature-walls.md) · [Interval verification for the physical host](counterexample_exponential_end_access.md)

## Physical trial

The scattering calculation uses the two ordinary sound-soft surrounding solids of the [stored geometry](counterexample_asymmetric_native_choice.json), and a second configuration with this insert filled in. The physical wave number is fixed at 3.8317059702665555 by a uniform dilation of the insert. For the specified numerical trial we used \(\epsilon=0.01\), orienting the insert by 0.7320740137339941 radians. The analytic existence proof is local and gives no explicit allowed upper bound for \(\epsilon\). A later enclosure proves the existence of an exact doublet at this amplitude within a radius of \(10^{-6}\) of the printed splitting controls. The coefficients used in the forward solve are numerical. [Finite-amplitude proof](exact-doublet-at-one-percent-exponential-curvature.md) [Calculation and direct far-field check](counterexample_exponential_curvature_insert.py)

The numerical controls were \((a,b,c,d)=(0.0000299917852364,0.0000284479982047,-0.00296698910936,0.00296683361899)\), with unscaled \(k=3.817045139356612\). At cutoffs 18, 30 and 42 the maximum checked residual of the two normalized interior modes and the first curvature Fourier coefficient was \(1.5\times10^{-8},6.2\times10^{-12},9.4\times10^{-15}\), respectively. This concerns the interior modes. The actual traveling plane wave still has a measurable trace on the same wall.

| Nodes per surrounding solid | Wall RMS | Interior RMS | Relative RMS change in the far field |
| ---: | ---: | ---: | ---: |
| 1,300 | 0.023000 | 1.56596 | 0.00075425 |
| 1,700 | 0.022912 | 1.56546 | 0.00075134 |
| 2,150 | 0.022900 | 1.56544 | 0.00075068 |

The relative far-field change is the RMS of the complex difference divided by the RMS of the original pattern over the same 1,321 observation directions. At each resolution the direct subtraction and an independent right-hand side driven by the native trace on the insert agreed to within \(6\times10^{-14}\) in absolute far-field units. The two configurations give different numerical patterns. No limit producing equal patterns has been established.

~~~sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_exponential_curvature_insert.py --nodes 1300 1700 2150
~~~
