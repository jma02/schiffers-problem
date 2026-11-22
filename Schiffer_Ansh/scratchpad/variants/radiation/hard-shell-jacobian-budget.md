# Counting nested hard walls by the measured Jacobian and transverse flux

Fix one traveling plane wave in two dimensions and the convention \(w=r^{-1/2}e^{ikr}F+O(r^{-3/2})\). Write \(U=u+iv\) for the physical total on a measured continuation region and \(Z=-\det D(u,v)\) in positively oriented Cartesian coordinates. Each counted candidate is a connected one-wall sound-hard solid, with the displayed field agreeing with its physical germ on the exterior side of its wall. Define

\[
 T=k^3\int_{S^1}(\theta\theta^t-dd^t)|F(\theta)|^2\,d\theta,\qquad
 \lambda=\lambda_{\max}(T)=-\lambda_{\min}(T)>0 .
\]

The trace identity and its normalization follow from the [hard momentum tensor](../../plane-wave-wall-momentum-tensors.md). For a smooth wall take \(\nu\) out of its solid and \(\tau\) its positive quarter turn, and let \(f=U|_\Gamma\), with primes denoting this oriented arclength. On the hard wall

\[
 Z=0,\qquad \partial_\nu Z=j_H=k^2\Im(\bar f f')-\Im(\overline{f'}f''),\qquad
 T={\rm sym}\int_\Gamma\nu\otimes\tau\,j_H\,ds .
\]

Indeed \(Z=-\Im(\overline{\partial_\nu U}\partial_\tau U)\), and \(\partial_{\nu\nu}U=-f''-k^2 f\) there. All these boundary identities hold for a \(C^2\) wall whenever \(U\) is a smooth continued germ through it; sufficient one-sided smoothness also suffices. No shape derivative appears in the following counts.

## Experiment 1. One positive measure pays for each full wall

In a smooth measured region define the positive zero-set measure

\[
 \mu=|\nabla Z|\,\mathcal H^1\lfloor\{Z=0,\ \nabla Z\ne0\}.
\]

A candidate wall in that region spends at least \(2\lambda\) of \(\mu\). The nuclear norm of \({\rm sym}(\nu\otimes\tau)\) is one, since its eigenvalues are \(1/2,-1/2\). Take the nuclear norm in the wall identity; points of zero gradient contribute zero. The same reasoning along the negative or positive measured eigenvector \(e\) gives the sharper weighted requirement \(\lambda\le\int_\Gamma|(e\cdot n_Z)(e\cdot\tau_Z)|\,d\mu\), using the normal and tangent to the regular zero set. This weight can remove entire straight symmetry rays from the budget. One may further restrict \(\mu\) to points satisfying \(\nabla Z\cdot\nabla u=\nabla Z\cdot\nabla v=0\), necessarily true on a feasible regular wall.

For \(N\) mutually disjoint nested walls in the region, \(2\lambda N\le\mu(M)\). The same sum applies whenever distinct walls have \(\mu\)-null pairwise overlap. In particular it counts distinct connected walls from common physical data even if they cross at isolated points, provided one uses the existing [planar hard-wall contact theorem](../../hard.md) excluding sharing an open arc followed by splitting. Positive-\(\mu\) overlap would give a common arc immediately in a regular zero chart.

The measure can be obtained without constructing the nodal arcs:

\[
 2\mu=\Delta |Z|-\operatorname{sgn}(Z)\Delta Z
\]

as distributions. On a regular zero chart this is the absolute-value jump in conormal; critical zeros add no mass. For the latter statement one can stratify the locally real-analytic zero set: a regular analytic arc where the function vanishes to order at least two has matching zero derivatives, and the remaining singular points are locally finite after stratification. The small-circle contributions around those points vanish since \(\nabla Z\) is locally bounded. The identically zero case gives the zero measure. Thus, for a nonnegative compactly supported smooth \(\chi\) which is at least one on the candidate walls,

\[
 4\lambda N\le \int |Z|\Delta\chi-\chi\operatorname{sgn}(Z)\Delta Z .
\]

Each expression depends only on the measured continuation and the chosen cutoff. A right side below \(4\lambda\) excludes every entire hard wall in the tested region; one below \(8\lambda\) allows at most one. For any fixed one-wall hard generator \(D\), the complete walls of all strictly containing competitors lie in its measured exterior, inside the data-derived bounding disk. Their count is bounded by \(\mu(B_R\setminus\bar D)/(2\lambda)\) whenever this integral is finite. A smooth analytic true-wall collar makes the latter finite; in general use the estimates in the next section when their one-sided regularity holds.

## Experiment 2. A bulk cost for every finite gap, including arbitrarily thin or contorted gaps

Let \(F_0\) be the actual shell between the outermost and innermost of \(N\ge2\) nested equal-data walls. Its boundaries have \(Z=0\). The preceding distributional identity and the outward derivative of \(|Z|\), which is \(-|\partial_{\nu_{F_0}}Z|\) on either zero boundary, give

\[
 2\mu(F_0)+\int_{\partial F_0}|\partial_{\nu_{F_0}} Z|
       =-\int_{F_0}\operatorname{sgn}(Z)\Delta Z .
\]

For smooth-up-to-wall data this can be justified directly by multiplying \(\Delta Z\) by a smooth approximation to \(\operatorname{sgn}(Z)\), or by integrating on offset boundaries and taking a limit. In the offset proof the points with zero wall normal derivative contribute zero by dominated convergence and the points with nonzero derivative have the indicated one-sided sign. The two end walls each cost \(2\lambda\); each intermediate wall costs \(2\lambda\) in \(\mu(F_0)\). Consequently

\[
 4\lambda(N-1)\le-\int_{F_0}\operatorname{sgn}(Z)\Delta Z
 \le \int_{F_0}(2k^2|Z|+|D^2U|^2).
\]

The second inequality uses the differentiated determinant identity \(\Delta Z=-2k^2Z-2\sum_i\det D(\partial_i u,\partial_i v)\). Each unknown gap consumes fixed strictly positive second-derivative energy; a putative infinite descending chain cannot have finite \(H^2\) energy in the union of its chambers, irrespective of the regularity of the limiting core. For a known test region \(M\) containing all the fluid gaps, \(\int_M[-\operatorname{sgn}(Z)\Delta Z]_+\) is a tighter nonnegative upper budget. A deficit excludes actual finite-displacement nesting.

For smooth end walls the integrated Euclidean Reilly identity with zero normal trace yields another version. Write \(\kappa_{\rm in},\kappa_{\rm out}\) for curvatures positive on convex portions of the corresponding solid, and \(f_i,f_o\) for their traces:

\[
 4\lambda (N-1)\le
 2k^4\int_{F_0}|U|^2
 +\int_{\Gamma_i}\kappa_{\rm in}|f_i'|^2
 -\int_{\Gamma_o}\kappa_{\rm out}|f_o'|^2 .
\]

Indeed \(2|Z|\le|\nabla U|^2\), the Neumann shell mode has \(\int|\nabla U|^2=k^2\int|U|^2\), and \(\int|D^2U|^2=k^4\int|U|^2-\int_{\partial F_0}\kappa_{F_0}|\nabla_\tau U|^2\). The inner curvature reverses orientation for the fluid shell. If positive inner curvature mass and wall gradients stay bounded, an infinite chain requires unbounded \(L^2\) mass. In particular convex nested walls have total curvature \(2\pi\); a uniform gradient bound and a finite bulk mass would preclude an infinite convex chain.

This also gives an explicit minimum missing area whenever the known density \(2k^2|Z|+|D^2U|^2\) is bounded by \(L\) on the trial fluid. A distinct buried rival then leaves at least \(4\lambda/L\) of fluid area. A full region of prescribed shape may replace the supremum by the measured integral over that region. For example, a fixed analytic outer hard wall has an actual inward continuation collar. If a buried rival contains a prescribed core and the intervening collar has budget below \(4\lambda\), no such rival exists, without any shape, reach or thickness bound on the rival itself.

## Experiment 3. A scalar phase-level count

In any hard comparison annulus the phase current \(\Im(\bar U\nabla U)\) has a single-valued stream function \(\psi\), because its flux through a hard separator is zero. Every hard wall is one of its level curves. In a measured regular annular band of closed stream levels choose its sign so that \(t=\psi\) increases outward. Use \(N=\nabla\psi/|\nabla\psi|\), \(\tau\) the positive quarter turn of \(N\), and a unit \(e\perp d\). Define

\[
 H(t)=\int_{\psi=t}|\nabla\psi|(e\cdot N)(e\cdot\tau) Z\,ds,\qquad
 P=k^3\int(\theta\cdot e)^2|F|^2>0.
\]

At **every** hard level \(H(t)=0\) and \(H'(t)=P\). All curve, measure and weight variations other than the normal derivative of \(Z\) are multiplied by its zero value. The normal speed of the levels is \(1/|\nabla\psi|\), giving the transverse flux exactly. Between two hard levels \(H'\) must drop to zero and return to \(P\) by Rolle's theorem. Hence

\[
 N\le 1+\left\lfloor\frac{\int|H''(t)|\,dt}{2P}\right\rfloor,\qquad
 (t_2-t_1)\sup_{[t_1,t_2]}|H''|\ge4P .
\]

For the second bound use \(H'(t)\ge P-\sup|H''|\min(t-t_1,t_2-t)\) and its zero integral. Counting the measured scalar roots with \(H'=P\) may be tighter. The band is identified by the measured field itself; the walls need not belong to an independently postulated library. This construction does not treat critical stream levels, which are already covered by the Jacobian measure in the preceding experiments.

## Experiment 4. A finite-displacement disk check

Take a true disk \(B_a\), \(k=1\), and any hypothetical connected rival with \(\bar B_b\subset K\Subset B_a\). The true total continues on the entire punctured disk by its outgoing cylindrical series, so the actual shell energy is bounded by the full annulus integral of \(|\nabla U|^2+|D^2 U|^2\). Reflection in the incidence axis makes \(\lambda=P\). The [deterministic script](../../hard-shell-jacobian-budget.py) computes \(P\) independently by angular far-field quadrature and the annular bound by orthogonality of the radial Bessel modes.

| \(a\) | \(b\) | \(4P\) | Conservative energy upper integral | Ratio |
|---:|---:|---:|---:|---:|
| 1 | 0.9 | 3.54067 | 7.63963 | 2.15768 |
| 2 | 1.9 | 9.50075 | 6.35611 | 0.66901 |
| 2 | 1.8 | 9.50075 | 14.23884 | 1.49871 |
| 4 | 3.9 | 17.33891 | 8.44279 | 0.48693 |
| 8 | 7.9 | 33.69786 | 14.27811 | 0.42371 |

The two tested modal cutoffs and quadrature grids agree to \(10^{-7}\). These are numerical checks, without interval certification. The strict analytic criterion does hold for **every sufficiently thin inward collar** of the actual disk at every frequency by continuity and \(P>0\), and likewise for general analytic outer walls. The test permits variations of arbitrary finite shape supported in that collar. It does not require orienting the shape derivative.

We also evaluated the sharper nonnegative integrand \([-\operatorname{sgn}(Z)\Delta Z]_+\) on the whole annulus. In the orthonormal polar frame the differentiated determinant uses \(\operatorname{Im}(\bar U_{;rr}U_{;r\tau}+\bar U_{;r\tau}U_{;\tau\tau})\). Integrating this quantity after the sign test uses angular trapezoidal and radial Gauss quadrature. The table gives the thresholds normalized by \(4P\), first with 25 modes and \(48\times512\) nodes, then with 35 modes and \(96\times1024\) nodes. The positive-part expression can jump at additional zero curves, so convergence is slower than for the unsigned integral.

| \(a\) | \(b\) | Unsigned ratio | Signed coarse ratio | Signed refined ratio |
|---:|---:|---:|---:|---:|
| 1 | 0.9 | 2.157680 | 0.078101 | 0.077989 |
| 2 | 1.8 | 1.498706 | 0.077248 | 0.077239 |
| 2 | 1.5 | 6.600567 | 0.575090 | 0.574506 |
| 4 | 3.5 | 2.951977 | 0.233720 | 0.233726 |
| 8 | 7 | 5.204024 | 0.675967 | 0.675944 |

All five refined ratios are below the exclusion threshold one, even though their unsigned ratios exceed it. These results quantify the difference between the two rigorous inequalities. The finite grids give numerical evidence for these specific radii.

**What worked.** Every entire connected hard wall gives a fixed positive observable. Charging it to one Jacobian zero-set measure, or using its one-sided contribution to the volume Kato identity, counts genuinely distinct nested walls and gives quantitative minimum missing energy and area.

**What failed.** Equality of the transverse fluxes on the two ends alone produces no sign contradiction. Large unknown shells can spend the required energy; in a punctured continuation the integral can diverge. Uniform one-wave uniqueness for all buried competitors does not follow from the count.
