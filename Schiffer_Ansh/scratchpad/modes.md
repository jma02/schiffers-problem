# Single-wave partial modes, analytic continuation and obstacle certificates

## 1. What a single true ball forces at arbitrary frequency

Let the true obstacle be one ball \(B(c,a)\). The competitor may be any admissible obstacle; use the same fixed boundary operator \(B\) for both. The statements below hold in \(N\ge2\).

* An equal-data competitor \(D'\) must contain \(c\) in its closure.
* For Dirichlet data, \(\partial D'\) cannot contain a relatively open patch of a graph of a real-analytic function defined on the whole of \(\mathbb R^{N-1}\), in any rigid coordinate frame. This excludes, for example, a patch given by a globally defined polynomial graph.
* For Neumann data, if \(\partial D'\) has a relatively open planar patch, its plane passes through \(c\) and is parallel to \(d\).
* For either boundary condition, if \(\partial D'\) contains a relatively open spherical patch and its supporting sphere avoids \(c\), that sphere must be \(\partial B(c,a)\).

**Punctured-space continuation.** The total field \(u\) of the true ball is single-valued and real analytic on \(\mathbb R^N\setminus\{c\}\). To see this, translate \(c\) to the origin. Write \(\alpha=(N-2)/2\), \(J_\ell^r=r^{-\alpha}J_{\ell+\alpha}(kr)\) and \(H_\ell^r=r^{-\alpha}H^{(1)}_{\ell+\alpha}(kr)\). For angular degree \(\ell\), the scattered field in the plane-wave expansion replaces the regular radial function \(J_\ell^r\) by \(-[(BJ_\ell)^a/(BH_\ell)^a]H_\ell^r\), with \(B\) evaluation or radial differentiation. The denominators are nonzero by the radial Wronskian. On a compact radial interval bounded away from zero, fixed-argument large-order asymptotics bound the degree-\(\ell\) summand by \(C(1+\ell)^p C_1^\ell/\Gamma(\ell+\alpha+1)\), including the polynomial bound for the angular projection kernel. In detail \(J_\nu(t)\sim(t/2)^\nu/\Gamma(\nu+1)\) and \(H_\nu^{(1)}(t)\sim-i\Gamma(\nu)(2/t)^\nu/\pi\); a fixed number of radial derivatives costs polynomial factors. The Neumann numerator and denominator gain factors asymptotic to \(\ell/a\) and \(-(\ell+N-2)/a\). The series converges locally throughout the punctured space, gives a Helmholtz solution there, and agrees with the physical solution outside the ball. The singularity at \(c\) is nonremovable: otherwise the scattered part would be entire and outgoing, hence zero. A plane wave alone satisfies neither boundary condition on a full sphere. [NIST large-order asymptotics](https://dlmf.nist.gov/10.19)

By Rellich's lemma the rival total field agrees with \(u\) near infinity. Since the exterior of the rival remains connected after removing the point \(c\) in dimension \(N\ge2\), continuation gives equality everywhere in that punctured exterior. If \(c\notin\overline{D'}\), this removes the singularity, which is impossible. On every patch of \(\partial D'\) away from \(c\), taking exterior traces now imposes the homogeneous condition on \(u\).

**Graphs and planes.** On a global analytic graph, the trace \(u\) is real analytic away from \(c\). Each component of that graph minus \(c\) is unbounded; projection onto the parameter plane verifies this also in dimension two. A Dirichlet patch would therefore give a sequence tending to infinity with \(u=0\), incompatible with \(|u|\to1\). For a Neumann plane \(P\), the same reasoning applied to \(\partial_\nu u\) gives \(d\cdot\nu=0\), since \(\nabla u^s=O(|x|^{-(N-1)/2})\) at infinity. If \(c\notin P\), the reflection \(u\circ\sigma_P\) agrees with \(u\) by equality of Cauchy data on \(P\) and analytic continuation in the complement of \(c,\sigma_P(c)\). Having two distinct possible sole singularities makes both removable, a contradiction. Planes through \(c\) parallel to \(d\) indeed have homogeneous Neumann trace for the true field, by reflection symmetry. This last fact does not construct a closed competitor.

**Spherical patches.** Let \(S=\partial B(q,b)\) support such a patch, \(c\notin S\). Analytic continuation on \(S\) gives \(Bu=0\) on the whole sphere. If \(c\) is outside its closed ball, the field is regular on the filled ball, hence an interior eigenfunction there (or zero). Only finitely many angular degrees can occur. Indeed the radial energy identity for regular modes of degree \(\ell\) excludes \(\ell(\ell+N-2)>k^2b^2\) for either homogeneous condition. Each remaining regular Bessel mode extends to an entire function decaying like \(O(|x|^{-(N-1)/2})\). By continuation their finite sum must equal \(u\) throughout the punctured space, contradicting its modulus at infinity.

If \(c\in B(q,b)\), \(u\) is a physical outgoing scattered field plus the same incident wave in the exterior of \(B(q,b)\), with its homogeneous boundary condition. Hence the two balls have the same field there. Each ball has a continuation with a single nonremovable singularity at its center. Equality on the complement of the centers forces \(q=c\). If \(a\ne b\), each angular mode of \(u\) satisfies homogeneous conditions at both ends of the concentric annulus. Integrating the radial equation there again excludes every degree with \(\ell(\ell+N-2)>k^2\max(a,b)^2\). This contradicts the plane wave's nonzero contribution in every angular degree: its regular radial Bessel factor cannot be canceled identically on an interval by an outgoing Hankel factor, by their Wronskian. Thus \(a=b\).

**What worked.** The field of one true sphere is explicitly continued even through portions blocked by the rival. The trace tests therefore apply to any rival boundary patch. Ball uniqueness has substantial prior literature; see [Liu and Zou](https://doi.org/10.1093/imamat/hxm013). **Where it stops.** A general true shape need not admit this single-point continuation. A compact analytic oval can have no open patch on a global analytic graph. The spherical-patch argument leaves out a supporting sphere through the singular center.

## 2. Deterministic numerical experiment in three dimensions

The script [modes_test.py](modes_test.py) uses the Taylor series of \(j_\ell\), a three-term recurrence for \(y_\ell\), and \(h_\ell=j_\ell+i y_\ell\). With \(t=ka\), the dimensionless angular scattering coefficient is \(s_\ell=-j_\ell(t)/h_\ell(t)\) for soft data and \(s_\ell=-j'_\ell(t)/h'_\ell(t)\) for hard data. For both boundary conditions the estimator

\[
\sqrt{(2\ell+1)(2\ell+3)|s_{\ell+1}/s_\ell|}\ \longrightarrow\ t
\]

follows from large-order Bessel asymptotics. The experiment uses exact model formulas evaluated in double precision.

| \(ka\) | Boundary | \(\ell=8\) | \(\ell=16\) | \(\ell=32\) |
|---:|---|---:|---:|---:|
| 0.75 | soft | 0.75136 | 0.75037 | 0.75010 |
| 0.75 | hard | 0.75599 | 0.75167 | 0.75044 |
| \(\pi\) | soft | 3.24927 | 3.16921 | 3.14876 |
| \(\pi\) | hard | 3.26309 | 3.17439 | 3.15019 |
| 6 | soft | 7.01902 | 6.20246 | 6.05058 |
| 6 | hard | 6.82696 | 6.20991 | 6.05321 |

**What worked.** Even when the soft monopole vanishes at \(ka=\pi\), the high modes retain the radius. **What failed.** The \(\ell=32\) soft coefficient at \(ka=\pi\) has magnitude \(2.16\,10^{-58}\); noise would overwhelm this ratio long before convergence. The calculation verifies a feature of the exact-data ball model and does not test general shapes.

## 3. A sufficient condition on measured data alone in dimension three

For a specified center (translated to zero), write the measured far field \(f=\sum_{\ell,m} f_{\ell m}Y_{\ell m}\) with orthonormal spherical harmonics and the asymptotic convention \(u^s\sim e^{ikr}f/r\). If the center is shifted from zero to \(c\), multiply the original far field by \(e^{ikc\cdot(\hat x-d)}\) to renormalize the plane wave. Define

\[
M(R)=k\sum_{\ell=0}^\infty |h_\ell^{(1)}(kR)|
 \sqrt{\frac{2\ell+1}{4\pi}}\left(\sum_{m=-\ell}^\ell |f_{\ell m}|^2\right)^{1/2}.
\]

If \(M(R)<1\) and \(kR<\pi\), the data identify their generating sound-soft obstacle among all admissible obstacles.

Indeed the outgoing continuation is represented by \(k\sum i^{\ell+1}h_\ell^{(1)}(kr)f_{\ell m}Y_{\ell m}\) near infinity. The modulus identity proved in [the one-sided size argument](one_sided_small.md) shows that each \(|h_\ell^{(1)}(kr)|\) decreases in \(r>0\). The angular addition theorem and Cauchy–Schwarz bound the whole series by \(M(R)\), uniformly on \(r\ge R\); uniform convergence gives a weak, hence smooth, Helmholtz solution for \(r>R\). The total continuation has modulus at least \(1-M(R)>0\) there. The outermost point of any rival extending beyond \(R\) is approached from infinity by a ray on which its physical field equals this continuation; the required zero at the endpoint is impossible. All candidates are therefore enclosed by \(\overline B_R\), and the common-enclosure theorem applies (enlarge \(R\) slightly if needed).

**What worked.** The enclosure can be certified from a single exact complex far-field function even in the absence of a prescribed search volume. **Where it stops.** A finite list of noisy coefficients alone does not bound the positive series tail. A value \(M(R)\ge1\) is inconclusive, since the triangle inequality ignores cancellation.

For Neumann data, an analogous gradient bound for an outgoing continuation encloses competitors using support directions oblique to incidence. The proof and its spectral limitation are in [the confinement experiment](reciprocity-and-confinement.md).

### A numerical threshold proved analytically for a single true sphere

For a three-dimensional sound-soft true sphere with \(t=ka\le23/20\), the data identify it against arbitrary admissible sound-soft competitors. Take \(R=3.14/k\); hence \(kR<\pi\). This applies even when the competitor is allowed to be nonspherical, disconnected and arbitrarily large.

For \(r\ge a\), the positivity formula for \(r^2|h_\ell^{(1)}(kr)|^2\) in [the size argument](one_sided_small.md) gives \(|h_\ell(kr)/h_\ell(t)|\le a/r\). The sphere's plane-wave expansion and \(|P_\ell(\cos\theta)|\le1\) therefore give

\[
|u^s(r,\theta)|\le \frac{a}{r}\sum_{\ell=0}^\infty(2\ell+1)|j_\ell(t)|
 \le \frac{a}{r}\left(1+t+\frac{t^2}{3(1-t/5)}\right).
\]

For the second bound use \(|j_\ell(t)|\le t^\ell/(2\ell+1)!!\), obtained by taking absolute values in the Poisson integral \(j_\ell(t)=t^\ell(2^{\ell+1}\ell!)^{-1}\int_{-1}^1 e^{its}(1-s^2)^\ell ds\). After degree two the ratio of consecutive majorant terms is at most \(t/5\). At \(t=23/20\), \(t(1+t+t^2/[3(1-t/5)])<3.132\), and the expression increases with \(t\) on this interval. Thus \(|u^s|<3.132/3.14<1\) for \(r\ge R\), and outermost-point confinement followed by common-enclosure uniqueness finishes the proof. [Bessel Poisson integral](https://dlmf.nist.gov/10.9)

**What worked.** The true sphere's partial-wave formula improves the one-sided size bound for that specific shape. **Where it stops.** At larger radius the sum of absolute values can exceed the incident amplitude; the angular phases may still cancel.
