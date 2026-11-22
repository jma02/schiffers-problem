# Audit of the compact wall envelope and an inward contour test at the actual incidence

## 1. The upper envelope argument

I checked section 5 of [the angular exception proof](../../soft-angular-exceptional-rivals.md), including the use of sections 1 and 3 on the interior tubes. The countable compactification and the common upper envelope work.

* Work in disjoint normal tubes about finitely many smooth boundary circles, with their inner cores fixed. Make the **total area of the tubes** less than \(\pi j_{0,1}^2/k^2\). The filled union of any two solids in this chart is the graph of the componentwise maximum, with connected exterior. If distinct members matched the same column, a nonempty one-sided difference from this filled union would support a nonzero Dirichlet eigenfunction at \(k^2\). It fits in the tubes, contradicting Faber–Krahn. This directly proves uniqueness within the chart, including its \(C^{1,1}\) closure.
* Bounded first-derivative Lipschitz constants and closed smaller \(C^1\) graph neighborhoods give compact sets by Arzelà–Ascoli. Separable \(C^1\) atlases and integer bounds cover all the original \(C^2\) walls. Requiring each fixed unchanged component and a fixed positive erosion in the changed components is closed. A compact graph class thus has a continuous unique selection on its compact incidence projection. Those conclusions require no measurable selector.
* On the support \(E\) of a positive finite logarithmic-energy measure, every nonempty relatively open set contains a compact nonpolar subset and every point is an accumulation point. For \(M=\bigcup_{d\in E}K_d\), the maximum upper height is attained at each base coordinate. Uniform slopes make its boundary a Lipschitz normal graph. The graph deformation preserves exterior connectedness and the erosion ensures \(M\ne D\).
* At an envelope point \(p\) with at least one lower height, first choose the lower-height compact nonpolar family with a strict vertical gap, then a single smaller box strictly above every member of that family. The normal paths from the common outer collar down to this box are uniformly free for that family. They give the joint spatial/angular continuation by Laurent interpolation. The compact smaller box contributes only finitely many directions with a spatial zero arc outside its all-angle spatial zero set \(S\). Pick a sequence of distinct parameters in \(E\) tending to a maximizing parameter and avoiding these finitely many. Their near-maximal graphs enter the box as full local arcs; their points at this base coordinate are in \(S\). Closedness puts \(p\) in \(S\). Every other member with smaller height reaches \(p\) from above on the same vertical path; equality by continuation gives its own physical value zero there. Tied maximal members have the zero Dirichlet trace at \(p\) directly. When every member has equal height no interpolation is needed.
* The individual fields restricted to the exterior of \(M\) therefore have the correct weak Dirichlet trace: they are continuous to their own \(C^{1,1}\) walls, in \(H^1\) to the new Lipschitz wall and zero there. The same fixed \(M\) now shares infinitely many columns with \(D\), which contradicts the fixed-pair shell eigenspace argument because a changed component has an outer free collar. This proves the compact incidence set in each class is polar. It leaves an individual prescribed angle unresolved.

## 2. One marked derivative bounds every hidden filling in a subwavelength cell

Fix the actual incident direction and its one measured far column. Suppose a putative proper inner rival leaves a smooth artificial contour \(\partial Q\) free, with its interior solid part \(K\) contained in \(P\Subset Q\). The continued **total** Cauchy data \(f,g\) on the contour must be the physical data for that rival. A way to verify this is to continue inward from a nonzero true conormal through the outer zero wall under the strict-inner hypothesis, and then along clear paths. Let \(u_0\) be the unique regular empty-cell solution with value \(f\). Require \(k^2<\lambda_1(Q)\). Set

\[
                   L(z)=g(z)-\partial_\nu u_0(z), \qquad z\in\partial Q ,
\]

with normal pointing out of \(Q\). The test uses one trace on a loop and just one marked value of \(g\).

For an explicit enclosure let \(Q=B_R(p)\) and \(P=\overline B_a(p)\), \(0<a<R\), \(kR<j_{0,1}\). Put \(\Phi(r)=J_0(kr)>0\), \(M=\|f\|_{\infty,\partial Q}\). Every such filling must satisfy at **every** mark

\[
  |L(z)|\le
  \frac{M}{R\Phi(R)^2\displaystyle\int_a^R \frac{ds}{s\Phi(s)^2}}
  \le \frac{M}{R\Phi(R)^2\log(R/a)}.                                      \tag{1}
\]

The statement includes arbitrarily many hidden components of arbitrary size within \(P\). If \(L(z)\ne0\), every candidate whose cell solid is confined in a concentric ball must attain a distance from \(p\) of at least

\[
      R\exp\!\left[-\frac{M}{R\Phi(R)^2 |L(z)|}\right].
\]

Indeed \(u_0/\Phi\) solves \(\operatorname{div}(\Phi^2\nabla v)=0\). Its modulus is bounded by \(M/\Phi(R)\) by the maximum principle applied to every real quadrature. The difference \(v=(u_0-U_K)/\Phi\) satisfies the same equation off \(K\), with zero outer trace and with \(u_0/\Phi\) on the hidden wall. The \(\Phi^2\)-conductivity condenser potential of \(P\) relative to \(Q\), extended as one on \(P\), is a supersolution. It dominates every real quadrature of \(v\) after multiplication by \(M/\Phi(R)\), by comparison on \(Q\setminus K\). For \(r>a\) its value is \((\int_r^R ds/(s\Phi(s)^2))/(\int_a^R ds/(s\Phi(s)^2))\). At the marked outer point divide the radial comparison by inward normal distance, then maximize over constant phases. Multiplying by \(\Phi(R)\) proves (1). This uses the empty lift only in a fixed known disk. For an arbitrary known compact \(P\Subset Q\), the same bound holds with \(M\) times the magnitude of the outer derivative of its weighted condenser potential when \(\Phi\) is constant on the outer boundary.

In dimension \(n>2\) the identical computation takes the regular radial Helmholtz function \(\Phi(0)=1\) in a ball below its first Dirichlet frequency. It decreases on this interval, since \((r^{n-1}\Phi')'=-k^2r^{n-1}\Phi\). The denominator in (1) becomes \(R^{n-1}\Phi(R)^2\int_a^R s^{1-n}\Phi(s)^{-2}\,ds\). A nonzero marked defect therefore forces
\[
 a\ge \left(R^{2-n}+\frac{(n-2)M}{R^{n-1}\Phi(R)^2|L(z)|}\right)^{-1/(n-2)}.
\]

If the measured germ is defined in \(Q\setminus\{p\}\) and has a nonremovable singularity at \(p\), some mark has nonzero \(L\): otherwise the empty lift has both the measured Cauchy traces and must agree on the punctured disk. Thus one loop and a single derivative give a strictly positive explicit exclusion radius even for essential singularities and vanishing monopole coefficient. No limiting comparison of a sequence of rival fields is required. For a general compact polar set \(S\Subset Q\) with a nonremovable continuation singularity and connected complement, the analogous statement holds for sufficiently small compact neighborhoods \(P\) of \(S\). The weighted condenser energies tend to zero by comparability with ordinary energy and zero capacity. In a fixed rim collar away from \(S\), the potentials solve a fixed uniformly elliptic equation, vanish on the outer circle and tend to zero in \(H^1\), hence their outer derivatives tend to zero by local boundary regularity. A single marked nonzero \(L\) then violates the condenser bound for every filling inside \(P\).

**What worked.** A regularized empty-cell continuation supplies an explicit reference derivative and the positive ground-state transform controls arbitrary hidden obstacles pointwise at the marked rim. **Limit.** The contour must be accessible under the candidate hypothesis and the potential solid inside it must be confined in the tested enclosure. A singularity surrounded by a large hidden solid is not excluded merely because the measured continuation is singular there.

For an explicit physical check, take \(k=1\), true disk radius \(6\), \(R=1\), and choose the mark on the perpendicular to the incident wave at the center. The [rational interval calculation](../../soft_inward_mark_interval.py) gives \(M<46{,}683{,}000\), \(\Re L(z)>889{,}201{,}000\), and \(M/(\Phi(1)^2|L(z)|)<0.089662\). Equation (1) excludes every local filling supported in the disk of radius **0.914**. The calculation encloses the first 49 Fourier modes and uses the Bessel recurrence for the trace tail. All omitted even modes have nonnegative real marked flux, and odd modes vanish at this mark. The [floating-point check](../../soft_inward_mark_check.py) stabilized at \(0.914244216\) by 64 modes. The interval claim uses only the rational bounds. This is a test under the proposed central confinement, with an outer true disk containing several wavelengths across its diameter.

## 3. A complementary sign and capacity test

In a general smooth subcritical \(Q\) choose one real phase \(\alpha\) with \(c=\min_P\Re(\alpha u_0)>0\). Let \(P_Q(y,z)\) be the usual positive Laplace Poisson kernel with respect to boundary arclength. Whenever \(K\) is nonempty,

\[
 \Re(\alpha L(z))\ \ge\
 c\,\big(\min_{y\in P}P_Q(y,z)\big)\operatorname{cap}_Q(K)>0 .              \tag{2}
\]

Here \(\operatorname{cap}_Q\) is the Dirichlet-energy condenser capacity. The real residual \(w=\Re\{\alpha(u_0-U_K)\}\) has zero outer trace and positive inner boundary values. Subcriticality gives \(w\ge0\) throughout; hence \(-\Delta w=k^2w\ge0\). Compare with \(c h_K\), the ordinary harmonic condenser potential times \(c\). On the outer boundary the inward derivative of \(w\) is at least that of \(c h_K\). Writing \(h_K\) as the Dirichlet Green potential of its positive equilibrium measure gives (2) with the stated sign. Thus equality at one mark forces the cell empty. A strictly negative mark rules out even the empty-cell hypothesis there. Small positive marked flux bounds the candidate capacity from above, which can be combined with an independently known positive capacity floor. For \(K=\varnothing\) all marks have \(L=0\).

As a physical check, consider a genuinely outgoing planar column with one isolated possible source center \(p\), plus the incident \(e^{ikd\cdot x}\). In a source-free punctured centered disk the angular mean is
\[
             A J_0(kr)+ B H_0^{(1)}(kr).
\]
Here \(A=e^{ikd\cdot p}\) for a field continued on the entire punctured plane, by its exterior incident/outgoing decomposition. The regular empty lift at the center equals \(m=A+B H_0^{(1)}(kR)/J_0(kR)\), and the rim average of \(L\) equals \(\ell=2iB/(\pi R J_0(kR))\) by the Bessel Wronskian. If \(B\ne0\) take small \(R\): the divergent negative \(Y_0(kR)\) gives \(\Re(\bar m\ell)<0\). If \(B=0\) then \(m=A\ne0\) and \(\ell=0\). With \(\alpha=\bar m/|m|\) there is a mark where (2) cannot hold once \(P\) lies in an open neighborhood on which \(\Re(\alpha u_0)>0\). For \(kR\le1\) the leading alternating Bessel series give \(|J_j(kr)/J_j(kR)|\le (4/3)(r/R)^j\) for every \(j\ge1\). The sum of the nonconstant modes of the empty lift on \(\overline B_a\) is bounded by \((8/3)M(a/R)/(1-a/R)\), and \(J_0(kr)\ge3/4\). Thus any \(a\) with that tail bound \(<|m|/2\) works, with \(c\ge |m|/4\). An actual soft disk of arbitrary radius at arbitrary fixed \(k,d\) realizes the calculation, including its frequencies with vanishing monopole. No restriction on other partial waves was made.

## 4. Finite one-wave path-and-contour certificate

For an arbitrary analytic planar Jordan candidate \(D\), the following is a sufficient certificate at the *specified* \(k,d\).

1. Establish outer inclusion of every competitor, for example by certified nonzero exterior paths with the complement left below the Faber–Krahn area. Same-sided contact then makes each proper competitor strictly inner.
2. Continue the measured field across a regular true-wall point and through an inward collar. In the remaining compact annulus outside finitely many disjoint candidate cells \(P_j\Subset Q_j\Subset D\), certify connected inward access away from isolated complex zeros. A finite closed cover with \(|U|\) bounded away from zero or invertible real two-phase spatial Jacobian suffices away from the true wall; in its collar use \(U/s\) after factoring analytic signed distance \(s\). Nonzero paths from the inward starter in the connected perforated region can then be perturbed off the isolated zeros. A first wall hit would contradict nonzero continuation, so any proper rival is confined to the union of the \(P_j\). The tests may use nonround \(P_j\), provided each \(Q_j\) is a subcritical known cell. More generally any separately verified localization to these cells suffices.
3. Read \(f\) on the rim of each relevant \(Q_j\) and compare at one mark using (1) or (2). **One strict violation** of a necessary bound valid also for the empty cell rules out the entire candidate. Alternatively, if each cell is forced empty, there is no proper nonempty rival. All rims and the finite annular charts use one column at the same original incidence.

For a measured germ single-valued on the complement of finitely many isolated interior singularities, with no additional common zero sheets, the cells may be taken arbitrarily small around those singularities. In the planar analytic case isolated nontransverse common zeros on a compact set can also be certified by local Weierstrass preparation and nonvanishing of the first nonzero coefficient of the resultant of the two real phases (after removing any complex common factor with isolated real locus), or by direct analytic zero bounds in each chart. The finite reachability and contour comparisons above suffice whenever these conditions are actually verified. The sign or norm test at just one nonremovable singularity then succeeds for a sufficiently small proposed cell. This conclusion requires no prior symmetry of the physical outer candidate or its rival. The example and the certificates do not assert that the annular continuation and localization always succeed for every analytic \(D\).
