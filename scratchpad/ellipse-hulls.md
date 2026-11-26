# One wave excludes protruding hulls: a finite pointwise criterion, verified for ellipses

## Rigorous statements (proved, no numerics)

**Theorem B (every analytic, indeed every \(C^2\), planar hard reference at
low frequency).** For each admissible hard \(D\subset\mathbb R^2\) there is
\(k_0(D)>0\) such that for all \(0<k<k_0(D)\) and every direction \(d\), no
hard rival with the same single pattern protrudes from \(\overline D\). In
particular, every protruding hull of [experiment 42](analytic-hulls.md)
is excluded by the single wave, for every ellipse.
*Proof.* This is the outer-containment half of
[experiment 38](low-frequency-identification.md): the planar layer
estimate gives \(\sup_{E_D}|u^s|\le C_Dk\) and
\(\sup_{|x|\ge1/k}|\nabla u^s|\le C_Dk^2\). The tilted lines put rivals in
the slab \(|kx\cdot d|\le1\), where \(\Re u>0\), and the zero-mean test
excludes a protrusion. \(\square\)

**Theorem C (near-circular ellipses at \(0<ka\le1\), every incidence).**
Fix \(0<ka\le1\). There is \(\varepsilon>0\) with the following property.
If \(\partial D=\Phi(\{|x|=a\})\) with \(\|\Phi-\mathrm{id}\|_{C^2}<\varepsilon\),
then for every direction \(d\) no hard rival with the same single pattern
protrudes from \(\overline D\). In particular this covers every ellipse
with semi-axes in \((a-\varepsilon',a+\varepsilon')\) for a suitable
\(\varepsilon'>0\), at any orientation (translation only rephases the
data).
*Proof.* Experiment 37 certified
\(\sup_{|x|\ge a}|u^s_{\rm disk}|\le0.9747\) for \(0.6\le ka\le1\) and
\(\le0.982\) for \(ka\le0.62\) (`disk_exterior.py`, `disk_equator.py`). By
rotation invariance the bound is uniform in \(d\). Pull the exterior
Neumann problem for \(D\) back to the fixed exterior of the disk by an
extension of \(\Phi\) that is the identity outside a large ball. The
transformed boundary integral operator depends continuously on \(\Phi\) in
\(C^2\), and the \(k=\)fixed operator for the disk is invertible. Hence
\(u^s_D\circ\Phi\to u^s_{\rm disk}\) uniformly on \(\{|x|\ge a\}\) as
\(\Phi\to\mathrm{id}\), uniformly in \(d\). This is standard domain-
perturbation continuity (Kirsch 1993; Potthast); outside a large ball it
follows from the uniform convergence of the boundary densities and the
\(r^{-1/2}\) decay of \(H_0\). So \(\sup_{E_D}|u^s_D|<1\) once \(\varepsilon\)
is small. The exterior total field then has the global phase
\(x\cdot d+\arg(1+e^{-ix\cdot d}u^s_D)\), and the
[phase obstruction](phase-obstruction.md) forbids every protruding rival.
\(\square\)

The constant \(\varepsilon\) is not explicit. Making it explicit needs a
quantitative bound on the shape derivative of the exterior Neumann
solution. Theorems B and C rigorously exclude the protruding hulls for
every ellipse at low frequency, and for near-circular ellipses through
\(ka=1\). The criterion below, and its floating-point verification,
extend the evidence to ellipses of moderate size and eccentricity, where
no proof is available.


[Experiment 42](analytic-hulls.md) showed that one wave leaves only
finitely many protruding hulls for a planar hard reference with analytic
boundary. Here we give a criterion, using **one wave only**, that excludes
all of them. It consists of finitely many pointwise nondegeneracy
conditions on the reference field, each expected to hold generically.
The criterion is then checked for 24 hard ellipses: three sizes, two
aspect ratios, and four incidence angles including both symmetric ones.
**The criterion is a theorem. Its verification for the ellipses is floating
point, not a certificate.**

## Reduction

Let \(D\subset\mathbb R^2\) be hard with analytic boundary, \(u\) its total
field for one \(k,d\), and \(B_{R_0}\) a ball containing every matching
rival ([hard-support.md](hard-support.md)).

* *A protruding hull is a cell bounded by Neumann arcs.* By experiment 42
  the protrusion \(\Omega\) is open and bounded, and
  \(\partial\Omega\cap E_D\) consists of exposed rival walls. On those walls
  \(\nu\cdot\nabla\Re u=\nu\cdot\nabla\Im u=0\), so they are *common gradient
  lines*. The boundary \(\partial D\) is a common gradient line too, since
  both gradients are tangent to it.
* *Uniqueness of continuation.* At a point where \(\nabla u\neq0\), at most
  one of the two real gradients vanishes. A Neumann arc through that point
  is then the unique integral curve of the nonzero gradient. Hence:
  - **Junctions.** An exterior Neumann arc can leave \(\partial D\) only at
    a point where \(\nabla u=0\), that is, at a zero of \(\partial_su\) on
    \(\partial D\). Otherwise the unique common gradient line through the
    point is \(\partial D\) itself.
  - **Corners.** Two Neumann arcs can meet at an angle only where
    \(\nabla u=0\).
* *Islands contain interior critical points.* Let \(\Gamma\subset E_D\) be a
  closed component of \(\partial\Omega\). Then \(\Re u|_\Gamma\) attains its
  maximum at some \(p\). There the tangential derivative is zero by
  maximality and the normal derivative by Neumann, so \(\nabla\Re u(p)=0\).
  (\(\Re u\) cannot be constant on \(\Gamma\): zero Cauchy data plus unique
  continuation would force \(\Re u\equiv0\), contradicting the plane wave
  at infinity.)
* *Local test at such \(p\).* Suppose \(\nabla\Im u(p)\neq0\), and put
  \(t=\nabla\Im u(p)/|\nabla\Im u(p)|\) and \(n=t^\perp\). Near \(p\), the
  curve \(\Gamma\) is the integral curve \(\gamma\) of \(\nabla\Im u\) through
  \(p\). On it, \(g(s)=n(s)\cdot\nabla\Re u(\gamma(s))\) satisfies
  \(g(0)=0\) and \(g'(0)=n^{T}\,\mathrm{Hess}(\Re u)(p)\,t=:\tau(p)\).
  If \(\tau(p)\neq0\), then \(\gamma\) is not a Neumann arc for \(\Re u\)
  near \(p\).

> **Criterion (asymmetric).** If **(S1)** \(\partial_su\neq0\) everywhere on
> \(\partial D\), and **(S2)** every critical point \(p\) of \(\Re u\) in
> \(B_{R_0}\setminus\overline D\) has \(\nabla\Im u(p)\neq0\) and
> \(\tau(p)\neq0\), then no hard rival protrudes from \(\overline D\).
> By (S1) there are no junctions, so every component of
> \(\partial\Omega\cap E_D\) is closed. By the island argument it passes
> through an interior critical point of \(\Re u\), and (S2) forbids that.

> **Criterion (incidence along a symmetry axis).** Here \(\partial_su\)
> vanishes at the two axis points \(p_\pm\), and the exterior axis rays are
> Neumann arcs. It suffices that:
> * **(S1')** \(\partial_su\neq0\) on \(\partial D\setminus\{p_\pm\}\), and
>   \(\nabla u\neq0\) along both exterior axis rays;
> * **(S1'')** at \(p_\pm\) the Hessians \(A=\mathrm{Hess}\,\Re u\) and
>   \(B=\mathrm{Hess}\,\Im u\), which are diagonal in the (axis, tangent)
>   frame by symmetry, satisfy \(a_1b_2-a_2b_1\neq0\);
> * **(S2)** at all **off-axis** critical points of \(\Re u\).
>
> By (S1'') the leading term of \(H\) at \(p_\pm\) is a nonzero multiple of
> \(v_1v_2\), so by the Morse lemma \(Z_H\) near \(p_\pm\) is exactly the axis
> and \(\partial D\). Hence the only Neumann arc leaving \(\partial D\) is an
> axis ray. By (S1') that ray contains no point with \(\nabla u=0\), so it
> cannot turn and runs to infinity. So it bounds no cell. An island
> through an axis critical point would contain the whole unbounded ray,
> which is impossible. Off-axis islands are excluded by (S2).

The criterion uses only the one measured wave and the reference.
(S1) and (S2) are open conditions, and each failure costs one extra real
equation. So for a one-parameter family, such as the incidence angle,
failures should be isolated. That genericity is not proved here.

## Verification for ellipses (`ellipse_criterion.py`)

* **Solver.** Method of fundamental solutions, with sources on an inner
  confocal ellipse. On the disk it matches the series to \(1.5\cdot10^{-14}\).
  On ellipses the Neumann residual falls from \(10^{-5}\) to \(10^{-12}\) as
  sources go from 40 to 90, and field values agree to all digits shown.
* **Enclosure.** \(R_0\) comes from the tilted-line enclosure with a
  sampled gradient bound \(|\nabla u^s|\le k\delta\), \(\delta<0.6\), on a
  circle. Its decay beyond the circle is assumed, not proved.
* **Critical points.** Grid seeds at spacing \(h=0.05\), then Newton.
  Points within 0.1% of \(\partial D\) are excluded: boundary critical
  points have \(\tau=0\) automatically and are covered by (S1).

\(k=1\), semi-axes \((a,b)\), incidence angle measured from the major axis:

| \(a\) | \(b\) | angle | \(R_0\) | crit. pts (off-axis) | min \(\lvert\nabla\Im u\rvert\) | min \(\lvert\tau\rvert\) | (S1)/(S1') margin | verdict |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | 0.5 | 30 | 2.2 | 1 | 1.04 | 0.448 | 0.032 | excluded |
| 1 | 0.5 | 60 | 2.4 | 1 | 1.29 | 0.880 | 0.041 | excluded |
| 1 | 0.8 | 30 | 2.3 | 1 | 0.99 | 0.516 | 0.020 | excluded |
| 1 | 0.8 | 60 | 2.4 | 1 | 0.97 | 0.426 | 0.022 | excluded |
| 2 | 1 | 30 | 3.6 | 7 | 0.63 | 0.067 | 0.073 | excluded |
| 2 | 1 | 60 | 6.8 | 13 | 0.44 | 6.6e-3 | 0.078 | excluded |
| 2 | 1.6 | 30 | 5.5 | 8 | 0.064 | 0.127 | 0.025 | excluded |
| 2 | 1.6 | 60 | 6.8 | 17 | 0.75 | 3.0e-3 | 0.023 | excluded |
| 3 | 1.5 | 30 | 7.4 | 12 | 0.67 | 0.016 | 0.074 | excluded |
| 3 | 1.5 | 60 | 15.0 | 53 | 0.56 | 1.3e-3 | 0.037 | excluded |
| 3 | 2.4 | 30 | 12.4 | 36 | 0.55 | 6.3e-4 | 0.018 | excluded |
| 3 | 2.4 | 60 | 15.6 | 58 | 0.53 | 2.9e-4 | 0.013 | excluded |
| 1 | 0.5 | 0 | 2.1 | 0 | – | – | \(2.6\cdot10^{-3}\) | excluded |
| 1 | 0.5 | 90 | 3.1 | 0 | – | – | \(3.3\cdot10^{-4}\) | excluded |
| 1 | 0.8 | 0 | 2.2 | 0 | – | – | \(1.3\cdot10^{-3}\) | excluded |
| 1 | 0.8 | 90 | 2.5 | 2 | 0.92 | 0.392 | \(7.2\cdot10^{-4}\) | excluded |
| 2 | 1 | 0 | 3.2 | 2 | 1.10 | 0.157 | \(3.1\cdot10^{-3}\) | excluded |
| 2 | 1 | 90 | 8.6 | 12 | 0.65 | 0.097 | \(3.1\cdot10^{-4}\) | excluded |
| 2 | 1.6 | 0 | 4.8 | 6 | 0.83 | 0.133 | \(1.4\cdot10^{-3}\) | excluded |
| 2 | 1.6 | 90 | 7.5 | 16 | 0.69 | 0.101 | \(6.5\cdot10^{-4}\) | excluded |
| 3 | 1.5 | 0 | 4.9 | 4 | 1.13 | 1.4e-3 | \(3.0\cdot10^{-3}\) | excluded |
| 3 | 1.5 | 90 | 18.0 | 60 | 0.54 | 0.021 | \(2.8\cdot10^{-4}\) | excluded |
| 3 | 2.4 | 0 | 10.6 | 22 | 0.68 | 0.055 | \(1.3\cdot10^{-3}\) | excluded |
| 3 | 2.4 | 90 | 17.4 | 65 | 0.57 | 0.023 | \(6.0\cdot10^{-4}\) | excluded |

For symmetric cases the margin column is \(\min|\nabla u|\) on the axis
rays (out to radius 60). For the remaining parts of (S1'), the minimum
of \(|\partial_su|\) away from \(p_\pm\) is 0.017–0.33, and the relative
Morse coefficient of (S1'') at \(p_\pm\) is 0.36–1.34, in all twelve
symmetric cases. The off-diagonal Hessian entries at \(p_\pm\) are below
\(1.5\cdot10^{-14}\), as symmetry requires. That is an independent check
on the solver.

**Completeness check.** Halving the seed spacing to \(h=0.025\) finds
exactly the same critical points in the four hardest cases, with the
same margins:

| case | count at \(h=0.05\) | count at \(h=0.025\) | min \(\lvert\tau\rvert\) | min \(\lvert\nabla\Im u\rvert\) |
| --- | ---: | ---: | ---: | ---: |
| (2, 1.6, 60°) | 17 | 17 | 3.0e-3 | 0.75 |
| (3, 2.4, 60°) | 58 | 58 | 2.9e-4 | 0.53 |
| (3, 1.5, 60°) | 53 | 53 | 1.3e-3 | 0.56 |
| (3, 1.5, 90°), off-axis | 60 | 60 | 0.021 | 0.54 |

## What worked and what failed

**Worked:** the protruding half of the problem for analytic planar
references reduces to finitely many pointwise checks, using the single
wave. For all 24 ellipses tested every check passes, so one wave excludes
every protruding hard rival (in floating point). This includes rivals of
unknown shape, size and topology, and incidence off the axes, where no
symmetry helps.

**What failed / limits:**

* A first run flagged \(\tau\approx10^{-17}\) at many points. They were
  critical points **on** \(\partial D\), where \(\tau=0\) is forced by the
  Neumann condition. Excluding them, as the reduction allows, removed
  every failure.
* The smallest \(\tau\) margins, around \(3\cdot10^{-4}\) for the largest
  ellipses at 60°, are relative values well above solver error (about
  \(10^{-12}\)) but not certified.
* Certification would need: interval enclosures of the MFS field together
  with an a posteriori bound for the true field; a rigorous enumeration
  of the critical points in \(B_{R_0}\), by interval Newton on boxes; and a
  proof of the enclosure radius.
* The criterion is sufficient, not necessary.
* **Inward rivals are untouched.** For ellipses they are the remaining
  half of one-wave uniqueness, as in experiment 38.
