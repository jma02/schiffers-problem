# Two prescribed soft waves globally identify a residual set of references

**Fixed experiment.** In \(N\ge3\) fix \(k>0\) and **any two nonparallel
incident directions in advance**. In the \(C^2\) topology on admissible
embedded boundaries, a residual set of sound-soft references is uniquely
determined by these two full patterns **against every admissible rival**.
The word "residual" modifies the *reference only*: possible rivals are
not restricted to a residual subset or a finite parameter model.
The conclusion is local in every \(C^2\) embedding chart, with any
component structure. It is stronger than the density in
[the azimuth argument](prescribed-azimuth.md).

**Variants.** In \(N=2\) with Dirichlet, fixing \(d_0\), the same residual
conclusion holds for all but countably many choices of \(d_1\) in a given
chart. For Neumann in any dimension, fix \(N-1\) linearly independent
initial directions. For almost every additional direction (also a
residual set of such directions), the resulting *one common design*
globally identifies a residual set of references in a given chart.
No almost-everywhere assertion about directions is being substituted for
"any two nonparallel" in the first assertion.

## 1. Compactify the *competitors* without introducing invisible limits

The \(C^2\) unit ball is not compact in \(C^2\). For integers \(L\ge2\)
use instead real defining functions on the cube \(Q_L=[-L,L]^N\) with
\[
 \|f\|_{C^1}\le L,\quad {\rm Lip}(\nabla f)\le L,\quad
 f\ge 1/L\ \text{within }1/L\text{ of }\partial Q_L,\qquad
 |\nabla f|\ge 1/L\ \text{where }|f|<1/L.
\]
These conditions are closed in \(C^1\), including the last: at a point
with strict \(|f|<1/L\) the same strict inequality eventually holds
along any convergent sequence. Arzela-Ascoli gives compactness in
\(C^1\). Let \(D_f=\{x\in Q_L:f(x)<0\}\). Its zero level is a compact
\(C^{1,1}\) hypersurface if nonempty. Restrict to nonempty \(D_f\)
with connected exterior. This is still closed in this compact family:
near any nonempty zero surface choose a smooth transverse vector field.
Its flow supplies a collar in which nearby zero surfaces are small
\(C^1\) graphs by implicit differentiation. Outside a smaller collar
there are no new zeros by uniform convergence. Translating the graph
heights in the flow coordinate with a cutoff gives ambient diffeomorphisms
converging in \(C^1\) to the identity, preserving signs and connectedness
of the exterior. If the limit has no zeros, the function is strictly
positive everywhere (positive at the edge), so nearby functions have no
zeros either. The discarded empty obstacle is distinguished by any one
plane wave. Call the resulting compact family \(K_L\).

Every physical \(C^2\) obstacle is represented in some \(K_L\): use
signed distance in a thin tubular neighborhood, smoothly saturated to
positive and negative constants on the two sides. Choose \(L\) large
enough for the bounds and for the small-value band to be inside the
unsaturated part. Thus no common curvature, size or reach bound is
being imposed on competitors. The closure of a stratum may contain
\(C^{1,1}\), not \(C^2\), rivals; this loss of regularity matters.

The maps \(f\mapsto\overline{D_f}\) in Hausdorff distance and
\(f\mapsto A_{D_f}\) for finitely many fixed incidences are continuous
on \(K_L\). For the latter, pull the exterior problem truncated on a
fixed enclosing sphere back by the preceding diffeomorphisms. They are
the identity near the sphere, the matrix coefficients converge in
\(L^\infty\), the incident forcing on the sphere is fixed, and the exact
outgoing variational problem is invertible. The pulled-back \(H^1\)
solutions converge; their traces on the sphere give convergent far fields.
This holds for Dirichlet and Neumann. The same continuity holds on the
reference embedding chart (there even in the stronger \(C^2\) topology).

## 2. A closed witness of nonuniqueness in each compact stratum

For each \(L,s\) let \(B_{L,s}\) consist of references \(D\) for which
some \(f\in K_L\) has all measured patterns equal and
\({\rm dist}_H(\bar D,\overline{D_f})\ge1/s\). This is closed *relative
to the admissible reference chart*: for a convergent sequence of
references take a convergent subsequence of their competitor functions
in \(K_L\) and pass both conditions to the limit. Distinct regular open
obstacles have distinct closures, so every genuine collision belongs
to at least one such set.

To prove all these closed sets nowhere dense we must find a dense set
of references distinguishable even against the **limit competitors**.
It would be wrong simply to say that the projection of a meagre relation
is meagre, or to take a limit of uniquely distinguishable pairs.

## 3. Supply that density at the prescribed frequencies and angles

- **Dirichlet, \(N\ge3\).** The rational-witness and finite-bad-directions
  proof in [two-soft-waves.md](two-soft-waves.md) works unchanged with
  \(C^{1,1}\) competitors: compact collars exist; solutions have zero
  continuous trace and are locally \(H^1\) up to the boundary; truncation
  gives \(H^1_0\) on the discrepancy. Alternatively the volume of the
  filled outer \(\epsilon\)-collar tends to the obstacle volume even
  without smooth normal coordinates: every point of the connected
  exterior has a path to infinity with positive clearance, hence lies
  outside that filled collar for sufficiently small \(\epsilon\).
  Thus for each first datum there are only countably many bad second
  directions even in this enlarged class. [Rotating the reference about
  the first wave](prescribed-azimuth.md) now produces, arbitrarily close
  to **any** admissible reference, one distinguishable from all \(K_L\)
  at the given fixed pair. No \(B_{L,s}\) contains an open set.
- **Dirichlet, \(N=2\).** Pick a countable dense set of references in the
  chosen separable \(C^2\) embedding chart. Fix \(d_0\) and avoid the
  countable union of their countable bad sets for \(d_1\), again for the
  enlarged rival class. Each reference in this dense set then works for
  the *same* design. Unlike \(N\ge3\), rotations fixing \(d_0\) supply
  no latitude freedom to remove the exception on \(d_1\).
- **Neumann.** Choose the dense sequence of references inside the
  [residual no-analytic-patch class](prescribed-generic.md). For each,
  [the normal-probe argument](outer-recovery.md) gives a null, meagre
  set of bad final directions outside which every matching obstacle is
  contained in that reference. That reference must also be contained in
  every rival by the exposed-patch argument. These two comparisons work
  for \(C^{1,1}\) *rivals*: an exposed patch is \(C^1\), normal traces
  are continuous by boundary \(W^{2,p}\) regularity, the fixed exterior
  fields are analytic, and the regular-zero or tangent-flow argument
  needs only that patch's \(C^1\) regularity. On the reference wall we
  still have the original \(C^2\) regularity and no analytic subpatch.
  Avoid the countable union of the final-direction exceptions of the
  dense references. This one design works on the chosen dense set.

In each case the complement of \(\bigcup_{L,s}B_{L,s}\) is a dense
\(G_\delta\) of references having no rival in any \(K_L\). In particular
each of these references is identified against every admissible obstacle.
This does not prove all \(B_{L,s}\) are empty. Bad references could lie
in a thin nonempty exceptional set, even for two prescribed soft waves.

## Topology stress test

Bounded embeddings or defining functions need not have compact closure
in the nominal \(C^2\) topology. On a graph patch,
\(f_n(x)=1+n^{-2}\cos(nx)\) has bounded \(C^2\) norm and converges in
\(C^1\), while its Hessians have no uniformly convergent subsequence
(their oscillations of height two occur on arbitrarily short intervals).
Smooth profiles may also converge with uniformly bounded Hessians to
\(C^{1,1}\setminus C^2\): locally \(x\sqrt{x^2+n^{-2}}\to x|x|\)
in \(C^1\) with uniformly bounded second derivatives. This is why the
closed witness argument had to check scattering, comparison, and
density **for the weaker limit class** instead of assuming compactness.

**Worked:** a countable union of compact competitor tests upgrades
fixed-design density to global uniqueness for residual *references*,
not just for pairs restricted to a typical class. **What failed:** the
exceptional references are not known to be absent, and no Baire or
compactness argument here supplies global injectivity for one prescribed
plane wave.
