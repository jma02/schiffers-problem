# Countable exposed-patch probes for hard obstacles in any dimension

Fix \(N\ge2,\ k>0\) and **any \(N\) linearly independent initial incident
directions**. Given their full Neumann patterns, a countable family of
boundary patches detects whether some rival protrudes outside a proposed
realization. This does **not** show the entire fiber is countable:
the exposed patch belongs to the rival, and need not determine the rival.
In the plane [a different argument](two-hard-waves-2d.md) does count
the fiber even with just one initial wave.

The attempted extension avoids small intersection angles by enumerating
analytic continuation germs. The incidence rank assumption is used
only for the scalar determinant below.

## 1. A countable cover by exposed patches (all dimensions)

For a fixed tuple of full patterns, the exterior fields are fixed germs
near infinity. Across all their realizations, there are only countably
many possible continued *tuples of fields on rational open balls*
reachable by continuation along a path through their exteriors. More
precisely, use a countable basis of balls with rational centers and
radii. Encode a continuation by a finite chain of such balls with
overlapping consecutive balls, starting from a reference exterior ball
near infinity. On each ball there is **at most one** analytic continuation
of the preceding tuple. Every point inside the connected exterior of a
realization is reachable by such a finite chain (start beyond the size
of that realization and the reference; rational starting balls are also
countable). This statement concerns germs on an entire ball; there may
be uncountably many physical points carrying them.

In each realization's exterior take the \(N\) complex total fields \(u_j\)
and form the real-analytic determinant of the \(N\) real column vectors
\[
 H=\det\left[\Re\left(\frac{\nabla u_j(x)}{ik e^{ikx\cdot d_j}}\right)
          \right]_{j=1}^N .
\]
The columns tend uniformly to the \(d_j\) at infinity, so \(H\not\equiv0\)
in that connected exterior. If the tuple satisfies Neumann on an interior
hypersurface patch, all columns are real tangent vectors there, hence
\(H=0\). The zero germ on such a patch is not identically zero in the
ambient ball, by analytic continuation in the exterior.

For each continued tuple on a rational ball list **countably many local
analytic hypersurface patches**, as follows. For every multiindex
\(\alpha\), cover the regular zero locus of \(D^\alpha H\) by a countable
atlas of connected analytic graph patches and take a countable basis of
smaller relatively open patches in these graphs. This list suffices
even if \(H\) has multiple zeros: whenever a smooth hypersurface patch
lies in \(H=0\), choose a point of *minimum* order \(m\) of \(H\) on that
patch. A derivative of order \(m-1\) vanishes on the whole patch and is
regular at the selected point. Locally its zero set coincides with the
patch, by equal dimensions and the implicit function theorem. Thus the
given patch contains a member of the countable list. Up to taking more
smaller patches, take bounded graph disks or cubes with compact closures
inside their chart.

For each listed geometric patch \(P\) met as a whole open patch of an
obstacle boundary in the fiber, choose **one** such obstacle as a reference
probe. Only countably many probes are selected; choice is for a
mathematical proof, not an algorithm for noisy data. No matching of
normal derivatives on the two sides of \(P\) is presumed in selecting
the probe.

Suppose \(D\) does **not** contain every other realization. Pick one
\(D'\not\subset D\), so after taking an open ball there is genuine
protrusion of \(D'\) outside \(\bar D\). In the connected exterior of
\(D\), the unbounded common exterior is proper and its relative boundary
has a patch of \(\partial D'\) inside \(E_D\) exposed to infinity
([comparison geometry](angular-obstruction.md), step 1).
On this patch, the fields of \(D\) satisfy Neumann. Taking a small rational
ambient ball inside \(E_D\) and working on the patch there gives a listed
\(P\subset\partial D'\cap E_D\), chosen small enough that its closure
is in \(E_D\). A reference probe carrying \(P\) has an open portion of
its interior **outside \(\bar D\)**: take eitherward points on its
interior side near the center of \(P\). In particular it is not contained
in \(D\). This reasoning only proves that some chosen probe is not
contained; it does **not** prove that the probe protrudes at an exposed
patch of \(\partial D\), or that \(D\) itself carries a listed patch.

## 2. Why this probe enumeration alone does not count the fiber

A nested pair with a common exterior field illustrates the quantifier
problem. An outer obstacle carries an exposed patch enumerable using
the *inner* realization's exterior. The inner obstacle need not have
any patch in the exterior of the outer one. Even if many candidates
share a listed open patch, specifying that patch does not generally
specify how a merely \(C^2\) hypersurface closes. There may be unrelated
components or a nonanalytic part hidden inside the probe.

In particular, a countable family of probes such that every nonmaximal
candidate fails to contain at least one probe is *not* a countable cover
by singleton candidates. A local argument for nested pairs alone cannot
be applied to these probes unless one first proves an appropriate
ordering or stratification of the fiber. In \(N>2\) the planar argument
excluding a small protruding arc does not transfer: for two intersecting
planes with a common tangent direction, a Helmholtz plane wave propagating
along their intersection is exactly Neumann on both, at any crossing
angle. Even a homogeneous harmonic polynomial independent of the common
normal directions can evade the planar blow-up test.

**Worked:** a single countable list of fields and analytic patches detects
the presence of an outward alternative for every non-outermost candidate
at once. **What failed:** what is enumerated is *a patch of the rival*, not
the realizing obstacle. Consequently the proposed general countability
and \(N+1\)-wave conclusion are **not established** by this argument.
