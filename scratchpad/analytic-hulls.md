# Analytic hard references: one wave leaves finitely many hulls

**Theorem.** Let \(D\subset\mathbb R^2\) be a nonempty admissible sound-hard
obstacle whose boundary is real analytic. Fix any \(k>0\) and direction \(d\).

1. **Finite hulls.** As \(D'\) ranges over *all* admissible hard
   obstacles with the same far field for \(d\), the filled pair hull
   \(\mathcal H(D,D')=\mathbb R^2\setminus G(D,D')\) takes only finitely
   many values. Here \(G\) is the unbounded component of
   \(\mathbb R^2\setminus(\overline D\cup\overline{D'})\). In particular,
   only finitely many matching rivals contain \(D\).
2. **One more wave, finitely many exceptions.** There is a finite set
   \(B\subset S^1\) such that for every \(e\notin B\), no hard obstacle
   matching the patterns for both \(d\) and \(e\) protrudes from
   \(\overline D\).

The rival is unrestricted: any size, topology, and boundary regularity
allowed by the PDF. The finite lists depend on \(D,k,d\).

In comparison, [outer recovery](outer-recovery.md) gets the same
conclusion as (2) for **every** reference, but with a measure-zero, meagre
exceptional set of second directions instead of a finite one. Part (1),
a finite outward structure after a **single** wave, has no counterpart
there. The inward alternative, a rival strictly inside \(D\), is not
addressed. That is the open part for analytic references, as in
[experiment 38](low-frequency-identification.md).

## Proof of (1)

*Step 1: the field and the detector continue across \(\partial D\).* The
total field \(u\) has zero Neumann data on the analytic curve
\(\partial D\). By analytic regularity up to the boundary (Morrey–Nirenberg)
and Cauchy–Kovalevskaya, \(u\) extends as a real-analytic Helmholtz
solution to an open set \(U\supset\overline{E_D}\cap\overline{B_R}\).
Hence \(H=\det(\nabla\Re u,\nabla\Im u)\) is real analytic on \(U\). It is
not identically zero ([detector](two-hard-waves-2d.md), by outgoing
interference).

*Step 2: a uniform enclosure.* By the tilted supporting lines of
[hard-support.md](hard-support.md), every matching rival lies in a fixed
ball \(B_{R_0}\). Take \(R>R_0\).

*Step 3: finitely many cells.* Let \(Z=\{H=0\}\) and
\(V=(B_R\setminus\overline D)\setminus Z\). This set is semianalytic and
relatively compact in \(U\), because \(\partial D\) is an analytic curve.
By Łojasiewicz's structure theorem it has **finitely many** connected
components \(V_1,\dots,V_M\).

*Step 4: the protrusion is a union of cells.* Fix a rival \(D'\) and put
\(\Omega=E_D\cap\operatorname{int}\mathcal H\), the part of the hull
outside \(D\). It is open and contained in \(B_{R_0}\). A point of
\(\partial\Omega\cap E_D\) lies on \(\partial G\setminus\partial D\), hence
on an exposed \(C^2\) wall of \(D'\). There the fields agree from \(G\)
and satisfy Neumann, so both \(\nabla\Re u\) and \(\nabla\Im u\) are tangent
to the wall and \(H=0\). Thus \(\partial\Omega\cap E_D\subset Z\), and
\(\Omega\cap V\) is relatively open and closed in \(V\). So
\(\Omega\cap V=\bigcup_{i\in I}V_i\) for some \(I\subset\{1,\dots,M\}\).

\(\Omega\) is regular open: \(\operatorname{int}\mathcal H\) is the
interior of a closed set, \(E_D\) has \(C^2\) boundary, and an intersection
of regular open sets is regular open. Also \(Z\) has empty interior. So
\(\Omega=\operatorname{int}\overline{\bigcup_{i\in I}V_i}\) is determined
by \(I\).

Finally, \(G=E_D\setminus\overline\Omega\). Indeed every point of
\(\partial G\cap E_D\) lies on an exposed wall whose other side lies in
\(D'\subset\operatorname{int}\mathcal H\), so it is in \(\overline\Omega\).
Hence the hull is determined by \(I\). There are at most \(2^M\) hulls.
If \(D\subset D'\), then \(G=E_{D'}\) and \(D'=\mathbb R^2\setminus\overline G\),
which proves the last claim of (1). \(\square\)

## Proof of (2)

Fix one of the finitely many hulls with \(\Omega\neq\emptyset\), and let
\(W=\partial\Omega\cap E_D\). This set is nonempty, since \(\Omega\) is a
nonempty bounded open subset of the connected unbounded \(E_D\). It
contains a \(C^2\) arc \(\gamma\) of an exposed wall. Any rival with this
hull that also matches the second direction \(e\) makes \(\gamma\) Neumann
for \(u_D(\cdot,e)\), by the same comparison argument with \(G\) unchanged.

The map \(e\mapsto\partial_\nu u_D(x,e)\) is real analytic on \(S^1\) for
each \(x\in\gamma\). If the set of such \(e\) were infinite, it would
accumulate, and \(\gamma\) would be Neumann for **every** incidence. That
is impossible:

* Fix \(z\in G\). The point source \(\Phi(\cdot,z)\) can be approximated
  in \(C^1\) on a neighbourhood of \(\overline D\cup\overline\gamma\) by
  finite Fourier–Bessel sums (Runge; the complement of that
  neighbourhood is connected and contains \(z\)). These sums are
  Herglotz waves, hence superpositions of plane waves.
* By continuity of the exterior Neumann solution operator of \(D\), the
  total point-source field \(\Phi_D(\cdot,z)\) of \(D\) also has zero normal
  derivative on \(\gamma\).
* Let \(z\to p\in\gamma\) from \(G\). The scattered part
  \(\Phi^s_D(x,z)\) is smooth near \((p,p)\in E_D\times E_D\), so its
  normal derivative stays bounded. But at the foot point \(x\) of \(z\)
  on \(\gamma\), \(\partial_\nu\Phi(x,z)\sim1/(2\pi\,\mathrm{dist}(z,\gamma))\to\infty\).
  This is a contradiction.

So each protruding hull has a finite exceptional set \(B_H\). Take
\(B=\bigcup B_H\), together with \(d\) itself if desired. \(\square\)

## In 3D

A Neumann wall surface in \(E_D\) is tangent to \(X=\nabla\Re u\),
\(Y=\nabla\Im u\) and to \([X,Y]\). So it lies in
\(Z_3=\{F=0\}\) with \(F=\det(X,Y,[X,Y])\), and this includes the set where
\(X\wedge Y=0\). If \(F\not\equiv0\), which holds whenever the first
pattern's intensity is not axially symmetric about \(d\)
([frobenius-data.md](frobenius-data.md)), Steps 1–4 apply verbatim. Then
an analytic 3D reference has finitely many hulls after one wave, and the
point-source argument shows that the exceptional second directions form
a proper real-analytic subset of \(S^2\) (closed and null). If
\(F\equiv0\), the argument says nothing; axisymmetric data are the
standard example.

## What worked and what failed

**Worked:** the global form of the exposed-wall constraint. Walls lie in
one fixed analytic set, whose complement has finitely many cells. This
turns the countable/meagre statements of experiments 15 and 22 into
**finite** ones for analytic references. The point-source blow-up then
reduces a second wave to a finite exclusion.

**What failed / limits:**

* The finite count \(M\) is not explicit. For the disk, experiment 39
  suggests that the exterior Neumann arcs bound no cell, so there are no
  protruding hulls at all, but that is not certified.
* Non-analytic references are excluded. \(H\) is only \(C^{0,\alpha}\) at
  \(\partial D\), and \(Z\) could accumulate there.
* Inward rivals, together with the choice among the finitely many hulls
  with a **single** wave, remain the core of Problem 1 for analytic
  references.
