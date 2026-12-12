# Recognizing a terminal filling from its own wall pressures

Fix the full calibrated far field of one traveling plane at \(k>0\) in the plane. Suppose a chamber search has selected the unbounded nonzero chamber and finitely many bounded chambers, with their continued complex fields. Let their regularized union be \(E\), with proposed material \(K=\mathbb R^2\setminus E\). Assume \(K\) is admissible and its components \(K_1,\ldots,K_p\) are closed Jordan solids. Assume the chamber fields have locally \(H^1\) zero extensions with zero boundary trace, combine to \(T\), and transmit on a spanning tree of entrance patches. Thus \(T\) has the measured field near infinity. These hypotheses concern the selected fields and geometry, before any forward check for \(K\).

The existing planar interface-forest theorem decides the remaining transmission by at most \(p-1\) open-face comparisons. In particular it already settles a connected terminal material when the interface geometry passes. Here the comparisons for disconnected material can instead be settled by **regularity of conormals on the proposed material itself**. A different exception is allowed for each real quadrature. [Planar interface-forest theorem](../../finite-list/finite_list.tex) · [Analytic interfaces and polar remainders](../analytic-interfaces-and-polar-remainders-at-a-first-crossing.md)

## A direct boundary integral in any dimension

First, even without a finite interface graph, there is an exact check when the selected chamber fields give the complex conormal \(q\) on surface-almost every point of the proposed \(C^2\) material wall. Keep the entrance and dense-union assumptions, now in \(\mathbb R^n\), \(n\ge2\). Use the normal from material into fluid. Require \(q\in L^2(\partial K)\), as any actual native conormal must be. With \(c_{n,k}\) the far-field constant of the outgoing fundamental solution of \(-\Delta-k^2\), put
\[
 F_*(\omega)=-c_{n,k}\int_{\partial K} e^{-ik\omega\cdot y}q(y)\,dS_y .
\]
The terminal state realizes \(K\) if and only if \(\|F_*-F\|_{L^2(O)}=0\) on any one prescribed nonempty open receiver aperture \(O\). This is direct integration of known boundary values, at interior Dirichlet resonances as well. Necessity is the zero-extension Green formula. For sufficiency form the incident plane minus the outgoing single layer with the given density. This potential is a single-valued Helmholtz field on the entire proposed exterior \(E\). Equality of the analytic far patterns on \(O\) gives equality everywhere, and Rellich identifies the potential with the recorded field in the far chamber. Across every certified entrance the neighboring recorded germ must then equal this same potential, by uniqueness of continuation. Following the entrance tree gives agreement in all chamber interiors, hence almost everywhere in \(E\) when the intervening zero set has zero volume. More generally density suffices on any part where the assembled terminal field is continuous. The standing zero-trace energy hypothesis now gives the Dirichlet condition for the potential on \(\partial K\). Exterior uniqueness proves realization. Use the zero-volume condition explicitly if the provisional state is known only in the Sobolev sense. A genuine Helmholtz field has a zero set of zero volume, so failure of that condition already rejects a proposed exhaustive nonzero-chamber state. [Single-layer formula for native component patterns](../removing-components-from-the-unrestricted-one-wave-list.md)

The entrance propagation in this converse is essential. A source on a trial wall reproducing a given far field otherwise need not have a zero-trace total on that wall. Once dense exhaustive chambers and their transmitting entrances have been certified, an equivalent source confined to the proposed material provides the missing global determination. The measured conormal supplies a specific density, avoiding a source-range inversion.

## A component test for exact realization

Use the finite internal graph from that theorem. Away from locally finite isolated points it has regular analytic open edges of joint zeros. At interior vertices the arms continue in analytic pairs with opposite tangents, with distinct tangent lines for distinct pairs. For the material test assume that near each tested material wall the finitely many incident ends land at individual points as ordinary arcs. In particular at a wall point with just one nontransmitting arm, a small fluid half-neighborhood slit by that arm has two connected sides, each abutting a nonempty open subarc of the wall. Transverse regular landings suffice. No graph reaches infinity. At a true analytic material wall the native field extends through it. The analytic nodal branches of a scalar quadrature give this landing structure for the one-dimensional joint zeros. The wall is itself one scalar branch and all other scalar branch tangents there are distinct.

For a real quadrature \(t=\Re(e^{-i\gamma}T)\), obtain \(q_j=\partial_\nu t\) from the adjoining chamber fields along the open arcs of \(\partial K_j\) between the finitely many graph marks, always with \(\nu\) pointing into the fluid. On an analytic material component say that the trace passes if **one real-analytic function on the whole wall** has these values. For \(q_j\) integrable in a regular analytic periodic parametrization, this is equivalent to
\[
                  |\widehat q_j(m)|\le C_j e^{-\delta_j |m|}
                 \quad(m\in\mathbb Z)
                 \quad\hbox{for some }\delta_j>0,\ C_j<\infty .
\]
Indeed an analytic periodic function extends holomorphically to a uniform strip by compactness. Conversely the series with these bounds converges holomorphically on a smaller strip and agrees almost everywhere with the measured trace, hence throughout each ordinary open wall arc. Values assigned at individual marks play no role.

* If \(p-1\) analytic material components pass for \(t\), then \(t\) satisfies \((\Delta+k^2)t=0\) throughout \(E\). The one untested component may have a \(C^2\) wall.
* If a specified terminal state realizes the column with these fields, every quadrature passes on every analytic material component, by analytic Dirichlet boundary regularity. In particular one failure rejects that state. When all walls are analytic, a quadrature failing to solve in \(E\) must fail the component test on at least two distinct walls.
* Apply sufficiency separately to the real and imaginary quadratures, allowing different exceptional components. If both pass the stated test, \(T\) is the physical total for \(K\). It has the required Dirichlet trace and the original incident plane and outgoing field near infinity, so exterior uniqueness gives the exact column. When the chambers were compulsory for this geometry, rejection of their state rejects the candidate itself.

Here the conormal is obtained from the retained fields. No shell eigenspace or hypothetical forward total of \(K\) enters the test.

For the proof, call an open graph edge defective for \(t\) if its two outward conormals fail to cancel. By analytic Dirichlet regularity their sum is analytic on the edge, so the support of the weak defect contains its whole open edge in that case. The transmitting entrances join all chamber interiors through neighborhoods where the defect vanishes. After the filled material components are collapsed to vertices on the sphere, the defective edges form a forest. Indeed a cycle would separate two nonempty open sets meeting chamber interiors, which the entrance paths join in its complement. Isolated points and interior vertices cannot support an \(H^{-1}_{\rm loc}\) defect alone in two dimensions.

A defective tree cannot end at an interior vertex. Split a small disk along the whole analytic zero branch through its only defective arm. On both sides the assembled field is free, and its zero trace on that analytic branch gives analytic extensions. On the opposite, already transmitting arm the extensions agree, hence they agree across the whole branch. This is the interior-leaf argument of the existing theorem.

Now suppose a defective tree ends at a tested material component. There is exactly one incident defective edge there. Let \(x\) be its endpoint. The passing \(q_j\) and zero trace are analytic Cauchy data on the analytic material wall near \(x\). Cauchy–Kowalevski gives a single local Helmholtz solution \(H\) with these data. All other internal edges transmit for this quadrature. On each side of the remaining slit, \(t-H\) solves Helmholtz with zero Cauchy data on an open part of that side's material subarc. Boundary uniqueness there and interior continuation give \(t=H\) on each entire local side. Thus the edge transmits near \(x\), contradicting its designation. A nonempty finite tree with an edge has two distinct leaves. With at most one untested material component no such tree exists. The remaining point defects vanish by zero capacity. This proves the component test. [Analytic elliptic regularity](https://doi.org/10.1002/cpa.3160100204)

## An angle obstruction at a single unchecked junction

There is a more local result when the zero arms have yet to be paired into complete analytic branches. Suppose a finite-energy real or complex Helmholtz field solves in a small planar disk slit along a single regular analytic half-arc from its center and has zero trace on both banks. Other already transmitted zero arms in the slit disk have regular \(C^\infty\) one-sided parametrizations up to the center. Write \(\beta_j\in(0,2\pi)\) for their ordered tangent angles measured from the slit. A nonremovable slit requires a **single positive odd integer** \(M\) with
\[
                         M\beta_j/(2\pi)\in\mathbb Z
                         \qquad\text{for every }j .                    \tag{1}
\]
In particular one opposite tangent arm suffices to transmit the slit. So do two arms whose tangent directions are opposite to each other, even without a known analytic curve joining them. This conclusion applies to each scalar phase vanishing on those arms.

To see this write the slit as \(x=f([0,\epsilon))\) in a complex coordinate, with \(f\) biholomorphic, and use \(x=f(z^2)\) on an upper half-disk. The lifted field \(V\) solves
\[
             \Delta_z V+4k^2 |z|^2|f'(z^2)|^2V=0
\]
with zero trace on the diameter. The Dirichlet integral is conformally invariant. The angular Poincaré inequality on each semicircle, using zero endpoint traces for almost every radius, also gives local \(L^2\) control up to the origin. The isolated point has zero capacity in the energy formulation. Analytic Dirichlet boundary regularity now gives an analytic germ on a full neighborhood of zero. The displayed coefficient is even in \(z\), so both \(V_e=(V(z)+V(-z))/2\) and \(V_o=(V(z)-V(-z))/2\) obey the same equation. If \(V_o\ne0\), its leading homogeneous polynomial has odd degree \(M\), is harmonic and vanishes on the real axis. It is therefore \(c|z|^M\sin(M\arg z)\) with \(c\ne0\).

Along a given arm the lifted parametrization is \(z=s\,a(s^2)\), \(s>0\), with \(a\) smooth up to zero and \(\arg a(0)=\beta_j/2\). This follows by composing the regular spatial parametrization with \(f^{-1}\), dividing out its parameter and taking a local smooth square root. Extend \(a(s^2)\) evenly. The composition of \(V_e\) with this parametrization has only even Taylor orders and that of \(V_o\) only odd orders. Their sum vanishes for \(s>0\), so each odd coefficient vanishes. Its degree-\(M\) coefficient gives (1). If no such \(M\) exists, \(V\) is even. It descends to a single solution on the punctured physical disk, including across the open slit since the two analytic determinations agree. Finite energy and zero point capacity remove the center.

For straight rays (1) is sharp even with two independent quadratures of a local Helmholtz field. Given such an odd \(M\), take the real and imaginary parts to be
\[
 J_{M/2}(kr)\sin(M\theta/2),\qquad
 J_{3M/2}(kr)\sin(3M\theta/2).
\]
Both have finite energy, zero traces on the slit banks and on all the specified rays. Their half-integer radial leading orders forbid ordinary analytic continuation through the tip. For instance \(M=3\) allows two transmitting arms at \(2\pi/3\) and \(4\pi/3\) with a genuine jump remaining on the slit. This local control imposes no incident condition at infinity.

The test recognizes or rejects a fully specified terminal state. It neither supplies such chamber data for every outer wall nor excludes an analytic buried geometry whose conormals satisfy the test. The arbitrary-frequency calibrated pair remains open.
