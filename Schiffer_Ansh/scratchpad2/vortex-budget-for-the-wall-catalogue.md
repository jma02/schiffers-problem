# A vortex bound for crossings in the one-wave catalogue

Fix a wavenumber, a traveling plane incident wave, and a connected filled planar sound-soft candidate \(K\) with \(C^2\) Jordan boundary that realizes the observed far field. Write \(E=\mathbb R^2\setminus K\), and let \(U\) be its physical total field. Rivals have connected exterior and any finite number of \(C^2\) solid components. All counts refer to this one illumination.

A *definite vortex* is an isolated zero of \(U\) at which two real quadratures have linearly independent leading harmonic polynomials of the same degree. Let \(V\) count them in \(E\). The numerical assertions require a finite upper bound for \(V\). No hypothesis is made on boundary analyticity or nonvanishing of the wall conormal.

Draw the following curves simultaneously.

* Draw every smooth Jordan curve of zeros of \(U\) compactly inside \(E\), including curves whose filled disks overlap.
* For each equal-data candidate \(L\), draw each proper arc of \(\partial L\cap E\) exposed to the unbounded joint exterior of \(K,L\), including its two endpoints on \(\partial K\). Count coincident arcs only once.
* Draw \(\partial K\). Write \(a\) for the number of distinct proper arcs. At an interior meeting point \(p\in E\) of at least two distinct branches, let \(r_p\) be their number, each smooth branch across \(p\) counting once.

Fill each connected component of this drawing by adjoining its bounded complementary faces. Let \(t\) be the number of maximal filled components under inclusion. Then

\[
             a+\sum_{p\in E}(r_p-1)+(t-1)\ \leq\ V.                 \tag{1}
\]

The sum ranges over the indicated meeting points only. This includes branches of mutually incompatible candidates.

## Experiment 1. What a bounded face must contain

The continuous current \(J=\operatorname{Im}(\overline U\nabla U)\) vanishes on \(\partial K\) and remains divergence free after extension by zero in \(K\). Thus the plane has a single-valued stream \(\Psi\) with \(\nabla\Psi=(-J_2,J_1)\). It is constant on \(K\) and on each connected zero curve of \(U\). It cannot be constant on a fluid open set. On a nonzero subball the latter would give a constant phase and globally dependent quadratures by unique continuation, contrary to the traveling incident plane and the decaying scattered field.

Every interior extremum of the stream is a definite vortex. Away from \(U=0\) the local equation \(\operatorname{div}(|U|^{-2}\nabla\Psi)=0\) excludes an extremum. At a zero, choose quadratures with leading orders \(p\le j\), canceling a dependent term of equal order if necessary. Write their harmonic leading terms \(r^pF(\theta),r^jG(\theta)\). Up to a nonzero constant the leading stream displacement is

\[
                  r^{p+j}[F'G-FG']/(p+j).
\]

For \(p<j\) this nonzero angular function has only frequencies \(j-p,j+p\) and changes sign. For \(p=j\), independent real leading sinusoids make the bracket a nonzero constant. This yields a strict extremum and a zero of field degree \(\pm p\). A definite vortex cannot belong to a native zero arc. See also *Annular stream turning vortices* in the second scratchpad.

Choose one point \(o\in\operatorname{int}K\). For each connected component \(C\) of the drawing, the stream has one value on all of \(C\). Every bounded complementary face of \(C\) contains \(o\) or a definite vortex. A face missing \(o\) is in \(E\). For a component disjoint from \(K\) this follows by connectedness of \(K\). For the component containing \(\partial K\), the only nonfluid face is its interior. The stream is constant on the boundary of the bounded fluid face and nonconstant inside, so it attains a different maximum or minimum there.

**Outcome.** This gives a genuine isolated joint zero even when the boundary of the face has corners or multiple intersections. Counting faces separately without accounting for nesting could spend the same vortex repeatedly.

## Experiment 2. Count the entire drawing without reusing vortices

The existing fixed one-wave finiteness theorem gives finitely many candidates. Each entire Jordan curve of zeros gives a candidate by taking its filled disk together with \(K\), discarding \(K\) as a separate component if enclosed. Distinct curves give distinct candidates. Each proper arc stays exposed throughout its component of \(\partial L\cap E\) because consecutive short subarcs have overlapping connected exterior collars disjoint from \(K\). It ends on \(\partial K\) at both ends. At an exposed endpoint same-sided tangency propagates an identical whole wall, and opposite-sided tangency is excluded by the native boundary expansion in an accessible gap. Thus the endpoints are transverse. Every exposed intersection of two nonshared walls is isolated in the compact set of such intersections for those two components, so there are finitely many. The two ends of one arc are distinct because a transverse intersection has only one exterior halfbranch of \(\partial L\). For these pairwise contact statements see the first scratchpad's *Fiber extrema* and *Soft collar nested reduction*.

In \(E\) a nontrivial scalar Helmholtz quadrature has analytic nodal branches with distinct tangents. Two drawn curves sharing a germ coincide up to their ends or are the same closed curve. Distinct branches meet transversely. Finiteness persists at endpoints on the merely \(C^2\) true wall. In the odd reflected conformal chart a nonzero quadrature has first term \(c r^m\sin(m\theta)\) with differentiated expansion. A transverse zero ray has a simple angular zero. On every sufficiently small semicircle the rescaled angular derivative therefore stays strictly signed in a fixed neighborhood of that ray. There is at most one zero there on each semicircle. Two smooth incoming arcs with that tangent coincide near the endpoint. Arcs with different tangents are separated sufficiently near it. This uses only the one-sided boundary expansion and gives a finite planar graph.

Let \(b_C\) be the number of bounded faces of a connected graph component \(C\). Euler's formula, with a dummy vertex on each otherwise vertex-free circle, gives

\[
 b_C-1=\sum_{v\in C}(\deg(v)/2-1),\qquad
 \sum_C(b_C-1)=a+\sum_{p\in E}(r_p-1).                               \tag{2}
\]

A boundary vertex with \(s\) ending arcs has degree \(2+s\), and there are \(2a\) ends in total. An interior intersection has degree \(2r_p\).

Filled hulls of disjoint connected finite planar graphs are disjoint or nested. A proper child hull lies in one bounded face of its parent. Indeed the connected child graph lies in a complementary face of its parent graph, and filling a graph inside a bounded simply connected face stays in the face. Graphs each lying in the other's unbounded face have disjoint filled hulls. Let \(n_C\) count the anchors \(o\) and definite vortices in the hull of \(C\). For finite \(V\), induction over these hulls gives

\[
   \sum_{C'\text{ in the subtree of }C}(b_{C'}-1)\le n_C-1.
\]

For each of the \(b_C\) faces, sum \(n_{C'}-1\) for the immediate children in that face. This is at most the anchor count of that face minus one. With no children this is the bounded-face existence assertion, and with children it follows by disjointness. Summing over the \(t\) maximal hulls spends at most \(1+V\) anchors. Equation (2) gives (1).

**Outcome.** Proper crosscuts and transverse meetings each consume the budget. Enlarging a nested chain need consume none of it.

## Experiment 3. Consequences for physical candidates

Each proper exposed arc determines at most one distinct exposed *whole rival component*. In the disk \(E\cup\{\infty\}\) a proper Jordan crosscut has just one side containing infinity. The unbounded joint exterior cannot cross that arc or \(K\), so the local fluid side is fixed. Two owners agree with \(U\) there on the same side. At the end of a common full-wall germ this gives an equality seed in the connected exterior side of their two same-oriented local graphs. Local contact propagation extends their common wall even if the starting collar is not in their global joint exterior. Open-and-closed propagation identifies the components. Hence the number of distinct *exposed* crossing components is at most \(V\). In particular at most \(V\) connected candidates are incomparable to connected \(K\). Incomparable connected candidates must have an exposed transverse switch since otherwise the joint frontier consists of entire components and gives containment. A rival component shielded inside a bounded pocket of the joint exterior need not itself own an exposed crosscut.

Distinct entire curves that meet do so at two or more points, by Jordan separation and transversality. In a cluster of \(s\) closed curves joined by crossings, insert them in an order meeting an earlier one. Each new curve adds at least two to \(\sum(r_p-1)\), including at previous multiple points. Thus \(s\le1+\lfloor V/2\rfloor\). For \(V\le1\), all optional entire curves have disjoint boundaries, so their filled disks are disjoint or nested.

If \(V=0\), every rival is comparable with \(K\), allowing disconnected rivals. No proper exposed crosscut exists. Each component of the joint frontier must be a whole component of \(\partial K\) or \(\partial L\). Exposure at a single-wall point is open in the wall. At contacts a same-sided tangency propagates a whole wall, an opposite-sided one is impossible, and a transverse switch would give a crosscut. The resulting frontier curves enclose pairwise disjoint filled disks since the unbounded joint exterior approaches all of them. A disk disjoint from \(K\) is bounded by a native zero curve in \(E\) and would contain a definite vortex. Thus there is one disk, containing \(K\). If owned by \(K\), then \(L\subseteq K\). If owned by \(L\), the disk is a full component of \(L\), leaving no room for further disjoint components and giving \(K\subseteq L\). In particular, for an inclusion-minimal connected \(K\) with \(V=0\), the **entire catalogue is a chain of connected enlargements of \(K\)**. Their walls are disjoint by the crossing count and contact propagation.

If \(V=1\) and there is a proper crosscut, it is unique and cannot meet an entire optional curve. The bounded fluid side \(P\) of that crosscut with \(\partial K\) contains the sole vortex. An enclosing disk with boundary disjoint from the base drawing contains all of \(K\), the crosscut and \(P\). A detached optional disk must contain the vortex and its boundary lies in \(P\). Indeed it cannot contain the based drawing, so it lies in one of its complementary faces, and the face containing the vortex is \(P\). The detached disks form one chain and the enclosing disks another above it. Thus even here the upper subfamily is a chain, while a rival that exposes a crossing owns the same unique crossing component. This last conclusion permits additional physically shielded pieces of the rival.

**What the order argument leaves.** At every fixed wavenumber the example in *Isolated two-disk Herglotz fiber* in the second scratchpad has exactly two smooth candidate solids globally, both concentric disks. Its two-mode Herglotz illumination differs from a traveling plane. A single angular partial wave gives the local limitation directly. Take \(U(r,\theta)=R_m(r)e^{im\theta}\) for \(m\ge1\) and a nonzero real Bessel combination \(R_m\) vanishing on a reference circle. Then \(\Psi'(r)=-mR_m(r)^2/r\). There are arbitrarily many nested zero circles and no definite fluid vortices. Multiplication by a constant normalizes its incoming partial wave to that of a regular Herglotz incident mode. Thus the regular wall-switching mechanism alone supplies no contradiction to an isolated nested pair, even though it limits the genuine plane-wave catalogue according to (1).

The earlier chamber-graph bound counts bounded nonzero chambers using the third Dirichlet eigenvalue. The present bound counts native isolated vortices over the whole catalogue. John's experiments 128–131 concern wall clearance, analytic continuation, switching monodromy and the simple-third limiting slit. These separate local obstructions do not force an extra candidate from a strict two-member chain.

## Experiment 4. When the first link of that chain is impossible

Suppose \(V=0\). If the conormal \(q\) of \(U\) on \(\partial K\) has two samples of opposite strict sign of \(\operatorname{Im}(\bar q\,\partial_s q)\), every rival is contained in \(K\). Consequently the unrestricted catalogue is a singleton if \(K\) is inclusion-minimal, or if \(\partial K\) has even one nonanalytic germ. The samples on a \(C^2\) wall can be taken in oriented conformal boundary coordinates. Changing the conormal scale by a positive factor preserves the sign where the physical derivative exists.

Indeed, the comparability theorem leaves only a strictly enclosing connected rival to exclude. Two different nested walls cannot meet, since exposed same-side tangency propagates the entire wall. Thus its annulus with \(K\) has two disjoint compact walls, and \(U\) vanishes on both. The boundary stream constants must be different, since otherwise the nonconstant stream would have an interior extremum. All maxima and minima on the closed annulus must be on the two rims by the absence of definite vortices. Each rim is therefore a whole extremal level, with one fixed sign of stream displacement throughout its side of the annulus. At a regular sample the conormal bracket gives, up to the choice of the same orientation sign at every sample, the coefficient of \(t^3/3\) of the stream displacement in an inward conformal coordinate \(t\). Opposite samples contradict the fixed sign. For the nonanalytic alternative, a strict smaller rival misses all of \(\partial K\), again by contact propagation. A real nontrivial phase of its physical field then vanishes on the entire wall in a fluid neighborhood. A \(C^2\) planar arc on a Helmholtz nodal set is analytic there, including at a critical zero where the distinct real-analytic branches have distinct tangent directions. This contradicts the marked germ.

A single *resolved stationary point* suffices in place of the two signs. At a boundary point take two real quadratures with first odd reflected leading terms \(a r^p\sin p\theta,\ b r^j\sin j\theta\), \(j>p\), canceling the first leading term in the second quadrature. If \(j-p\ge2\) the leading angular stream coefficient is proportional to

\[
 p\cos(p\theta)\sin(j\theta)-j\sin(p\theta)\cos(j\theta).
\]

It is nonzero and orthogonal to the strictly positive function \(\sin\theta\) on \((0,\pi)\) since its two frequencies are \(j-p,j+p\). It has both signs. This contradicts either extremal rim, including at a common conormal zero. The boundary orders exist with first derivative asymptotics under \(C^2\) regularity in a conformal chart. Equivalently, an enclosing rival with \(V=0\) requires the projective conormal map \([\Re q:\Im q]\), continuously resolved across its isolated common zeros, to be locally monotone with nonzero derivative everywhere. The local statement follows for \(j=p+1\) by division by the common tangential factor of order \(p-1\) in the boundary expansions. The differentiated expansions give a nonzero derivative, so the resolved map is a covering of the projective circle. Thus **zero projective degree** alone excludes a strict enlargement. For example it suffices that \(q\) is nowhere zero and is contained in a single closed half-plane through the origin, since its ordinary complex argument then has total change zero. There is no small-frequency requirement on these implications.

For a connected \(K\) invariant under reflection \(S\) about an axis parallel to the incident direction, reflection preserves the incident wave and \(\,U\circ S=U\). Normalize \(\Psi=0\) on \(K\). The current transforms as a vector and its rotation changes orientation, so \(\Psi\circ S=-\Psi\). A strict extremum cannot be fixed by \(S\). Definite vortices thus come in distinct opposite-sign pairs, and \(V\le1\) already gives \(V=0\). Also reflection reverses the boundary orientation, making the conormal bracket odd. It is nonzero somewhere: on any open arc on which \(q\ne0\), identically vanishing bracket would give a constant complex phase of \(q\); the corresponding real quadrature and its conormal would vanish on the arc, contradicting boundary Cauchy uniqueness and the traveling plane. Therefore both bracket signs occur, at every positive \(k\). For \(C^2\) charts use the conformal conormal and a reflected chart with reversed tangential orientation. Under \(V\le1\) all rivals are contained in this symmetric \(K\), and under minimality or a nonanalytic marked germ one obtains uniqueness against all of them.

These conditions have genuine traveling-plane realizations. For example take the smooth radial graph \(\rho(\theta)=1+\epsilon B(\cos\theta)\), where \(0<\epsilon<1/4\) and \(B(t)=e^{-1/t^2}\) for \(t>0\), \(B(t)=0\) otherwise. At each junction the wall agrees with the unit circle on a one-sided arc and departs on the other side, so that germ is nonanalytic. Illuminate along the horizontal symmetry axis. The direction-uniform fixed-shape theorem in the first scratchpad's *Soft exterior pointwise low frequency* proves \(U\ne0\) on the whole physical exterior for all sufficiently small positive \(k\). In particular \(V=0\), giving every hypothesis here. This verifies nonvacuity; small-frequency uniqueness for this example also follows by the earlier methods. The new implication is conditional at *any* fixed frequency and permits nondefinite joint zeros.

## Experiment 5. Locating the only possible crosscut for one vortex

Let \(V=1\) without the mirror assumption, and denote its vortex by \(z\). If an exposed crosscut exists, (1) makes it unique. Its bounded pocket \(P\) has boundary made of the crosscut and one subarc of \(\partial K\), on all of which \(\Psi=c_K\). In \(P\) the difference \(\Psi-c_K\) has one strict sign. Both signs would give two distinct definite vortices. An interior point at the boundary value in the one-signed case would be another local extremum, again impossible. It follows that \(P\) is exactly the connected component containing \(z\) of \(\{\Psi>c_K\}\) for a maximum and of \(\{\Psi<c_K\}\) for a minimum. One inclusion uses connectedness of \(P\); the reverse holds since a path in the strict excursion cannot cross the boundary of \(P\). The native measured field therefore determines the sole possible exposed arc, namely \(\partial P\cap E\). If that set is not a single native zero crosscut with two transverse contacts, every pairwise comparison with \(K\) has no exposed switch. This conclusion does not assert anything about an individual rival component fully shielded from the common exterior.

The endpoint angles are also restricted. At one end let the angle on the pocket side from the true wall tangent to the crosscut be \(\alpha\in(0,\pi)\). In conformal coordinates take odd harmonic orders \(p<j\) as in Experiment 4. Both leading terms vanish along the crosscut's tangent, so \(\alpha=a\pi/b\) in lowest terms with integers \(b\ge2\), \(b\mid p\), \(b\mid j\). On the angular interval \((0,\alpha)\) the leading stream Wronskian has one weak sign. Set \(\vartheta=b\theta/a\), so its two sine frequencies on \((0,\pi)\) become \(a(j-p)/b\) and \(a(j+p)/b\). Both are positive integers. If the first is at least two the Wronskian is orthogonal to the strictly positive \(\sin\vartheta\) and changes sign. Thus \(a=1\), \(b=j-p\) and

\[
                         \alpha=\frac{\pi}{j-p},\qquad j-p\mid p .
\]

Every interior point of the swallowed true-wall subarc must have \(j-p=1\) by the full half-disk version. Moreover the prior exterior turning bound for a single physical wall gives \(\tfrac12\sum_{\partial K}(j-p-1)\le V+1=2\). Hence the two endpoint denominators must satisfy \(b_1+b_2\le6\), with additional stationary marks consuming the same allowance. This is a necessary test from the native field, with no geometric assumption on the unknown rival.

If there are no exposed switches between a given pair, their joint frontier consists of disjoint whole owner curves as above. Independently choosing the smaller configuration on every resulting filled disk gives the physical intersection, and choosing the larger gives the physical union. The smaller configuration's field supplies the continuation across any removed wall from its exterior collar. This is precisely the pairwise gluing in *Soft collar nested reduction*, once absence of switches has been established. The intersection cannot be empty since that would yield the incident wave alone and hence zero scattering for the original nonempty soft object. Consequently a connected inclusion-minimal \(K\) with no possible crosscut is the least catalogue member even for disconnected rivals.
