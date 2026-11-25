# A protruding rival forces a vortex of the measured exterior wave

Let \(D\) be two disjoint closed planar disks and \(U\) their sound-soft total field for a single traveling plane wave at any \(k>0\). Allow every rival with compact \(C^2\) boundary and connected exterior. Winding is positive counterclockwise.

* **All incidences.** Every protrusion either encloses or cuts off from joint infinity an ordinary isolated true-fluid vortex of nonzero winding, or the filled union of the two solids strictly engulfs a true disk with nonzero projective wall period. In particular, zero periods on both true disks and absence of ordinary isolated vortices imply containment of every rival.
* **Charge localization.** There is a finite list of integer charges in the true exterior and one integer period for each disk, all determined by the true wave. If all the integers vanish, every matching rival is contained in \(D\). If the exterior charges vanish and a rival protrudes, the disk periods are opposite and nonzero, and a compact current trajectory in the discrepancy separates the two disks.
* **Axial incidence.** A protruding rival requires two mirror-related **isolated zeros of \(U\) itself** with opposite nonzero local windings in the true exterior. Absence of an isolated vortex of nonzero winding in the open upper half of the true exterior excludes all protrusions. If an individually emitting component protrudes, there is such a vortex with \(\operatorname{wind}_p U\,\Psi(p)>0\), where the stream is zero on the line of centers. The signed test also applies whenever a protruding component meets a true disk.

Consequently, at axial incidence, if the upper true exterior has no nonzero-degree isolated vortex and \(k^2\) is at most the third even Dirichlet eigenvalue of each disk slit from its center to the inversion of the other center, the disks are unique against arbitrary rivals. [Buried-rival spectral bound](two-disk-axial-symmetric-discrepancy.md)

Both all-incidence tests apply to any finite union of disjoint planar sound-soft solids with compact analytic boundary and connected exterior. For more than two components the sum of the enclosed periods must be nonzero when all exterior charges vanish. The axial vortex-pair conclusion applies to any reflection-symmetric union of planar solids with compact \(C^2\) boundary and connected exterior for which each solid component meets the reflection axis. The incident direction must be parallel to that axis. The next arguments give both extensions.

## Current circles and the finite charge test

Write \(E_D=\mathbb R^2\setminus D\), \(J=\Im(\bar U\nabla U)\). There is a global stream \(\nabla\Psi=(-J_y,J_x)\), since \(J\) is divergence free and each wall has zero normal flux. Extend it continuously by the corresponding constant across each solid. It is nonconstant on every open fluid ball. Otherwise \(U\) has constant phase on a subball on which it is nonzero, and one real quadrature vanishes on all of \(E_D\), contrary to the traveling plane wave plus the decaying scattered field. [Current trajectories and comparison rooms](../Schiffer_Ansh/scratchpad/mixed-stream-rooms.md)

For a matching rival \(B\), let \(G\) be the unbounded component of \(E_D\cap E_B\). The normalized streams and fields coincide on \(G\). If \(B\) protrudes, \(E_D\setminus\bar G\) has a nonempty bounded component \(\Omega\) meeting the interior of \(B\). Its relative boundary in \(E_D\) lies on \(\partial G\cap\partial B\). Indeed a ball missing both solids and meeting \(G\) lies in \(G\), and interior points of \(B\) stay away from \(G\). The remaining boundary points lie on \(\partial D\). The true stream on \(\partial\Omega\) therefore takes values in a finite set of wall constants. Pick an attained regular level avoiding this set by Sard's theorem. Its level in \(\Omega\) contains a compact regular Jordan circle \(\Gamma\), since the level has positive clearance from the boundary. Along the circle oriented by \(J\),
\[
                    \frac{d}{ds}\arg U=\frac{|J|}{|U|^2}>0 .
\]
Its winding is nonzero.

On each true fluid chart factor \(u=\Re U=h a,\ v=\Im U=h b\) by the real analytic greatest common divisor. Relatively prime real analytic planar germs \(a,b\) have an isolated common zero if they vanish together. Indeed a common complex factor and its conjugate give a common real factor, using their real Weierstrass product if distinct and the unique monic Weierstrass polynomial if associated. On smaller overlapping charts the reduced projective phase
\[
                          \Theta=(a+ib)/(a-ib)
\]
agrees by equality on the dense set \(U\ne0\). It extends across common nodal arcs apart from a discrete set \(P\) of residual common zeros. There are finitely many in \(E_D\). The true field extends to full analytic collars of the true walls by analytic Dirichlet boundary regularity, and \(U\ne0\) for large real distance. [Soft-wall local factorization](../Schiffer_Ansh/scratchpad/recovered-soft-wall-regularity.md) · [Morrey and Nirenberg on analytic boundary regularity](https://doi.org/10.1002/cpa.3160100204)

Assign each \(p\in P\) the degree of \(\Theta\) on a small counterclockwise circle. Assign each true component the degree on a counterclockwise exterior parallel curve so close that the exterior collar contains no point of \(P\). For a counterclockwise regular current circle its \(\Theta\) degree is both twice its nonzero \(U\) winding and the sum of charges and disk periods enclosed, by planar homology. On a large circle its degree is zero since \(U\) is homotopic through nonzero functions to the incident wave there. This proves both all-incidence assertions.

## An extremum traps an ordinary isolated vortex

At an interior point \(p\), let \(u,v\) be the two real quadratures, after an orientation-preserving orthogonal change of basis. Arrange the orders \(m\le n\) of their first nonzero homogeneous terms, eliminating a proportional leading term if needed. The quadratures are globally independent, so the orders are finite. Their first terms in polar coordinates are \(r^m P_m(\theta)\) and \(r^n Q_n(\theta)\), where \(P_m,Q_n\) are nonzero spatial harmonics of the indicated degrees by the Helmholtz equation. A nonzero constant is allowed at degree zero. The angular unit component of \(J\) is \(r^{m+n-1}(P_m Q_n'-Q_n P_m')+O(r^{m+n})\). Since \(\partial_r\Psi=-J_\theta\), if \(m<n\) the first angular coefficient in \(\Psi-\Psi(p)\) changes sign. Indeed the displayed Wronskian has mean zero by orthogonality and is not identically zero, since otherwise \(Q_n\) and \(P_m\) would be proportional on an interval. This also treats \(U(p)\ne0\), where \(m=0<n\).

If instead \(m=n\), the two leading harmonics are independent, so \(m\ge1\). Write their pair as \(A(\cos m\theta,\sin m\theta)^T\) for an invertible real matrix \(A\). Integration gives
\[
            \Psi(p+r e_\theta)-\Psi(p)
                =-\tfrac12\det(A)\,r^{2m}+O(r^{2m+1}).
\]
Thus these points, and only these, are local extrema. They are strict extrema and isolated zeros of the actual field, whose winding is \(m\,\operatorname{sign}\det A\) by comparison on small circles with the leading harmonic pair. This characterizes the required vortices by their measured local jets and excludes vortices with proportional leading terms even when their raw topological degree is nonzero.

In a bounded open fluid room with stream equal to one constant \(c\) on its boundary, some global maximum exceeding \(c\) or global minimum below \(c\) lies in the room. The classification proves
\[
                       \operatorname{wind}_p U\,(\Psi(p)-c)>0        \tag{1}
\]
at every such extremizer. Related degree estimates for nested sound-hard walls use regular level circles and allow nonisolated zeros. [Hard-wall vortex estimates](../Schiffer_Ansh/scratchpad/hard-nested-vortex-pairs.md)

## Outermost frontier and the all-incidence extremum test

Fill all bounded complementary components of \(D\cup B\) and call the result \(F\). Its components \(F_i\) have connected boundaries. Indeed take the finitely many connected clusters of the unfilled union and their individual fills. The fills of disjoint clusters are disjoint or nested. The outermost fills are the components of \(F\), since finitely many disjoint compact full planar continua with positive separation have connected joint complement (the planar separation theorem for a disjoint union). A compact full connected planar continuum has connected boundary, as can also be seen by approximation from its simply connected exterior by nested Riemann-map level curves whose cluster set is its frontier. [Janiszewski on planar separation](https://rcin.org.pl/dlibra/publication/168662/edition/134158)

The two physical fields agree on \(F^c\). Their normalized streams agree on \(\overline{F^c}\) by continuity. Every frontier point is on at least one original wall. Its stream is therefore one of the finitely many original wall constants and, by connectedness, there is a *single* value \(c_i\) on \(\partial F_i\).

Let \(\Omega\) be any nonempty component of \(\operatorname{int}F_i\setminus D\). Every protrusion supplies such a room. Its frontier lies in \(\partial F_i\cup\partial D\), and the true stream is nonconstant inside. Some global maximum on \(\bar\Omega\) exceeds \(c_i\), or some global minimum is below \(c_i\). In the former case call the extremal value \(M\); the other case has all signs reversed. If any maximizer lies in \(\Omega\), the local extremum argument gives an ordinary isolated vortex of positive degree there. It used the constant boundary in the preceding section only to produce the interior extremizer.

Otherwise \(M>c_i\) must occur on a true wall, of some component \(D_\ell\). Its value equals \(M\) on all of \(D_\ell\). The connected component \(D_\ell\) lies in \(F_i\); it cannot meet \(\partial F_i\) since \(M\ne c_i\), hence \(D_\ell\subset\operatorname{int}F_i\). Its entire small free exterior collar lies in \(\Omega\) by connectedness of that collar and the fact that \(\bar\Omega\) meets this wall. The stream is strictly less than \(M\) throughout the collar. Choose an exterior parallel curve so close that its collar contains no residual common zero and take a regular stream level between its maximum and \(M\). In the filled disk bounded by this parallel curve, the superlevel component containing \(D_\ell\) has an outer regular Jordan boundary in the collar enclosing the true component. Its current circulates counterclockwise. Consequently its degree for the projective phase, equal to the wall period \(h_\ell\), is strictly positive. For a minimum the period is negative. In either case
\[
                        h_\ell(M-c_i)>0 .
\]
This proves the all-incidence dichotomy in each separate room. The vortex alternative locates the point in the actual filled union of \(D\) and \(B\). In particular an outer rival containing \(D\) has to contain the vortex in its interior unless it meets the nonzero-period alternative.

In the engulfed-wall alternative there is also a directly testable sign condition on the physical Cauchy data. Let \(s\) increase counterclockwise along the true wall, \(n>0\) be outward distance and \(q(s)=\partial_n U(s,0)\). Taylor expansion \(U(s,n)=q(s)n+O(n^2)\) gives
\[
       \Psi(s,n)-\Psi(s,0)=-\tfrac13\,\Im(\bar q q')\,n^3+O(n^4).
\]
The sign of \(\Im(\bar q q')\) must therefore be nonnegative all along an engulfed maximizing wall and nonpositive all along a minimizing wall. It cannot vanish on a whole open arc, since then a real quadrature would have zero Cauchy data there. If this conormal expression takes both signs on each true component, every protrusion forces an ordinary vortex of the specified harmonic-jet type, even when wall periods are nonzero. It suffices on each component that either its period vanishes or this sign change holds.

## Axial incidence for arbitrary reflection-symmetric reference solids

Assume the true solid is reflection invariant, every true component meets the axis, and the incidence is parallel to it. For reflection \(R\) one has \(U\circ R=U\), and \(\Psi_D\) is reflection odd when normalized to zero at a far axial point. Each true wall constant is zero, since the wall contains an endpoint of the component's compact intersection with the axis. Thus the true stream extended across the solids vanishes on the *whole* axis. For analytic true walls, each individual projective period is zero by reversing the orientation of its symmetric parallel curve.

If \(F_i\) meets \(D\), it contains a whole true component, meets the axis and therefore has \(c_i=0\), by an endpoint of the compact axial intersection of \(F_i\). Every boundary point of each room has true stream zero. If \(F_i\) misses \(D\), all its room boundaries lie on \(\partial F_i\) at value \(c_i\). Hence (1) gives an ordinary isolated vortex in each occupied room, and reflection gives its mate of opposite nonzero degree. A nonzero-degree vortex cannot lie on the axis. Whenever \(F_i\) meets the axis, the signed condition \(\operatorname{wind}_p U\,\Psi(p)>0\) holds as well. The mirror of the rival is unnecessary, and the conclusion holds for smooth true walls without an analyticity assumption at those walls.

In the two-disk problem every individually emitting component of any matching rival contains a finite-word or limiting measured mark in its interior, and those marks lie in the true disks on their line of centers. Hence any protruding emitting component gives \(c_i=0\). A protruding silent component meeting a true disk has the same consequence. [Individual partial fields and measured marks](two-disk-buried-bridge-spectral-gap.md)

Every vortex supplied by a room extremum has independent leading harmonic terms of equal degree in the two real quadratures, as proved above. Whether the measured exterior possesses the required vortices, or whether a rival can realize a protrusion when they occur, remains open in this argument.
