# A physical natural boundary bounds the analytic capacity of an exterior map's singular set

Let one planar sound-soft total field at a prescribed positive frequency and traveling incident direction have a single-valued Helmholtz continuation to \(E=\mathbb C\setminus C\). Assume \(C\) is a nonempty finite union of disjoint filled analytic Jordan regions and every point of \(\partial C\) obstructs local physical continuation from \(E\). The measured far field determines such a \(C\). There are explicit strictly convex analytic examples satisfying these hypotheses at every \(k,d\). [Physical natural-boundary theorem](physical-natural-boundary-determines-the-analytic-wall.md)

Consider a matching obstacle with an analytic Jordan component \(K\) containing all of \(C\). Its normalized exterior Riemann map is
\[
 F(t)=A t+B+\sum_{n\ge1}b_n t^{-n},\qquad A>0 .
\]
Suppose this map continues single-valuedly and meromorphically to the component \(\Omega\) of \(\widehat{\mathbb C}\setminus S\) containing infinity, for some compact \(S\subset\mathbb D\). Then
\[
              F(\Omega)\ \subset\ \widehat{\mathbb C}\setminus C,
              \qquad  A\,\gamma(S)\ \ge\ \gamma(C),                 \tag{1}
\]
where \(\gamma\) is analytic capacity. The image inclusion also applies along individual regular analytic continuation paths of the exterior map inside the unit parameter disk, even when these have different branches.

For a single connected core, let \(c\) and \(b\) be its logarithmic capacity and conformal center, the leading and constant coefficients of its normalized exterior map. Write \(r_F=\limsup_{n\to\infty}|b_n|^{1/n}\) for the inner radius of convergence of the rival's exterior Laurent series, with \(r_F=0\) for a finite Laurent sum. A match requires the strict inequality
\[
                    A^2r_F^2>c^2+c\,|B-b| .                      \tag{2}
\]
Thus one measurement rules out every rival violating this inequality. In particular it excludes all exterior maps meromorphic off a compact set of zero analytic capacity, including maps with arbitrary isolated essential singularities at the omitted points. For a single core, every matching array has a unique component containing it, because the core is connected and the components are disjoint. The criteria apply if that component is analytic, regardless of the other walls. For several cores the component hypothesis in (1) applies, in particular, to every single Jordan rival. The conclusions are independent of the relative placement and require no frequency restriction.

There is also a geometric test using the exterior Green function \(G_C\) with pole at infinity. The filled Green level \(\{G_C\le\log(1/r_F)\}\), with \(G_C=0\) on \(C\), must lie strictly inside the proposed component \(K\). This tests its closest approach to the measured core in its exterior conformal coordinates.

## The image of the continued exterior map

The connected exterior of a matching obstacle is reachable by native physical continuation and therefore misses \(C\). At a contact of its analytic component wall with \(\partial C\), analytic Dirichlet continuation from the fluid would extend the field through the core boundary. Agreement on the connected local exterior side of the core follows from agreement on the open physical side. Hence \(C\subset K^\circ\) under the enclosure hypothesis. The wall of \(K\) is wholly in \(E\) and the continued total \(U\) vanishes there. [Core containment and the analytic contact argument](physical-natural-boundary-determines-the-analytic-wall.md)

Take an ordinary parameter in \(\Omega\cap\mathbb D\), avoiding zero, poles and critical points. Take a path to it in \(\Omega\) from \(|t|>1\), avoiding those discrete sets and infinity. A piecewise smooth path with finitely many circle crossings can be chosen. Keep the portion after its last crossing of the unit circle. The conjugate of the second characteristic coordinate on the complexified wall is \(F(1/\bar t)\). Along this portion it stays on the native exterior of \(K\), including its wall at the initial point, so it stays in \(E\). The compact path has positive clearance there even if it passes through a different component of the candidate array. We use the continuation of \(U\) from the true obstacle on all of \(E\).

The first characteristic track \(F(t)\) cannot first meet \(\partial C\) along this path. Here are the continuation details. Near the initial circle point, the zero wall identity is \(U(F(t),F^\#(1/t))=0\) in independent characteristic coordinates, with \(F^\#(s)=\overline{F(\bar s)}\). At a fixed opposite anchor near the initial point, the second trace of \(U\) continues through the proposed hit along \(F^\#(1/t)\). This follows from its Green layers on smooth enclosing contours close enough to \(C\) to miss this compact exterior track and the anchor. Up to the proposed hit the wall identity in the anchored Goursat formula gives a second-kind Volterra equation for the first trace along \(F(t)\). Its kernels are entire in the characteristic differences and both parameter tracks have holomorphic germs along the compact path. Picard iteration on finite subpaths and at the arriving germ continues that trace across the endpoint in \(t\). Since the first coordinate is regular there this supplies a holomorphic trace in \(z=F(t)\). The transposed equation on the conjugate path gives the other trace of the same field at \(\bar z\), from the known first trace along \(F(1/\bar t)\). Using the two continued traces in the anchored Goursat formula gives a real Helmholtz germ through the hit. It agrees with the single-valued \(U\) up to the hit by uniqueness along the first physical track. This contradicts the pointwise obstruction. All steps also work for a path of regular parameter germs over \(0<|t|<1\) issuing from the wall. [Anchored formula and the two trace transfers](../Schiffer_Ansh/scratchpad/analytic-soft-all-waves-inner-probes.md) · [Pathwise first-hit argument](rational-inner-maps-against-a-physical-natural-boundary.md)

This puts every tested ordinary finite value in \(E\). If a skipped parameter mapped into \(C\), openness would put ordinary parameters mapping into \(C^\circ\) arbitrarily close, since each core is the closure of its interior. A pole has value infinity in the spherical complement of \(C\). The native exterior already misses \(C\), proving the first assertion of (1).

For a compact plane set \(X\), \(\gamma(X)\) is the supremum of \(|\lim_{z\to\infty}z h(z)|\) over holomorphic \(h\) on \(\widehat{\mathbb C}\setminus X\) with \(|h|\le1\) and \(h(\infty)=0\). For each test \(h\) for \(C\), the composition \(h\circ F\) on \(\Omega\), extended as zero on other complementary components, is admissible for \(S\). Its coefficient at infinity is that of \(h\) divided by \(A\). This proves the capacity bound directly from the definition. It is nontrivial since an interior disk of \(C\) already has positive analytic capacity. [Analytic capacity and removable sets](https://arxiv.org/abs/math/0204027)

## The Laurent radius and the conformal center

For connected \(C\) denote its normalized exterior map by \(L(t)=ct+b+O(1/t)\). Then \(g(z)=1/L^{-1}(z)\) maps \(\widehat{\mathbb C}\setminus C\) conformally to \(\mathbb D\), with
\[
                 g(z)=c/z+cb/z^2+O(z^{-3}) .
\]
Schwarz's lemma after composing with \(L(1/s)\) shows \(\gamma(C)=c\). Analyticity of the rival wall gives \(r_F<1\). Apply (1) to the closed parameter disks of radii \(r\) with \(r_F<r<1\). Their analytic capacity is \(r\), so \(r_F\ge c/A>0\). Taking \(S=\{|t|\le r_F\}\) in (1) gives a disk map
\[
 H(s)=g(F(r_F/s))
     ={c\over A r_F}s+{c(b-B)\over A^2r_F^2}s^2+O(s^3).
\]
Schwarz's lemma gives \(|H(s)/s|\le1\). Schwarz–Pick at zero for this quotient gives
\[
                  c\,|B-b|\ \le\ A^2r_F^2-c^2 .
\]
If equality holds, \(H(s)/s\) is a disk automorphism or a unimodular constant, using also the constant extremal case of Schwarz's lemma. In either case \(H\) is a finite Blaschke product. It continues analytically across \(|s|=1\) and has modulus one there. The analytic Jordan boundary of \(C\) makes \(L\) holomorphic on a whole collar of its parameter circle by Schwarz reflection. The identity \(F(r_F/s)=L(1/H(s))\), initially just inside \(|s|=1\), would then extend \(F\) holomorphically through its entire convergence circle. Compactness gives a smaller inner convergence radius, contradicting the definition of \(r_F\). This proves strictness in (2).

The same continuation contradiction rules out equality \(|H(s)|=|s|\) at every \(0<|s|<1\), since a Schwarz extremal is a rotation. Consequently
\[
             G_C(F(t))=\log |L^{-1}(F(t))|
                           >\log(|t|/r_F),\qquad r_F<|t|<\infty .
\]
On \(|t|=1\) the whole rival wall is outside the stated filled Green level, and the wall encloses \(C\). The filled level is connected and compact, so it lies in \(K^\circ\). Equivalently any matching analytic component has
\[
             r_F>\exp\!\left(-\min_{z\in\partial K}G_C(z)\right).
\]

## Nonalgebraic rivals and robustness

Take \(F(t)=t+\epsilon h(1/t)\) with any transcendental entire \(h\) and sufficiently small nonzero \(\epsilon\). This is univalent on the closed exterior. Indeed \(h\) is Lipschitz on the closed unit disk and \(|1/t-1/u|\le |t-u|\) on the closed exterior. Angular \(C^2\) closeness to the circle gives strict positive curvature. Its omitted parameter set \(S=\{0\}\) has analytic capacity zero. No open wall arc is algebraic. An algebraic arc identity would continue on \(\mathbb C^*\) to a polynomial relation between \(F(t)\) and \(F^\#(1/t)\). At zero the second coordinate has a simple pole, so substitution gives a nonzero polynomial in \(F(t)\) with meromorphic coefficients there. The polynomial is nonzero since the second coordinate is nonconstant. The elementary polynomial root bound then bounds \(F(t)\) by a power of \(1/|t|\) near zero, contrary to its essential singularity. Thus this example compares two analytic shapes each of which can lack every algebraic arc.

If a convex natural-core template and a convex analytic rival excluded above have disjoint walls or meet only transversely, the existing all-frequency Hausdorff neighborhood theorem applies. There is a positive tolerance within which **every pair of convex perturbations** gives distinct far fields at every \(k,d\). This includes rough or nonanalytic perturbations and strictly nested templates. The size of that tolerance is existential. [Uniform neighborhood theorem](hausdorff-neighborhoods-separated-by-one-wave-at-all-frequencies.md)

An analytic rival whose continued exterior map omits the measured core and whose Laurent data pass (2) still has to satisfy its entire physical zero wall identity. These necessary tests leave that case open.
