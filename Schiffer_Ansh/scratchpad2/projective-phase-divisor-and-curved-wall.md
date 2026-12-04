# Phase degrees after removing common real nodal factors

For a planar native total field \(U=u+iv\) of a soft candidate \(K\), its projective phase on \(U\ne0\) is \(P=U/\bar U\). At a regular point of a joint zero arc both quadratures have a common real factor defining the arc. Canceling it continues \(P\) through the arc. The question in this experiment is whether *all* points on a smooth joint zero wall can simply be ignored when using the winding of \(P\).

## A sufficient fixed-direction test for any number of true components

At each point in the true exterior factor the two real-analytic germs \(u,v\) by a greatest common real-analytic divisor \(g\). The residual pair \(u/g,v/g\) has isolated simultaneous real zeros locally. One way to see this is to use Weierstrass preparation and division (or unique factorization of planar convergent power series): if the complexifications have a one-dimensional common component, a common complex factor occurs; if not real up to a unit, also take its conjugate. Conversely a nonisolated real zero set has a real-analytic arc in such a complex component. Up to a real-analytic unit the residual pair is intrinsic and its projective phase agrees on overlapping punctured charts. It gives a map \(P:E_K\setminus Z_{\rm res}\to S^1\) with locally finite exceptional points. At an exceptional point let its projective index be the degree on a small positively oriented circle. This is twice its residual-pair Brouwer degree.

If all these indices vanish, and the projective periods around the independent true solid components vanish, every equal-data soft rival is contained in \(K\). Only \(h-1\) component periods need be checked for \(h\) connected true pieces, since the far circle has period zero. For connected \(K\) no material period test is needed. Component periods may be taken on any disjoint fluid Jordan collars with loops avoiding the local exceptional set and encircling one respective component. The choice does not matter when the residual indices vanish, even if exceptional points accumulate at the true wall. Indeed any two homologous fluid cycles cobound a finite compact chain inside the exterior; only finitely many residual points there need removal. On the punctured surface their small boundary loops account for the whole discrepancy in degrees. The same argument with the far circle proves the claim on the redundant component.

In particular every loop in each nonzero chamber has zero ordinary \(U\)-winding, since its projective winding is twice that winding. No bounded component of \(\{U\ne0\}\subset E_K\) can have this property. For completeness, lift its ordinary phase to \(\varphi\) and test the divergence-free current \(J=|U|^2\nabla\varphi\) there with \(\chi_\epsilon(|U|)\arctan\varphi\), where the cutoff rises from zero to one between \(\epsilon,2\epsilon\). It has compact support in the chamber because its entire boundary has \(U=0\), including the physical soft wall. The error is at most \(\pi\int_{0<|U|<2\epsilon}|\nabla U|^2\to0\). Fatou gives constant phase in the chamber, contradicting unique continuation for the traveling complex incident plane. All nonzero fluid belongs to its unique unbounded nonzero chamber, which contains the far zero-free sea. It is in the joint exterior of any equal-data rival \(L\) because a relative frontier of the joint exterior in \(E_K\) has \(U=0\). Density of the nonzero field in \(E_K\) excludes any rival solid material there. Thus \(L\subseteq K\). This is the chamber winding test in the first scratchpad's *Phase*, with the phase periods reduced to isolated local tests plus the component periods.

## A genuine charged residual point on a smooth zero wall

At \(k=1\) choose the conformal chart \(z=f(w)=w+iw^3/3,\ w=s+it\), with \(f'(0)=1\). The Euclidean Helmholtz equation pulls back to

\[
        \Delta u+V u=0,\qquad V=|1+iw^2|^2=1-4st+(s^2+t^2)^2 .
\]

Let the two real analytic Cauchy solutions \(u_2,u_4\) have \(u_p(s,0)=0\), \(\partial_tu_p(s,0)=p s^{p-1}\), \(p=2,4\). Each leading term is \(\Im w^p\). Both vanish along the smooth curved physical line \(z=s+is^3/3\). The first reduced function \(F=u_2/t\) has \(F_s(0)=2\), so \(F=0\) is a graph \(s=h(t)\). Both \(u_p\) are even under simultaneous inversion \((s,t)\mapsto(-s,-t)\), by comparing Cauchy data. Hence \(h\) is odd.

The constant part of the potential preserves oddness in \(s\) of all the terms generated from \(\Im w^p\). The first term that can change the value on \(s=0\) comes from \(-4st\). At order \(p+4\) its correction \(H_{p+4}\) has \(\Delta H_{p+4}=4st\Im w^p\) and zero Cauchy data on \(t=0\). Direct differentiation gives

\[
 H_6=\frac{2}{3}s^2t^4-\frac{2}{45}t^6,\qquad
 H_8=\frac43s^4t^4-\frac{16}{15}s^2t^6+\frac{4}{105}t^8 .
\]

The isotropic contributions at these same and lower orders remain odd in \(s\). All higher corrections respect the inversion parity. Thus

\[
 h(t)=\frac{t^5}{45}+O(t^7),\qquad
 \frac{u_4(h(t),t)}t=\left(\frac4{105}-\frac4{45}\right)t^7+O(t^9)
                  =-\frac{16}{315}t^7+O(t^9).
\]

The second identity uses \(\partial_s\Im(s+it)^4|_{s=0}=-4t^3\). The pair \((F,u_4/t)\) has an isolated zero of degree \(-1\), by using \(F,t\) as an orientation-preserving coordinate pair. The entire local joint zero set of the original pair is just the smooth wall \(t=0\); there are no isolated native zeros near its origin. The reduced projective phase nevertheless has local index \(-2\). Its parallel winding can jump at a smooth joint wall with exceptional conormal orders \(p=2,j=4\).

**Outcome.** Vanishing of all *residual* indices controls arbitrary true component counts after accounting for the component periods. A condition on isolated *native* zeros alone cannot be substituted into this particular topological proof. The stronger connected-solid containment theorem in *Anchored wall width and signed pockets* uses the acoustic stream to force \(j=p+1\) on an outermost enclosing wall. The calculation above explains the need for that local PDE step. This is a local exact Helmholtz example, with no assertion that it is a radiating soft obstacle.

## The test in all dimensions, including Neumann walls

The first scratchpad's *Nested contact and pressure*, Experiment 6, already proves the common-divisor meridian construction and arbitrary-rival mixed containment when \(H_1(E_K;\mathbb Q)=0\). The formulation below adds the explicit independent material periods for arbitrary \(H_1\), their planar far-circle redundancy, and the measured strictly convex carrier application. The local curved-wall control above distinguishes the residual from native indices. The homologically trivial case is included to state exactly what the extension uses.

Let \(n\ge2\), and take a bounded \(C^2\) true solid \(K\) with connected exterior \(E_K\) and either soft or hard homogeneous condition on each component. Its actual field \(U=u+iv\) in \(E_K\) determines the following test at a single fixed wavenumber and direction. A possible rival has the same geometric and label allowances, with no relation between its component system and the true one.

At each fluid point divide \(u,v\) by their greatest common real-analytic divisor as before. The intrinsic residual zero set \(Z\) is closed in \(E_K\), locally real analytic, and has real codimension at least two. To check codimension, use the complexifications in a sufficiently small polydisk. Relatively prime holomorphic germs have common complex zero set of complex dimension at most \(n-2\); a conjugate-invariant common hypersurface would already supply a real common factor, and non-invariant common factors occur in conjugate pairs. The real locus of a conjugation-invariant complex analytic set has real dimension at most its complex dimension, as seen on the smooth or conjugate-stable singular strata. After shrinking the neighborhood this excludes any real common hypersurface germ nearby. The polar phase \(P=(u+iv)/(u-iv)\) is well-defined and real analytic on \(E_K\setminus Z\) after cancellation. Two local choices agree there since they agree on the open dense set \(U\ne0\).

Fix a locally finite real-analytic Whitney stratification of \(Z\). Assume the degree of \(P\) is zero on a small transverse normal circle about each top-dimensional stratum of dimension \(n-2\). It suffices to use one point in each connected such stratum, as transport along the stratum preserves meridian degree up to sign. Check also the periods of \(P\) on loops in \(E_K\setminus Z\) representing generators of the free part of \(H_1(E_K;\mathbb Z)\), allowing any representatives after vanishing of the meridional degrees. There are no period checks of the latter kind when \(H_1(E_K;\mathbb Z)=0\), for example off a ball-shaped solid in \(n\ge3\). A class represented by a loop in the far zero-free sea automatically has zero period.

These tests imply zero phase degree on every loop in \(E_K\setminus Z\). To see this on integral homology, represent each loop relation in \(E_K\) by smooth singular two-chains or by maps of compact oriented surfaces with boundary. Perturb their interiors relative to their prescribed boundary cycles to be transverse to all strata on a compact neighborhood of the chains. Strata of codimension at least three are avoided, and the codimension-two strata are met in finitely many transverse points. Compactness and avoidance of the lower strata give finiteness even when the individual top-dimensional stratum is not closed. After small disks about these points are removed, the introduced circles are signed meridians. They have zero period, giving exactly the same degree relation on the original boundary curves. Consequently the degree homomorphism on \(E_K\setminus Z\) factors through \(H_1(E_K;\mathbb Z)\); torsion maps to zero. A loop in \(\{U\ne0\}\) has ordinary winding half its projective degree. The proof therefore supplies smooth real lifts of the ordinary phase separately on every component of that set.

Write \(G\) for the unbounded common exterior with any matching rival \(L\), and \(H=E_K\setminus G\). This is a bounded measurable set invariant under local flows of the physical current \(J=\operatorname{Im}(\bar U\nabla U)\) inside \(E_K\). In fact at each relative boundary point of \(G\), its exterior side in a small rival-wall box is connected, meets \(G\), and lies in \(G\). Matching fields make \(J\) tangent to that rival wall: it vanishes on soft walls, and has zero normal component on hard ones. The analytic vector field preserves the wall there by local flow uniqueness. Thus \(G\), and also its complement in \(E_K\), is locally invariant. Changing variables in the flow gives \(\int_H\operatorname{div}(bJ)=0\) for smooth \(b\) compactly supported in \(E_K\).

On the nonzero components choose the above phase lifts \(\varphi\) and use \(b=\arctan\varphi\), with a cutoff outside a large ball, a true-wall cutoff at distance \(\delta\), and an amplitude cutoff rising from zero to one between \(\epsilon\) and \(2\epsilon\). The far cutoff is constant on \(H\). For fixed \(\delta\), the amplitude-cutoff error is bounded by \(C\int_{0<|U|<2\epsilon}|\nabla U|^2\) on that compact support and vanishes. The true-wall cutoff error tends to zero subsequently because \(J\) is continuous up to the \(C^2\) walls and has zero normal trace on every true component, \(\arctan\) is uniformly bounded, and the tubular strip has volume \(O(\delta)\). Smooth cutoffs or approximation justify the test using only flow-invariance inside the fluid. Fatou now gives

\[
              \int_{H\cap\{U\ne0\}}
                   \frac{|J|^2}{|U|^2(1+\varphi^2)}=0 .
\]

The analytic sets where \(U=0\) or \(J=0\) have zero volume in the fluid: far away the field and the current are nonzero and \(E_K\) is connected. Thus \(H\) has zero volume. No portion of the rival solid can protrude into \(E_K\), proving \(\bar L\subseteq K\). This also handles unknown componentwise labels on both the true solid and the rival, and it only uses the one prescribed plane at infinity.

The same argument works on the exterior of a full-dimensional compact \(C^2\) trial carrier \(C\) for the measured germ, if its current extends continuously with \(J\cdot\nu_C=0\). For the *least compact convex continuation carrier*, computed from the outgoing column, every matching generator has \(C\subseteq\operatorname{conv}(\bar L)\) by the support theorem in the first scratchpad's *Hard mixed data carrier*. The residual meridian test gives \(\bar L\subseteq C\). For strictly convex \(C\), all points of \(\partial C\) are extreme, so \(\partial C\subseteq\bar L\); connectedness of its exterior then gives \(\bar L=C\). Identical footprints cannot have different labels since that gives zero Cauchy data on an open wall patch. This is a specialization of the earlier carrier accessibility result with its test on whole phase chambers replaced by the residual meridians and ambient cycle tests.

**What remains.** A transverse regular common zero of the two real quadratures gives meridional degree \(+2\) or \(-2\) for \(P\). Those zeros are allowed by the Helmholtz equation and prevent applying this certificate directly. The proof gives no implication from vanishing of the *sum* of meridian degrees when individual strata have nonzero degree.
