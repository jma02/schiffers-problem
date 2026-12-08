# Exact spatial returns of the planar chamber current

Let \(C\) be a bounded complex-nonzero chamber of a planar sound-soft total field \(U=u+iv\) for one traveling incident plane. The frequency \(k>0\) and obstacle size are arbitrary. Write \(\rho=|U|\), \(J=u\nabla v-v\nabla u\), and \(d\theta=J/\rho^2\) in \(C\). It suffices that the two independent quadratures are weak Dirichlet eigenfunctions in \(H^1_0(C)\) at \(k^2\), as in the variational compact-obstacle setting. The results permit interior stationary points and infinitely many complementary components.

**Almost every point of \(C\) lies on a simple closed current orbit.** Take any embedded, connected \(C^1\) arc \(P\) transverse to \(J\) in \(C\), and put \(dF=|J\cdot\nu|\,ds\) on it. For almost every \(y\in P\) in this flux measure, let \(T(y)\) be the first time that the flow \(\dot x=J(x)\) returns to the **same spatial point** \(y\). Let \(m(y)\) be the positive integer number of physical phase turns made in that time. Define
\[
 E_\theta=\int_C |J|^2/\rho^2,\qquad
 \Phi=E_\theta/(2\pi),\qquad M=\int_C\rho^2 .
\]
If the observed arc has total flux \(f\), its returns satisfy
\[
 \int_P T(y)\,dF(y)\le |C|,\qquad
 \int_P m(y)\,dF(y)\le\Phi\le\frac{k^2M}{2\pi}.                    \tag{1}
\]
For instance the flux on which no spatial return occurs by \(N\) complete phase turns is at most \(\Phi/(N+1)\), for any nonnegative integer \(N\). The flux on which no return occurs by current time \(t>0\) is at most \(|C|/t\). These are simultaneous restrictions on the single continuation proposed to realize \(P\). The phase on the original transverse arc may vary.

## Why the planar returns close

The current extended by zero off \(C\) is distributionally divergence free on the plane. Test the two weak equations against \(v\zeta\) and \(u\zeta\), for a real smooth spatial test \(\zeta\), and subtract. Consequently the rotated extended current has a global weak stream potential \(\psi\). For example, mollify the curl-free rotated field on concentric disks, take primitives with a fixed mean and pass to the local Sobolev limit. The extended current is locally integrable by Cauchy–Schwarz, and in \(C\) the resulting potential is a smooth single-valued primitive with \(\nabla\psi=(-J_2,J_1)\). The current is nontrivial by independence of the quadratures, and its stationary set has area zero by interior analyticity.

The flow in the bounded chamber preserves area and is complete in both time directions almost everywhere. For the weak Dirichlet setting, this follows from the compact cutoff argument in the [return-time theorem](../return-times-of-the-measured-phase-current.md#conservation-and-global-return). Its input is a sequence \(\chi_j\in C_c^\infty(C)\) tending to one almost everywhere with \(\int_C|J\cdot\nabla\chi_j|\to0\). Indeed use amplitude cutoffs between \(1/j\) and \(2/j\), whose directional-derivative errors are bounded by a constant times the Dirichlet energy on the transition sets. Approximate in \(H^1_0(C)\), using \(J\in L^2(C)\) since Dirichlet eigenfunctions on bounded open sets are bounded by heat semigroup domination. On initial points escaping before time \(b\) the integral of \(|\chi_j|\) is at most \(b\int_C|J\cdot\nabla\chi_j|\), by area preservation up to escape. This proves the completeness assertion and permits Poincaré recurrence on the full-measure invariant set.

At a recurrent point \(p\) with \(J(p)\ne0\), choose a small flow box with a transverse segment through \(p\). The stream is strictly monotone along that segment. At arbitrarily large times the orbit returns inside the box near \(p\). Moving along the box for a bounded additional time, of either sign, puts the orbit on the transverse segment. Its stream value has stayed \(\psi(p)\), so the intersection is \(p\) itself. Uniqueness for the smooth ODE makes the orbit a simple closed curve up to its least positive period. The physical phase advances strictly along it at rate \(|J|^2/\rho^2\), hence by \(2\pi m\) with \(m\ge1\). If the full chamber winding subgroup is \(g\mathbb Z\), then \(g\mid m\).

Every such orbit lies in an open annulus of closed orbits. Flowing from a short transverse segment near a periodic point for nearly its period defines a smooth first-return map on a smaller segment, by the implicit function theorem and compactness of the regular orbit. Conservation and strict monotonicity of \(\psi\) make that map the identity. The least period varies smoothly there and its integer winding \(m\) is locally constant. The complement of the periodic regular orbits has area zero and is invariant until escape. A flow box therefore gives flux zero for its intersection with every transverse arc, including the prescribed \(P\).

## How much room one returning arc consumes

Choose the orientation of \(P\) so that \(d\psi/ds=|J\cdot\nu|>0\). Distinct starting points of \(P\) have distinct stream values. Thus even when one closed orbit crosses a full phase section many times, it meets \(P\) only once. Let \(A_P\) be the union of the periodic orbits represented on \(P\), ignoring endpoints. For nonnegative Borel \(h\), the flow change of variables gives
\[
 \int_{A_P}h(x)\,dx
    =\int_P\int_0^{T(y)} h(X_t(y))\,dt\,dF(y).                       \tag{2}
\]
The Jacobian at \(t=0\) is the absolute normal current on \(P\), and area preservation propagates it. Before the first spatial return these coordinates are injective. Local periodic annuli provide a countable collection of charts, with overlaps removed when integrating. Apply (2) to \(h=1\) and \(h=|J|^2/\rho^2\). The latter integrates along each orbit to \(2\pi m(y)\). Both inequalities in (1) are equalities with the chamber integrals taken over \(A_P\). Finally \(E_\theta\le\int_C|\nabla U|^2=k^2M\).

There is also a geometric restriction on the observed loops. Write \(L(y)\) for the length of the simple closed orbit and \(a(y)\) for the area enclosed by it in the plane, including any enclosed material. Phase time \(s\) runs over \(2\pi m(y)\) in a period, with \(|dx/ds|=\rho^2/|J|\). Equation (2) with \(h=\rho^2\), followed by Cauchy–Schwarz and the planar isoperimetric inequality, gives
\[
 M\ \ge\ \int_{A_P}\rho^2
 \ \ge\ \int_P\frac{L(y)^2}{2\pi m(y)}\,dF(y)
 \ \ge\ 2\int_P\frac{a(y)}{m(y)}\,dF(y).                             \tag{3}
\]
Every closed orbit surrounds part of the complement of \(C\), since its nonzero winding prevents contraction in the nonzero chamber. In particular if the filled interior of an observed orbit is known free of the native solid, it contains a genuine interior joint zero of the two quadratures, by the degree of the continuous field on the orbit.

In a proposed bounded continuation room \(B\), an observed family with specified first-return lower bounds \(t_0(y)\) must have \(\int_P t_0(y)dF(y)\le |B|\). Tracking can stop before the actual return. For a turn-count test use any independent bound for \(\Phi\), for example the measured exterior energy bound available in the small-radius regime. A single exceptional separatrix can fail to return. Several arcs may be combined directly if their stream-value intervals are disjoint; counting every arc separately as if it represented different orbits can overestimate the occupied area. [Phase transport and the exterior energy budget](310-opposite-caps.md) · [Earlier finite-end stream-degree formula](../finite-chamber-stream-degree.md)

## The primitive case can have arbitrarily long turn counts

For the angular annular mode \(U=R(r)e^{im\varphi}\), with \(R>0\) between two Dirichlet walls, a radial segment spanning the whole annulus represents every current circle. Both bounds in (1) and the two geometric inequalities in (3) are equalities. Even a primitive chamber can have a positive-flux band with arbitrarily large return count. Use the [resonant annulus construction](../../Schiffer_Ansh/scratchpad2/persistent-pressure-winding.md#a-resonant-annulus-where-the-topological-correction-is-arbitrarily-weak). Given \(m\ge2\), the annulus can be chosen to have simultaneous radial modes \(R_{m,2}\) and \(R_{p,1}\) at the same frequency, with \(\gcd(m,p)=1\). Take
\[
 U_\varepsilon=R_{m,2}(r)e^{im\varphi}
           +\varepsilon R_{p,1}(r)e^{ip\varphi}.
\]
A circle near the outer boundary has degree \(m\), while the circle where \(R_{m,2}=0\) has degree \(p\). A connecting radial segment on which the angular factors differ by \(i\) is zero free. These loops lie in the same chamber, whose winding is consequently primitive.

For \(\varepsilon>0\) sufficiently small, the outer conormal \(q(\varphi)\) is \(C^1\)-close to a nonzero multiple of \(e^{im\varphi}\). Thus \(\operatorname{Im}(\bar q\,\partial_\varphi q)\) has one strict sign on the whole outer circle. In a thin collar at inward distance \(h\), the tangential current has that sign with magnitude \(h^2\) times a continuous coefficient bounded away from zero. Integrating the transverse stream derivative shows that nearby stream levels are closed polar graphs by strict radial monotonicity, compactness and the implicit function theorem. They have winding \(m\) by homotopy to the original collar circle. They fill positive area and meet a transverse arc in positive flux. Scaling the annulus puts the example at any desired \(k>0\).

These are chamber eigenfields. Whether they are realizable in a collision under one prescribed traveling plane remains open. A primitive winding does not force one-turn spatial returns. What survives for the actual field at every size is the flux-weighted cost of its exact returns.
