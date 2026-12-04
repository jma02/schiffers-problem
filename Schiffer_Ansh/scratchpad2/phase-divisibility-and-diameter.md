# Winding divisibility, intrinsic distance, and the incident-plane carrier

Fix the physical sound-soft total \(U=e^{ikd\cdot x}+w\) at the one prescribed \(k,d\), in the connected exterior \(E\) of a candidate. Assume the winding of \(U\) along every closed path in \(E\setminus\{U=0\}\) is divisible by an integer \(p\ge1\). Write \(\rho=|U|\). A bounded connected component \(C\) of this nonzero set has zero boundary values and a loop on which the winding is nonzero. The root-phase variational calculation already gives \(2p-1\) strictly subfrequency modes, two threshold modes and \(2p\) disjoint phase bands of volume at least \(\omega_n(j_{n/2-1,1}/k)^n\) each. Here \(j_{\nu,1}\) is the first positive zero of \(J_\nu\). [Earlier chamber current and lifted-phase trials, §3](../scratchpad/chamber-directional-current.md)

## Linear geometric bound for a planar convex Dirichlet room

Let \(G\) be a bounded smooth convex planar domain in the native fluid of this candidate, carrying \(U\) with zero Dirichlet trace on its boundary. Boundary portions can belong to the physical wall. Assume \(U\) and its first derivatives have their usual boundary traces. This is a geometric condition on a proposed bounded discrepancy room, including its internal zeros. Then there is an interior definite vortex \(z\) of order \(m\), a nonzero multiple of \(p\), and
\[
 \sqrt2\,k\,\operatorname{diam}_{\rm int}G
   \ \ge\ \sqrt2\,k\sup_{x\in G}|x-z|
   \ >\ m+1\ \ge\ p+1.                                        \tag{1}
\]
In fact every nonzero real quadrature \(u=\Re(e^{-i\alpha}U)\) satisfies
\[
              2k^2\int_G |x-z|^2u^2>(m+1)^2\int_G u^2 .         \tag{2}
\]
Simple connectivity can replace convexity for the existence of the vortex. For (1)–(2) it suffices that \(G\) is star-shaped about that vortex. If a bounded nonzero cell becomes such a convex room upon filling its isolated, removable joint zeros, its own intrinsic diameter is at least the Euclidean diameter of that room and obeys (1).

Indeed \(J=\Im(\bar U\nabla U)\) is divergence free. Its stream function on the simply connected room is constant on the connected boundary since \(U=0\) there. It is nonconstant, because vanishing current on an open set would make two real quadratures dependent there and then throughout the physical exterior, contradicting the traveling plane at infinity. An interior strict extremum occurs: the local leading harmonic Wronskian at any interior extremum forces the two harmonic leading terms to have the same order \(m\) and be linearly independent. In brief, a common leading order with dependent terms can be separated by a real target change until the orders differ; the stream's leading term then has changing signs. A nonzero value of \(U\) corresponds to unequal orders \(0,j>0\) and gives the same exclusion. With equal independent order the leading current is a nonzero multiple of \(r^{2m-1}e_\theta\), the extremum is strict, the zero isolated and its local winding is \(\pm m\). Every quadrature has order exactly \(m\). The small surrounding circle is in the actual nonzero exterior, so \(p\mid m\). [Planar stream-extremum calculation](vortex-budget-for-the-wall-catalogue.md)

We prove the estimate for a real Dirichlet eigenfunction \(u\) at \(k^2\) of interior vanishing order \(m\) in any bounded smooth \(G\subset\mathbb R^n\) star-shaped about \(z\). In this calculation \(m+1\) in (2) becomes \(m+n/2\). Translate \(z\) to zero. For an integer \(q\ge2\), lift \(u\) to the harmonic function
\[
 H_q(x,y)=u(x)h_q(y),\qquad
 h_q(y)=\fint_{S^{q-1}} e^{k\omega\cdot y}\,d\omega
 \quad \text{on }\mathcal G=G\times\mathbb R^q.
\]
It vanishes on the lateral boundary and retains order \(m\) at zero since \(h_q(0)=1\). In dimension \(N=n+q\) write \(S(r)=\int_{\partial B_r\cap\mathcal G}H_q^2\), \(D(r)=\int_{B_r\cap\mathcal G}|\nabla H_q|^2\). Integration by parts yields \(S'=(N-1)S/r+2D\) and \(D=\int H_q\partial_r H_q\) on the cut sphere. The Rellich identity gives
\[
 rD'-(N-2)D
   =2r\int_{\partial B_r\cap\mathcal G}|\partial_rH_q|^2
     +\int_{B_r\cap\partial\mathcal G}(X\cdot\nu)|\partial_\nu H_q|^2 .
\]
These identities hold for almost every radius by ball truncation. The last term is nonnegative by star-shapedness. Differentiation and Cauchy–Schwarz show \(rD/S\) is nondecreasing. Its limit at zero is \(m\) by the homogeneous leading harmonic term. Hence \(S(r)/r^{N-1+2m}\) is nondecreasing on \((0,\infty)\).

Now let \(F_q(t)\) be the integral of \(H_q^2\) against the full centered, normalized heat kernel \((4\pi t)^{-N/2}\exp(-|X|^2/(4t))\), extending by zero outside \(\mathcal G\). Substitution \(r=\sqrt t\,s\) in the radial integral shows \(F_q(t)/t^m\) is nondecreasing: it is a fixed positive weighted integral of \(S(\sqrt t\,s)/(\sqrt t\,s)^{N-1+2m}\). All integrals converge, including derivatives, by the Gaussian decay. The product form gives
\[
 F_q(t)=A(t)\,\mathbb E_{\omega,\eta}\exp(k^2t|\omega+\eta|^2),
 \qquad A(t)=(4\pi t)^{-n/2}\int_G e^{-|x|^2/(4t)}u^2 .
\]
Here the expectation is just normalized double spherical integration. The mean squared inner product \(\fint\fint(\omega\cdot\eta)^2=1/q\), so Lipschitz continuity on the compact interval \([-1,1]\) shows the second factor tends to \(e^{2k^2t}\) for every fixed \(t\). This deterministic spherical-average limit introduces no random hypotheses. Thus \(A(t)e^{2k^2t}/t^m\) is nondecreasing. Its logarithmic derivative gives
\[
       m+n/2\ \le\ 2k^2t+
     \frac{\int_G |x|^2e^{-|x|^2/(4t)}u^2}
          {4t\int_G e^{-|x|^2/(4t)}u^2},\qquad t>0.             \tag{3}
\]
The weighted mean of \(|x|^2\) is strictly below its unweighted mean \(R_u^2=\int |x|^2u^2/\int u^2\). Indeed \(r^2\) strictly increases and its Gaussian weight strictly decreases, and the nonzero density \(u^2\,dx\) is not supported on a sphere. Inserting \(t=R_u/(2\sqrt2 k)\) proves \(m+n/2<\sqrt2\,kR_u\), hence (1)–(2).

**Experiment outcome.** A linear bound in the divisibility follows for a smooth convex planar discrepancy room. It is independent of any small-amplitude cutoff or a uniform phase speed. The star-shapedness condition is used by the sign of the lateral Dirichlet pressure term; an inward-facing hole can reverse that sign. Moreover a multiply connected room can carry its entire winding around the hole with no interior vortex. The bound from (3) refines a diameter calculation when quadrature masses are known. A convex enclosure of a nonconvex room supplies no sign on that room's own boundary.

The order \(p\) of this diameter bound is sharp for local Dirichlet fields. In the unit disk take the first radial mode in angular order \(p\), multiplied by \(e^{ip\theta}\). Its only interior zero is the center, its winding subgroup is \(p\mathbb Z\), and its wavenumber \(k_p\) satisfies \(p<k_p\le p+O(p^{1/3})\). For the upper bound, a radial sine supported in \(1-\epsilon<r<1\) has Rayleigh quotient at most \(p^2/(1-\epsilon)^2+C/((1-\epsilon)\epsilon^2)\); put \(\epsilon=p^{-2/3}\). The lower bound follows from the angular energy and strictly positive radial energy. The punctured disk has intrinsic diameter 2. This validates the scaling in the room problem without asserting that this stand-alone eigenfield is generated by the physical incident plane.

There is also an explicit pressure correction for a smooth simply connected planar room that is not star-shaped. Its stream still supplies a vortex \(z\). Center there, take the one-variable harmonic lift \(H(x,y)=e^{ky}u(x)\) on \(\mathcal G=G\times\mathbb R\), let \(S(r)\) be its cut-sphere mass as above, and fix \(D=\operatorname{diam}G\). Define
\[
 \delta=\int_0^{2D}
 \frac{\int_{B_r\cap\partial\mathcal G}[-X\cdot\nu]_+|\partial_\nu H|^2}
 {S(r)}\,dr .
\]
This is finite for a fixed regular room: the numerator vanishes near zero, and \(S\) is positive and continuous away from zero. On the lateral wall the numerator uses \(e^{2ky}|\partial_\nu u(x)|^2\). The same Rellich identity gives \(N'(r)\ge-\int_{B_r\cap\partial\mathcal G}[-X\cdot\nu]_+|\partial_\nu H|^2/S(r)\) for \(N=rD(r)/S(r)\), where here \(D(r)\) denotes the cut-ball energy. Hence \(N(r)\ge m-\delta\) up to radius \(2D\) and \(S(2D)/S(D)\ge2^{2+2(m-\delta)}\). For a fixed \(x\in G\) set \(s=|x-z|\), \(\tau_r=(r^2-s^2)^{1/2}\). Integrating over the two graphs \(y=\pm\tau_r\) expresses \(S(r)\) at \(r=D,2D\) as the integral of \(2(r/\tau_r)\cosh(2k\tau_r)u^2\,dx\). In their pointwise ratio, \(2\tau_D/\tau_{2D}\le1\) and \(\tau_{2D}-\tau_D\le\sqrt3D\). Thus
\[
                 kD\ \ge\ \frac{\log2}{\sqrt3}(m+1-\delta).
\]
The negative-support integral quantifies how much an indented wall can weaken this estimate. Its size requires the pressure of the specified field, and no uniform bound on it follows from the winding alone.

## A carrier-dependent distance bound on every bounded nonzero cell

Put \(V=e^{-ikd\cdot x}U\). Its winding numbers are those of \(U\), since the known incident-plane phase has a global real lift. The relative phase
\(\beta=\arg V\bmod 2\pi p\) is defined on \(C\) up to a constant sheet choice and is onto the circle of circumference \(2\pi p\). Its differential is
\[
       d\beta=\Im(dU/U)-k\,d\cdot dx .
\]
For any nonnegative continuous periodic weight \(b(t)\) such that \(b(\beta(x))|\nabla\beta(x)|\le1\) throughout \(C\),
\[
               \operatorname{diam}_{\rm int} C
                   \ \ge\ \tfrac12\int_0^{2\pi p}b(t)\,dt .      \tag{4}
\]
Indeed \(\beta\) decreases lengths from the intrinsic path metric to the circle with arclength \(b(t)\,dt\), and is onto. The quotient circle's diameter is half the indicated circumference, also when the weight vanishes on arcs. A uniform verified bound \(M\) on the relative phase speed gives \(\pi p/M\). Bounds varying along the measured angular levels can do better. The same proof works for any smooth real gauge in place of \(kd\cdot x\).

For \(0<a<\min_\gamma\rho\) on a nonzero winding loop \(\gamma\), the component \(C_a\) of \(\{\rho>a\}\cap C\) containing \(\gamma\) still maps onto the root circle. If \(L\) bounds \(|\nabla V|\) (the differential operator norm) on this core, its intrinsic diameter is at least \(\pi p a/L\). Consequently an upper intrinsic-diameter bound on \(C\) below this threshold requires a shortcut leaving the amplitude core between suitable points. If distances within the core are at most \(Q\) times those in \(C\), the cell itself has diameter at least \(\pi p a/(QL)\).

The norm bound for \(\nabla V\) alone gives no linear estimate by treating the phase cover as a metric target. The pulled-back Euclidean metric on its radius-\(a\) disk is the flat cone \(dr^2+r^2 d\beta^2\) with total angle \(2\pi p\). The disk has intrinsic diameter \(2a\) for **every** \(p\); a path approaching the tip joins even opposite sheets with this limiting length. A local Helmholtz field \(J_p(kr)e^{ip\theta}\) has winding \(p\) on arbitrarily small circles. Thus topological winding does not prescribe a minimum circumference for all winding loops, even at fixed wavenumber. This is a local eigenfield example, not a physical counterexample to a larger lower bound for the diameter of the whole cell. Unconditionally, the old \(2p\) phase-band volume bound and the Euclidean isodiametric inequality give
\[
             k\,\operatorname{diam}_{\rm int}C
                   \ \ge\ 2j_{n/2-1,1}(2p)^{1/n}.
\]

**Experiment outcome.** The incident-plane correction calibrates a transport test on arbitrary multiply connected cells and on their observable amplitude cores. Near an isolated charged zero the phase speed can diverge in every sheet, and the core's intrinsic distances can exceed the cell's distances. No assumption on the behavior at infinity controls this local division by \(\rho\).

## At least p distinct scattered-amplitude basins per physical cell

Every \(C\) contains at least \(p\) distinct whole exterior components of \(\{|w|<1\}\), all bounded, with a separately attained minimum on each. It also contains at least \(p\) distinct whole exterior components of \(\{|w|>1,\ |U|<2\}\). Both counts refer to the ordinary scattered field of the prescribed plane, with its actual unit normalization. The known single-basin test followed by the same winding argument gave one component of each of \(\{|w|<1\}\) and \(\{|w|>1\}\). For the higher-count overshoots the cutoff \(|U|<2\) keeps the different lifted sheets distinct. [Single-basin and finite-list tests](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/volume-above-a-scattered-amplitude-threshold.md)

Choose a continuous \(p\)-th root \(W\) of \(V\) on \(C\), using the winding divisibility. Extend it by zero to all of \(\mathbb R^n\). This extension is continuous since \(|W|=\rho^{1/p}\to0\) on the bounded cell frontier. There exists a loop \(\gamma\subset C\) on which \(W\) has nonzero winding. The image of \(W\) contains the full disk \(|z|<\min_\gamma|W|\): otherwise an omitted nonzero \(z\) in that disk would give a map to \(\mathbb C\setminus\{z\}\) taking the contractible ambient loop to a loop with nonzero winding about \(z\). All nonzero values so attained lie in the cell.

The disk \(\{v:|v-1|<1\}\) lies in the right half-plane and has \(p\) disjoint inverse branches under \(z\mapsto z^p\). Each is hit by \(W\), since the \(p\) roots of any sufficiently small positive real \(v\) are all attained. Their points lie in distinct components of \(\{|w|<1\}\), because \(|w|=|V-1|\) and a component cannot change sheets. The cell frontier has \(|w|=1\), so these are whole exterior components; their minima below one are attained by continuity on the compact closures. Similarly the set \(\{|v-1|>1,\ |v|<2\}\) misses the nonnegative real ray, so its \(p\) angular sheets separate; every sheet is hit at a root of a sufficiently small negative \(v\). The same frontier argument gives the asserted truncated overshoots.

More quantitatively let \(a_*=\sup_\gamma\min_\gamma |U|\), over the nonzero winding loops of this cell. For any \(0<\eta<1\) with \(1-\eta<a_*\), the same \(p\) sublevel components already occur at threshold \(\eta\): choose \(v\in(1-\eta,\min(a_*,1+\eta))\) and use the \(p\) roots as above. Thus the exterior count of bounded subunit basins divided by \(p\) bounds a candidate's number of bounded cells, and the earlier finite-list chamber count can use this stronger allowance. In the plane the earlier two-sided winding contour calculation already supplies multiple hits of sufficiently small carrier values, including on both sides of a suitable Jordan loop. The assertion here distinguishes entire bounded basins in every dimension. [Planar small-level contour results](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/winding-on-small-level-contours-and-the-finite-list.md)

The behavior of the prescribed plane at infinity yields another term. Let \(b\) be the number of bounded nonzero cells and let \(e=1\) if the unbounded nonzero component carries a nonzero winding, \(e=0\) otherwise. Then the total number of **bounded** exterior components of \(\{|w|<1\}\) is at least
\[
                                 p b+(p-1)e .
\]
On the unbounded component choose its root \(W\) so \(W\to1\) at infinity, which is possible since \(e^{-ikd\cdot x}U\to1\) uniformly. Extend by zero off that component, including into the solid. If it winds, the same contraction argument produces all \(p\) branches of the subunit disk. Only the branch containing the point 1 can meet the connected far sea, so the other \(p-1\) basins are bounded. They are disjoint from all basins previously charged to bounded cells. The truncated overshoot count is at least \(p(b+e)\), since every overshoot is bounded by outgoing decay. This additional count uses the actual relative phase at infinity.

**Experiment outcome.** The anchored carrier turns global divisibility into separate local minima of the actual scattered amplitude. Counting these minima can reject a candidate with a known chamber requirement. The far field determines the exterior germ; applying the count in a proposed hidden cell uses the specified candidate's continuation.
