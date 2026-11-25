# Compact continuation for planar Laurent-polynomial sound-hard obstacles

Fix one traveling incident plane wave and any positive wavenumber. Let the true obstacle be the interior of the regular Jordan image of the unit circle under its normalized exterior conformal map

\[
 f(t)=a t+a_0+\sum_{j=1}^m a_{-j}t^{-j},\qquad a>0,\quad a_{-m}\ne0.
\]

The exact complex far field has **only finitely many admissible planar sound-hard rivals**, including disconnected rivals of arbitrary initial size, curvature, and component count. This applies to nonelliptical algebraic ovals of arbitrarily large degree. The rivals have the prescribed Neumann condition, compact \(C^2\) boundary, and connected exterior.

## Experiment 1. Continue the field through every real branch point

Write \(s=\log|t|\), \(\theta=\arg t\), \(U=u\circ f\). The physical equation and wall condition are

\[
 U_{ss}+U_{\theta\theta}+k^2K U=0,\qquad U_s(0,\theta)=0,\qquad K=|tf'(t)|^2.
\]

The [compact-cylinder propagation experiment](critical-wall-extrema.md) gives a single-valued analytic solution on every finite cylinder. Here is why its estimates apply to arbitrarily large *fixed* \(k\). Fix a negative target depth \(T\) and choose \(T<B<A\). On \(0\le s\le L\) the physical solution is bounded, with \(L>B\). Reflect \(U,K\) evenly across the Neumann wall. The reflected equation holds weakly. For \(K\) on this physical collar the sum of its angular Fourier coefficients weighted by \(e^{A|n|}\) is uniformly bounded, since it is a trigonometric polynomial of fixed degree.

Take \(w(s)=B(1-|s|/L)\), so \(|w'|<1\), and put \(N_M=\sup_{|s|\le L,n}e^{w(s)\min(|n|,M)}|U_n(s)|\). The interval Dirichlet Green kernel for \(-\partial_s^2+n^2\), \(n\ne0\), is bounded by \(e^{-|n||s-s'|}/(2|n|)\). The homogeneous endpoint contribution times the weight is bounded by a constant times the physical supremum. The convolution \(K U\) costs at most a constant times \(N_M\) and the integrable radial weight \(e^{-(1-B/L)|n||s-s'|}\). Thus the inhomogeneous contribution to the weighted coefficient is bounded by \(C k^2 N_M/n^2\), independently of \(M\). Choose \(n_0\) so that \(Ck^2/n_0^2<1/2\). The finitely many lower modes are bounded by \(e^{Bn_0}\sup |U|\). Taking the supremum and then \(M\to\infty\) gives \(|U_n(0)|\le C_{B,k}e^{-B|n|}\). The other initial values are \(U_n'(0)=0\).

Propagate to \(-T\le s\le0\) with the original coefficient. The free mode propagator over a distance \(h\) for the pair \((U_n,U_n'/(1+|n|))\) has norm at most \(C_T e^{|n|h}\). Use an angular weight \(e^{(b+T-|s|)|n|}\), with \(0<b<B-T\). Its decrease pays for the free growth. On this compact strip \(K\) has bounded weighted convolution norm. Duhamel iteration converges by the ordered integration volumes \(T^j/j!\). A smaller residual angular weight gives all fixed angular derivatives, and the equation gives the radial derivatives. The resulting solution is smooth across \(s=0\) and is real analytic by analytic elliptic regularity, even where \(f'=0\). Overlapping strips agree by the physical Cauchy data. In particular \(U\) lives on the cylinder itself.

**What worked.** Large fixed \(k\) changes only the high-mode cutoff. A bound on the measured physical field is enough for qualitative continuation. No angular separation of variables is required. **Where it stops.** A rational map with a pole away from zero inside the disk gives singular coefficients before the cylinder reaches its negative end. The estimate only propagates up to the pole's radius for that map.

## Experiment 2. Count all walls on the physical plane

Choose a disk \(B_R\) containing the closures of all competitors, using the [oblique-support enclosure](reciprocity-and-confinement.md). Both ends of the parameter cylinder map uniformly to physical infinity. Thus \(f^{-1}(\overline B_R)\) is compact. Let

\[
 H(s,\theta)=\det\left(\partial_{(s,\theta)}(\Re U,\Im U)\right).
\]

This scalar is real analytic and nontrivial. On the physical sheet at a point of independent real gradients this follows by conformality. Such a point exists because the nonzero outgoing far field gives an oscillating interference determinant along an oblique ray. The image under \(f\) of \(H=0\) on the compact set, together with the finitely many critical values in the disk, is a compact subanalytic set of dimension at most one. Its triangulation is a finite graph. The compact-projection and triangulation details are those of [finite elliptic fibers, Experiment 2](finite-elliptic-fibers.md).

For any rival, join the exterior side of a regular wall point to the exterior physical sheet by a path in its own connected exterior avoiding the critical values. One can start inside the common enclosure near its boundary and stay there, since that boundary has a collar disjoint from both obstacles. Lift the path on the finite cover. The transported solution agrees with the rival field there by Rellich and unique continuation. The last local inverse extends through the regular wall point, so the Neumann condition puts that point in the projected zero set. The critical values were included separately. Every rival wall is an embedded circle in the finite graph. There are finitely many such circles because an embedded circle includes every open edge that it meets. There are finitely many possible unions of their filled Jordan interiors.

The same proof works for any exterior map analytic for \(|t|>e^{-A}\) for which some \(0<T<A\) has \(f(\{|t|=e^{-T}\})\cap\overline B_R=\varnothing\). Here \(R\) must contain all rivals at the specified frequency. The bounded part between the inner barrier and infinity is the proper continuation surface needed in the proof. In the mode argument choose \(T<B<A\), use a slightly larger angular strip for the physical-collar coefficient, and on the negative side use a width below \(A-|s|\). This covers analytic perturbations of each fixed Laurent oval at every specified frequency. Choose an inner contour where the original \(f\) lies beyond the common enclosure by a positive margin. Small smooth perturbations have uniform far-field gradient bounds tending to zero with radius, by fixed-outer-boundary well-posedness and the exterior representation on that fixed boundary. Consequently one \(R\) works throughout a neighborhood. Require the perturbed maps to stay close on the contour and analytic on a slightly wider annulus. This includes maps with off-center interior poles and maps with essential singularities deeper inside the barrier.

**What worked.** The rival can use different analytic branches in different exterior charts. Taking the whole compact projected graph counts those possibilities. The same data leave only *finitely many* bad second incident directions, since each distinct pair among the finitely many candidates has only finitely many failure angles by all-incidence uniqueness and incident-angle analyticity. [Deterministic second-incidence argument](planar-countability.md) **Where it stops.** A finite graph may contain several closed cycles. Projections of different sheets may also introduce spurious joins.

## Experiment 3. Validate cycles on a finite cover

List the unions \(K\) of the finitely many disjoint filled \(C^2\) circles in the graph. For each, remove the finite set \(P\) of critical values from \(B_R\setminus\bar K\). This punctured exterior inside \(B_R\) is connected since the outer collar is disjoint from \(K\) and the full exterior of the admissible candidate is connected. Take the connected component of its cover reached by the known exterior germ. Check two conditions.

1. The values of \(U\) on this component agree over all lifts of each regular exterior point. It suffices to test equality as analytic germs over one small regular exterior ball. Continuation along paths in the finite covering transports the sheet pairs. Equivalently integrate the squared difference for every pair over that ball.
2. For the descended field the Neumann derivative vanishes on the interiors of all regular boundary edges. Each is an analytic identity on an interval, obtainable from the lifted field and the physical tangent. One may integrate its squared modulus on a compact subinterval of every analytic open edge.

These conditions are also **sufficient**. Off \(P\) the descended field solves Helmholtz and agrees with the measured radiating germ. Near any critical value \(p\), boundedness of \(U\) on the compact cover gives a bounded physical field. Its gradient is \(O(|z-p|^{-1+1/q})\) for maximum ramification order \(q\), by factoring the analytic projection locally as a \(q\)-th power. The same bound holds up to a boundary sector on its exterior side. Thus the local field has finite energy and its flux across an excised circle tends to zero. Removing these excisions in the weak Neumann identity proves the correct equation and boundary condition also at \(P\). Regular boundary vertices give the same conclusion with bounded gradient. Gluing to the measured far germ on the outer collar gives the actual direct solution by exterior uniqueness. Exact uniqueness is equivalent to precisely one candidate passing these two tests. A simpler sufficient condition is that the graph has only one regular embedded Jordan circle.

**What worked.** Geometry recovery reduces to finitely many cycle and analytic-identity tests on the continued field. The criterion eliminates spurious sheet switches and validates disconnected candidates as well. **Where it stops.** No numerical error tolerance or effective cost for a zero-identity test follows. Nor do the criteria yet assert that every Laurent oval has exactly one passing union.
