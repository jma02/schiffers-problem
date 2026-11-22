# Local isolation for a fixed planar sound-hard obstacle

**Theorem.** Fix one incident plane wave, any positive wavenumber \(k\), and a bounded planar Jordan obstacle with smooth boundary \(\Gamma\), with the Neumann condition. There is an \(\varepsilon>0\) such that every \(C^2\) Jordan competitor whose boundary is a normal graph \(t=h(s)\) over \(\Gamma\), with \(\|h\|_\infty<\varepsilon\), has a different full complex far field unless \(h=0\). Heights may change sign. A \(C^{4,\alpha}\) reference boundary, \(0<\alpha<1\), suffices by boundary Schauder regularity. The proof needs three continuous derivatives of the total field at the boundary. The radius may depend on the reference obstacle and the incident wave.

## Experiment 1. Detect a second wall from normal derivatives

Let \(s\) be periodic arclength along \(\Gamma\), \(t\) signed distance increasing outward, and choose the curvature convention for which the metric is \(dt^2+(1+\kappa(s)t)^2ds^2\). Write \(u(s,t)\) for the total field on the exterior side. Identify complex numbers with vectors in \(\mathbb R^2\) and put \([v,w]=\operatorname{Im}(\bar v w)\). Define

\[
Q(s,t)=[u_s,u_t],\qquad U(s)=u(s,0).
\]

On every hard curve where the field is defined, the two real gradients are both tangent to the curve, so \(Q=0\). The vanishing is coordinate invariant since the coordinate Jacobian is invertible in the tube.

The equation in these coordinates is

\[
u_{tt}+\frac{\kappa}{1+\kappa t}u_t+
\frac{u_{ss}}{(1+\kappa t)^2}
-\frac{t\kappa'}{(1+\kappa t)^3}u_s+k^2u=0.
\]

The Neumann trace gives \(u_t(s,0)=0\). Evaluating and differentiating the equation at \(t=0\) gives

\[
A:=u_{tt}(s,0)=-U''-k^2U,\qquad
B:=u_{ttt}(s,0)=-3\kappa A-2\kappa k^2U+\kappa'U'.
\]

Here \(u_{st}(s,0)=u_{sst}(s,0)=0\) by tangential differentiation of the Neumann trace. Thus \(Q(s,0)=0\) and

\[
Q_t(s,0)=[U',A],\qquad Q_{tt}(s,0)=[U',B].
\]

The function \([U,U']\) cannot vanish on an open boundary arc. Otherwise there is a subarc on which \(U\ne0\), since zero Cauchy data would give the zero total field. On this subarc the derivative of the argument of \(U\) is zero. A fixed real projection \(v=\operatorname{Re}(c u)\), \(c\ne0\), then has zero Cauchy data there. Extension of \(v\) by zero through that subarc solves the same equation weakly, so unique continuation makes \(v\) vanish throughout the exterior. Along \(x=rd\), where \(d\) is the incident direction, \(v=\operatorname{Re}(c e^{ikr})+o(1)\), a contradiction.

If \(Q_t\) is nonzero somewhere on the boundary, choose a closed interval \(I\) of positive length where it stays separated from zero. Otherwise it vanishes everywhere, and

\[
Q_{tt}(s,0)=-2\kappa(s)k^2[U'(s),U(s)].
\]

A closed Jordan curve cannot have identically zero curvature. Curvature is nonzero on some arc, and \([U',U]\) is nonzero somewhere on that arc. Shrink to a closed interval \(I\) where \(|Q_{tt}(s,0)|\) stays separated from zero. In either case a uniform Taylor estimate on \(I\) gives a \(\delta>0\) such that \(Q(s,t)\ne0\) on \(I\times(0,\delta)\). If the field extends through a subarc to negative \(t\), the same Taylor estimate holds on both sides on any compact subinterval there.

**What worked.** At a suitable arc the vanishing order of the determinant in the normal direction is at most two. The curvature term handles the case in which the entire first-order test vanishes.

**Where the calculation stops.** It yields a collar along one arc. Zeros of the determinant farther from that arc remain possible. A zero itself is only a necessary condition for a hard wall.

## Experiment 2. Competitors on both sides of the boundary

Assume a sequence of distinct equal-data competitors with \(\|h_j\|_\infty\to0\). In the fixed tubular chart the outer boundary of the union with the true obstacle is \(t=\max(0,h_j)\). Its exterior is connected. Indeed a continuous graph of sufficiently small height in a tubular neighborhood is obtained from \(\Gamma\) by a homeomorphism, using a cutoff translation of the normal coordinate strictly increasing in that coordinate. Rellich's lemma and unique continuation give equality of the total fields above this graph.

For all sufficiently large \(j\), \(h_j\le0\) on \(I\). At a point with \(h_j(s)>0\) the reference field is regular across the rival wall and has the rival's Neumann condition by exterior agreement. This would give \(Q(s,h_j(s))=0\) in the zero-free exterior collar.

We use the planar boundary-contact lemma in [the earlier contact experiment, section 1](hard.md). Two equal-data \(C^2\) Jordan obstacles that coincide on an open arc with the same interior side and the unbounded common exterior beside that arc coincide globally. The lemma propagates local equality through any endpoint, using the one-sided leading harmonic expansion of a real projection of the total field whose value there is zero. In the present application the connected graph exterior verifies exposure.

Fix a large index \(j_0\). If \(h_{j_0}\) vanishes on all of \(I\), the contact lemma already gives equality. Otherwise there is an open subinterval where \(h_{j_0}<0\). The field of this one rival provides a Helmholtz extension of the reference field through that subarc. On a smaller closed interval \(J\) of positive length there is a strip \(J\times(-\delta',\delta')\) in the rival's exterior, with a two-sided zero-free determinant for \(0<|t|<\delta'\), by Experiment 1.

For every subsequent sufficiently small graph, its total field agrees with this extension above its wall in that strip. Indeed, the region between the graph and the fixed upper face of the strip is connected, and the fields already agree above \(t=0\). Its wall must have \(Q(s,h_j(s))=0\) by the Neumann condition. Thus \(h_j=0\) on the interior of \(J\), so the contact lemma gives equality. This contradicts the choice of the sequence and proves the theorem.

**What worked.** One inward-pointing rival supplies a common extension on an arc for every later comparison. This avoids estimating derivatives of any of the varying fields or requiring small derivatives of the graph heights.

**What remains.** The conclusion isolates one specified obstacle in its far-field fibre. The argument allows the possibility of distinct pairs of varying obstacles with their common far field approaching the reference pattern. It also allows a distant rival reproducing the exact reference pattern.

## Experiment 3. Test the need for the second derivative

On an annulus take the exact local solution \(u(r,\theta)=R(r)e^{in\theta}\), \(n\ge1\), where \(R\) is the real solution of the Bessel ODE with \(R(a)=1\), \(R'(a)=0\), and \(ka=n\). At the circle \(r=a\) the ODE gives \(R''(a)=0\) and \(R'''(a)=-2n^2/a^3\ne0\). In physical arclength \(s=a\theta\), \(Q=-(n/a)RR'\), so its first normal derivative vanishes and its second is \(2n^3/a^4\), in agreement with Experiment 1.

**What worked.** A circle resonance attains order two exactly, including the sign and factor in the curvature formula.

**Where the example stops.** This mode supplies local Cauchy data. It has one angular mode and cannot represent the prescribed plane wave plus an outgoing field throughout the exterior.
