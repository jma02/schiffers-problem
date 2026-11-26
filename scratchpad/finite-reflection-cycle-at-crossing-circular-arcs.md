# One traveling plane wave separates any exposed transverse crossing of genuine planar circular arcs

Let two admissible bounded planar sound-soft obstacles with connected physical exteriors have open circular boundary arcs of positive finite radii whose relative interiors meet transversely at \(p_0\). Assume their local common exterior sector is in the unbounded common exterior. For every \(k>0\) and every prescribed real incident unit direction, their complex far fields differ. The radii and the crossing angle are unrestricted. The other portions of their boundaries may be arbitrary admissible \(C^2\) walls.

The proof uses analyticity across the physical arc only at the observed crossing. At a rational angle the circle reflections give a finite cycle of *characteristic paths*. The paths through the interiors of the bodies carry analytically continued germs. Only one characteristic needs a physical access path to infinity. Its incident exponential fixes amplitudes at both ends of the cycle.

The argument also gives a fact about a single physical field. At a point in its connected exterior, or at a point admitting its analytic continuation from that exterior through a regular boundary patch, a zero germ cannot contain two transverse circle arcs of finite positive radii. Two one-sided analytic traces at the same point suffice when this full field germ is independently available. The continuation through a corner of the native obstacle is a separate hypothesis. The irrational-angle obstruction to local Helmholtz nodal crossings is classical. The rational-angle calculation below uses the incident wave and the radiation condition. [Fernández-Bertolin, Gröchenig and Jaming, non-crossing lemma](https://arxiv.org/abs/1711.05520)

## Local reduction and the reflection cycle

Suppose the data agree. Equality in the unbounded joint exterior and analytic continuation across the regular circular wall give one analytic Helmholtz germ \(U\) with both zero traces. Its two real phases are independent. A dependence would propagate in the native exterior to the traveling plane plus a decaying scattered field. At each positive order \(n\) the space of possible leading homogeneous harmonic polynomials on the two tangents has at most one real dimension. Thus two distinct orders must occur. Each is divisible by \(q\) when the angle of the tangent lines is \(\alpha=h\pi/q\) in lowest terms, and an irrational angle already contradicts the existence of one nonzero phase. [Local crossing argument](denominator-five-circular-wall-crossings.md)

Identify physical points with complex numbers. In independent coordinates \(z=x+iy,\ w=x-iy\), put
\[
 P=k^2/4,\quad a=ik\bar d/2,\quad b=ikd/2,\quad ab=-P,\qquad I=e^{az+bw}.
\]
The two complex circles have maps
\[
 S_i(z)=\bar c_i+\frac{r_i^2}{z-c_i},\qquad
 J_i(w)=c_i+\frac{r_i^2}{w-\bar c_i}\qquad(i=1,2).
\]
Write \(T=J_2S_1\). It fixes the two intersections \(p_0,p_1\) and has order \(q\), as seen in the Möbius chart straightening both circles to lines. Starting with a variable characteristic \(Z\), form the \(2q\) nodes
\[
 z_j=T^jZ,\qquad w_j=S_1(z_j)=S_2(z_{j+1}),\qquad j\bmod q .
\]
All \(z_j\) start at \(p_0\), all \(w_j\) at \(\bar p_0\). Consecutive edges use \(S_1,S_2\), respectively. Among the \(z_j\), only \(z_0\) tends to infinity as \(Z\to\infty\), since every nonidentity power of \(T\) fixes precisely \(p_0,p_1\). Among the \(w_j\), at most one tends to infinity, by injectivity of \(S_1\). Both neighbors of any infinite node have finite endpoints.

Take the characteristic anchors \(z_A,w_A=\bar z_A\) at a physical exterior point sufficiently close to \(p_0\) in the germ neighborhood. The scattered traces \(f(z)=(U-I)(z,w_A)\), \(g(w)=(U-I)(z_A,w)\) start as fixed ordinary germs. For \(W=U-I\), or for \(W=U\) with its corresponding total traces, the Goursat formula is
\[
 W=f(z)+g(w)-W_A R(z-z_A,w-w_A)
  +\int_{z_A}^z R_1(z-s,w-w_A)f(s)\,ds
  +\int_{w_A}^w R_2(z-z_A,w-t)g(t)\,dt ,
\quad R(u,v)=\sum_{\ell\ge0}\frac{(-Puv)^\ell}{(\ell!)^2}.
\]
Here \(R_j\) is differentiation in argument \(j\). On either complex circle \(W=-I\) for scattered traces and \(W=0\) for total traces. Specifying one trace along a path determines the other on its image by this equation. It is a scalar Volterra equation of the second kind, with analytic bounded kernel on compact regular path segments. Picard iteration locally continues the unknown holomorphic germ. The usual integral formula follows also by termwise differentiation and the two characteristic initial values. [Goursat representation and circle transfer](../Schiffer_Ansh/scratchpad/disk-array-schottky.md)

Choose the \(Z\)-path from \(p_0\) through the collar into the native exterior and on to a ray \(Z=\rho s,\ s\to+\infty,\ |\rho|=1,\ a\rho>0\). On the compact part avoid the finitely many poles of the node maps. Near \(p_0\) the germ supplies the short path to the nearby anchor. In the exterior the native single-layer representation has squared distance \((Z-y)(w_A-\bar y)\) for wall sources \(y\). Its fixed opposite anchor stays clear of their conjugate coordinates. Hence \(f(Z)\) continues along this path and on its terminal ray is \(O(e^{C\sqrt s})\), including harmless polynomial factors. Indeed the kernel has argument \(O(\sqrt s)\) and on a fixed continuation determination the Hankel function is bounded by this exponential, also if the continuation adds a regular Bessel kernel. The compact part can be taken piecewise smooth with bounded total variation and positive source clearance after leaving the collar. Along it the windings are uniformly bounded over the wall sources. The terminal ray can always start outside a ball containing the obstacles.

Starting from this \(f\), traverse the edges by successive scalar Volterra solves. At every finite path time all node maps are regular. Two constructions arriving at the same node trace on the same parametrized path continue the same initial germ and hence coincide. This proves the circle identities along the whole cycle without assuming that its other paths avoid material, native branch cuts or singularities of an independently specified continuation.

## Amplitudes at a single infinite node

At the two neighbors of \(z_0=Z\) let \(g_i=g(S_i(Z))\) be the reached scattered trace. On the growing ray,
\[
  g_i=-e^{aZ+b\bar c_i}
        \left(1+\frac{2b r_i^2}{Z}+O(|Z|^{-2})\right).                  \tag{1}
\]
Here and in the estimates below, compact history integrals at a finite pair are bounded and at a pair with one infinite coordinate are \(O(e^{C\sqrt s})\).

For clarity, the unknown integral in its Volterra equation, on the ray, has kernel
\[
 K_i(Z,V)=R_2(Z-z_A,S_i(Z)-S_i(V))S_i'(V)
\]
with integration in \(dV\). The other integral has the subexponential bound above by the native estimate on \(f\) and the Bessel series. For \(Z=\rho s, V=\rho v,\ s/2\le v\le s\), the Bessel series gives
\[
 K_i(Z,V)=\frac{P r_i^2}{Z}
   +O\!\left(\frac{(1+s-v)^2}{s^2}e^{C\sqrt{s-v}}\right).
\]
Indeed \(S_i'(V)=-r_i^2/(V-c_i)^2\), the constant term of \(R_2\) is \(-P(Z-z_A)\), and its remaining relative bound is \(O(|(Z-z_A)(S_i(Z)-S_i(V))|e^{C\sqrt{s-v}})\), with the product \(O((s-v)/s)\) on this interval. On the earlier part of the ray above a fixed large initial radius the kernel is \(O(s e^{C\sqrt s})\). After weighting by \(e^{-(a\rho)(s-v)}\), this part has exponentially small integral for \(v\le s/2\); the near part has integral norm \(O(1/s)\). On a sufficiently late tail the weighted equation is a contraction, giving \(g_i=O(e^{a\rho s})\), then \(g_i=-e^{aZ+b\bar c_i}(1+O(1/s))\). Substituting this leading estimate in the integral gives \(-e^{aZ+b\bar c_i}P r_i^2/(a Z)+O(e^{a\rho s}/s^2)\), using \(\int^Z e^{a V}\,dV\sim e^{a Z}/a\). The incident term is \(e^{aZ+b\bar c_i}(1+b r_i^2/Z+O(s^{-2}))\). Since \(P/a=-b\), solving for \(g_i\) gives (1).

Across an edge at which both coordinate maps have finite limiting values, the opposite trace is the negative of the known trace modulo \(O(e^{a\rho s}/s^2)\) if the known trace is \(O(e^{a\rho s})\). Both kernels are bounded and both coordinate speeds are \(O(s^{-2})\), since the maps are Möbius with finite values at infinity. The same exponential weighting first bounds the unknown and then bounds each terminal integral by \(O(e^{a\rho s}/s^2)\). The incident term is bounded there. One may equally use total traces, since they differ from their scattered traces by bounded terms at finite coordinates with the other anchor fixed.

If all \(w_j\) are finite at the end, the other path between the two neighbors in (1) has \(2q-2\) finite-to-finite edges. Its even number of sign changes equates the two displayed expansions through relative order \(1/Z\). Consequently
\[
 e^{b(\bar c_1-\bar c_2)}=1,\qquad r_1=r_2 .                             \tag{2}
\]
The centers are different by transversality. Thus \(d\) is parallel to \(c_1-c_2\) and \(k|c_1-c_2|\) is a nonzero multiple of \(4\pi\).

## The second infinite node

Suppose \(w_j=W=LZ+D\) tends to infinity. The physical anticonformal map \(Z\mapsto\overline{LZ+D}\) fixes both intersections and infinity. It is the Euclidean reflection in the line \(p_0p_1\): in coordinates making those two points real its linear coefficient and translation are fixed by the two fixed points. In particular
\[
                 L(c_1-c_2)=-\overline{c_1-c_2}.                         \tag{3}
\]
Here the centers lie on the perpendicular bisector of the chord. The two finite neighbors of \(W\) are \(x_i=J_i(W)\to c_i\). Their reached total first traces at the fixed opposite anchor have leading terms
\[
        f^{\rm tot}(x_i)=C_i e^{aZ}(1+O(1/s)),\qquad C_i=e^{b\bar c_i}.
\]
In fact the chain from \(z_0\) starting with circle \(i\) ends with that same circle at \(W\). From the primary neighbor to the last finite first trace there are an odd number of edges, so the minus sign of (1) becomes a plus. The notation \(f^{\rm tot}\) always uses the corresponding reached paths, even when the physical endpoint alone does not specify a sheet.

At this infinity put \(\lambda=a/L\) and use the Goursat identity for *total* traces. Its transfer gives
\[
                   C_1/C_2=\exp[-P(c_1-c_2)/\lambda].                   \tag{4}
\]
Here are details allowing the trace at this second infinity to be entirely nonphysical. Move the fixed first anchor to \(x_A\) on the reached first path sufficiently close to \(c_1\), keeping \(w_A\) fixed. Both edges can use the same lifted anchor by returning along the fixed compact prefix to the old anchor before following the other first path. This is an application of the same Goursat formula on the product of the continued paths; the first traces are unchanged. Write \(G_A(W)=U(x_A,W)\). In the zero-circle equation at \((x_i(W),W)\), the first-coordinate integral and base term are \(o(e^{a\rho s})\). For the first integral, on \(s/2\le v\le s\) its kernel \(R_1(x_i(W)-x_i(L\rho v+D),W-w_A)\) is bounded by \(Cs\,e^{C\sqrt{s-v}}\) and its path speed is \(O(s^{-2})\). The earlier range costs \(O(e^{C\sqrt s})\) times a polynomial and \(e^{a\rho s/2}\). Thus the terms left in that equation, divided by \(e^{aZ}\), are \(C_i+o(1)\), \(G_A(W)/e^{aZ}\), and the weighted convolution of \(G_A\) with \(R_2(x_i(W)-x_A,W-W')\).

On the first edge take \(x_A\) so close and the initial tail so late that \(|x_1(W)-x_A|<\eta\), where
\[
 P\eta\int_0^\infty e^{2\sqrt{P\eta u}-(a\rho)u}\,du<1/2 .
\]
The weighted tail convolution has norm below \(1/2\), since \(|L\rho|=1\). Hence \(G_A(W)/e^{aZ}\) stays bounded. For a constant limiting amplitude \(B\), the limit of the direct term plus its convolution is \(B\exp[-P(c_i-x_A)/\lambda]\). This follows by integrating the power series of \(R_2(c_i-x_A,L\rho u)L\rho\) against \(e^{-(a\rho)u}\) on \(u\ge0\). Dominated convergence follows from the square-root exponential kernel bound for every fixed bounded \(c_i-x_A\). Choose \(B=-C_1\exp[P(c_1-x_A)/\lambda]\). Subtract its constant trial amplitude in the first weighted equation. The bounded difference satisfies an equation with forcing tending to zero and tail norm below \(1/2\); splitting off any fixed prefix yields a limiting supremum at most half itself. Thus the amplitude actually tends to \(B\). Substitution in the second edge by dominated convergence yields (4).

By \(ab=-P\) and (3), (4) gives
\[
                       e^{2b(\bar c_1-\bar c_2)}=1 .                      \tag{5}
\]
Consequently \(d\) is parallel to the center difference and \(k|c_1-c_2|\) is a nonzero multiple of \(2\pi\).

## The local frequency cannot obey the spacing

Use the inverse straightening chart \(F(u)=p_0+A u/(1-Bu)\), scaled to \(|B|=1\); then \(|A|=|p_0-p_1|\). Its potential is \(t|1-Bu|^{-4}\), where \(t=k^2|p_0-p_1|^2\). In both cases just found the two tangent angles relative to the chord are rational multiples of \(\pi\). With a second infinity, the chord reflection belongs to the two-circle group, so in the straightening chart its line is one of the dihedral mirrors, whose angles differ from either initial line by an integer multiple of \(\pi/q\). Indeed the chart takes the chord line to the line through zero and its pole and conjugates every physical circle reflection to reflection in the corresponding straight line. In the first case (2) makes the two circles chord-reflections of each other, so their tangents bisect symmetrically about the chord. On normalizing the physical chord endpoints to 0 and 1, a tangent with chord-relative angle \(\theta\) has center \(1/2-i\cot(\theta)/2\). Both cotangents are finite and algebraic. Hence \(|c_1-c_2|/|p_0-p_1|\) is nonzero algebraic. Either spacing (2) or (5) now implies that \(t\) is transcendental, by transcendence of \(\pi\).

To test that parameter locally, start a normalized real leading harmonic of order \(n\in q\mathbb N\). For rays at \(0,\alpha\) take the leading term \(\sin(n\theta)\). In a degree-\(n+j\) angular row use imaginary parts of modes \(e^{i(n+l)\theta}\) times complex coefficients. Each particular coefficient is obtained by multiplying earlier rows by the negative potential and dividing the resulting offset-\(l\) coefficient by \((j-l)(2n+j+l)\), for \(|l|\le j-2\). At a nonresonant row the unique free top harmonic cancels both ray values. At \(j=q\) the trace difference (after division of the upper trace by \(e^{in\alpha}\) and subtraction of \(\sigma=(-1)^h\) times the lower trace) eliminates the top harmonic. An analytic germ requires the resulting polynomial in \(t\) to vanish at the physical parameter. Its coefficients are algebraic in the geometries above. In fact the potential rows are polynomial in \(B,\bar B,t\), the trigonometric constants and \(B\) here are algebraic, and the nonresonant solves use constant nonzero determinants. At transcendental \(t\), every coefficient of this polynomial must vanish.

Only the direct potential term from the leading harmonic contributes to the coefficient linear in \(t\): all nonleading rows before resonance are \(O(t)\). In a general final row \(M\) its contributions, before taking the ray trace, at offsets \(l=2s-M\), \(1\le s\le M-1\), are
\[
             -\frac{s}{4(n+s)}\,B^{2s-M}.
\]
Indeed the potential coefficient at relative degree \(M-2\) is \(s(M-s)B^{2s-M}\) after removing \(t\) and the particular denominator is \(4(M-s)(n+s)\).

With a second infinity put \(\theta=2\arg B\), so both \(e^{i\theta}\) and \(e^{i(\theta+2\alpha)}\) are \(q\)-th roots of unity and \(B^q=\pm1\). Neither root equals one since neither original ray is the pole line (both circles are genuine). The first-resonance trace at \(M=q\) consequently has linear coefficient \(\sigma B^{-q}/4\) times
\[
 n\int_0^1 x^{n}(1-x^q)
 \left\{\frac{\sin(\theta+2\alpha)}{1-2x\cos(\theta+2\alpha)+x^2}
          -\frac{\sin\theta}{1-2x\cos\theta+x^2}\right\}dx .              \tag{6}
\]
Here \(s/(n+s)=1-n/(n+s)\); the unweighted sine sums vanish and the weighted sums follow by a finite geometric series. The bracket changes sign at most once and is not identically zero. Its numerator is
\[
 2\sin\alpha\,[(1+x^2)\cos(\theta+\alpha)-2x\cos\alpha].
\]
On \(0<x<1\), \(x+x^{-1}\) is strictly decreasing. Identical vanishing would force \(\cos\alpha=\cos(\theta+\alpha)=0\) and hence \(\alpha=\pi/2,\ \theta=0\bmod\pi\), making at least one of the two roots equal one. A nonzero weight with at most one sign change has a zero Mellin integral for at most one positive \(n\): after a zero at \(n_0\), subtract the constant \(x_*^{\,n-n_0}\) from \(x^{n-n_0}\), where \(x_*\) is the sign-change location. The resulting integrand has constant strict sign almost everywhere. Thus at most one of the two distinct real phase orders can have zero linear coefficient.

With only one infinity use (2) and put \(B=1\), with the two lines at angles \(\pm\beta\), \(0<2\beta<\pi\), \(2\beta=h'\pi/q\) reduced. The pole line is the real axis. Here \(h'\) is odd, since for even \(h'\) that axis is a dihedral mirror and gives a second infinite node. Project each solution onto the reflection parity of its leading term. Use the angular basis \(\sin((n+l)\theta-n\beta)\), whose upper-ray values are \(\sin(l\beta)\) and whose lower zeros follow by parity. The one free harmonic of this parity cancels the upper trace through \(j<2q\) because \(\sin(j\beta)\ne0\). At \(M=2q\) its upper trace vanishes and the particular trace must vanish. The recurrence again produces a polynomial over the algebraic numbers. Its linear coefficient, by the same direct formula, is a nonzero constant times
\[
           n\sin(2\beta)\int_0^1
               \frac{x^n(1-x^{2q})}{1-2x\cos(2\beta)+x^2}\,dx .
\]
Indeed \(\sin((2s-2q)\beta)=(-1)^{h'}\sin(2s\beta)\). This integral is strictly positive up to its displayed nonzero prefactor. Even one real phase is incompatible with the transcendental \(t\). This exhausts the cycle cases.

The global conclusion concerns the full traveling incident wave plus its outgoing scattered field. One real local Helmholtz germ can vanish on two genuine crossing circles at exceptional frequencies, as happens for specific sixty- and forty-five-degree configurations. The argument above uses the physical characteristic growth to impose a frequency spacing before testing the local polynomials. It does not require either wall to contain its whole supporting circle and gives no conclusion for a hidden crossing without an accessible common germ. [Local examples](../Schiffer_Ansh/scratchpad/soft-circle-local-germ-existence.md)
