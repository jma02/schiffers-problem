# A traveling incident wave forbids two different finite limits of characteristic zero tracks

Let \(k>0\), let \(U\) be the total for a prescribed real traveling incident plane and any bounded planar sound-soft obstacle, and put
\[
 Z=x_1+i x_2,\qquad W=x_1-i x_2,\qquad \lambda=k^2/4.
\]
The complexification satisfies \(U_{ZW}=-\lambda U\). We give a non-Laurent obstruction using the incoming wave.

**Two-level consequence.** Let \(f\) be regular and univalent on the closed unit exterior with a simple pole at infinity. Suppose \(f\) continues holomorphically from a rim neighborhood along a path in \(0<|t|<1\) to a pole \(p\ne0\), with a meromorphic germ at that pole. For any \(R>1\) the two planar sound-soft solids with walls \(f(\mathbb S^1)\) and \(f(R\mathbb S^1)\) have different complex far fields for every \(k>0\) and every prescribed traveling plane. The statement applies in particular to any two such levels of a rational map with an off-center pole, including after rescaling the smaller radius to 1. It also allows other singularities away from the selected continuation. The same proof allows a pole in a local finite branched coordinate.

The more general assertion below permits two different wall parametrizations. Its two tracks have to be zeros of the **same branch**, a requirement that cannot be dropped from the argument.

## 1. The characteristic assertion

Use a connected complex curve of regular \(Z\)-charts, possibly a covering over part of the physical plane. We use only a compact path between two chart points and small coordinate disks at its ends. Suppose the physical complexification has an analytic continuation to a neighborhood of this path times the logarithmic cover of \(|W|>R_0\), and there are zero tracks
\[
        U(\alpha(W),W)=U(\beta(W),W)=0.
\]
The endpoints of the path have finite physical coordinates \(a,b\). In their respective charts the tracks satisfy, throughout every fixed bounded interval of unwrapped arguments,
\[
 \alpha(W)=a+O(|W|^{-\nu}),\qquad
 \beta(W)=b+O(|W|^{-\nu}),\qquad
 |\alpha'(W)|+|\beta'(W)|=O(|W|^{-1-\nu})                           \tag{1}
\]
for some \(0<\nu\le1\). These estimates hold for converging Puiseux tracks. Assume the germ at \(Z=a\) with \(W\) on the continued branch can be continued **in \(W\) alone** back to a native exterior determination, with \(a\) in the physical exterior. Then
\[
                                  a=b .
\]
In the application below \(a,b\) belong to the same exterior and the \(Z\)-path is prescribed by the exterior parametrization. A straight segment between them need not lie in that exterior.

### Growth near one endpoint

Write \(V=U_Z\). In the chart at \(a\), the equation and the zero track give
\[
           V_W(Z,W)=-\lambda\int_{\alpha(W)}^Z V(\xi,W)\,d\xi .            \tag{2}
\]
Fix a ray in a bounded interval of unwrapped arguments. On the dyadic block \(r\le |W|\le2r\), the track lies in the disk \(|Z-a|\le K r^{-\nu}\) and has length \(O(r^{-\nu})\) there. Take \(K\) large and start at \(r\) large enough that the disk is within the fixed chart. On this disk, propagation from the start of the block to any of its points increases the sup norm of \(V\) by at most
\[
       \sum_{j\ge0}\frac{(C r^{1-\nu})^j}{(j!)^2}
             \le \exp(C_1 r^{(1-\nu)/2}) .                               \tag{3}
\]
Indeed the \(j\) ordered integrations along the \(W\)-ray give \(r^j/j!\). For these fixed ordered times, the \(j\) nested primitives in (2) have norm at most \((C_2 r^{-\nu})^j/j!\). Take the common contour following \(\alpha\) from the earliest time through the later times and then along the segment to \(Z\). In the outermost primitive start at the last track point. In each successive inner primitive start at its earlier track point and stop at the preceding integration variable on the contour. The integration parameters thus form a subset of the ordered simplex on the whole contour. Holomorphy on the disk allows precisely these choices, including on a contour with repeated points. This proves (3) by the convergent Volterra series.

The disks shrink on successive blocks. The same argument at \(b\) and integration from each zero track show that
\[
            |U(a,W)|+|U(b,W)|\le C\exp(C|W|^\gamma)
                  \quad\text{for some }\gamma<1/2.                       \tag{4}
\]
One can take any \((1-\nu)/2<\gamma<1/2\), thereby including polynomial growth when \(\nu=1\). Constants may depend on the finite interval of arguments. The estimate is uniform there by compactness on the starting circle. On a compact \(Z\)-path between the endpoints, (2) with a fixed extra length instead gives \(O(\exp(C\sqrt{|W|}))\) for \(V\) and \(U\). For this use the endpoint disk followed by the compact path and short final chart segments. On a path with several sheets the ordered primitives use the path restrictions in those charts.

### The Laplace transform and its return around zero

Take a sufficiently large positive \(W_0\) on one determination. For \(\Re\zeta>0\) start with
\[
        F(Z,\zeta)=\int_0^\infty e^{-\zeta t}U(Z,W_0+t)\,dt .
\]
Integrating the differential equation gives
\[
                    \zeta F_Z+\lambda F=V(Z,W_0).                       \tag{5}
\]
These transforms continue to the logarithmic cover of \(\zeta\ne0\) by rotating the terminal ray of integration in \(W\), keeping its initial point \(W_0\) and using an arc on a fixed large circle. More precisely use \(e^{-\zeta(W-W_0)}\,dW\) and a terminal direction with \(\Re(\zeta W)\ge c|\zeta|\,|W|\). Nearby directions are equivalent by contour deformation and the sublinear exponential growth above. A finite chain suffices on any bounded interval of arguments, and (5) continues with its original single-valued right side.

Write \(F_a(\zeta)=F(a,\zeta)\), \(F_b(\zeta)=F(b,\zeta)\). By (4), as \(\zeta\to0\) on any finite interval of unwrapped arguments,
\[
       |F_a(\zeta)|+|F_b(\zeta)|\le C\exp(C|\zeta|^{-\sigma}),
           \qquad \sigma=\gamma/(1-\gamma)<1.                         \tag{6}
\]
This follows by optimizing \(C r^\gamma-c|\zeta|r/2\) in the terminal integral. For \(|\zeta|\ge1\) on such an interval the bound is \(C\exp(C|\zeta|)\), including the fixed connecting contour.

Let \(\Delta F\) be the difference after one turn of \(\zeta\) and the initial determination, continued on the same logarithmic cover. Equation (5) yields
\[
                  \Delta F_a=e^{-\lambda(a-b)/\zeta}\Delta F_b .       \tag{7}
\]
Suppose \(a\ne b\). In \(T=1/\zeta\), choose a ray on which \(\Re(\lambda(a-b)T)=\lambda|a-b||T|\). By (6) and (7), \(\Delta F_a(1/T)\) is bounded by \(e^{-c|T|}\) on that ray for \(|T|\) large. On any finite sector it is bounded by \(C\exp(C|T|^\sigma)\). These two bounds force it to vanish.

Here are details of this last implication. Use a sector of opening \(\omega\) strictly between \(\pi\) and \(\min(2\pi,\pi/\sigma)\) with the decay ray as one edge. Rotate the sector to \(0<\arg T<\omega\) and set \(z=T^{\pi/\omega}\). The resulting function on the exterior of a half-disk in the upper half-plane has growth \(C\exp(C|z|^\rho)\), \(\rho=\sigma\omega/\pi<1\), and on the positive real boundary decays as \(\exp(-c z^{\omega/\pi})\). Restrict the domain to the upper half-plane outside a semicircle of large radius \(A\), and map this domain to the upper half-plane by \(w=z+A^2/z\). The inverse has \(|z|\asymp|w|\) at infinity and preserves the positive real tail. Multiply the function in \(w\) by \(\exp(-(-iw)^{\rho'})\) with \(\rho<\rho'<1\), using the right-half-plane power. This makes it bounded because \(\Re((-iw)^{\rho'})\ge\cos(\rho'\pi/2)|w|^{\rho'}\). A nonzero bounded holomorphic function on the upper half-plane cannot decay as \(\exp(-c x^{\omega/\pi})\) along that real boundary tail. Indeed map a point where it is nonzero to the disk center. After scaling the sup norm to at most one, Jensen's inequality and Fatou bound the integral of the negative boundary logarithm on that tail against a positive weight comparable to \((1+x^2)^{-1}\). The proposed decay makes it infinite. Thus \(\Delta F_a=0\).

### A single-valued transform of this growth contradicts the incident plane

Now \(F_a\) is single-valued on \(\mathbb C^*\). Split its Laurent series into
\[
                   F_a(\zeta)=E(\zeta)+\sum_{j\ge1}c_j\zeta^{-j}.
\]
The entire function \(E\) has exponential type by the large-\(\zeta\) estimate. Estimate (6) on a full turn and Cauchy's inequality give \(|c_j|\le (C/j)^{j/\sigma}\) after enlarging \(C\), by taking a radius comparable to \(j^{-1/\sigma}\). Therefore
\[
                  H(t)=\sum_{j\ge1} c_j\,t^{j-1}/(j-1)!
\]
is entire with bound \(C\exp(C|t|^{\sigma/(1+\sigma)})\) by the factorial estimate. Its Laplace transform is the principal part above, by absolutely convergent termwise integration on every right half-plane \(\Re\zeta\ge c>0\). In particular \(E\) is the Laplace transform of \(g(t)=U(a,W_0+t)-H(t)\), bounded on \(\Re\zeta\ge1\).

We give the elementary support argument for this entire part. The exponential-type bound and Phragmén–Lindelöf on the two left quadrants based at 1 imply \(|E(\zeta)|\le C e^{A(1-\Re\zeta)}\) on \(\Re\zeta\le1\), taking \(A\) larger than its type and applying the principle to \(e^{A(\zeta-1)}E(\zeta)\). For \(t>A\) the integral of \(e^{\zeta t}E(\zeta)/(\zeta-2)^2\) on the upward line \(\Re\zeta=1\), divided by \(2\pi i\), is zero by closing with left semicircles. Substitution of the Laplace integral and Fubini identify it with
\[
                   \int_t^\infty (s-t)e^{2(t-s)}g(s)\,ds .
\]
For this kernel close the vertical contour to the right for \(s>t\), picking up the double pole at 2, and to the left for \(s<t\). Multiplying by \(e^{-2t}\) and differentiating twice gives \(e^{-2t}g(t)=0\) for \(t>A\). Thus the germ \(U(a,W)\) on the chosen branch equals the entire function \(H(W-W_0)\).

Its continuation in \(W\) back to the physical branch must give the same entire function. But at fixed exterior \(a\) the native incoming term is
\[
                  \exp\!\left(\tfrac{ik}{2}
                    ((d_1-i d_2)a+(d_1+i d_2)W)\right).
\]
On a ray where its modulus grows as \(e^{k|W|/2+O(1)}\), the scattered layer grows at most \(C\exp(C\sqrt{|W|})\). Indeed on a bounded-argument route in the conjugate exterior, the compact boundary kernel has Hankel argument \(k\sqrt{(a-y)(W-\bar y)}\) of size comparable to \(\sqrt{|W|}\), with bounded winding. Fixed-order Hankel estimates and the logarithmic continuation formula bound every such determination by \(C\exp(C\sqrt{|W|})\). The true conormal density is integrable. The resulting order-one growth contradicts the bound for \(H\), proving \(a=b\). [Hankel asymptotics](https://dlmf.nist.gov/10.17) · [Continuation](https://dlmf.nist.gov/10.11)

## 2. Why the two circle levels give simultaneous tracks

Assume equal data for the two levels in the opening statement. The smaller obstacle's physical total has zero traces on both walls. Put \(f^\#(v)=\overline{f(\bar v)}\), and take the exterior \(Z\)-chart \(Z=f(e^x)\), \(\Re x>0\), with \(W=f^\#(v)\) in the other coordinate. On the physical exterior product, with logarithms unwrapped, the compact-boundary representation gives the holomorphic germ
\[
       G(x,v)=U(f(e^x),f^\#(v)).
\]
Its two analytically complexified zero identities near their real rims are
\[
           G(-\log v,v)=0,\qquad
           G(2\log R-\log v,v)=0 .                                    \tag{8}
\]
Take the same determination in both identities, starting with real positive \(v\) and real \(x\). The exterior product contains all real positive \(x,\log v\). The first identity uses analytic homogeneous Dirichlet regularity at the original wall, and the second begins on the larger rim and continues to \(1<v<R\) in that product.

We detail the continuation across \(v=1\) and along the selected path so that the same branch is used throughout. A rotation of the parameter allows a starting point 1 for a path of the stated kind, conjugated for the \(v\) coordinate. Near \((0,1)\) the native field is holomorphic by analytic boundary regularity. This provides a local \(v\)-edge through 1 at a small fixed positive \(x_0\). Use an exterior \(x\)-edge at \(v_0>1\) close to 1. The rectangular Goursat equation
\[
            G_{xv}=-\lambda (e^x f'(e^x))(f^\#)'(v)\,G
\]
then continues \(G\) through \(v=1\) on every compact portion of the right half-plane in \(x\) needed here. Integrate twice from the two edges. Iteration is bounded by a constant times \(\sum C^j/(j!)^2\) on fixed finite rectangles of paths. Uniqueness and the exterior product identify this with the native branch on the original side, so both identities extend to just inside the circle.

Along the remaining \(v\)-path in \(0<|v|<1\), put \(Z_1(v)=f(1/v)\). The first identity in (8) gives the propagation equation for \(V=U_Z\) in exterior \(Z\)-charts,
\[
 \frac{d}{dv} V(Z,f^\#(v))
      =-\lambda (f^\#)'(v)\int_{Z_1(v)}^Z V(\xi,f^\#(v))\,d\xi .
\]
Take all primitives on the simply connected right half-plane in \(x\), with initial point \(x_1=-\log v\). Every compact segment of the path avoiding poles has both \(x_1\) and \(x_2=2\log R-\log v\) in a compact subrectangle of that half-plane. The integral operators there are bounded on holomorphic functions continuous on the closed rectangle, by integration along straight segments in \(x\) with bounded \(e^x f'(e^x)\). Ordinary iterated integration in \(v\) therefore continues \(V\) locally holomorphically along the path. Its \(Z\)-primitive from \(Z_1(v)\) continues \(U\). This construction also works through critical points of \(f^\#\) since it never divides by \((f^\#)'(v)\). The second identity persists by analytic continuation. Near the pole the two \(x\)-tracks remain in a compact rectangle even for repeated turns, since \(p\ne0\).

On the final pole end invert \(W=f^\#(v)\) in a Puiseux parameter. Then \(v\to\bar p\), and the two limiting characteristic points are
\[
                         a=f(1/\bar p),\qquad b=f(R^2/\bar p).
\]
They satisfy (1), are finite and distinct by exterior univalence, and the corresponding \(Z\)-charts are regular. For the fixed \(Z=a\) the germ in \(W\) returns to the native determination by reversing the selected path. If necessary deform its compact part to avoid the isolated zeros of \((f^\#)'\), using the local holomorphic continuation in \(v\) just proved. This ensures the reversed route uses ordinary \(W\)-charts throughout. The characteristic assertion now rules out equality of the two measured columns.

**Scope.** A centered Laurent pole sends both opposite endpoints to infinity, where this argument does not apply. The [finite Laurent commutator](finite-level-commutator.md) treats that case for \(m\ge2\). For two unrelated parametrizations it remains necessary to establish which tracks are reached on the same physical germ and whether their limiting characteristic points differ.
