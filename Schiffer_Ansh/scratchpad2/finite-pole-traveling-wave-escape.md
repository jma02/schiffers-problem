# A traveling plane cannot vanish on an accessible finite-pole inverse sheet

Write \(z=x+iy,\ w=x-iy\) as independent complex variables and \(\delta=d_1+id_2\) for the incident unit direction. The physical planar Dirichlet total for a bounded smooth rival \(K\) continues from any native real exterior point, along paths for which \(z\notin K,\ w\notin\overline K^{\,*}:=\{\bar y:y\in K\}\), by
\[
 V_K(z,w)=e^{ik(\bar\delta z+\delta w)/2}
     +c\int_{\partial K}q_K(y)
               H_0^{(1)}\!\left(k\sqrt{(z-y)(w-\bar y)}\right)\,ds_y .
\]
Here \(c\) is the fixed layer convention and \(q_K\) is the native conormal, integrable for each admissible rival. The entire argument below works for any fixed finite compact complex source measure in the outgoing layer. Continue the logarithm in the Hankel kernel from its actual physical branch.

Suppose the zero germ on a complexified true rim can be continued in this product exterior to a holomorphic inverse sheet \(w=w(z)\) at infinity, with \(w(z)=w_*+O(1/z)\) there and \(w_*\) at positive distance from \(\overline K^{\,*}\). Assume that the physical \(z\)-access reaches the unbounded free region where this sheet is defined. Then a collision is impossible, regardless of the number of components or of the radiation from any particular component.

To prove this, continue along that sheet to \(z=-i\delta R\) for all sufficiently large real \(R\), connecting outside a ball enclosing every source. Along the ray the real part of \(ik\bar\delta z/2\) is \(kR/2\), and the other incident exponent stays bounded. Hence the magnitude of the plane is at least \(c_0e^{kR/2}\).

For \(Q_y=(z-y)(w-\bar y)\) one has \(|Q_y|\le CR\). On the chosen branch, \(|\log Q_y|\le C(1+\log R)\) uniformly for all \(y\in\partial K\). On the finite access the initial physical logarithm is real and bounded over the compact source set, and its change is the integral of \(dz/(z-y)+dw/(w-\bar y)\) along paths with positive clearance. On the ray the first term integrates to \(O(\log R)\) in absolute value and the second to \(O(1)\), since \(w\) is regular at infinity with derivative \(O(R^{-2})\). The convergent order-zero Bessel series give
\[
  |H_0^{(1)}(k\sqrt{Q_y})|
     \le C(1+\log R+R)e^{C\sqrt R}.
\]
For instance the term with the continued logarithm is a fixed multiple of the regular \(J_0\) series. In the remaining series the coefficients differ from \(1/(m!)^2\) by at most a constant times \(1+m\) and fixed powers of \(k\). Summing their absolute values gives the displayed bound. It includes every branch reached by the access. Integration against the fixed source charges gives the same bound for the outgoing field, incompatible with the incident lower bound and \(V_K=0\) on the graph. No uniform source-norm bound over rivals is needed. [Order-zero Bessel power series](https://dlmf.nist.gov/10.8.E2)

In the [simple-pole branch construction](pole-box-branch-capacity.md), after transposition one is on the unique near-pole inverse on \(|z-p_h|>C\sqrt{|\epsilon|}\). It is regular at infinity in the conformal parameter and sends infinity to the pole \(a\). The reciprocal coordinate tends to \(w_*=Z_h^*(1/a)\) in its single free disk. Return on the near-pole inverse to the free top of the starting spoke. The global true exterior supplies access to infinity whenever the rival is contained in the true array; the real \(z\)-path never meets the small branch-value disk in the originating component. For a merely exposed patch the same conclusion follows whenever the common exterior supplies this escape, as in the [exposed-rectangle theorem](exposed-pole-and-exterior-chambers.md). Outer obstacles can be bypassed along that path. Thus the switch after the box capacity estimate directly contradicts a traveling plane. A period making a full circuit about the measured sources is another route in the one-component case.

**What worked.** A finite pole sends one characteristic coordinate to infinity while the other remains bounded in the fluid. The traveling plane and the compact outgoing layer have different growth orders on a chosen ray. This distinguishes a missing true component without any assumption about its individual far-field contribution.

**Where it stops.** An inverse graph not reachable through the rival's product exterior need not carry its native zero germ. The small-content meridian and the two-component-coordinate clearance in the branch proof supply that access; an abstract pole on a different sheet alone is insufficient.
