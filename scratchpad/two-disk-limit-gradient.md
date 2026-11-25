# Inverse-distance gradient growth at both two-disk limiting points

For two disjoint planar sound-soft disks of any radii and gap, let \(\alpha<\beta\) be the two bipolar limiting points, after a rigid motion placing their centers on the real axis. At one fixed \(k>0\) and any prescribed real plane-wave incidence, continue the physical total \(U\) from the open gap along the central real interval \((\alpha,\beta)\). At its two ends,
\[
 0<\limsup_{r\downarrow0}r|\nabla U(\alpha+r)|<\infty,
 \qquad
 0<\limsup_{r\downarrow0}r|\nabla U(\beta-r)|<\infty .
\]
The two lower bounds hold individually, even for oblique incidence and unequal disks. This is a statement about the native continuation of the measured wave. Strict inclusion of the points in every admissible rival follows independently by the [corner argument](disk-array-pair-limit-interiors.md).

Write \(T(z)=(z-\alpha)/(z-\beta)\), so the two physical circles have equations \(|T|=r_1,r_2\), with \(r_1<1<r_2\). The marked set has positive real \(T\) or is an endpoint. On \((\alpha,\beta)\) one has \(T<0\). Starting at a real point in the genuine fluid between the two circles gives a product determination in the independent characteristic coordinates \(z,w\) on simply connected thin neighborhoods of this whole interval, including inward-pointing cones at both ends. The zero identities \(T(z)T(w)=r_j^2\) hold on this determination. Each is seeded when \(T(z)=T(w)=-r_j\) at the gap-facing tip of its physical circle; the diagonal path from the gap to that tip lies in true fluid up to the wall. The whole graph with negative real first argument stays in the product of the two intervals and follows from identity continuation there. [Bipolar singular set](../Schiffer_Ansh/scratchpad/two-disks-arbitrary-wall.md)

Put \(A(h)=T^{-1}(-h)\), \(C(l)=T^{-1}(-1/l)\); then \(A(0)=\alpha,C(0)=\beta\), and both derivatives are nonzero. At the mixed corner, the two graphs are \(l=h/r_j^2\). In logarithmic variables set \(h=e^{\tau+x},\ l=e^{\tau-x}\), so \(x_j=\log r_j\). The function \(v(\tau,x)=U(A(h),C(l))\) on \(x_1<x<x_2\) vanishes at both endpoints and solves
\[
 v_{\tau\tau}-v_{xx}+k^2 e^{2\tau} A'(e^{\tau+x})C'(e^{\tau-x})v=0.
\]
Both the potential and its \(x\)-derivative are \(O(e^{2\tau})\). Although the physical wave is complex, the Dirichlet wave energy estimate applies directly. At no time can both wave data vanish identically, by wave uniqueness and the identity theorem in the two independent characteristic coordinates. The energy of \((v,v_\tau)\) in \(H_0^1\times L^2\) is bounded above and away from zero as \(\tau\to-\infty\) by the integrable logarithmic-derivative estimate on the energy. Applying Duhamel in the free Dirichlet wave group gives a nonzero free asymptotic state. The error from its free evolution is \(O(e^{2\tau})\) also in \((H^2\cap H^1_0)\times H^1_0\): the forcing is the potential times \(v\), with \(H^1_0\) norm \(O(e^{2\tau})\). Thus the discrepancy of each first derivative at the midpoint \(x_*\) tends to zero. [Energy and graph-norm proof for this strip equation](quadratic-acnode-gradient.md)

Each of \(v_\tau+v_x\) and \(v_\tau-v_x\), considered separately at \(x_*\), has strictly positive finite limsup in modulus. For the free wave these traces are periodic. Each odd Dirichlet sine mode at the midpoint contributes its time derivative only, and each even mode its spatial derivative only. The time frequencies for distinct mode numbers are distinct. Thus either combination vanishing identically would kill every sine mode and both free data. The asymptotic estimate transfers the positive limsups to the measured solution. The combinations equal \(2h A'(h)U_z\) and \(2l C'(l)U_w\), respectively, at the mixed coordinate pair.

To transfer these statements to *physical* points on the two diagonals, the native total is bounded on the whole real square \((\alpha,\beta)^2\). Here are details of the endpoint control. Rescale \(l\) by a positive constant so the zero graphs at the mixed corner have slopes \(1,\mu\), \(0<\mu<1\). The pullback solves \(V_{hl}=aV\) with \(a\) bounded on a full small bidisk. Put \(F(h)=V(h,R)\). Subtract the rectangular integration formulas at \((h,l)\) and \((l,l)\). On \([\mu^jR,R]^2\) this bounds \(\sup|V|\le 3\sup|F|\) for small \(R\). The second zero gives
\[
 |F(\mu h)-F(h)|\le \|a\|_\infty R h
       \sup_{[\mu^{j+1}R,R]^2}|V|,\quad
       \mu^jR\le h\le\mu^{j-1}R,\ j\ge1 .
\]
Consequently the successive suprema of \(F\) grow by at most the factors \((1-3\|a\|_\infty R^2\mu^{j-1})^{-1}\), whose product converges. The same bound on the opposite fixed edge follows from the square bound. Apply also at the swapped corner \((\beta,\alpha)\) using the swapped circle graphs; symmetry of the *incident wave* is unnecessary. This supplies bounded traces at both ends of each characteristic, initially with opposite anchor close to the other endpoint. A fixed finite shift to a common central anchor preserves boundedness by the Riemann formula with bounded kernels. Reconstruct from those two bounded traces using the same formula on the finite-length real interval. This proves the square bound. [Detailed rectangle estimate](quadratic-oval-acnode-interior.md)

Finally \(U_{zw}=-k^2U/4\). Moving the opposite coordinate along the bounded central interval changes \(U_z\) by \(O(1)\), and moving the first coordinate changes \(U_w\) by \(O(1)\). Thus the two positive limsups at mixed pairs imply physical gradient lower bounds at \(\alpha\) and \(\beta\), respectively. Applying the same strip estimates after swapping the two variables bounds the other characteristic derivative at each endpoint as well. Since \(|A(h)-\alpha|\asymp h\) and \(|C(l)-\beta|\asymp l\), these bounds establish both displayed estimates.
