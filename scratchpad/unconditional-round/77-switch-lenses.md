# A sign constraint around the entire cycle of exposed switches

Take two connected planar \(C^2\) sound-soft obstacles matching the same calibrated traveling plane at \(k>0\). Suppose their filled union \(W\) has \(2q>0\) exposed transverse switches \(p_i\), indexed cyclically on its Jordan boundary. The open face \(I_i=(p_i,p_{i+1})\) belongs to one owner. Let \(C_i\) be the room on its inside for the field exterior to the **other** owner. Each \(C_i\) is a Jordan domain bounded by \(I_i\) and a subarc of that other owner's wall. Indeed, for each fixed owner, the exposed faces removed with its rival are disjoint crosscuts in its exterior disk. The unbounded side of each crosscut contains every other exposed face. Their bounded sides are disjoint and exhaust the part of the owner's exterior inside \(W\), since leaving that part in its fluid requires crossing one of the faces. This uses \(2q>0\), so both endpoints of every face are distinct. Opposite owners' rooms can overlap in bounded joint-fluid pockets. [Exposed crosscut count](../../finite-list/finite_list.tex#L4297) · [Room geometry and angular-order bound](../../finite-list/finite_list.tex#L11840)

Fix one nonzero real phase of the common traveling-wave total. Let \(m_i\) be its order at \(p_i\), and \(\beta_i\) the joint exterior angle there. Define positive integers
\[
 E_i=m_i\beta_i/\pi,\qquad T_i=m_i(\pi-\beta_i)/\pi .
\]
The native leading polynomials agree on the common exterior cone and hence on the plane. Relative to one boundary ray their common form is \(A_i r^{m_i}\sin(m_i\theta)\), with \(A_i\ne0\). The rays bounding the joint exterior are roots, giving both integer counts. \(E_i\) counts the sign sectors in the exterior wedge; \(T_i\) counts them in either of the two private wedges. Both real quadratures in every room are independent Dirichlet modes at \(k^2\), by continuation to the traveling plane. [Switch expansions and individual index costs](../../Schiffer_Ansh/scratchpad/planar-pocket-hull-switch.md)

### Which extra lower mode is forced?

At either end of \(I_i\) record the sign in the room sector next to that face, using a fixed interior ray sufficiently close in angle to the face. Let \(x_i=1\) if the two recorded signs differ, and \(x_i=0\) otherwise. Write \(N_i^<=\#\{\lambda_j^D(C_i)<k^2\}\), counting multiplicity. Then
\[
 \sum_{i=1}^{2q}x_i\equiv \sum_{i=1}^{2q} E_i\pmod 2,                             \tag{1}
\]
\[
 N_i^<\ \ge
 \max\!\left\{1,\ \left\lceil\frac{T_i+T_{i+1}-2}{2}\right\rceil
       +{\bf1}_{T_i\equiv T_{i+1}\,(\mathrm{mod}\ 2)}x_i\right\}.                \tag{2}
\]
These bounds hold for every single fixed phase, including one cancelling the lowest order simultaneously at several switches. If all \(T_i\) have the same parity and \(\sum E_i\) is odd, at least one room receives the extra sign change in (2). When its ceiling is already at least one, this raises the strict spectral count there. Known endpoint signs identify the room.

To prove (1), measure angle at a switch from the first exposed ray to the second through the exterior. In the adjacent room at angle \(0^-\) the sign is \(-\operatorname{sgn}A_i\). In the other room at angle \(\beta_i^+\) it is \((-1)^{E_i}\operatorname{sgn}A_i\). Their product is \((-1)^{E_i+1}\), independently of the angular origin or reflection. Multiply over the switches, then pair the same sign factors by exposed faces. There are evenly many switches.

For (2), follow the two fans in boundary order on one room. Each end has \(T_i-1\) or \(T_{i+1}-1\) sign changes within its fan. Across the gap facing the exposed arc the change is \(x_i\). The signs at the other ends differ precisely when \(x_i+(T_i+T_{i+1})\) is odd. Thus when the two fan sizes have the same parity an endpoint mismatch supplies **two** further changes in the cyclic sign list. With different parities the two gaps together give exactly one change. A cyclic list of \(2s>0\) sign runs on a Jordan boundary requires at least \(s+1\) distinct interior nodal domains, by the disjoint-tree count. The restrictions to all but one nodal domain give \(s\) independent nonpositive trial directions that inject into the strict lower modes. Indeed a linear combination perpendicular to the lower modes would be a threshold eigenfunction vanishing on the omitted open domain. Ground-state simplicity independently gives \(N_i^<\ge1\). [Cyclic sign-run argument](../../finite-list/finite_list.tex#L11803)

### Using the conormal on the open faces

There is a stronger version if the full face of the common exterior field is available. Let
\[
 Z_i=\sum_{z\in I_i,\ \partial_\nu u(z)=0}
           \big(\operatorname{ord}_z u-1\big)
\]
for the chosen scalar phase \(u\), taking its analytic determination from the other owner's fluid. The sum is finite. On the open analytic zero arc the conormal has isolated zeros, since identically zero Cauchy data would force \(u=0\). Near either switch the boundary gradient expansion has nonzero normal leading coefficient on the exposed ray, excluding accumulation there. At a pure point of order \(s\) the half-plane in the room has \(s\) alternating sectors. The conormal changes sign along the face exactly when \(s-1\) is odd. Consequently
\[
  Z_i\equiv x_i\pmod2,\qquad
  N_i^<\ \ge\
  \max\!\left\{1,\left\lceil
                (T_i+T_{i+1}-2+Z_i)/2
                         \right\rceil\right\}.
\]
For the count, include the \(s\) marked sectors at each pure conormal zero, together with the two endpoint fans. The list has at least \(T_i+T_{i+1}-2+Z_i\) sign changes before enforcing even cyclic parity. In particular odd total exterior sector count forces at least one sign-changing pure conormal zero, even without an assumed sign or winding for the conormal between switches.

### A gain over optimization of the separate corner counts

Consider the two-switch order data
\[
 (\beta_1,\operatorname{ord}_{p_1}\Re U,\operatorname{ord}_{p_1}\Im U)
       =(\pi/3,9,3),\qquad
 (\beta_2,\operatorname{ord}_{p_2}\Re U,\operatorname{ord}_{p_2}\Im U)
       =(\pi/2,4,2).
\]
These jets are locally compatible with two transverse Dirichlet rays: at each vertex take \(J_m(kr)\sin(m\theta)\) with the given orders in the two quadratures. This local construction makes no global scattering assumption. The previous separate room bound, even maximized over the real phase, charges three lower modes in each lens: the real phase gives \(T_1,T_2=6,2\), and every phase with a nonzero imaginary coefficient gives \(2,1\). But for the real phase \(E_1,E_2=3,2\). By (1) exactly one of the two exposed arcs has opposite end signs. By (2) its room costs at least **four** strict lower modes, and the other costs at least three. If the owners intersect just at these two transverse points, the rooms are disjoint. Zero-extend their strict lower modes and two threshold modes apiece into \(W^\circ\). All these trials vanish on the open common material, so projection to the strict lower modes of \(W^\circ\) is injective by unique continuation. This gives \(N^<_{W^\circ}(k^2)\ge11\), compared with ten from the separate corner counts. Without disjointness only same-owner room spaces may be summed by this argument.

The parity in (1) exhausts what the local sign products around a cycle alone enforce. Given any binary edge marks with the prescribed parity, choose one initial endpoint sign and propagate around the cycle, multiplying alternately by the prescribed edge and vertex signs. Their total product is one, so the assignment closes. The example therefore establishes a strict gain over the corner-order inequalities from compatible local data. It does not establish simultaneous realizability at two vertices by the measured traveling plane. In particular the cycle gives no contradiction for general two-switch pairs with even total exterior count.
