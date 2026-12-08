# What every straight-line current flux measures from one traveling wave

Let \(U=p+w\), \(p=e^{ikd\cdot x}\), be the planar total field of a compact regular closed sound-soft solid with connected exterior. Extend the total field by zero through the solid and write \(J^0=\Im(\bar U^0\nabla U^0)\). Normalize the far field by \(w(r\omega)=r^{-1/2}e^{ikr}(A(\omega)+O(r^{-1}))\). For a unit normal \(n\), put \(P_n=\{\omega:n\cdot\omega>0\}\) and let \(a_n\) be \(1,1/2,0\) according as \(n\cdot d\) is positive, zero, or negative. The whole-line reading is
\[
 \int_{x\cdot n=t}(J^0-kd)\cdot n\,ds
     = k\left(\int_{P_n}|A(\omega)|^2\,d\omega-a_n\int_{S^1}|A(\omega)|^2\,d\omega\right).       \tag{1}
\]
Here \(d\omega\) is arclength. The formula holds for almost every offset through a variational wall and every line in free fluid. The integral uses growing centered segments. In either tail away from an incidence-parallel line the leading interference term is a decaying oscillatory term with nonzero limiting phase derivative. On an incidence-parallel line the normal component is absolutely integrable. In particular every line normal to \(d\) has a strictly negative defect, since a nonempty regular closed soft solid scatters this nowhere-zero incident field and its analytic far field cannot vanish on a hemisphere.

**Half-plane flux.** The weak equation tested with a real cutoff times \(U^0\) gives \(\operatorname{div}J^0=0\). Center polar coordinates on the line and divide by the incident phase there. This multiplies \(A\) by a unit-modulus smooth factor. In the half-disk above the line, the line integral on the left equals the outward far-arc integral of the same current defect by divergence. At rough walls this follows by smoothing the half-plane cutoff and using one-dimensional slicing. The scattered-scattered arc term tends to \(k\int_{P_n}|A|^2\). The interference arc term, up to \(O(r^{-1/2})\), is
\[
  k\sqrt r\,\Re\int_{P_n} (1+d\cdot\omega)A(\omega)
                         e^{ikr(1-d\cdot\omega)}\,d\omega .
\]
If \(n\cdot d<0\), the arc avoids the forward stationary point. At the backward point the amplitude factor \(1+d\cdot\omega\) has a double zero, so dividing by \(\partial_\theta(1-d\cdot\omega)\) gives a smooth quotient there. Integration by parts shows that this arc term tends to zero. Reversing the normal gives the formula for \(n\cdot d>0\). In the parallel case reflect one arc in the incidence axis. The difference of their interference integrals has amplitude factor \(A(\theta)-A(-\theta)\), vanishing at the forward endpoint. The same integration by parts gives zero in the limit for the difference. Their sum tends to \(-k\int_{S^1}|A|^2\) by zero total flux on the full circle. This proves (1), including its half weight.

**Offset of through-going current paths.** Take \(d=(1,0)\) and choose the physical stream \(\Psi\) with \(\Psi_y=J_x^0,\ \Psi_x=-J_y^0\). There are constants \(c_\pm\) such that \(\Psi(x,y)=ky+c_\pm+o(1)\) as \(x\to\pm\infty\), uniformly for bounded \(y\). Indeed \(J_y(x,0)=O(|x|^{-3/2})\) on the far axial tails by the differentiable outgoing expansion, and \(J_x\to k\) uniformly in the far field. At each fixed stream height the far branches are unique graphs over \(x\), since on each sufficiently distant vertical line \(\Psi_y>k/2\) everywhere. Their transverse positions converge to \((\Psi-c_\pm)/k\). Any streamline joining the two ends therefore has the **same lateral displacement**
\[
   y_+-y_-=(c_- -c_+)/k=\int_{\omega_y>0}|A|^2\,d\omega
                                     -\tfrac12\int_{S^1}|A|^2\,d\omega .
\]
For the second equality apply (1) on one horizontal line above the obstacle. No integration inside the solid is needed.

## Why the full family of normal fluxes cannot decide the filling

Let a known disk \(B\) strictly enclose the native solid. Continue the measured field in the exterior of \(\bar B\) and select a bounded union \(O\) of whole components of its complex-nonzero set there, as a proposed exterior share of a bounded chamber. Put \(G=\mathbf1_O J\) there. **Every such assignment has a compact divergence-free extension through the disk.** It can be chosen zero near any prescribed compact \(K\Subset B\). Thus all straight-line normal integrals of the proposed chamber current can vanish simultaneously. Subtracting the extension from \(J^0\) preserves every reading (1) for the complementary current, at every normal and almost every offset. The same holds for fluxes through closed contours in the weak divergence sense.

Indeed \(G\) is divergence free in the exterior, including across the observed zeros. To see this, cut off a selected component where \(|U|\le\epsilon\) and use a transition up to \(2\epsilon\). The error is bounded by a constant times the local integral of \(|\nabla U|^2\) on that shrinking band. The union version follows with the same bound since its pieces are disjoint. Write \(R\) for counterclockwise rotation by \(\pi/2\). The closed form \(RG\cdot dx\) has zero period around the disk because \(G\) vanishes far out. Thus \(\nabla s=RG\) defines a stream, constant zero near infinity after normalization. Its boundary trace \(s_0\) is Lipschitz, since the measured field is smooth on a neighborhood of the guard and \(G\) is bounded there. Extend \(s\) into \(B\) in \(H^1\), multiply the inner extension by a cutoff equal to one near the guard and zero near \(K\), and take \(-R\nabla s\). It is compactly supported and divergence free. For almost every whole line its normal flux is the difference of the stream at the two ends, hence zero. A collar on which the assignment has already continued consistently can be kept by doing the extension at its inner guard. A connection to an omitted component in that collar would already reject the assignment by continuation. [Positive continuation and its escape test](317-complementarity.md) · [One-chamber reduction](../one-chamber-nested-reduction.md)

There is a precise cost for this relaxed completion. With no imposed inner core, every finite-energy continuation of the current differs in \(B\) from \(-R\nabla h\) by \(-R\nabla v\), with \(h\) the harmonic extension of \(s_0\) and \(v\in H^1_0(B)\). Indeed a solenoidal difference on the simply connected disk has a stream whose boundary tangential derivative is its zero normal trace. Orthogonality to \(\nabla h\) gives the exact minimum missing squared current \(\int_B|\nabla h|^2\). This minimum fixes the normal trace at the guard. Requiring a specified collar of positive width can raise it.

For an actual chamber \(C\) with this exterior portion write \(M=\int_C|U|^2\). The Dirichlet eigenfunction bound \(\|U\|_\infty^2\le ek^2 M/(4\pi)\) and \(\int_C|\nabla U|^2=k^2M\) yield the all-size necessary condition
\[
       \int_O|J|^2 +\int_B|\nabla h|^2\ \le\ \frac{ek^4}{4\pi}M^2 .                \tag{2}
\]
The heat estimate follows by applying the Dirichlet heat semigroup for time \(1/(2k^2)\) to the chamber eigenfunction and bounding its \(L^2\)-to-point norm by the free kernel. An independent mass ceiling can reject a proposed chamber with (2). In the subcritical reporting disk one can use its measured exterior mass plus the interior upper bound from the masked Dirichlet lift. Without a mass ceiling, (2) lower-bounds the required chamber mass. The solenoidal extensions above need not be currents of Helmholtz fields. They locate the precise missing condition in using the continuum of normal fluxes alone. [Masked disk mass bound](317-plane-completion.md) · [Phase transport for actual chamber currents](309-phase-transport.md)

## Connectivity imposes a binary eigenvector condition on the observed stream offsets

List the bounded nonzero components \(P_1,\ldots,P_N\) outside \(\bar B\), writing \(P_0\) for the one reaching infinity. This list is finite: the physical field is nonzero far out, and on a compact annulus containing all observed zeros it is analytic on a neighborhood, so its sign conditions and the circular cuts are relatively compact semianalytic sets. Let \(\Psi\) be the native stream on the exterior of the reporting disk, normalized at any fixed point. For each \(j>0\), form the exterior stream \(s_j\) of \(\mathbf1_{P_j}J\), normalized to zero at infinity as above. All entries of the real matrix
\[
       B_{ij}=(s_j-\delta_{ij}\Psi)|_{P_i},\qquad 1\le i,j\le N,
\]
are constants computed from the measured exterior: the gradient of this difference vanishes throughout the connected open set \(P_i\). Changing the origin of \(\Psi\) adds a scalar matrix and preserves the eigenvectors.

If \(\epsilon\in\{0,1\}^N\) is the visible mask of a single connected native chamber \(C\), then \((B\epsilon)_i\) must have the same value \(-c\) for **all selected** \(i\). Indeed the globally projected chamber current has a stream \(s_C\) normalized to zero at infinity. It equals \(\sum_j\epsilon_js_j\) on the observed exterior. The difference \(\Psi-s_C\), using the physical continuation of \(\Psi\), has zero gradient throughout the connected chamber, hence one constant \(c\) there. This conclusion holds at every size and allows other bounded chambers. In particular any two selected portions bordering the visible unbounded component must meet it at the same native stream height, even if the native solid is disconnected.

On each other native chamber \(s_C\) is constant, and on the one reaching infinity its constant is zero. Consequently \(t\) distinct nonzero values of \((B\epsilon)_i\) on unselected indices force at least \(t\) **additional** bounded native chambers, regardless of wall smoothness or the size of the reporting disk. The lower generator then has at least \(t+2\) regular closed matches in a nested chain: take a spanning tree of its connected chamber graph rooted at the unbounded vertex and fill one nonroot leaf at a time. The retained graph stays connected at every step. If \(C\) is the **only** bounded native nonzero chamber, any nonempty visible mask therefore satisfies
\[
                    B\epsilon=-c\epsilon .                                \tag{3}
\]
Checking (3) uses neither an energy ceiling nor interior continuation. For instance if \(B\) is diagonal with distinct diagonal entries, at most one observed component can belong to that chamber. More generally, discard every binary eigenvector whose selected components miss independently forced visible sets. If none survive, the proposed one-chamber filling is excluded. A nonzero visible mask is forced in the small-radius setting with its two opposite cap patches. At larger sizes a chamber may stay entirely inside the reporting circle. A surviving eigenvector supplies a necessary connectivity condition. [Opposite-cap requirements](310-opposite-caps.md) · [Earlier stream-height coherence for connected candidate solids](148-coherence.md)

## Which local currents could give an additional flux?

In the plane consider any current affine in the two real pressure gradients,
\[
    F=M(x,u,v)\nabla u+N(x,u,v)\nabla v+D(x,u,v),
\]
with smooth coefficients defined through \((u,v)=(0,0)\). Require zero divergence for every local pair of real Helmholtz solutions at the prescribed \(k>0\), and zero normal flux whenever both vanish on a straight soft wall, with arbitrary wall orientation. Then, locally in space and globally in the pressure variables \(\mathbb R^2\),
\[
     F=c(u\nabla v-v\nabla u)+R\nabla[\Phi(x,u(x),v(x))],
                 \qquad c\text{ constant},\quad \Phi(x,0,0)=0.           \tag{4}
\]
Conversely each such current has the stated properties. Thus in this class the only flux beyond tangential derivatives of an already known scalar is the physical current up to scale. For example the flux of the second term across an oriented open guard arc is just the difference of its endpoint values, with sign fixed by the normal. It is also solenoidal after applying the same scalar to a zero-extended chamber field.

To prove (4), at a point the values, gradients and trace-free Hessians may be prescribed independently for each real phase: use the regular local circular modes of angular orders zero, one and two, whose leading terms realize the required jets. The trace of each Hessian is fixed by Helmholtz. Arbitrary trace-free Hessians in \(\operatorname{div}F\) force \(M=aI+bR\), \(N=c_1I+eR\). Comparing the quadratic terms in the independent gradients gives \(a_u=(c_1)_v=0\), \(a_v+(c_1)_u=0\), \(b_v=e_u\). Take a target primitive with \(\Phi_u=b,\Phi_v=e,\Phi(x,0,0)=0\), and subtract the total rotated gradient in (4), absorbing its explicit \(x\)-derivative into \(D\). The two remaining scalar coefficients have the form \(a=A(x)-c(x)v\), \(c_1=B(x)+c(x)u\).

In the remaining current the terms linear in the gradients require \(D_u=-\nabla_x a\) and \(D_v=-\nabla_x c_1\). Equality of mixed derivatives gives \(\nabla c=0\), then \(D=-u\nabla A-v\nabla B+D_0(x)\). The zeroth-order terms require \(\Delta A+k^2 A=\Delta B+k^2B=0\) and \(\operatorname{div}D_0=0\). Thus the extra possibilities before imposing the wall condition are the ordinary Green currents against the two fixed test fields \(A,B\), and a fixed divergence-free vector. On a straight wall through any point the two normal derivatives can be prescribed independently using multiples of \(\sin(k n\cdot(x-x_0))\). Zero normal flux for every such pair and every \(n\) gives \(A=B=0\), \(D_0=0\), proving the classification. It leaves room for singular phase weights, higher derivatives and global information about which Helmholtz continuation a candidate admits.
