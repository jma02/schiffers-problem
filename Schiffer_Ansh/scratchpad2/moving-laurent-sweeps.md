# Analytic variation of the Laurent host, frequency and incidence together

Let \(m\ge2\) and consider the family
\[
 f(t)=a t+b_0+\sum_{j=1}^m b_j t^{-j},\qquad a>0,\quad b_m\ne0,
\]
regular and univalent on the closed unit exterior. All coefficients, the positive wavenumber \(k\), and the real incidence \(d\in S^1\) may vary real analytically along a connected open interval \(J\) with coordinate \(s\). A **reference value** is an \(s_0\in J\) where the two real phases of the native field have no common real zero arc anywhere in \(\mathbb C^*\) other than the true rim.

If the family has one reference value, only finitely many \(s\) in each compact subinterval can admit a different sound-soft rival with equal complex far field. More strongly, on each fixed compact parameter annulus there are only finitely many such \(s\) with even one extra native zero arc meeting the annulus. In particular this applies in the following cases.

* The family reaches sufficiently small optical size \(ka\) while its normalized coefficients \((b_j/a)_{1\le j\le m}\) remain in a compact subset of the regular univalent degree-\(m\) class.
* At any one prescribed value of the shape and frequency, all but countably many real incident directions give reference values on the entire punctured surface. This gives a test at arbitrary optical size, with no restriction on the rest of the analytic deformation.

The first case gives a **uniform bound** on the number of exceptional frequencies on any compact positive band over all directions and all hosts in a compact subset of this finite-dimensional class. More generally the finite count is locally uniform over auxiliary analytic parameters of any family having a reference value at the central auxiliary parameter. The reference need not persist under the auxiliary variations.

## 1. A fixed-frequency test using complex directions

Fix a host and a positive frequency. In (2), (7) and (11) of [the low-frequency proof](cone-low-frequency.md), keep \(k\) fixed and allow complex incidence \(\zeta\in\mathbb C^*\). The incident exponential on the independent variables is
\[
 I_\zeta(A,B)=\exp\!\left(\tfrac{ik}2(\zeta^{-1}X(A)+\zeta Y(B))\right).
\]
The incident parameter on the real circle is \(\zeta=d_1+i d_2\). We prove that for every fixed sufficiently small \(0<|t|<1\), the native total \(U_\zeta(\log t,\overline{\log t})\) is not identically zero in \(\zeta\).

Put \(A=\log t\) with bounded imaginary part and \(T=e^{-\Re A}\). Use a path to \(-A\) beginning with the change of argument at real part zero and continuing radially in the exponential coordinate. Take \(\zeta=M\xi,\ M\to+\infty,\ |\xi|=1\), choosing \(i\xi e^{-A}=T\). Write
\[
 p(B)=\Re\big(ik\xi Y(B)/2\big),\qquad p_*=p(-A).
\]
On the radial path \(p(B)=(ka/2)e^{\Re B}+O(1)\), with derivative in \(\Re B\) equal to \((ka/2)e^{\Re B}+O(e^{-\Re B})\). For large \(T\) the endpoint uniquely maximizes \(p\) on the whole path. Also \(p_*>(k/2)\max_{z\in\partial D}|z|\), uniformly in the selected argument.

On the exterior edge \((0,B)\) the scattered part is bounded by
\[
 C_T(1+M)^N\exp\!\left(\tfrac{kM}{2}\max_{z\in\partial D}|z|\right).
\]
Indeed the physical incident Dirichlet and Neumann data have this bound in any fixed finite smooth norm, increasing \(N\) if needed. The fixed exterior Dirichlet problem bounds the total conormal as well. Use the outgoing single-layer representation of the scattered field with that conormal, which is valid also at interior Dirichlet frequencies. On the fixed characteristic path the source kernels have bounded \(L^2\) norms by the logarithm estimate in the low-frequency proof. The same bound holds on the other exterior edge \((B',0)\) along the path to \(-\bar A\), including its incident part since \(Y(0)\) is a wall coordinate. Constants can depend on \(t\) throughout this fixed-\(t\) limit.

Normalize all field values by \(E_M=\exp(ik M\xi Y(-A)/2)\). The normalized values on the first exterior edge tend to zero at every point except the endpoint, where they tend to one. They are uniformly bounded on that edge, and the other normalized exterior edge tends uniformly to zero. In (7) of the low-frequency proof the ordered-triangle bounds therefore give a uniform bound on the normalized field over the first square. On every square truncated strictly before its final endpoint the normalized field tends uniformly to zero, by the same estimates and strict maximality. Bounded convergence in the double integral gives
\[
 E_M^{-1}U_\zeta(A,0)\to-1 .
\]
At every strictly earlier point on this inner edge the limit is zero. The opposite inner edge tends uniformly to zero. Apply the same bounded convergence in the ordinary rectangle (11), since all truncated rectangles have vanishing normalized side suprema. This proves
\[
 E_M^{-1}U_\zeta(A,\bar A)\to-1 .
\]
No estimate uniform as \(t\to0\) is needed. Holomorphy on \(\mathbb C^*\) in \(\zeta\) now proves the claim by the identity theorem.

## 2. There is no all-direction arc besides the true circle

The all-direction zero set \(S\) is compact in \(\mathbb C^*\). Section 1 excludes one end and the ordinary physical decay excludes the other. The function
\[
 t\longmapsto\int_0^{2\pi}|U_{e^{i\alpha}}(t)|^2\,d\alpha
\]
is real analytic by the [joint continuation](finite-exceptional-directions-on-every-laurent-oval.md). Thus \(S\) is a finite embedded graph, allowing isolated points. At each vertex its incident arcs occur in opposite pairs. Indeed every such arc lies on a nodal line of one fixed nonzero real phase. Its leading homogeneous polynomial is harmonic even at a critical point of \(f\), giving smooth analytic branches with distinct tangent lines by simple-root lifting in the blowup chart. Any branch containing an all-direction subarc continues as an all-direction zero branch across the vertex by the identity theorem on that analytic branch.

The graph includes the entire unit circle. Any additional arc would give a second independent cycle, since removing the circle edges leaves even degrees and at least one edge. Hence the complement has at least two bounded faces. At least one bounded face \(\Omega\) has closure disjoint from zero, because \(S\) has a positive distance from that point. All directional waves would vanish on \(\partial\Omega\), and belong on \(\Omega\) to the kernel in \(H^1_0(\Omega)\) of
\[
                      -\Delta_t-k^2|f'(t)|^2 .
\]
For the zero trace assertion truncate the real and imaginary parts separately near zero value, using their smoothness up to the compact boundary. The kernel is finite dimensional by compactness of the Dirichlet embedding and boundedness of the potential. Any finite list of distinct plane directions gives independent functions there, by continuing a putative linear relation to the physical exterior and using the expanding-ball mean square of the incident sum. This is impossible.

By [the angular trace argument, §1](finite-exceptional-directions-on-every-laurent-oval.md), on each compact annulus the joint real set \((t,d)\) of native zeros with \(t\notin S,\ f'(t)\ne0\) has dimension at most one. Only finitely many directions have a positive-dimensional fiber there by compact subanalytic charts. Every extra arc has an open part in this set by the preceding argument and finiteness of the critical points. A countable exhaustion proves the reference-value assertion at fixed frequency.

## 3. Analytic dependence including the shape coordinates

We detail the dependence needed for [the cone divisor proof](cone-divisor-compactness.md). Near any regular real parameter the physical boundary is an analytic family of embeddings. The exterior solution and its Cauchy data on a fixed surrounding circle depend real analytically on the parameters. One justification is to transport the region between the moving boundary and the circle onto the fixed region by a smooth diffeomorphism equal to the identity near the circle. Extend the small boundary displacement into a fixed collar with a smooth cutoff. This is analytic as a map of parameters into every fixed finite smooth norm. The pulled-back variational coefficients in the annulus are analytic by the Jacobian formulas. At the outer circle use the outgoing Dirichlet-to-Neumann map, locally holomorphic in \(k\) at positive \(k\). In Fourier order \(n\) on a circle of radius \(b\) its symbol is \(k(H^{(1)}_{|n|})'(kb)/H^{(1)}_{|n|}(kb)\), equal to \(-|n|/b+O(1/|n|)\) uniformly on a small complex frequency disk by the large-order Bessel series. The finite remaining denominators stay nonzero after shrinking that disk. This yields holomorphy in the trace operator norm. The variational problem with incident forcing at the outer circle is invertible at the real center by the usual exterior uniqueness and Fredholm alternative. Inversion by a Neumann series gives the asserted dependence. The fixed-circle layer formula then gives joint analyticity off that circle. Nearer the wall, including the conormal in a fixed trace norm, one can use the pulled-back boundary problem with homogeneous inner trace and its bounded weak flux map into \(H^{-1/2}\).

For the continuation one may use the [compact cylinder construction](compact-laurent-incidence-branches.md) or directly the characteristic formulas. For the latter, use the layer representation at exterior characteristic pairs with both parameters strictly exterior and off the wall. All source kernels depend holomorphically on local complexifications of the coefficients, where conjugate coefficients are continued from real coordinates. To include the two axes with one endpoint at the rim, the conormal is also analytic into \(L^2\). Indeed uniform local boundary \(H^2\) estimates for the pulled-back homogeneous Dirichlet problem hold for small complex perturbations by absorption into the real-center estimate on a fixed collar, using a cutoff with commutator bounded by the \(H^1\) solution norm. Equivalently apply the fixed-center Dirichlet inverse for a coercive shift on a cutoff patch and invert the small coefficient perturbation \(H^2\cap H^1_0\to L^2\). Thus the normal traces depend holomorphically in \(L^2\). In the exterior layer logarithms split off \(\log(t-\tau)\) for the unit source parameter \(\tau\) and use the holomorphic nonvanishing divided difference for the other factor. The singular log is independent of the parameters. The \(L^2\) kernel estimates of §1 then apply locally uniformly to complexified parameters on compact paths all the way to the rim. Real spatial analyticity across the wall and on compact log rectangles, jointly with the parameters, also follows from the finite-shift cylinder proof in [the annular double](../scratchpad/annular-double.md). Its estimates are uniform under these small complex perturbations since the holomorphic values on each required finite exterior collar are uniformly bounded, the potential has a fixed finite angular band, and the Dirichlet trace stays zero.

On the cone, the inner inverse of \(f\) on each sector depends analytically as well, choosing a local root of \(b_m\ne0\). The characteristic estimates on the two axes and the rectangle are uniform on small complex parameter neighborhoods, with \(\sigma=(m+1)/(2m)<1\). The coefficient bounds and asymptotic expansions of [the cone argument, §1](cone-divisor-compactness.md) therefore hold with \(s\) as base variable in place of \(k\). More explicitly, the compensated jump remains the same analytic identity by continuation from the real family. Uniform fixed-edge growth follows from (6)–(8) of the low-frequency proof with \(k\) now on compact neighborhoods of a fixed positive value, replacing the exterior estimates by \(C e^{CT}\) from the layer. All constants used at a fixed center may depend on the center.

The small-frequency estimates in [the low-frequency proof](cone-low-frequency.md) are uniform over compact normalized shape families as well. After translation and dilation one has \(a=1,\ b_0=0\) and frequency \(ka\). The divided differences stay uniformly away from zero, \(|b_m/a|\) stays bounded below in normalized coordinates, and all inverse and path bounds are uniform by compactness. The augmented static layer inverse is continuous on this class by its logarithmic kernel splitting and invertibility. The small-\(k\) perturbation estimate holds uniformly by the same Hankel remainder bound on the compact family of smooth curves. The nonzero constants and phase gap in (1) of that proof have uniform margins, and directions change only the phase offset and bounded incident coefficients. This proves the first reference-value criterion.

## 4. Counting the exceptional parameters

Apply [cone divisor compactness, §§2–5](cone-divisor-compactness.md) with base variable \(s\). For clarity, its escape step needs only one reference value. The limiting monic common polynomial on a real generic line through a cluster either contains the vertical radial segment, or restricts to a nonzero germ in the radial displacement \(h\). In the latter case it has a simple root at \(h=0\), since it divides the first surviving angular Taylor coefficient of the limiting translated wave at fixed central \(s\). This coefficient is a nonzero combination of \(e^{ih},e^{-ih}\). The implicit root persists as a real common branch for every nearby real \(s\). In the vertical case the two Hermite polynomials in the cited proof give a real common angular branch on a fixed neighborhood, again for every nearby real \(s\). Either would produce actual common arcs at the central \(s\) and at all nearby \(s\) along a sequence escaping to the pole. Thus the set of escape parameters is open and closed, and it misses the reference value.

The residual common divisor after division by \(|t|^2-1\) now has closed and open projection by the compactness and harmonic-leading-term argument of that proof. It too misses the reference. Indeed the reference has no extra arcs, and even at a point of the rim a common spatial factor of the divided pair would give an extra arc. Its tangent must be different from the deleted circle factor by simplicity of the harmonic lines. Therefore there is no joint residual divisor. The local resultant in a spatial coordinate is nonzero as a germ in the other coordinate and \(s\). Evaluating at a suitable fixed transverse spatial argument gives a nontrivial one-variable test vanishing whenever a common arc meets a smaller box.

All these local tests can include auxiliary analytic parameters, since only nonvanishing at the central auxiliary parameter as an \(s\)-germ is needed. Weierstrass preparation in \(s\) bounds the number of roots uniformly over a smaller neighborhood of the auxiliary parameter. Cover the prescribed compact \(s\)-interval and compact spatial annulus by finitely many such boxes. For actual rivals the compact annulus can be chosen uniformly on these sets by the [native graph argument](native-laurent-rival-graph.md), using uniform exterior decay and the bounds away from zero of \(a,|b_m|\). This proves both finiteness and the uniform bound, including the case \(s=k\) with the entire host and direction as auxiliary parameters.

For example, at fixed wavenumber and fixed laboratory direction take
\[
 f_s(t)=s\left(t+\sum_{j=1}^m c_j e^{i\omega_j s}t^{-j}\right),
 \qquad s>0,\quad \sum_j j|c_j|<1,\quad c_m\ne0 ,
\]
with arbitrary real \(\omega_j\). The divided difference criterion ensures exterior regularity and univalence, and the normalized family stays compact in this class. The conclusion applies on every compact positive interval even when the shape changes independently of rigid rotations. The counts are uniform on compact sets of these \(c_j,\omega_j\), frequencies and directions.

**Limitation.** An analytic parameter curve lying entirely in a possible exceptional locus may have no reference value. In particular an arbitrary compact closed exceptional curve in incidence space is not ruled out by this argument.
