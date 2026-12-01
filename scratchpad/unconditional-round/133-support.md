# A single source point must have even winding on every accessible wall loop

Let \(n\ge3\) be odd. Fix one traveling plane \(I(x)=e^{ikd\cdot x}\) at any \(k>0\), and its full calibrated sound-soft far field \(F\). Suppose a real analytic wall patch has complex continuations along the paths under consideration. A compact carrier \(C\) means the scattered germ continues as a single-valued real Helmholtz field on its connected exterior. Use a real seed on the wall patch where this continuation agrees with the physical germ, with real access from infinity avoiding \(C\). These conditions hold for a strictly buried candidate and for a wall seed exposed beyond the measured convex carrier.

For a source point \(a\) put \(q_a(X)=(X-a)\cdot(X-a)\) with the complex bilinear product. Call a path accessible when \(q_a\ne0\) on it for every \(a\in C\). A wall loop here returns to the same wall germ at the seed, so the continued zero trace is again zero on that real patch. Then
\[
 \boxed{\ \text{There is a single }a_*\in C\text{ such that }
           \operatorname{wind}_{\gamma}q_{a_*}\in2\mathbb Z
          \text{ for every accessible wall loop }\gamma.\ }                \tag{1}
\]
For a smooth buried solid with finitely many components, one may choose \(a_*\) in a component with nonzero individual outgoing layer, and every point of that component works. The earlier odd-dimensional obstruction forbade one loop flipping *all* source signs. Here even a collection of different loops flipping all sources between them is forbidden. For example, the three parity vectors \(110,101,011\) on three components span no all-odd vector, but cannot all occur. [Earlier parity obstruction](../even-dimensional-wall-monodromy.md)

## Averaging the outgoing solutions

Use \(u^s(r\omega)\sim r^{-(n-1)/2}e^{ikr}F(\omega)\), ordinary surface measure, and set
\[
 L_n=(2\pi/k)^{(n-1)/2}e^{-i\pi(n-1)/4},\qquad
 E(X)=\int_{S^{n-1}}e^{ik\omega\cdot X}F(\omega)/L_n\,dS_\omega .
\]
Represent the scattered wave by outgoing Green layers on a smooth contour tightly enclosing \(C\). The incoming layers on the same contour use the identical complex densities. Their difference, outgoing minus incoming, is precisely the entire regular wave \(E\). Indeed the difference of the kernels is the regular spherical Bessel kernel, a constant multiple of the uniform angular wave. Differentiation gives the corresponding double-layer identity. The outgoing far coefficient of this difference is \(F\); the outgoing stationary-phase coefficient of a Herglotz wave of density \(g\) is \(L_n g\), fixing the normalization. [Herglotz and far-field conventions](120-polarization.md) · [Spherical Hankel formulas](https://dlmf.nist.gov/10.49)

In dimension three, reversing the square root of \(q_a\) sends \(e^{ikr}/(4\pi r)\) to \(-e^{-ikr}/(4\pi r)\). The dimension-raising operator \(-(2\pi r)^{-1}\partial_r\) commutes with this reversal, giving minus the incoming kernel in every odd dimension. This statement survives source-normal differentiation because the winding parity is locally constant in the source. The returned layer is therefore selected source by source by one sign.

If (1) failed, each \(a\in C\) would have an accessible loop with odd winding at \(a\). Its odd-winding set is open in a neighborhood of \(a\), so compactness selects finitely many loops \(\gamma_1,\ldots,\gamma_N\) whose odd sets cover \(C\). On a whole neighborhood of \(C\) all these loops have positive characteristic clearance and the odd sets still cover. Put the smooth source contour in this neighborhood, preserving real access to the seed. Compose the loops, in a fixed order, once or zero times each, and average the \(2^N\) returned fields. All have zero trace on the original patch. At each contour source at least one loop reverses the sign; exactly half the compositions there use each kernel. Consequently the averaged field on that real wall patch is \(I+E/2\). A traveling atom plus an integrable angular density cannot vanish on a real hypersurface patch. This proves (1). For a physical solid use the individual outgoing conormal layers. A component of zero far field contributes neither an outgoing nor an incoming exterior layer, by Rellich and the regular-wave difference. The averaging proof can thus be applied just to the active components. [Single-atom zero-set theorem](../traveling-atom-range.md)

## A branch choice at a finite real return

For a connected buried candidate \(K\), continue from the real wall seed to a real point \(x\) in the measured common exterior, arriving at a specified complex wall germ \(B\). If the path misses the characteristics of \(K\), the returned field must be one of the two measured germs
\[
             V_+=U,\qquad V_-=2I+E-U,                                  \tag{2}
\]
with \(+\) for even and \(-\) for odd source winding. For this open path close \(q_a\) along the positive axis. The integer can be computed at any one \(a\in K\). Formula (2) follows from the kernel switch and the outgoing-minus-incoming formula above. It applies as well on using the connected measured convex carrier as \(C\), at a seed and target with the indicated physical access. Spatially conjugating the path preserves winding parity in odd dimensions.

If \(B\) contains an open smooth real hypersurface patch, its germ can be a zero of **at most one** of the two fields since their sum is \(2I+E\). At such a return the measured trace therefore determines the required parity or excludes access altogether. For disconnected \(K\), failure of both measured germs to vanish on \(B\) forces either an actual characteristic hit or material in **both** the even and the odd source regions. Otherwise the source change would have been uniform. Specifically the real set swept out by the characteristics is the union, over \(X=u+iv\) on the path, of the spheres \(|a-u|=|v|\), \((a-u)\cdot v=0\). The parity is locally constant on its complement and even on the unbounded component. Thus the two regions are specified by the complex wall path. This test needs no entire physical quadrature. The even-dimensional return identity instead uses additive logarithmic monodromy. [Finite real returns in even dimensions](129-geometry.md)

## A rational distance on an algebraic patch

Suppose the wall contains a real algebraic hypersurface patch, with irreducible complexification \(X\), and the continued scattered field has a compact real carrier \(C\) with \(\mathcal H^1(C)=0\). Then for some single \(a\in C\),
\[
                       q_a\text{ is a square in }\mathbb C(X).          \tag{3}
\]
This improves the odd-cardinality product-square condition for a finite point carrier, including when its possible parity vectors have even total parity. A regular real seed outside \(C\) exists; it can be approached through the physical exterior avoiding \(C\), since sets of zero length do not disconnect an open subset in these dimensions.

To verify that accessibility suffices, let \(X^\circ\) be the smooth affine locus. No \(q_a\) vanishes identically on it, by the real wall patch. In each coordinate chart of complex dimension \(p=n-1\), the union \(T(C)\) of the characteristic zero sets has \(\mathcal H^{2p-1}=0\). At a zero of \(q_a\) of order \(l\), some complex derivative of order \(l-1\) vanishes with nonzero derivative in a chart coordinate. On the exact-order stratum the implicit function theorem thus puts the incidence in a locally Lipschitz graph over the other \(2p-2\) real chart variables and \(a\in C\). Take countably many smaller charts for each stratum. The product of a bounded \((2p-2)\)-box with \(C\) has zero \((2p-1)\)-measure: over each radius-\(r\) ball covering \(C\), subdivide the box into \(O(r^{-(2p-2)})\) boxes of side \(r\). This proves the assertion on projecting each graph to \(X^\circ\). The incidence union is relatively closed by compactness of \(C\). [Earlier curve-stratum avoidance](25-native-continuation.md)

Take \(a_*\) from (1). If \(q_{a_*}\) were nonsquare, the algebraic square-root double cover on \(X^\circ\setminus\{q_{a_*}=0\}\) would be irreducible and connected. Lifting paths gives a based loop there of odd winding. It can be perturbed off all of \(T(C)\), in the same homotopy class in that open set. To see this, cover the loop by a chain of coordinate balls in the open set, keeping its basepoint; choose overlap points off \(T(C)\). In a smaller convex coordinate ball, two such points can be joined by two straight segments avoiding \(T(C)\), since its radial projection from either point has zero \((2p-1)\)-measure on the direction sphere. The resulting changes are homotopies in the original balls. This contradicts (1), proving (3).

For an ellipsoid with semiaxes \(a_i\), (3) can hold only at the center of a sphere or one of the two ordinary real foci of a prolate hyperspheroid with exactly one longer axis. Indeed the smooth affine quadric has integrally closed coordinate ring, so a rational square root of \(q_c\) is regular. Its degree is at most one because the associated graded coordinate ring is the quotient by the leading homogeneous quadratic, irreducible in \(n\ge3\). The root is real on the real ellipsoid and has the form \(b+\ell\cdot x\) with real coefficients. Comparing the two quadratics modulo the ellipsoid equation gives
\[
       I-\ell\ell^{T}=\mu\,\mathrm{diag}(a_i^{-2}),\qquad
       c=-b\ell,\qquad \mu=b^2(1-|\ell|^2).
\]
On \(\ell^\perp\) the first matrix has eigenvalue one, so \(\mu>0\). For \(\ell=0\) all axes are equal and \(c=0\). Otherwise there are \(n-1\) equal short axes \(a_\perp=\sqrt\mu\), a long axis \(a_\parallel=|b|\) in direction \(\ell\), and \(|c|^2=a_\parallel^2-a_\perp^2\). Thus a triaxial or oblate ellipsoid in odd dimension has no compact carrier of zero Hausdorff length for any single prescribed traveling plane. This conclusion concerns singular support of the scattered continuation. Even a connected inner solid of positive volume may block the proposed wall paths, and no argument here excludes that general strictly nested pair.
