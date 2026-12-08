# One-wave uniqueness beyond the first three-mode union of equal disks

Fix a wavenumber \(k>0\) and any incident traveling plane wave. For a planar solid \(D\), write \(\operatorname{rad}(D)\) for the radius of its smallest enclosing disk. The center is free. Both the true solid and its competitors are compact regular closed sets with connected exterior, with the variational sound-soft condition. Their boundaries and numbers of components are unrestricted.

In coordinates scaled by \(k\), let \(O(r,d)\) be the interior of the union of two closed radius-\(r\) disks at center separation \(d\). Put
\[
 r_*=\inf\{r>0:\lambda_3^D(O(r,d))\le1
                     \text{ for some }0\le d\le2r\}.
\]

**Theorem.** There exists a constant \(\eta>0\) such that every attainable one-wave far field has at most one candidate satisfying
\[
                      k\operatorname{rad}(D)\le r_*+\eta .
\]
This radius is uniform over the incident direction, disk centers and shapes. Three Dirichlet modes are already possible in a union of two disks of scaled radius \(3.349\). The added margin in the theorem is existential. [Critical-radius bracket and certificate](322-equal-certificate.md)

The two-disk comparison uses a bounded fluid chamber between candidates. Its real and imaginary pressures and their modulus supply three Dirichlet trials. At the first radius at which those trials can fit, there is just one eigendirection available at the measurement frequency. A rotation through \(180^\circ\) swaps the enclosing disks and preserves that eigendirection. Applying this fact to the two physical fields separately would make a standing plane wave vanish on a circular arc.

## Both candidates supply a chamber

Set \(k=1\). Suppose there are matching pairs with the maximum of their two circumradii tending to \(r_*\). Enlarge the two enclosing disks for each pair to that common maximum. Use a translation and rotation to put their centers at \((\pm d_j/2,0)\). Remove the constant phase resulting from translation and pass to a convergent subsequence of incident unit vectors. Disjoint disks are impossible since the two native fields would glue to a free-space solution with a nonvanishing incident plane on a soft wall. The center separations thus have a convergent subsequence. [Disjoint-disk argument](321-critical-disks.md)

For all large \(j\) each disk has radius below \(j_{1,1}\), the first positive zero of \(J_1\). A disk at this size admits at most one Dirichlet eigenvalue through one. If the two candidates were nested, a nonzero chamber of the smaller solid's field in the larger solid would supply three trials inside the larger disk alone. Thus each solid protrudes into the other's fluid. Choose a nonzero point of the first field in the second solid's interior and let \(C_{1j}\) be its chamber. Define \(C_{2j}\) in the opposite order. Both chambers lie in \(O_j=O(r_j,d_j)\). The unbounded common exterior has constant membership almost everywhere in each nonzero chamber, by dividing its Sobolev-projected field by the nonzero native field. Our chambers miss that exterior, which contains everything outside the two disks. This works for regular closed walls of arbitrary regularity. [Chamber and three-trial proof](321-critical-disks.md)

By min–max \(\lambda_3(O_j)\le1\). At every limiting separation for the minimum radius the two disks overlap transversely, the first two eigenvalues are strictly below one, and the third equals one and is simple. The certified separation and eigenvalue bounds apply to every placement. Denote the fixed limiting closed disks by \(A,B\), the limiting open union by \(O\), and a real unit third eigenfunction by \(\psi\). The isometry \(I:x\mapsto-x\) preserves \(O\). Consequently \(\psi\circ I=\pm\psi\). Only simplicity is needed here. [Simplicity and continuity](322-equal-certificate.md)

## The same mode appears in two independently continued pressures

For either native field, take the three chamber trials and choose a real unit combination orthogonal in \(L^2\) to the two strict lower modes of the limiting union, using zero extensions. Its energy is at most one. By Rellich compactness its limit belongs to \(H^1_0(O)\), has norm one and achieves the lower bound one on that orthogonal complement. After choosing signs both trial sequences converge in \(L^2\) to \(\psi\), so each sequence of chambers eventually meets every fixed interior ball.

The two native fields converge, along a common subsequence, off \(A\) and off \(B\), respectively. Call the limits \(U_A,U_B\). Each is the same limiting incident plane plus an outgoing field. On \(B^\circ\setminus A\) one has \(\psi=\Re(c_A U_A)\) with \(c_A\ne0\). Indeed select a ball in that crescent on which the limiting field and its current are nonzero. The whole ball belongs to \(C_{1j}\) eventually. The identity
\[
 -Q(|U_{1j}|)=\int_{C_{1j}}
   \frac{|\Im(\overline{U_{1j}}\nabla U_{1j})|^2}{|U_{1j}|^2}
\]
bounds the negative shifted energy of the modulus below by a positive constant. Here \(Q(f)=\int(|\nabla f|^2-|f|^2)\). Both physical quadratures pair to zero with every chamber test under this form. Since the normalized combinations approach energy one, the modulus coefficient tends to zero. Independence of the two limiting quadratures on the ball bounds their coefficients. This gives the claimed real projection there and then on the connected crescent by continuation. The same argument supplies a nonzero \(c_B\) with \(\psi=\Re(c_B U_B)\) in \(A^\circ\setminus B\). [Detailed modulus argument and exterior compactness](321-critical-disks.md)

The complex field \(U_A\) vanishes on the exposed arc \(\partial B\setminus A\), and \(U_B\) vanishes on \(\partial A\setminus B\). Otherwise a small ball centered at a nonzero arc point is free of zeros of the corresponding native field for large \(j\). It meets the chamber by the interior mass of \(\psi\), so lies wholly in that chamber. It also contains an open set outside the enclosing union \(O_j\). This proves the arc assertions directly in the free fluid of the respective native limits.

## Turning the disks through a half-turn

Absorb the sign of \(\psi\circ I\) into \(c_B\). On \(B^\circ\setminus A\) the two descriptions of the same mode give
\[
                   \Re(c_A U_A(x)-c_B U_B(-x))=0 .
\]
Both fields in this expression solve Helmholtz throughout the exterior of \(A\), so the identity continues there. Write \(\xi\) for the limiting incident direction. Along \(x=t\xi\) at infinity, decay of both scattered fields gives
\(\Re(c_A e^{it}-c_B e^{-it})\to0\). This real sinusoid can decay only if \(c_B=\overline{c_A}\). The real part of the incident difference therefore vanishes everywhere. The difference of the two scaled scattered fields is outgoing and has zero real part. Multiplication by \(i\) makes it real, so it satisfies both radiation conditions and vanishes by Rellich's lemma.

Consequently the complete complex difference outside \(A\) equals
\[
             c_A e^{i\xi\cdot x}-\overline{c_A}e^{-i\xi\cdot x}.
\]
On the exposed arc of \(B\), both native terms on the left vanish. The expression on the right has just parallel lines of zeros because \(c_A\ne0\). An open circular arc cannot lie in those lines. This contradiction excludes every sequence of matching pairs approaching \(r_*\). It also treats a pair exactly at \(r_*\) by the constant sequence. Radii below \(r_*\) are already excluded by the three-trial comparison, proving the positive margin.

The size restriction here applies to both shapes. When only the true solid has a size restriction and competitors can be arbitrarily large, the explicit uniform one-wave uniqueness radius is \(2.3006/k\). For unrestricted size the finite-list theorem still permits a second candidate. The argument above uses concentration in a single threshold eigenspace. At larger radii two independent chamber limits need not select the same eigendirection. [True-obstacle-only radius](315-native-radius.md) · [All-size finite-list theorem](../../finite_list_short.tex#L164)
