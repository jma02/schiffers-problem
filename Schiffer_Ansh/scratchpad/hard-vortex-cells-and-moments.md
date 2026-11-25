# Excluding additional planar obstacles in the presence of physical vortices

Fix a single incident traveling plane wave, frequency \(k>0\), and the exact total field \(U=u_1+iu_2\) outside a known physical obstacle \(D\). Let \(J=\Im(\bar U\nabla U)\) and \(W=\det(\nabla u_1,\nabla u_2)\), with the gradients in the determinant as rows. An additional component \(A\) means a filled smooth Jordan solid, compactly contained in the open exterior of \(D\), on whose entire wall the continued field satisfies a homogeneous hard or soft condition. This is the remaining comparison after the true components have been identified. The statements below do not require a priori size, curvature, or shape bounds on \(A\).

## 1. What the location of signed vortices implies

If \(\ell\) is a complete line with normal \(n\) such that \(J\cdot n\) is nonnegative on its physical exterior portion and strictly positive on some part of every open subinterval there, \(A\) cannot contain a point of \(\ell\) in its interior. In fact integrate \(\operatorname{div}J=0\) over the part of \(A\) on one side of the line. The physical normal current on \(\partial A\) vanishes for either wall type. Equivalently use a smooth monotone approximation of the cut half-plane indicator in the conservation law for the extension by zero of \(J|_A\). The flux across the line is zero, whereas every nonempty interval of \(\ell\cap A\) gives strictly positive flux. For rigor at an exceptional tangent offset one can instead restrict to \(A\), where its stream \(\Psi\) with \(J=(-\Psi_y,\Psi_x)\) is smooth up to the boundary and constant on its connected wall. Every component of \(\ell\cap A\) is a bounded interval whose endpoints are on that wall. Integrating its signed tangential stream derivative gives precisely zero, contradicting the strict sign. The last proof also works for any properly embedded separating curve with the signed transverse current condition, including a curve that passes through the true solid elsewhere.

Thus each proposed \(A\) lies in one cell cut out by such lines or curves. Its stream cannot be constant inside any open set by unique continuation and the incoming traveling wave. Since its boundary stream is constant, a regular attained level there gives a closed streamline strictly inside \(A\). Its winding is nonzero because \(J\) is everywhere nonzero and tangent of fixed sign. If all physical zeros are isolated, some nonzero-index zero lies inside \(A\). More generally some compact degree test in \(A\) is nonzero. The complete no-return cuts therefore confine any possible addition to cells containing a topologically charged region. [Degree argument](hard-stream-loop-audit.md)

There are two geometric obstructions to a conclusion based just on putting all signed vortices on the same side of a directed line.

* Every physical one-wave field has \(J=kd+o(1)\) uniformly at infinity. A sufficiently far upstream line perpendicular to \(d\) already has the strict sign, with all zeros on its downstream side.
* Every *simple* physical vortex \(p\) shields a whole disk from every straight directed line, irrespective of its normal direction. In coordinates centered at the vortex, \(J(p+h)=W(p)(-h_y,h_x)+O(M|h|^2)\). Take \(r>0\) with \(B_{3r}(p)\) in the physical exterior and \(5Mr<2|W(p)|\), with \(M\) a uniform bound for the displayed remainder coefficient. On any line at distance at most \(r\) from \(p\), the points at tangent displacements \(+2r\) and \(-2r\) from the foot have opposite normal currents. Therefore no refinement by extra complete one-signed straight lines can shrink its cell to the vortex.

**What worked.** Signed cuts lead to exact confinement of an arbitrarily shaped added component, and they can be used in any number. **Where it stops.** Knowing that all vortex projections are on one side of one line supplies no exclusion in that half-plane. The shielding calculation is a local consequence of the actual Helmholtz field and does not construct a second physical obstacle.

## 2. Spatial moment certificates in a cell with both vortex signs

Write \(X_i=\nabla u_i\). For any real smooth \(h\), the following have zero integral over a proposed solid \(A\):
\[
 \begin{array}{ll}
 L_i h=\operatorname{div}(hX_i)=\nabla h\cdot X_i-k^2 h u_i
          &\text{on hard additions},\\[2mm]
 M_{ij}h=\operatorname{div}(h u_i X_j)
     =h(X_i\cdot X_j-k^2u_i u_j)+u_i\nabla h\cdot X_j
          &\text{on either hard or soft additions}.
 \end{array}
\]
Indeed the flux is zero pointwise on the wall in each indicated case. The constant and quadratic-phase tests are special cases: a hard addition has \(\int_A u_i=0\), and either type has \(\int_A(|\nabla v|^2-k^2v^2)=0\) for every real linear combination \(v\) of the phases. A translation Rellich test for a hard addition also gives \(\int_A\nabla(k^2v^2-|\nabla v|^2)=0\), since the divergence-free Helmholtz stress tensor has scalar normal traction on a Neumann wall.

**Cell criterion.** Assume every putative addition lies in a cell of the previous experiment that either has no compact nonzero degree test or can be covered by a compact geometric enclosure \(K\) on whose physical portion some finite real linear combination of the \(M_{ij}h\) is strictly positive. Equivalently, it suffices to enclose the portion of the cell where a proposed addition can lie, for example using the independent outer support bound below. Then no soft or hard addition exists. For hard additions alone the \(L_i h\) can be used as well. Different signed cells can use different multiplier functions. If the true wall components are forced by other conditions, the result applies to the entire class of admissible mixed and disconnected rivals.

The hard multiplier search has an exact convex alternative on compact \(K\) inside a neighborhood of definition of the physical field. Either there are polynomial \(h_1,h_2\) with \(L_1h_1+L_2h_2>0\) throughout \(K\), or there is a positive probability measure \(\mu\) supported in \(K\) for which \(X_1\cdot\nabla\mu=X_2\cdot\nabla\mu=0\) as distributions. Indeed the linear subspace of these polynomial tests inside \(C(K)\) either meets the open cone of strictly positive functions or can be separated from it by a nonzero positive functional annihilating the subspace. The Riesz representation theorem gives the stated measure. Polynomials approximate each smooth compactly supported test together with its first derivatives on a containing box, e.g. by multivariate Bernstein polynomials, so the distributional identities follow. Conversely either such distribution kills every test. Restriction of Lebesgue measure to an actual hard addition is one possible such measure. The alternative itself need not give an addition.

On a neighborhood where the real Lie algebra generated by \(X_1,X_2\) spans both directions, such a measure has zero distributional gradient and is a constant density there. Indeed commutators of smooth first-order differential operators annihilating a distribution still annihilate it, as do their smooth linear combinations. In particular if every point of \(K\) is in this full-rank region and every connected component of that region meeting \(K\) meets its exterior, the separating polynomial exists. This sufficient statement concerns compact \(K\) in the open physical exterior. The original flux certificates remain meaningful up to a true wall using its one-sided data.

**What worked.** A single candidate can contain several vortices of either sign. A positive divergence excludes it without assigning a distinct charge to every possible component, and the mixed-wall multipliers need only first physical derivatives. **Where it stops.** Finding a polynomial positive on an entire continuum and certifying all no-return cuts require further estimates. A separating functional supported on isolated simultaneous critical points need not come from the area of a hidden solid.

## 3. Paths to the known wall and regular marked germs

For any hard wall in the physical exterior, \(W=0\) and \(X_i\cdot\nabla W=0\) for \(i=1,2\) everywhere along it. The second identity differentiates \(W=0\) tangentially using the two Neumann gradients. Hence the real quantity
\[
 P^2 = (W/k^2)^2 + |(\nabla U\cdot\nabla W)/k^4|^2
\]
vanishes on every such wall. A path with \(P>0\) that starts at a charged physical vortex and approaches the true solid cannot start inside an addition, because the addition has positive distance from the true solid and the path would cross its boundary. One may instead extend the path beyond a support enclosure for every prospective addition. To obtain an enclosure choose an oblique orthonormal basis \(e_i\) with \(d\cdot e_i\ne0\). Far away \(\partial_{e_i}U=ik(d\cdot e_i)e^{ikd\cdot x}+o(1)\); the two support extrema of any hard addition in that direction must be in the bounded region where that derivative can vanish. If all zeros are isolated and every nonzero-index zero has one of these paths, there are no additional hard components. Isolated zeros by themselves exclude additional soft walls.

For any direction \(\omega\ne\pm d\) with \(F(\omega)\ne0\), the whole remote ray has \(P\ge c_\omega r^{-1/2}\) in the plane. In the standard far-field normalization put \(z=e^{ikr(1-d\cdot\omega)}F(\omega)\). Then \(W/k^2=r^{-1/2}\det(d,\omega)\Im z+O(r^{-1})\), whereas \(\nabla U\cdot\nabla W/k^4=i e^{ikd\cdot x}r^{-1/2}\det(d,\omega)(d\cdot\omega-1)\Re z+O(r^{-1})\), by twice differentiating the outgoing expansion. The two terms cannot vanish together at leading order. This also holds on any closed angular subsector where the three explicit factors are bounded away from zero.

A usable marker for the initial true-component recovery is a nonanalytic boundary germ of a true hard Jordan component at a point \(p\) with \(U(p)\ne0\) and some \(X_i(p)\ne0\). Suppose a smooth path approaches \(p\) transversely from infinity in the true exterior with both \(P>0\) and \(U\ne0\) until its endpoint. A first rival contact on the open path is impossible by the hard \(P\) or soft \(U\) test on its exposed wall, since the true field is analytic there and agrees on the adjacent common exterior. If the rival misses \(p\) altogether it continues the true physical field across that germ, forcing analyticity. A competitor touching \(p\) must be hard. If the tangent differed from the true one, one half of its arc enters the true exterior and the transverse intersection has a single exposed exterior sector connected to the approaching path. Tangency to \(X_i\) forces its limiting tangent to agree with the true one, a contradiction. When the tangents agree, the transverse exterior approach excludes opposite interior sides. The same-sided contact theorem identifies the whole true component by continuation. The argument uses a regular first derivative at the marker; the [symmetric saddle proof](hard-vortex-ray-uniqueness.md) treats different markers at which both gradients vanish. [Contact theorem](hard.md) · [Continued germs](planar-wall-germs.md)

**What worked.** The determinant may cross zero along a usable path, since the two differentiated tangency conditions supply an independent obstruction. **Where it stops.** Simultaneous zero-gradient markers and nonisolated physical zeros require separate analysis. The existence of the indicated paths is a physical field condition.

### A divergence test localized to the vortex

One can construct a signed spatial multiplier from such an escape path. Write \(X=X_1,Y=X_2\), and take a smooth compact path \(\sigma\) from a simple vortex \(p\) to a point \(q\) outside the support enclosure, with \(P>0\) throughout. A tubular neighborhood has full rank in \(\{X,Y,[X,Y]\}\). At \(W\ne0\) the first two span. At \(W=0\), if \(X\ne0\) and \(Y=aX\) at the point then differentiating the determinant gives \(\det(X,[X,Y])=XW\). The same formula with \(Y\) gives the other nonzero derivative when needed. Full rank follows from \(P>0\).

Take \(\chi\ge0\) a smooth bump in a sufficiently small ball, strictly positive at its center. The flux
\[
 F_0(x)=\int_0^1\chi(x-\sigma(s))\,\sigma'(s)\,ds
\]
has divergence \(\chi(x-p)-\chi(x-q)\). Its support stays in the full-rank tube, and the sink ball can be placed wholly outside the support enclosure. Subtract a compactly supported divergence-free field in the source ball realizing the single vector \(F_0(p)\) at its center (rotate the gradient of a cutoff times a suitable linear function). The resulting \(F\) has \(F(p)=0\) and the same divergence.

Represent \(F=aX+bY+h[X,Y]\) with smooth compactly supported coefficients using a partition of unity on the tube and local bases. Near \(p\) use \(X,Y\) themselves, hence \(a(p)=b(p)=0\) and \(h\) vanishes on a neighborhood of \(p\). The exact product-rule identity
\[
       \operatorname{div}(h[X,Y])
        =\operatorname{div}\big(\operatorname{div}(hY)X-
                                  \operatorname{div}(hX)Y\big)
\]
then represents \(\chi(x-p)-\chi(x-q)=L_1 g_1+L_2 g_2\) with smooth coefficients still vanishing at \(p\). Thus the hard test is nonnegative throughout the whole unknown support enclosure and strictly positive at the particular forced enclosed vortex. It makes no demands on the ranks at other stagnation points. If the path misses other field zeros, the same construction uses mixed multipliers: shrink the tube so that \(U\ne0\) off a tiny source neighborhood, and express each \(g_j\) there through the factors \(u_1,u_2\) using \(u_i/|U|^2\). Near the simple vortex use \((u_1,u_2)\) as local coordinates; Hadamard's lemma gives \(g_j=u_1h_{1j}+u_2h_{2j}\), since \(g_j(p)=0\). Patch the coefficients to obtain \(\sum M_{ij}h_{ij}\) with precisely the same source and sink.

**What worked.** The positive divergence can be required only near the specific charged zero that an addition contains. An unrelated critical point cannot defeat this localized smooth test. **Where it stops.** A compactly supported smooth multiplier is generally not polynomial. Uniform polynomial approximation alone would lose the exact zero margin away from the source.

## 4. Two physical hard disks at a finite frequency

The [two-disk experiment](hard_vortex_escape_two_disks.py) uses single-wave Neumann collocation for two radius-one disks centered at \((0,\pm1.2)\), \(k=3.5\), incidence \(15^\circ\) to the positive \(x\)-axis. The outgoing sources lie on concentric radius-0.77 circles. With 78 and 96 sources per disk the relative independent boundary residuals were respectively \(1.55\,10^{-8}\) and \(1.44\,10^{-10}\). A square-grid phase winding followed by Newton iteration gave the following identical positions to the digits shown.

| Degree | Vortex location | Best sampled outward cut angle | Sample minimum \(P\) on its eight-unit segment | Best wall-ending cut minimum \(P/s\) |
|---|---|---:|---:|---:|
| −1 | \((-1.5304196,-0.6390459)\) | \(285^\circ\) | 0.20519 | 0.94515 |
| +1 | \((-1.4192409,-1.1627321)\) | \(90^\circ\) | 0.20647 | 1.0793 |

Here \(s\) runs from 0 at a true wall to 1 at the located vortex; the wall-ending path samples \(0.0005\le s\le1\). The inspected field square was \([-4.8,4.8]^2\). No completeness claim follows from these point samples.

The current-line search used 39 normal directions within \(76^\circ\) of the incidence. Each surviving line was sampled across tangent coordinates from −21 to 21 in steps of 0.025, omitting points inside the true disks. At spacing 0.05 in the field grid, the smallest observed normalized current \(J\cdot n/k\) on any accepted line was 0.02586. The clipped polygon cells for the two vortex locations had 21 and 16 sides. The best minimum of \((|\nabla v|^2-k^2v^2)/k^2\) over 181 rotated phases was \(-0.827\) in both cells.

For each cell the script expands \(h\) in centered Cartesian monomials and seeks a positive polynomial combination by the nearest point of the convex hull of sampled feature rows. Columns are scaled by their sampled maxima and the resulting coefficients normalized to unit \(\ell^1\) norm in the scaled coordinates. It then checks the same polynomial on a three-times finer field grid, 251 points on every polygon edge, and sampled true-disk boundary arcs. At 96 sources per disk the held-out minima were:

| Test | Negative-vortex cell | Positive-vortex cell |
|---|---:|---:|
| Hard divergence, spatial degree 2 | −0.001662 | −0.005780 |
| Hard divergence, spatial degree 3 | 0.001396 | 0.008880 |
| Hard divergence, spatial degree 4 | 0.01201 | 0.009425 |
| Mixed-wall divergence, spatial degree 2 | −0.007690 | −0.01258 |
| Mixed-wall divergence, spatial degree 3 | 0.01587 | 0.01636 |

Reproduce with \(\texttt{hard_vortex_escape_two_disks.py --k 3.5 --gap 0.4 --angle 15 --n 96 --step 0.05 --cells --check-cuts}\). A [one-disk control](hard_vortex_escape_disk.py) used its exact outgoing series and did not detect an exterior vortex in the surveyed annulus for \(ka=1,2,3,4,5,6,8,10,14,18\). A zero outside the survey or two zeros in one pixel could be missed.

**What worked.** Additional spatial moments survive independent mesh checks where the sign of the ordinary phase energy fails. The two distinct physical vortex signs persist under source refinement. **What failed.** The seemingly positive quadratic training margins both turn negative on held-out points. All the physical figures above are numerical. A proof for these particular disk positions would require an interval enclosure of the exact boundary solution and all charged zero clusters, a uniform check of the cuts including their tails, and positivity between samples. A positive boundary residual estimate alone supplies none of those three verifications.
