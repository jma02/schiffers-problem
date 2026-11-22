# Independent audit of the hard-wall outgoing derivative tensor

Use outward normal \(\nu\) from the solid, positively oriented unit tangent \(\tau\), arclength \(s\), and physical far field \(F\) normalized by \(u^s=r^{-1/2}e^{ikr}(F+O(r^{-1}))\) in the plane. Let \(f=U|_\Gamma\) be the complex trace for one incident \(e^{ikd\cdot x}\).

## Experiment 1. Just one perpendicular derivative

Take a nonzero real vector \(v\perp d\). The whole Cartesian derivative \(w=\partial_v U=\partial_v u^s\) is outgoing, with far field \(ik(v\cdot\theta)F(\theta)\). Put \(a=v\cdot\nu,\ b=v\cdot\tau\). Its boundary values are

\[
  w=bf',\qquad \partial_\nu w=-(af')'-k^2af.
\]

For a smooth wall the second formula follows by differentiating the true Neumann condition tangentially and using the Helmholtz equation in the normal direction. Equivalently it is minus the exact translation shape load. Thus the term involving \(a'\) in the imaginary flux is real before taking its imaginary part, and the outward radiation identity gives

\[
 \sum_{\Gamma_j}\int_{\Gamma_j}ab\,
 \left[k^2\Im(\bar f f')-\Im(\bar f' f'')\right]\,ds
 = k^3\int_{S^1}(v\cdot\theta)^2|F(\theta)|^2\,d\theta>0.
\]

The far field is real analytic and not identically zero: otherwise the incident wave would have zero normal derivative at its own support point. Thus the positive sign remains strict even if \(F\) vanishes at particular angles.

If a real \(C^1\) speed \(h\) is invisible, \((hf')'+k^2hf=0\). Therefore \(h\Im(\bar f f')\) is constant on each component. On a component with \(h\ne0\) somewhere this constant cannot be zero: a wall patch where \(h\ne0\) has a smaller patch where \(f\ne0\), and would have constant phase there. One nonzero real quadrature would have both zero traces on an open physical patch, contradicting unique continuation and the incident wave. Hence on that component \(h\) and the current are both nowhere zero. The differential equation there yields

\[
 \Im(\bar f'f'')=\Im(-k^2\bar f'f-(h'/h)|f'|^2)
                =k^2\Im(\bar f f').
\]

Thus an invisible speed cannot affect every component. For a connected hard solid the entire real normal shape differential is injective at every \(k,d\). For a nonzero dilation plus any Euclidean Killing generator, the normal flux on every filled component is \(2\sigma|D_j|\ne0\), so every planar hard template has all-frequency transverse dilation modulo its allowed rigid motions. This removes all geometric qualifications in the planar template theorem of [the similarity analysis](hard-similarity-scale-differential.md). For a union of components this does not by itself exclude an invisible speed supported only on a proper subset. The known local graph theorem also upgrades the connected smooth case to local nonlinear one-wave injectivity. [Planar local graph theorem](hard-planar-shape-kernel.md)

**Outcome.** No use of a forward-translation pressure formula, high-frequency approximation, sign of the normal speed or geometric symmetry is required for the strict obstruction.

## Experiment 2. Audit of the complete tensor and the \(C^2\) endpoint

For arbitrary \(v\) write \(c=d\cdot v\) and \(w=(\partial_v-ikc)U\), still outgoing. Its boundary trace is \(bf'-ikcf\) and its normal is the same as above. Integration by parts on the closed components gives

\[
 \Im\int_\Gamma\bar w\partial_\nu w
     =\sum_j\int_{\Gamma_j} ab\,j_H
       -kc\int_{\Gamma}a(k^2|f|^2-|f'|^2),
 \qquad j_H=k^2\Im(\bar f f')-\Im(\bar f'f'').
\]

Its outgoing far field is \(ik(v\cdot\theta-c)F\). The exact translation pressure moment is
\(\int_\Gamma a(k^2|f|^2-|f'|^2)=-2k^2\int (c-v\cdot\theta)|F|^2\), by linear translation of the original full complex far field, including its zero forward translation derivative. Substitution gives \(\int ab\,j_H=k^3\int[(v\cdot\theta)^2-c^2]|F|^2\). Polarization yields exactly the symmetric tensor in the proposed calculation. It has a positive value on \(d^\perp\) and a negative one on \(d\).

For \(C^2\) walls, local \(H^2\) regularity up to a \(C^{1,1}\) Neumann wall supplies \(f'\in H^{1/2}(\Gamma)\), and \(f''\in H^{-1/2}(\Gamma)\) distributionally. Consequently the second product in the integrated tensor is the dual pairing of \(f''\) with \(abf'\); \(a,b\) are \(C^1\) Sobolev multipliers. The weak normal formula follows without differentiating pointwise curvatures. For a test \(\zeta\) extended across the wall, translation of the integral Green identity gives the shape derivative normal formula, or directly integrate the identity

\[
 \operatorname{div}\{v(\nabla U\cdot\nabla\zeta-k^2U\zeta)
                         -(v\cdot\nabla\zeta)\nabla U\}
     =\nabla(\partial_v U)\cdot\nabla\zeta-k^2(\partial_v U)\zeta .
\]

The only surviving boundary terms are \(a(\nabla_\Gamma f\cdot\nabla_\Gamma\zeta-k^2 f\zeta)\), since the normal trace of \(U\) vanishes. This yields the formula with the same orientation for the inner boundary of a finite exterior annulus. The radial radiation calculation on its smooth outer boundary is classical. For the special case of invisibility, \(U\) is also \(C^{1,\alpha}\) up to the wall for \(0<\alpha<1\), for instance by local \(W^{2,p}\) regularity at every finite \(p\). Then \((hf')'\) is continuous by the weak shape equation. On a changed component \(h\ne0\) everywhere, so \(f\in C^2\) there and the cancellation holds even pointwise. The needed normal speeds include those from smooth ambient variations of a \(C^2\) wall.

**Outcome.** Signs, constants, complex conjugation and the \(C^2\) pairings agree. The numerical constant \(k^3\) corresponds to the stated physical normalization convention.

## Experiment 3. Higher-dimensional remnant

In any dimension let \(v\perp d\), \(a=v\cdot\nu\). The same weak identity gives \(\partial_\nu\partial_v U=-\operatorname{div}_\Gamma(a\nabla_\Gamma U)-k^2aU\). On an open set where an invisible \(h\) is nonzero,

\[
  \partial_\nu\partial_v U=-h\,\nabla_\Gamma(a/h)\cdot\nabla_\Gamma U .
\]

If the two physical tangential gradients have real rank at most one, their two real contractions with different tangent vectors have zero mutual imaginary product. The outgoing flux density of \(\partial_v U\) therefore vanishes on this set. In the plane that rank bound is automatic. A smooth three-dimensional wall with no real-analytic open patches and an invisible similarity speed can only have rank at most one on \(\{h\ne0\}\), by the complementary elliptic boundary-symbol theorem in [the similarity analysis](hard-similarity-scale-differential.md). If the speed's zero set has no interior, the continuous flux density would vanish everywhere, contrary to the strictly positive outgoing flux. Consequently any invisible nonzero similarity on a nowhere-analytic smooth three-dimensional true obstacle must be tangent to an open wall patch. In the special case of a nonzero dilation plus a translation, any such patch contains straight radial segments away from the unique affine fixed point, impossible on a strictly convex wall.

**Outcome.** The positive full radiation test persists in all dimensions. In three or more dimensions the two real pressure gradients can span a plane, which prevents directly dropping the flux density for a general wall.
