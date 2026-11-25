# The periods of the total field restrict a connected algebraic rival to a Laurent circle level

Let \(D\) be a planar sound-soft body with regular univalent exterior
map
\[
 F(\zeta)=a\zeta+a_0+\sum_{j=1}^p b_j\zeta^{-j},\qquad ab_p\ne0 .
\]
At every \(k>0\) and real traveling incidence the following hold.

1. If an equal-data rival has a connected real-analytic Jordan wall
   containing any algebraic open arc, its whole boundary is a regular
   simple circle level \(F(|\zeta|=r)\) of this **same map**. Its
   whole exterior is parametrized univalently by \(F\) on \(|\zeta|>r\),
   so the two physical obstacles are nested. It can
   only use a radius at which the analytically continued physical
   total has identically zero trace. There are at most finitely many
   such rival radii for a fixed column.
2. No equal-data rival, even with otherwise unknown walls and
   components, has any straight wall arc.
3. For an arbitrary rival, each of its algebraic arcs lies either on
   a circle level of \(F\), or on the zero set of the measured regular
   Herglotz wave \(H_{F_d}\) whose angular density is the far column.
   In particular the latter alternative is impossible for an arc
   analytically extending around a regular oval if \(k^2\) is not
   a Dirichlet eigenvalue of the region enclosed by that oval.

For \(p=1\) the true shape is an ellipse; the existing
[one-wave ellipse theorem](../Schiffer_Ansh/scratchpad/soft-ellipse-all-k.md)
already gives uniqueness against every rival. The assertions below
are proved for \(p>1\), apart from the general arc alternative which
works for every \(p\).

## An algebraic loop on the physical zero germ

On the log-coordinate cover write \(A=\log\zeta,\ B=\log\eta\),
\(z=F(\zeta),\ w=F^\#(\eta)\) with \(F^\#(\eta)=\overline{F(\bar\eta)}\).
The true total extends holomorphically as \(U(A,B)\); its increment
under either single positive logarithmic period is a nonzero constant
multiple of \(H_{F_d}(z,w)\), with \(F_d\) the measured outgoing far
field. This follows from the outgoing order-zero Hankel jump on
winding a squared source distance once, which is a regular Bessel
kernel proportional to the sphere average of a plane wave. The
angular density equals the physical far field up to a nonzero scalar,
including its phase. The identity established first on a native
exterior open set holds on both entire log coordinates by
continuation. [Period formula](entire-equation-for-rival-walls.md)

Pass to the irreducible algebraic component containing the proposed
real arc. Its compact normalization has finite meromorphic coordinates
\(z,w\). Over this curve select the component of the finite pair
cover \(F(\zeta)=z,\ F^\#(\eta)=w\) carrying the physical zero germ,
and take its compact normalization \(Y\). Such a germ is reached
from infinity through the rival exterior avoiding the finitely many
true critical values, and has \(\eta=\bar\zeta\), \(B=\bar A\)
on the initial real wall arc. The zero identity continues along any
path on \(Y\) avoiding zeros and poles of \(\zeta,\eta\).
[Access and lifted zeros](laurent-exterior-against-quadrature-patches.md)

If \(\zeta\eta\) is nonconstant meromorphic on \(Y\), it has a zero
or pole of order \(m\ne0\). Connect a small positively oriented
circle around that point to the seed, avoiding the finitely many
excluded points, and retrace the access after the circuit. The two
logarithms acquire periods whose integers sum to \(m\). Thus \(U=0\)
and \(U+\mathrm{const}\,mH_{F_d}=0\) as germs over the same original
patch. In particular \(H_{F_d}\) vanishes on the patch. If the product
is constant instead, its value on the real patch is \(r^2>0\), so
that patch lies on \(F(|\zeta|=r)\). Moreover the initial zero on
this real patch makes \(U(A,2\log r-A)=0\) for every complex \(A\)
by the identity theorem. This proves the alternative. For a regular
real-analytic oval the vanishing of \(H_{F_d}\) extends around the
oval. It is a nonzero entire Helmholtz wave, so gives a nontrivial
Dirichlet eigenfunction of its interior there.

On a connected real-analytic rival wall the same vanishing would
extend to the *entire physical boundary*. In the usual normalization
write \(F_K\) for the rival far operator and \(F_d=F_K\delta_d\).
If \(H_{F_d}=0\) on that wall, exterior uniqueness yields
\(F_K F_d=0\). On the other hand \(F_d\in\overline{\operatorname{ran}
F_K}=(\ker F_K)^\perp\), using normality from unitarity and smoothing
the incident point mass. The equality \(F_d=0\) would contradict
Rellich and the nonvanishing incident trace. Hence the circle-level
alternative is compulsory.

## Extending the real level arc around a closed regular wall

For \(p>1\) the rational parametrization
\[
  \zeta\longmapsto
  \big(F(\zeta), F^\#(r^2/\zeta)\big)
\]
is birational onto its complex image. Indeed the doubly transitive
inverse-sheet action of \(F\) is primitive: the loop about infinity
fixes the native sheet and cycles all other sheets. An intermediate
field between \(\mathbb C(F)\) and \(\mathbb C(\zeta)\) supplies an
invariant partition of inverse sheets, so is one of the endpoints.
The second coordinate cannot lie in the first field, because both
rational maps have degree \(p+1\), requiring
\(F^\#(r^2/\zeta)=L(F(\zeta))\) for a Möbius map \(L\). The left
side has a pole of order \(p\) at \(\zeta=\infty\), whereas the right
side is either finite or has pole order one. This proves birationality.
The parameter sphere is the compact normalization, and its real
involution is \(\zeta\mapsto r^2/\bar\zeta\).

The irreducible polynomial equation of this image extends by real
analyticity throughout the connected Jordan wall. Each analytic
wall parametrization lifts to the normalization, including at
singular image points. For example the inverse parameter \(\zeta\)
is a rational function of \(z,w\) on the curve; its composition
with a complexified analytic wall parameter is meromorphic through
each isolated exceptional point and hence extends as a map to the
sphere. On regular points the lift is unique and real, hence
\(|\zeta|=r\) also at the exceptional points by continuity. The
extended lifts agree on overlaps. Since the derivative of the
physical wall coordinate \(z\) in a regular real wall parameter is
nonzero, the lift has nonzero derivative and \(F'(\zeta)\ne0\)
there. Its image is open and closed in the parameter circle, hence
all of it. The lift is injective because the wall is embedded and
\(F\) maps each lift back to the given point. Thus the entire level
is regular simple and equals the wall. Return to the initial physical
access through the rival exterior. The native inverse starts near
infinity outside this parameter circle and cannot cross it along the
access: its image would then meet the rival wall. At the regular seed
the exterior side of the rival consequently lifts to the outer side
of the parameter circle. Holomorphicity preserves this local side
and gives positive orientation to the simple image. By the argument
principle the number of preimages in \(|\zeta|>r\) is one for
exterior targets and zero for interior targets (there is one simple
pole at infinity). Hence \(F\) maps the closed parameter exterior
univalently onto the physical rival exterior and its boundary.
In particular the rival and the true obstacle are genuinely nested,
including when the rival level has smaller radius.

Finally every rival lies in a fixed ball by decay of the physical
scattered field and the farthest-point argument. A whole circle
image can be contained there only for a compact set of \(r\in(0,\infty)\):
the angular Fourier coefficients of \(F(re^{i\theta})\) include
\(ar\) and \(b_p r^{-p}\). Fixing any \(\theta\), the continued
trace \(U(\log r+i\theta,\log r-i\theta)\) is real analytic in \(r\);
as \(r\to\infty\) the incident modulus is one and the physical
scatter decays. Its zeros in that compact set are finite.
[Farthest-point enclosure](first-pattern.md)

## A straight patch forces an impossible reflection

For \(p>1\) no circle level can contain an open straight subarc.
Indeed the real-affine line equation would hold on the entire
angular trace by real analyticity. After rotation and addition of
a constant, its Fourier coefficients would be conjugate-symmetric.
There is a nonzero coefficient at \(-p\) and none at \(p\).
Consequently the regular Herglotz wave vanishes on the line.
Write the physical reflection in it as \(R x=Mx+b\). The entire
field \(H_{F_d}(x)+H_{F_d}(Rx)\) has zero Cauchy data on the line
and therefore vanishes identically. Its angular density is
\[
                    F_d(\omega)+e^{ik(M\omega)\cdot b}F_d(M\omega).
\]
Injectivity of the Herglotz transform makes this density zero. The
same expression is the outgoing far field of \(v(x)+v(Rx)\), with
\(v\) the true scattered wave, so \(v(Rx)=-v(x)\) near infinity.

The original and reflected bodies thus have proportional scattered
germs for their respective original and reflected traveling incidences.
For clarity, the [Laurent covering comparison](../Schiffer_Ansh/scratchpad/algebraic.md)
still applies with these different incident waves. Each scattered
field continues on its complete finite cover of the real plane
punctured at its finite critical values, by the exterior Laurent
continuation. Its distinct inverse sheets give distinct scattered
field germs. Otherwise two coinciding sheets and double transitivity
would make all sheets coincide, producing a single-valued solution
outside finitely many marks. At these marks every lifted branch
remains bounded because the real pulled-back total is smooth at
every finite nonzero preimage of \(F\), and all such fibers are
compact. Bounded isolated singularities of a real Helmholtz solution
are removable, so its entire outgoing scattered part would vanish,
an impossibility. Subtracting an entire incident wave or multiplying
by a nonzero constant does not change which scattered germs coincide.
Continuing the two proportional native scattered germs around the
union of their critical values therefore identifies their covers.
In particular their rational maps differ by a native-sheet
parameter scaling: the cover isomorphism, locally the holomorphic
composition of their inverse maps, extends across omitted points
to the parameter spheres, fixes the native pole at infinity, and
fixes their only other pole at zero. The reflected exterior is
again of finite Laurent form, by conjugating the original chart and
the parameter together and applying the affine reflection.

In such common coordinates the two physical exteriors are images
by the same \(F\) of \(|\zeta|>1\) and \(|\zeta|>r'\), on which
the respective maps are univalent. Different radii would give
strictly nested domains of different area: univalence on the larger
parameter exterior already separates any annular subregion of the
two exteriors. Reflection preserves area, hence \(r'=1\) and the
true body is invariant under the reflection. By linearity its
scattered field for the incident sum
\(e^{ikd\cdot x}+e^{ikd\cdot Rx}\) now vanishes. If \(Md=d\)
the two incident phases are identical because \(b\) is normal to
the mirror. Otherwise the zeros of this two-term sum lie on
parallel straight lines. Neither possibility supplies a zero trace
on the compact regular true wall. This contradiction excludes the
straight patch in every position.

## The native inverse on an arbitrary rival and piecewise algebraic walls

For **every** admissible rival \(K\) with this single column, its
connected physical exterior \(E_K\) has a single-valued holomorphic
map \(T:E_K\to\mathbb C^*\) with \(F(T(z))=z\), equal to the native
inverse near infinity. Indeed begin in \(E_K\) with the finite
critical values deleted. Every loop based at a far point there
returns the rival scattered field to its own germ. Continuation of
the true scattered field along this loop must give that same germ.
The distinct-germ assertion above thus forces the loop to fix the
native inverse sheet. The analytic inverse is single valued on this
punctured exterior. At a deleted point interior to \(E_K\),
properness of the Laurent rational map bounds all inverse branches
and keeps them away from zero, so removable singularities give the
claim. In particular \(T\) is injective and \(F'(T(z))\ne0\) inside.
It extends continuously to the wall and is injective on its closure:
near a \(C^2\) wall point take nested local one-sided neighborhoods
whose intersections with the exterior are connected. The closures
of their \(T\)-images have compact connected intersection in the
finite fiber over the boundary point, hence a single point. This
constructs the continuous extension and \(F\circ T=\mathrm{id}\)
retains injectivity.

At any wall point with \(F'(T(z))\ne0\) the lifted physical total
is real analytic across the wall by its inverse chart. Its \(C^2\)
real wall branch is then real analytic there. For this planar nodal
fact it is enough to use a nontrivial real phase of the Helmholtz
solution: near a zero of finite order \(j\) its leading homogeneous
harmonic term has \(2j\) distinct simple ray directions. Blow up in
polar coordinates and apply the analytic implicit function theorem
to the angular equation divided by the radial power. Opposite rays
belong to the same analytic branch by continuation through signed
radius, and the \(C^1\) wall tangent makes the local choice unique.
[Detailed planar nodal-curve argument](../Schiffer_Ansh/scratchpad/nodal-marker-regularity.md)

Suppose \(K\) has a connected \(C^2\) semialgebraic Jordan wall.
The wall has a finite stratification into analytic arcs of real
algebraic curves and finitely many points, by real semialgebraic
cell decomposition. Equivalently, a semialgebraic plane curve of
dimension one is contained in the zero set of a nonzero polynomial
(collect the nontrivial equalities in a quantifier-free sign
description), whose irreducible factors have only finitely many
singularities and mutual intersections. On these arcs the period
alternative applies. At least one of them must be a level arc:
otherwise \(H_{F_d}\) would vanish on the whole wall by continuity,
contrary to the operator argument. The reached inverse on that arc
is exactly \(T\), by the single-valuedness just proved.

Take a maximal open part of the Jordan wall on which \(|T|=r\)
continues from this arc. At a boundary point of this part either
\(F'(T)=0\), or the real analyticity of the wall and the regular
inverse chart extend the level beyond the point, by the local
analytic identity theorem. Thus every possible departure from
the circle level is at one of the finitely many critical moduli.
At a ramified point put \(\zeta_c=T(z_c)\). The lifted level arc
approaches \(\zeta_c\) along the circle \(|\zeta|=|\zeta_c|\).
Its injectivity and continuity imply it contains a full one-sided
angular interval ending there.

For \(p>1\) impose the following conditions at every critical point:
it is simple and
\[
                1+\Re\frac{\zeta_c F'''(\zeta_c)}
                                     {3 F''(\zeta_c)}\ne0 .
                \tag{*}
\]
Writing \(F(\zeta_c e^{is})=z_c+C s^2+D s^3+O(s^4)\) gives
\(C=-\zeta_c^2 F''(\zeta_c)/2\ne0\) and
\(D/C=i(1+\zeta_c F'''/(3F''))\). By (*) the curvature on each
regular side is unbounded as \(s\to0\): its numerator
\(\Im(\overline{z'}z'')\) is
\(6\Im(\bar C D)s^2+O(s^3)\) and \(|z'|^3\asymp |s|^3\).
The physical \(C^2\) wall has bounded curvature there. Hence no
ramified endpoint can be reached. The level covers the connected
wall, and the preceding local regularity and orientation argument
makes its entire exterior a native \(F\)-level. In particular under
(*) the finite nested-level conclusion holds for **all connected
\(C^2\) semialgebraic rivals**, without analyticity at their seams.

These critical-point assumptions are open dense in the admissible
degree-\(p\) charts, even for fixed \(a\ne0\) and \(p=2\). The
labeled critical roots are exactly the nonzero roots of the monic
polynomial \(\zeta^{p+1}F'(\zeta)/a\), whose \(\zeta^p\) coefficient
is zero. Conversely any ordered \((p+1)\)-tuple of distinct nonzero
roots with sum zero supplies coefficients \(b_1,\ldots,b_p\), with
\(a_0\) arbitrary, by expanding that polynomial. This root-parameter
space is the complement of finitely many complex hyperplanes in the
connected sum-zero vector space, hence is connected. For each
label the left side of (*) is real analytic there. On the example
\(F(\zeta)=a\zeta+\epsilon\zeta^{-p}\), \(0<p|\epsilon|<|a|\),
all roots are simple and
\(\zeta_c F'''/F''=-(p+2)\). The left side equals \((1-p)/3\).
Thus no labeled equation can vanish on an open set of the root
space. The simple-root covering by labeled tuples is locally
biholomorphic onto the coefficient space off the discriminant,
and the inequalities are permutation invariant. This proves
open density there and then on its open admissible subset; the
discriminant itself has empty interior. At sufficiently small
\(\epsilon\) the displayed example is strictly positively curved.

There is a complementary conclusion with **no genericity assumption on the Laurent coefficients**. At each fixed \(k>0\), apart from finitely many incident directions, every connected \(C^2\) semialgebraic rival is one of the finitely many nested levels. At each prescribed direction the same statement holds outside a locally finite set of frequencies. Indeed the inward critical-preimage evaluation theorem makes every \(C^2\) rival real analytic throughout at these data. A semialgebraic Jordan boundary has an algebraic open arc, for example by taking the product of the finite nonzero polynomials in a description by signs: if none vanished at a point, membership in the boundary would be locally constant there. The connected analytic case above now applies. [Critical-preimage evaluation and the exceptional parameters](nonalgebraic-rival-wall-patches.md)
