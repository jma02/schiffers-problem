# One prescribed wave excludes exponential radial deformations of algebraic wall arcs

Let the true planar sound-soft body have a regular univalent exterior chart \(F(\zeta)=a\zeta+a_0+\sum_{j=1}^p b_j\zeta^{-j}\), with \(p\ge1\) and \(ab_p\ne0\). Take a connected compact Riemann surface \(X\) with an antiholomorphic involution \(\sigma\) and an open arc of fixed points. Let \(A,h\) be meromorphic on \(X\), with \(A\not\equiv0\), \(h\) nonconstant and \(h(\sigma t)=\overline{h(t)}\). At every positive frequency and for every prescribed incident traveling wave, a rival containing even one regular open arc
\[
                     z=c+A(t)e^{h(t)},\qquad \sigma t=t
\]
has a different complex far field. The arc need only be defined locally on the real locus. The genus, translation, orientation and degrees are unrestricted. The rest of the rival can be any admissible \(C^2\) geometry, including other components.

In geometric terms, start with any real algebraic arc in the physical plane and multiply the displacement of each point from a fixed center by the exponential of a real algebraic function that varies along the arc. The regular portions of the resulting curve satisfy the theorem. Indeed normalize the irreducible complex curve of the original coordinates together with the chosen branch of the height function and compactify; the two coordinates and the height are meromorphic, with the real involution supplied by conjugation. On the parameter sphere with \(\sigma t=1/\bar t\), this also covers all ovals \(z=c+a_1t\exp h(t)\) whose log radius is a nonconstant real trigonometric polynomial, at every placement and scale. The result concerns the **physical plane** and requires no relation between the proposed parametrization and the true exterior map. For \(A=t\) and constant \(h\) the separate [rational-interior theorem](laurent-exterior-against-quadrature-patches.md) already excludes circular arcs.

Write \(G(t)=c+A(t)e^{h(t)}\), \(B(t)=\overline{A(\sigma t)}\), \(J(t)=\bar c+B(t)e^{h(t)}\) and \(R=B/A\). The characteristic coordinates on the complexified arc are \((z,w)=(G,J)\). If \(R\) is constant, the real arc satisfies \(\overline{z-c}=R(z-c)\), so it is straight and the [straight-patch theorem](algebraic-rivals-are-laurent-levels.md) applies. Below \(R\) is nonconstant.

## Transporting the two inverse sheets separately

The finite singular values of the inverse of \(G\) lie in a finite set \(S\). Indeed the meromorphic differential \(dA+A\,dh\) has finitely many zeros. It cannot vanish identically since \(e^h\) has an essential singularity at every pole of \(h\). The only possible finite asymptotic value at any such pole is \(c\). To verify this, choose a coordinate \(u\) tending to infinity at the pole, in which \(h\sim \gamma u^M\) and \(A\sim\gamma_1 u^j\). If \(G\) tends to a finite value different from \(c\) on an escaping path, \(\Re h=-j\log |u|+O(1)\). Thus the path is eventually confined to one narrow angular sector about a direction where \(\Re(\gamma u^M)/|u|^M=0\). In that sector \(\log A=O(1+\log|u|)\) on a continuous determination. But \(h+\log A\) is a continuous logarithm of \(G-c\), which is bounded there since \(G-c\) converges to a nonzero limit. This contradicts \(|h|\asymp |u|^M\). At poles of \(A\) away from poles of \(h\) the function simply tends to infinity. Removing \(S\) and infinity in the target therefore gives an unbranched covering. Equivalently, a lift stopping short at an ordinary value either has a finite regular limit, where the inverse continues, or eventually leaves every compact set and supplies an asymptotic path. Compact accumulation at a regular preimage confines the lift to its local inverse chart. The same reasoning at a critical preimage uses its finite power-map chart. [Inverse singularities and covering criterion](https://arxiv.org/abs/2110.06134)

Let \(P\) be the finite critical-value set of \(F\). Use a basepoint outside \(P\cup S\). The \(G\)-cover there has infinitely many sheets by the great Picard theorem at a pole of \(h\), choosing the basepoint to avoid the possible exceptional value. The cover is connected because its domain is a connected punctured Riemann surface with a relatively closed discrete subset removed away from the finitely many essential singularities. Its monodromy (the action of closed continuation paths on the inverse sheets) is transitive. The subgroup of base loops acting trivially on the finitely many sheets of \(F\) is normal and has finite index. Every orbit of this subgroup on the \(G\)-sheets is infinite. Indeed there are finitely many such orbits, and the full transitive action permutes them.

There is a value \(b\in P\) different from \(c\). The rational map \(F\) has degree \(p+1\), a pole of order \(p\) at zero and a simple pole at infinity. Riemann–Hurwitz leaves \(p+1\) units of ramification over finite values, whereas a single fiber carries at most \(p\). Fix a small loop about \(b\) approached by a specified path from the basepoint. Apart from finitely many \(G\)-sheets, that approach lands over \(b\) at an ordinary point \(t_b\) with \(J(t_b)\notin\bar P\) and both coordinates finite. In detail the lifts approaching \(b\) terminate at finite preimages of finite local degree, by the absence of an asymptotic path to \(b\). Only finitely many end at critical preimages. The further bad endpoints satisfy \(J(t_b)=\bar c+(b-c)R(t_b)\in\bar P\cup\{\infty\}\). They are finite in number since \(R\) is nonconstant meromorphic on the compact surface. Each such endpoint accounts for finitely many sheets.

Before making the prescribed approach, lift a base loop acting trivially on \(F\), placing the current \(G\)-sheet among the infinitely many available choices outside the bad finite list. A small circle at the selected \(t_b\), followed by retracing the entire access, is now a closed path on the parameter surface. On the pair of inverse charts \(F(\zeta)=G(t), F^\#(\eta)=J(t)\), it performs the specified nonidentity local permutation about \(b\) on the first factor and the identity on the second. Along the access one can avoid the discrete preimages of the other critical values under \(J\) by small detours, preserving the \(G\)-image homotopy relative to \(P\); the return uses the reverse detours. The circle itself has trivial second action because \(J\) remains in a small disk of ordinary values there.

Prepending any chosen base loop before the prepositioning and retracing it at the end gives every conjugate of that first-factor permutation. Although the prepended path may change the \(G\)-sheet, the same infinite-orbit argument applies starting on the new sheet. The monodromy of \(F\) over the complement of \(P\cup S\) is the full monodromy over the complement of \(P\), by perturbing paths past the additional finite marks. This action is doubly transitive: it is transitive and the loop about infinity fixes the native inverse and cycles the remaining \(p\) sheets. Hence the normal subgroup generated by a nonidentity permutation is transitive, as its orbits form an invariant partition. We have proved transitivity on the first factor with the second fixed. Interchanging \(G\) and \(J\) gives the same result in the second factor with the first fixed, since their meromorphic companion ratio is then \(1/R\). Together these closed paths can choose the two inverse sheets independently. Logarithms accumulated along such a finite access can have arbitrary fixed integer periods.

## A sequence where the signed incident wave outgrows both scattered waves

Under a far-field match the true total and its physical conjugate both vanish on a germ of the lifted arc. A real path through the connected rival exterior avoiding \(P\) reaches that germ from the common far exterior. Both totals extend on the independent entire log coordinates of \(F,F^\#\), so their zero identities continue along the parameter paths just used. [Physical access and entire lifts](laurent-exterior-against-quadrature-patches.md)

Choose a pole of \(h\) and the coordinate \(u\to\infty\) used above. On a sector there choose \(f=\sqrt{AB}\) and put \(d_c=d_1+i d_2\) for the prescribed real incident direction. The function
\[
                  L=\frac{\bar d_c A+d_c B}{2f}
\]
is a nonconstant meromorphic Puiseux germ at the pole. Indeed it equals \((\bar d_c/\sqrt R+d_c\sqrt R)/2\), a nonconstant rational expression of the nonconstant local branch \(\sqrt R\). There is a ray \(u=\ell e^{i\theta}\) on which the leading term of \(h\) has strictly positive real part and nonzero imaginary part, and on which \(|\Im L|\ge C\ell^{-m}\) for all large \(\ell\), for some \(m\ge0\). To see the latter assertion use the first nonconstant term of its convergent Puiseux series if the leading constant is real, or its leading pole term when unbounded. Except at finitely many ray angles its imaginary part has a nonzero leading coefficient. A nonreal leading constant already suffices.

Here \(z,w\) are both large. Transport the zero identities to the start of the remote ray, choosing both true inverse sheets native there by the independent transitivity just proved. Continue on those native ends for the entire tail. The quantity \(\tau=f e^h\) has magnitude at least \(\exp(C_1\ell^M)\) for all large \(\ell\), after decreasing \(C_1>0\). Its continuous argument tends to signed infinity since \(\arg f\) is bounded on the ray and \(\Im h\) has nonzero leading coefficient there. On a sequence tending to infinity, \(\tau\) is positive real. Since the translations contribute only a real constant to the incident phase,
\[
 \left|\Im\!\left((\bar d_c z+d_c w)/2\right)\right|
                     =\tau|\Im L|\ \ge C\tau\ell^{-m}
\]
on that sequence. The larger of the two signed incident exponentials has modulus at least \(\exp(k C\tau\ell^{-m})\).

In contrast each physical source \(\xi\) on the compact true wall admits a local square root of \((z-\xi)(w-\bar\xi)\) which equals \(\tau+O(\ell^D)\) at these points, for a fixed \(D\). Factor out \(\tau^2=(z-c)(w-\bar c)\). The correction to the positive root is bounded by a constant times \(1+|A/f|+|B/f|\), which grows at most polynomially. For this near-positive root the outgoing and incoming order-zero Hankel functions and \(J_0\) are bounded by a polynomial in \(\tau\) times \(\exp(C\ell^D)\), uniformly in \(\xi\), by the large positive-sector asymptotics. The actual continued kernel may have extra regular \(J_0\) periods. Their count is \(O(1+\ell^{D'})\) for some \(D'\): on the native ends the two characteristic logarithms at a source are \(h+\log A+O(1)\) and \(h+\log B+O(1)\), up to the fixed choices from access. This uses the exterior Laurent expansion at infinity, and is uniform on the compact source wall. The order-zero logarithmic Hankel periods are linear in the winding number. [Hankel continuation](https://dlmf.nist.gov/10.11) · [Large-argument asymptotics](https://dlmf.nist.gov/10.17)

The single-layer representation of each scattered field now bounds the log of its modulus from above by a fixed polynomial in \(\ell\), including the factor \(\log\tau=O(\ell^M+\log\ell)\). This contradicts the required cancellation of a signed incident wave whose log modulus grows at least as \(k C\tau\ell^{-m}\). It proves the claim for an arbitrary open arc.

## The explicit transcendental true exterior, at every physical placement

The same exclusion holds for the true chart
\(F(\zeta)=\zeta+(i/100)(e^{1/\zeta}-1)\) and **every**
translation \(c\), including the accumulation mark of its inverse
critical values. The frequency and the real incidence remain
arbitrary. We use the previously proved properties of this chart:
it has a compact countable inverse-singular set \(\Sigma\) with a
single accumulation value \(s_*=-i/100\), infinitely many isolated
values each carrying just one simple transposition, and doubly
transitive inverse monodromy. It has a native branch
\(F^{-1}(z)=z+O(1/z)\) at infinity and the true total and its
conjugate extend on the complete two-log cover.
[Infinite-cover properties and continuation](transcendental-exterior-all-algebraic-arcs.md)

A constant companion ratio \(R=B/A\) gives a straight patch and is
already excluded for this true chart by the arbitrary-degree
algebraic-arc theorem. Assume \(R\) nonconstant. The additional
issue is that an inverse sheet of \(G\) need not have an infinite
orbit under base loops fixing *all* true \(F\) sheets. It suffices
to control two particular sheet labels, as follows.

Work over \(Z=\mathbb C\setminus(\Sigma\cup S)\), where \(S\) is the
finite inverse-singular set for \(G\) used above and may include
\(c\). This base and the relevant covering domains are connected.
Indeed after the poles of \(h\) and the poles of \(A\) are removed,
the inverse images of these relatively closed countable target sets
are relatively closed and countable. Extra removal of finitely
or countably many points does not reduce the old monodromy: each
compact loop can be deformed slightly within disks in the old
domain to avoid the added relatively closed countable set. In
particular the \(F\)-action on its target fiber is still doubly
transitive, and the \(G\)-action is transitive.

For the simultaneous target action on the two fibers of \(F,G\),
a based meridian about any isolated simple \(F\)-critical value
outside \(S\) acts by a transposition on the first fiber and the
identity on **every** \(G\)-sheet. Conjugating with base loops and
using double transitivity on the first fiber shows that the image
contains
\[
   \big(\pi,\mathrm{id}\big)\quad
       \text{for every finite-support permutation \(\pi\) of the
       \(F\)-sheets}.
   \tag{1}
\]
No meridian about \(c\) is needed, even when \(c=s_*\).

There is a pole \(t_*\) of \(h\) at which \(R\) is finite nonzero
or infinite. In fact the pole set is invariant under \(\sigma\),
and \(R(\sigma t)=1/\overline{R(t)}\), so a pole of \(h\) with
\(R=0\) has a partner with \(R=\infty\).
Choose an isolated true simple critical value \(b\notin S\cup\{c\}\)
such that in the finite nonzero case
\[
                   \bar c+(b-c)R(t_*)\ne\bar s_* .
\]
Only one additional value is excluded by this condition. Infinitely
many solutions of \(G(t)=b\) approach this particular pole of \(h\).
To see this use \(v=h(t)\) as an inverse Puiseux variable. On a
sector around the positive imaginary axis choose a sheet with
\(A(t(v))=\gamma v^\alpha(1+O(v^{-\delta}))\), \(\gamma\ne0\) and
\(\delta>0\). A holomorphic logarithm \(\ell(v)\) there has
derivative \(O(1/|v|)\). For large \(j>0\), let
\(L_j=\log(b-c)+2\pi i j\). The equation
\(v=L_j-\ell(v)\) is a contraction in a unit disk about
\(L_j-\ell(L_j)\): the center error is \(O(\log j/j)\), and the
derivative bound is \(O(1/j)\). The corresponding distinct parameter
points tend to \(t_*\).

On this sequence \(J=\bar c+(b-c)R(t)\) tends either to infinity
or to a finite value different from \(\bar s_*\). Hence some
(and in fact all but finitely many) such endpoints have finite
\(J(t_b)\notin\bar\Sigma\). The only potential finite limit
inside \(\bar\Sigma\) is an isolated mark here, and equality to
it cannot repeat infinitely, by the finite fibers of nonconstant
meromorphic \(R\). The selected \(t_b\) is an ordinary inverse
of \(G\) since \(b\notin S\).

Fix a small meridian about \(b\) with a prescribed approach from
the basepoint. In the \(F\)-fiber it moves two fixed labels \(i,j\).
On a suitable \(G\)-sheet the approach reaches the chosen ordinary
\(t_b\), and the circle there has trivial action on the companion
\(F^\#\)-sheets because \(J(t_b)\notin\bar\Sigma\). From the
currently reached \(G\)-sheet choose any target loop \(\delta\)
sending it to that suitable sheet by \(G\)-transitivity.
To perform any desired transposition of \(F\)-labels \(i',j'\),
append to \(\delta\) a loop supplied by (1) that sends the
current images of \(i',j'\) to \(i,j\). This preserves the now
correct \(G\)-sheet. Lift this combined prepositioning and the
prescribed approach under \(G\). Away from the final small circle,
perturb the compact parameter access by small detours avoiding
\(J^{-1}(\bar\Sigma)\) and the poles; these form a relatively closed
countable set. Keep its endpoints and its \(G\)-image homotopy in
the complement of \(\Sigma\), possible by small local chart detours.
Following the small circle and the exact reverse access now gives
a closed parameter path that acts on the true \(\zeta,\eta\) pair
by the prescribed transposition in \(\zeta\) and the identity in
\(\eta\). After interchanging the two coordinates, the same proof
uses the nonconstant ratio \(1/R\) and \(F^\#\). Thus all target
pairs of true sheets can be reached by finite parameter paths
from the selected physical germ.

Finally join the germ to an ordinary point of the growing ray of
the preceding section, avoiding the countable exceptional parameter
sets, and use these choices of sheets to enter both native ends.
The real physical access can also avoid the countable true marks
inside the rival exterior. On the ray both characteristic coordinates
eventually lie outside the bounded true marks. The two compact-source
Hankel estimates and their winding bounds from the preceding section
apply without change on the native ends, since the native true inverse
at infinity is regular with the same linear leading term. The two
zero identities give the same exponential contradiction. This covers
all centers \(c\), even if \(\sigma\) exchanges poles of \(h\).
