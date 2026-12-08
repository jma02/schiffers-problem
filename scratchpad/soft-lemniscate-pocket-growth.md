# Exclude an individual lemniscate pocket even if its other lobes are blocked

Let \(R\) be a nonconstant rational map with \(|R(\infty)|\ne1\)
(sphere convention), and let \(|R|=1\) be regular. **Any one bounded
component \(W\) of \(\{|R|<1\}\) is impossible as a physical
sound-soft pocket for one traveling plane wave**, at every positive
frequency and incidence. Here \(W\subset E_D\) and
\(U|_W\in H^1_0(W)\) for the actual total field of a \(C^2\) bounded
soft obstacle with connected exterior. Neither the other components
nor a collar of \(\bar W\) have to be fluid. Multiply connected
pockets and contacts with the obstacle are allowed. In fact any
returning finite complex angular measure must be atomless. This
includes each separate Cassini lobe \(\{|z^2-a^2|<1\},\ a>1\);
the [previous no-leak criterion](soft-pocket-lemniscate.md) does
not apply to just that lobe.

The reason is an intrinsic growth restriction on **every** interior
Dirichlet eigenfunction, of any multiplicity. Continue the edge
\(A(z)=v(z,\bar a)\) from a generic real anchor \(a\in W\), using
independent characteristics \(z,w\). Along any fixed finite access
to a straight far ray \(z=z_0+\lambda S,\ |\lambda|=1,\ S\to\infty\)
avoiding the finite geometric exceptions, it has zero exponential
type on that determination:
\[
                    |A(z_0+\lambda S)|\le C_\eta e^{\eta S}
                   \quad\hbox{for every }\eta>0 .                  \tag{1}
\]
Only piecewise analytic compact paths with finitely many level
crossings are needed here. No whole-plane single-valued eigenmode
or real-infinity decay of that eigenmode is asserted.

## 1. Supply the physical edges from *inside* the selected pocket

Use the [joint splitting surface and value-form transport](soft-lemniscate-continuation.md)
for \(R(Z_i)=t,\ R^*(H_j)=1/t\). Delete all fibres over
\(0,\infty,R(\infty),1/\overline{R(\infty)}\); avoid the finitely
many critical values in finite access paths as in that proof.
The compact analytic walls give ordinary elliptic extension of
each homogeneous Dirichlet eigenfunction into a thin collar, also
at a wall later attached to \(D\): this uses the *interior eigenmode*,
not the exterior scatterer's layer. Represent the mode by its two
Green traces on the walls of a slightly enlarged pocket (shrink its
holes). Its product germs are thus available when both physical
projections lie in \(W\), with clearance even at its walls.

At one ordinary \(t_0\) on the unit circle keep **only** conjugate
pairs with the real mark on the boundary of the chosen \(W\).
There is at least one: a boundary component maps locally
diffeomorphically onto the unit circle, and its image is closed.
Place the axis anchor \(a\) inside this \(W\); choose paths in the
enlarged pocket from it to the marks. On an inner-side path
\(|t|<1\) each native \(A_i\) from these marks is supplied since
its projection stays in this same sublevel component, and the
zero trace supplies the missing \(B_i\). On the outer side \(B_i\)
is supplied and \(A_i\) is missing. In either case a *supplied*
edge returning to \(t_0\) ends on a mark of \(\partial W\).
It is that mark's native edge plus an entire regular-layer period,
as in the exterior construction. No information about eigenmodes on
any other lobe is required. A missing edge may well return to a
different lobe. It is then represented by a Volterra expression in
the supplied edges, **not** by a physical value on that lobe.

More precisely, use the sided-loop splitting argument in section 3
of the linked note with the following restricted operations. Write
\(\kappa=k^2/4,\ J(X,Y)=\sum_{j\ge0}(-\kappa XY)^j/(j!)^2\). Each
pair of labelled endpoints \(Z,H\) supplies two history operators:
\[
 \begin{split}
 ({\cal K}_1 f)(x)&=\int_{x_0}^x
   J_1(Z(x)-Z(s),H(x)-\bar a)f(s)\,dZ(s),\\
 ({\cal K}_2 f)(x)&=\int_{x_0}^x
   J_2(Z(x)-a,H(x)-H(s))f(s)\,dH(s).
 \end{split}                                                       \tag{2}
\]
Use their deck reindexings as well. All equations for missing
edges solve with **\(I+{\cal K}_j\)** on the left, as follows by
integrating the Riemann formula by parts. Only linear combinations,
forward history operators, these two kinds of inverses and
holomorphic endpoint terms are required. In particular one must
not grant an inverse for either sign of an arbitrary integral
kernel when estimating growth. The global endpoint terms actually
produced are finite sums of the original \(J\) terms, regular
source periods, or integrals of the kernels in (2) on *fixed
compact* histories against already continued values; include their
deck reindexings. To check closure, split each transform or solve
at the end of a sided loop: the fixed portion is exactly such a
history term and the new path uses the reindexed kernel of the
same sign. For a supplied native layer its period is a weighted
integral of \(J(z-b,w-\bar b)\) or its source derivative, with one
coordinate held at the anchor. For a missing native edge its
returned equation is its original value relation with one such
split, and its supplied edge has just been represented. This is
the induction for finite expressions; it does not require bounded
complexity after *infinitely* many loops.

Here is the explicit return system, to check closure on just the
selected marks. Let \(I\) index those marks and
\(a_i(x)=v(Z_i(x),\bar a),\ b_i(x)=v(a,H_i(x))\), \(i\in I\).
These are **one-variable slices with fixed anchors**, not values
\(v(Z_i(x),H_i(x))\) with two moving arguments. The latter value
is zero initially on the paired graph and supplies, for each \(i\),
the *single* equation
\[
       (I+{\cal K}_{1,ii})a_i+(I+{\cal K}_{2,ii})b_i=C_i,           \tag{4}
\]
by the value formula with the two fixed initial histories absorbed
in \(C_i\). Subscripts \(ij\) on a kernel mean use \(Z_i,H_j\)
in (2); \(I+\mathcal K\) denotes identity plus history. Around an
inner loop write \(\sigma,\tau\) for the permutations of \(Z,H\).
Reidentify the endpoint with \(x_0\) by the deck map. The two returned
germs \(a_i^\ell,b_i^\ell\), in these coordinates, satisfy
\[
 \begin{split}
 a_i^\ell &= a_{\sigma i}+E_i,\\
 b_i^\ell &= (I+{\cal K}_{2,\sigma i\,\tau i})^{-1}
       [C_i^\ell-(I+{\cal K}_{1,\sigma i\,\tau i})a_i^\ell] .
 \end{split}                                                       \tag{5}
\]
Here \(\sigma i\in I\) because the *given* physical coordinate
stays in \(W\); \(E_i\) is its physical layer period. \(C_i^\ell\)
is the reindexed \(C_i\) minus the two old integrals over the
fixed compact loop. On it both edges exist: obtain the missing
one from (4) using the given one. Nothing on the right of (5)
requires \(b_{\tau i}\); indeed \(\tau i\) need not be in \(I\).
The label \(\tau i\) occurs only in globally known **geometric
kernels**. For an outer loop interchange \(a,1,\sigma\) with
\(b,2,\tau\); there \(\tau i\in I\), with no condition on
\(\sigma i\). This exhibits a closed class of *expressions*, not
a permutation action on native solutions.

To iterate (5), split the continuation of any previous
\({\cal K}f\) into the new deck-reindexed \({\cal K}f^\ell\)
plus its compact old history. For a previous solve
\((I+{\cal K})u=f\) this gives the same inverse applied to
\(f^\ell\) minus the compact history of \(u\). These compact
portions are already defined: for a single sided path all the
original native inputs continue, and thus so does any finite
expression in them by local Volterra uniqueness. Constants and
compact histories pulled back by another deck map are again of
the specified type. Induction first on expression depth and then
on the number of sides proves the claim. A finite path can be
split into based sided loops followed by its last open side by
inserting and then retracing unit-circle connectors. This is valid
on the original path of the edge; inserted connectors never reset
its value.

## 2. Tail calculus for the two different inverse operations

Set \(t(S)=R(z_0+\lambda S)\). For all large \(S\) this stays on
one side of the unit circle. On every joint determination along
this tail, with some \(\delta>0\), the following estimates hold for
**all** labels:
\[
 |Z_i(S)|\le CS,\quad |Z_i'(S)|\le C,\qquad
 H_j(S)=h_j+O(S^{-\delta}),\quad H_j'(S)=O(S^{-1-\delta}).         \tag{3}
\]
Indeed any root tending to infinity at \(R(\infty)\) grows linearly
in \(S\): all inverses going to that same point at infinity have
the same local degree there. Other roots tend to finite limits
in convergent Puiseux powers of \(1/S\). A reflected root cannot
tend to infinity since \(R(\infty)\ne1/\overline{R(\infty)}\).
The assertions also hold when either target is zero or infinity
using reciprocal coordinates there. In the polynomial case one
can take \(\delta\ge1\), but no such bound is needed.

Call functions obeying (1) small on this ray. Fixed endpoint terms
from section 1 are small: (3) and the Bessel series bound give
\({\rm poly}(S)e^{C\sqrt S}\) even for fixed source derivatives.
If the ray is approached by an outer-side path from \(t_0\), the
supplied native \(B_i\) remains bounded: its reflected projection
converges to an interior point of \(W\), since the limiting
reflected target is in the *open* disk. The same applies to
supplied \(A_i\) on an inner-side approach when \(|R(\infty)|<1\):
the branch inside the bounded \(W\) cannot be one of the escaping
roots. The tail is eventually in one small source-free disk for
each such supplied edge. Missing or previously transported edges
are handled by the operations below. Finite access before a tail
cut \(S_0\) only adds fixed compact histories.

Both forward operators preserve smallness. For a requested weight
\(\eta>0\) and \(|f(s)|\le C_{\eta/2}e^{\eta s/2}\), a direct bound
for the full integral on \(S_0\le s\le S\) is
\[
  C_{\eta/2}(1+S)^{M+1}\exp(C\sqrt S+\eta S/2)
                         \le C'_\eta e^{\eta S}.
\]
Here the extra polynomial factor covers the interval length. There
is also a fixed-weight row estimate: for the first kernel use
\(|Z(S)-Z(s)|\le C(S-s)\) to get \(Ce^{C\sqrt{S-s}}\);
for the second split at \(S/2\) and use the early and late bounds
below. Multiplication by \(e^{-\eta(S-s)}\) then makes the row
integrals uniformly bounded, without claiming they are both small.
For the inverses the naive forward estimate followed by Gronwall
is not enough.

**Inverse along the growing coordinate.** On \([S_0,S]\) let
\(Nf(S)=\int_{S_0}^S f(s)\,dZ(s)\), and for *constant* \(b\) put
\[
 P_bf(S)=f(S)+\int_{S_0}^S J_1(Z(S)-Z(s),b) f(s)\,dZ(s)
                  =\exp(-\kappa bN)f(S).
\]
The equality follows by expanding the series:
\(N^qf=\int (Z(S)-Z(s))^{q-1}f(s)\,dZ(s)/(q-1)!\) for \(q\ge1\).
These identities are valid on each finite interval. Hence
\(P_bP_c=P_{b+c}\) and \(P_b^{-1}=P_{-b}\); constant shifts in both
directions preserve smallness by the forward estimate. If
\((I+{\cal K}_1)f=g\), after splitting the fixed prefix this reads
\(P_{H(S)-\bar a}f(S)=g_{\rm tail}(S)\), where the parameter on
the left is frozen at the *output* \(S\). With
\(u=P_{h_j-\bar a} f\) the exact equation is
\(P_{H(S)-h_j}u(S)=g_{\rm tail}(S)\). This does not commute a
variable coefficient through an integral: first use the constant
semigroup identity, **then** evaluate it at that endpoint.
Given \(\eta>0\), take \(S_0\) so large that
\(\sup_{S\ge S_0}|H(S)-h_j|\le\epsilon\). The remaining kernel is
bounded by \(C\epsilon e^{C\sqrt{\epsilon(S-s)}}\) with respect to
\(ds\), using (3) and the series for \(J_1\). Its row norm with
weight \(e^{-\eta(S-s)}\) is less than \(1/2\) for sufficiently
small \(\epsilon=\epsilon(\eta)\). The finite-interval sup norm
estimate, uniform in the upper endpoint, gives \(u=O_\eta(e^{\eta S})\).
Precisely, to bound \(f\) at a requested weight \(\eta\), perform
this step at weight \(\eta/2\), choosing its \(S_0\) *first*. Then
apply \(P_{-(h_j-\bar a)}\) on that very interval. Its convolution
costs at most a polynomial times \(e^{C\sqrt S}\); it gives the
\(\eta\) bound without assuming that transforms with different
starting cuts are equal. Thus \(f\) is small.

**Inverse along the bounded coordinate.** For \((I+{\cal K}_2)f=g\),
on \(s\le S/2\) the weighted row norm of the split tail costs at
most \({\rm poly}(S)e^{C\sqrt S-\eta S/2}\); on \(s\ge S/2\)
the kernel is bounded by
\[
        C S^{-\delta}\exp\!\left(C\sqrt{S^{-\delta}(S-s)}\right).
\]
Indeed \(J_2(X,Y)\) costs \(C|X|e^{C\sqrt{|XY|}}\);
\(|H(S)-H(s)|\le C S^{-1-\delta}(S-s)\) and
\(|H'(s)|\le C S^{-1-\delta}\) on the latter half. After weighting,
both row norms tend to zero as the split start tends to infinity,
uniformly in the final endpoint. All fixed-prefix forcings are
small. The same sup estimate proves that \(f\) is small.

For each fixed \(\eta\), all tail estimates can be applied on finite
intervals before taking their supremum; no a priori global weighted
bound on the solution was assumed. Thus the native missing edges on
the final sided path are small, and induction shows the same for
every finite expression left by the compact access and its loops.
This proves (1), on whatever determination those paths actually
select.

## 3. The comparison uses no reflected escape through the unknown obstacle

Choose \(a\in W\) off the finite exceptional preimages and start
from the native interior germ of the physical \(U|_W\). Reverse a
chosen mark connector to retrieve its actual \(A\) germ at \(a\).
In the connected \(E_D\) choose a primary path from \(a\) to a
fixed-offset ray \(z=z_0-i d S\), with finite access avoiding the
exceptional preimages. The second characteristic is held at
**\(\bar a\) throughout**. Along this path the intrinsic continuation
of \(A\) and the physical boundary-layer continuation agree, by
uniqueness of one-variable analytic continuation from \(a\).
Explicitly, prepend to the physical \(z\)-path the path from a
selected mark back to \(a\), reversing exactly the connector used
to define that mark's \(a_i\). Project this combined path by \(R\)
and lift from \(Z_i\) at \(x_0\). Away from finite exceptions its
\(Z_i\) projection is the specified \(z\)-path by ordinary inverse
uniqueness. Initially \(a_i=A\circ Z_i\) on the fixed-\(\bar a\)
slice. At each short inverse chart continuing this one-variable
germ along the joint lift is exactly continuing \(A\) along its
\(Z_i\) projection and composing with \(Z_i\). Sided transforms
and the overlap equations (4)-(5) supply **that** continuation;
none is an evaluation at \(w=H_j\). The reverse connector returns
precisely the original \(A\)-germ at \(a\). It need not be an
escape path of the actual exterior; only its retraced pocket germ
is used before reaching \(a\). Consequently the function on the
final ray is a specific finite expression of section 2, including
any permutations caused by its compact access. This gives (1) for
the fixed-anchor physical edge, not just for a moving wall trace.
The physical scattered part at this fixed anchor is bounded by
\(C(1+\log S)e^{C\sqrt S}\): each log of \(z-b\) has bounded
angular lift on the straight tail and \(a\) stays clear of all
compact sources. The incident plane has modulus \(e^{kS/2+O(1)}\).
This contradicts (1) with \(\eta<k/2\). For a finite measure with
an atom at \(d\), dividing its incident field by that plane gives
the nonzero atomic mass in the limit by dominated convergence,
as in the [atomic growth test](soft-pocket-schwarz-capacity.md).
A real standing phase of a single plane has opposite nonzero atoms
and works as well, its incoming and outgoing layers obeying the
same estimate.

As a consequence, no component of a union of disjoint
sound-soft lemniscate solids of these kinds is **removable** at
the given datum: deleting it would put this whole selected lobe
in a matching physical exterior with zero wall values (when nothing
is left the incident plane itself has no zeros). In particular
different nonempty selections of components from one fixed regular
level always give different columns. More generally two unequal
arrays with each component of the indicated kind and **pairwise
disjoint or identical component closures across the arrays** cannot
match. The complement of the combined disjoint filled Jordan
solids is connected by rerouting paths along their separated
outer collars. A component owned by just one array would be an
impossible pocket in the other's fluid after Rellich comparison
in that whole joint exterior. This does not handle arbitrary
overlapping or nested arrays from unrelated level sets.

**Limit.** All estimates may depend on the mode, geometry and the
finite access word. They give no uniform bound when approximating
an arbitrary fixed wall by increasingly complicated lemniscates.
In particular the result does not exclude a non-lemniscate
discrepancy or prove unrestricted sound-soft uniqueness.
