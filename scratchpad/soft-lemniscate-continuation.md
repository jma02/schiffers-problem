# A finite atlas for every rival of a polynomial lemniscate scatterer

Let \(P\) be a nonconstant complex polynomial of degree \(n\), with
\(|P|=1\) a regular level. Take as the true planar sound-soft solid
**any nonempty selection of whole components** of \(\{|P|<1\}\).
The components are smooth analytic Jordan solids (a bounded hole
in a component would contradict the maximum principle on its outer
Jordan curve). Allow a bounded admissible \(C^2\) soft competitor
\(K\) of arbitrary position, size and component count, with connected
exterior. Fix one \(k>0\), one traveling plane and its complex far
field. Write \(V_P=\{P(c):P'(c)=0\}\) and put
\[
    T=\{0,\infty\}\ \cup\ V_P\ \cup\ \{1/\bar v:v\in V_P\},
        \qquad B=\{p\in\mathbb C:P(p)\in T\}.                      \tag{1}
\]
Reciprocals use the sphere convention.

**Theorem.** Every equal-data competitor has a real-analytic wall
at every point outside \(B\). At each \(p\) with \(P(p)\ne0\),
including the critical exceptions, its two wall half-germs have
convergent Puiseux graphs over their tangent, with denominators
dividing \(L_n=\operatorname{lcm}(1,\ldots,n)\). In particular a
**\(C^\infty\) matching rival can be nonanalytic only at actual zeros of
\(P\)**, at most \(n\) distinct points. This is independent of
frequency and direction. No nesting, physical attachment, free
near-wall access from infinity in the common exterior, spectral
simplicity or conformal-map rationality is assumed.

Thus any \(C^2\) reference with infinitely many nonanalytic boundary
points, possibly all confined to a tiny closed set, is distinguished
from *every* such polynomial lemniscate array by one wave. The polar
branch values at \(P=0\) are not treated as ordinary critical points.
For [strict nesting](soft-algebraic-wall-blockers.md) the separate
source-cone argument also removes the roots as possible wall points
of the inner rival. The theorem is not a uniqueness theorem against
all analytic rivals.

## 1. Put all the characteristic changes on one finite surface

Use the usual physical coordinates in independent
\(z=x_1+ix_2,\ w=x_1-ix_2\), and use \(P^*(w)=\overline{P(\bar w)}\).
Consider the compact connected normal splitting cover \(X\) of the
\(t\)-sphere for **both** equations
\[
                    P(Z)=t,\qquad P^*(H)=1/t .
\]
For example normalize the sphere in the compositum of their two
splitting fields over \(\mathbb C(t)\). The \(n\) labelled roots
\(Z_i,H_j\) of the respective equations are meromorphic on \(X\).
With only \(t=0,\infty\) deleted they are all finite holomorphic
functions, even at critical values (use local surface coordinates).
Let \(X_0\) be this twice-punctured-base surface, i.e. remove the
*whole fibres* over 0 and infinity. Deck transformations preserve
\(X_0\) and act transitively over an ordinary base value. Ramification
over \(t_*\notin\{0,\infty\}\) has order dividing \(L_n\):
all local inverses are convergent power series in a common
\((t-t_*)^{1/L_n}\) by local inversion at finite points of local
degree at most \(n\). This common root already splits the two
equations locally. No claim that the physical field itself has
finite global monodromy follows from this finite *geometric* cover.

Fix a mark \(t_0\) on \(|t|=1\) and label roots at one point \(x_0\)
over it so \(H_i(x_0)=\overline{Z_i(x_0)}\). All points of the unit
circle are ordinary, by regularity. The conjugate pairing persists
in each small *real* unit arc. Take a fixed physical anchor \(a\)
far outside the true solid. Its total field \(v\) (or its real
quadrature) admits physical product-exterior layer germs. In fact
extend first across the analytic Dirichlet walls, by analytic
elliptic boundary regularity, to a uniformly thin real collar into
each true solid. Zero data and the analytic equation suffice. Use
the two ordinary Green traces of the outgoing correction on slightly
inset analytic curves: their exterior still has the same outgoing
field by representation. A real quadrature uses conjugate incoming
layers too. In particular the whole closed region \(|P|\ge1\),
and all unselected closed sublevel components, have strictly
positive distance from these source curves. No boundary condition on
the inset curves is needed.

Choose initial axis germs \(A(z)=v(z,\bar a)\), \(B(w)=v(a,w)\)
at every \(Z_i(x_0),H_i(x_0)\) by taking from \(a,\bar a\) paired
conjugate paths in this enlarged exterior to the respective real
marks. These choices make (ordinary real) \(v=0\) at each *selected*
wall and agree with the native wall identity on its open arc.
There is no such assertion at unselected marks. Different marks can
use different paths. The germ lists at \(x_0\) are
\(A_i=A\circ Z_i,\ B_j=B\circ H_j\) on those determinations.

## 2. Why the value form, rather than a derivative divided by a root speed

Write \(J(X,Y)=\sum_{r\ge0}(-k^2XY/4)^r/(r!)^2\).
Integrating the [characteristic reconstruction](soft-characteristic-first-contact.md)
by parts gives the *value* formula, with \(v_0=v(a,\bar a)\),
\[
 \begin{split}
 v(z,w)=A(z)+B(w)-v_0J(z-a,w-\bar a)
 &+\int_a^z A(s)J_1(z-s,w-\bar a)\,ds\\
 &+\int_{\bar a}^w B(s)J_2(z-a,w-s)\,ds .                         \tag{2}
 \end{split}
\]
Here subscripts denote partial derivatives, not Bessel orders.
Test at \(w=\bar a\), or differentiate the derivative form before
integrating by parts to check both signs. For each selected pair
\((Z_i,H_i)\), set the left hand side to zero. The two portions of
the integrals up to the initial real mark are fixed histories:
their dependence on the future endpoint on \(X_0\) is holomorphic
everywhere since \(J\) is entire. What remains is an equation
\[
 A_i(x)+B_i(x)=C_i(x)+
     \int_{x_0}^x \bigl[K_i(x,s)A_i(s)+M_i(x,s)B_i(s)\bigr] .     \tag{3}
\]
The kernels are holomorphic functions of the endpoint and
holomorphic **one-forms** in the integration parameter on
\(X_0\times X_0\), including the factors \(dZ_i(s)\) or \(dH_i(s)\).
For example \(K_i=-J_1(Z_i(x)-Z_i(s),H_i(x)-\bar a)\,dZ_i(s)\).
Crucially the coefficients of the two endpoint values are one;
there is no \(1/P'\) in a local surface coordinate. Given one
edge on any finite path, (3) continues the other by a linear
Volterra equation. On a finite chain of charts its ordered iterates
cost \(C^r L^r/r!\); regular terminal chart data give a holomorphic
terminal germ.

## 3. Switching sheets on repeated crossings

Take paths in the base away from \(T\) until the last endpoint. On
an inner-side path from \(|t|=1\) into \(|t|<1\), all the \(B_j\)
are supplied by physical layers: \(|P^*(H_j)|>1\). An \(A_i\)
starting at an unselected mark is also supplied physically since
its projection stays in that unselected sublevel component. For an
\(A_i\) at a selected mark use (3) with its known \(B_i\). On the
outer side the roles reverse. These statements hold along unit
circle connectors as well, using the inset positive clearance.
They apply to finite ordinary-side paths and up to any finite
terminal point on the cover at \(t\ne0,\infty\), allowing a
ramified terminal germ in the base. Native roots finite at such a
terminal point vary holomorphically on the cover; the known
physical projections remain clear of sources and (3) has regular
coefficients there.

It would not be legitimate now to call every returned pair a
physical conjugate pair: continuations around the two sides can
permute the root lists differently. Here are the details that
permit *arbitrarily many finite crossings* despite this. At \(x_0\)
allow expressions built by finitely many of the following operations
from the finitely many native edges and globally holomorphic
functions on \(X_0\):

- finite linear combinations and multiplication by such global functions;
- a history transform \(F\mapsto\int_{x_0}^x K(x,s)F(s)\);
- solving \(G(x)=F(x)+\int_{x_0}^x M(x,s)G(s)\).

In the last two operations the kernels are globally holomorphic of
the function/one-form type in (3). All expressions exist locally.
They continue along any path on which all native inputs continue,
including through a regular surface endpoint, by the same Volterra
bound. For a based loop in either closed side of the unit circle,
each native edge returns, over \(t_0\), to an expression of this
class in the original physical labels. In detail:

1. For an edge *given by a physical layer* on that path the returned
   germ is the native edge at the permuted physical coordinate
   plus a function holomorphic on \(X_0\). Indeed the two chosen
   paths from the original axis anchor to the same endpoint differ
   in winding about the compact source curves. A changed Hankel
   logarithm adds a constant multiple of the entire
   \(J_0(k\sqrt{(z-b)(w-\bar b)})\) kernel at each source; the
   integers are constant on each connected source curve. The same
   holds after source-normal differentiation. Thus the difference is
   entire in the physical endpoint, pulled back by a labelled root.
2. For a missing selected edge split (3) after the loop. The old
   path's two history integrals are now global holomorphic functions
   of the new endpoint (histories fixed); the remaining equation
   solves for the returned missing value from the returned *given*
   edge of step 1 by the permitted transforms. This uses no
   identity at the permuted pair of real marks. Identify the final
   sheet over \(t_0\) back with \(x_0\) by a deck transformation;
   the reindexed kernels on \(X_0\times X_0\) remain global.
3. The same closure holds for any finite expression, by induction
   on its construction. For a history transform split the return
   into its fixed loop history and its continuation from the new
   base; for a Volterra solve the split gives its same type of
   equation with the returned forcing plus a global history term.
   This proves closure under another loop without assuming that
   changes of the *missing* edges are entire, or even independent
   of the permutation.

Concatenate finitely many such based loops and a final one-sided
open path. To represent a path crossing the unit circle finitely
often, insert a circle connector back to \(t_0\) and its reverse
at each crossing. Cancellations retrace the *same* lifted germs.
This proves the required continuability of all initial edges. For
the application only piecewise real-analytic paths with finitely
many crossings, avoiding the finite exceptional set on their open
parts, are needed. The statement also applies if the final path
ends on the circle. This argument is related to the [one-pair
Volterra loop method](../Schiffer_Ansh/scratchpad/hard-rational-all-rivals.md);
a single returned difference satisfying an unchanged native
equation is not available for the independently permuted lists.

## 4. Read the wall of the actual rival, not the chosen continuation sheet

**Path synchronisation lemma.** Start (2) at its corner \((a,\bar a)\)
with its native axis germs, so its two initial histories have zero
length. Let \(\gamma_1,\gamma_2\) be arbitrary specified paths from
the two anchors along which the respective individual axis germs can
be continued. On each compact regular prefix the formula with those
axis germs and those two histories continues the original bidisk
germ along the *particular product path* \((\gamma_1,\gamma_2)\).
It is not necessary that parameters used to find the two axis germs
agree. Indeed subdivide the prefix into simultaneous short time
intervals where each edge is holomorphic in its own coordinate
disk. At the left endpoint split each integral into its already
traversed history and a short endpoint integral. The history is
holomorphic in both future variables by the entire kernel. Integrate
the two remaining holomorphic integrands in their respective disks
to variable endpoints. This defines a bidisk germ there. Splitting
at a later point in the same pair of disks gives the same germ,
by additivity and local path independence of the short integrals.
Consecutive bidisks agree on an overlap by this argument and germ
continuity of the edges. This proves the lemma by finite induction.
At a final ramified endpoint the same splitting works on the two
root-coordinate disks, using the holomorphic pullbacks of the forms
in (2). Only on the endpoint side of the last regular point are
root coordinates needed.

Take \(a\) in the far common exterior, chosen off all exceptional
fibres. For each axis start from one mark germ from section 1 and
*retrace its own defining physical anchor-to-mark path in reverse*.
All such connector paths may be chosen piecewise analytic avoiding
the finite bad preimages on their open arcs. The physical layers
give continuation on that reverse path, necessarily returning the
original axis germ at \(a\) or \(\bar a\), not one from a permuted
mark. Continuation by section 3 agrees: on the initial collar
the Volterra solution is the prescribed edge germ, by the zero-wall
identity and uniqueness in (3), and subsequent chart overlaps
uniquely continue it. A sided-loop split retains the old history
as an endpoint function; it is an identity for the transported
germ, not an instruction to restart it from a new physical label.
Inserted connector-reverse pairs therefore cancel. The detour to
the mark and back is used *only to establish continuability of the
original axis germ*. It is not an extra integration history in (2).

Now choose a real path \(\gamma\) in the rival exterior from \(a\)
to one side of \(p\in\partial K\), piecewise polygonal with a final
short exterior normal segment, avoiding \(B\) except at its endpoint.
Choose segments crossing the lemniscate only finitely often. For the
two axes section 3 supplies continuation along \(\gamma,\bar\gamma\)
by the respective parameter paths \(P(\gamma)\) and
\(1/P^*(\bar\gamma)\), *with possibly different permutations*.
Apply the lemma to (2) with exactly \(\gamma,\bar\gamma\) as histories
from \(a,\bar a\). The resulting bidisks continue the far physical
germ along the real diagonal path \((\gamma,\bar\gamma)\). The actual
rival field is real analytic all along this path before first contact,
so it too supplies bidisks there. The far germs agree by Rellich;
on each consecutive overlap the two real restrictions, hence the
holomorphic germs, agree by ordinary analytic uniqueness. This
identifies the terminal determination on the fluid side. There is
no claim that independently selecting arbitrary terminal labels or
discarding the histories would produce the rival's physical field.

At \(P(p)\notin T\) the transported axes are ordinary holomorphic
germs. At each finite nonzero \(P(p)\), write \(z=p+g^{L_n}\) and
\(w=\bar p+h^{L_n}\); both joint root lists are holomorphic in
these parameters, and all histories in (2) are regular there. The
one-sided terminal assertion of section 3 still applies after every
finite expression. We get a holomorphic bidisk germ, including
the tip, in \(g,h\), not just a bound on the physical half-sector.
Use compatible roots on the real diagonal \(h=\bar g\). The
[planar nodal-branch argument](soft-characteristic-first-contact.md)
now gives the two Puiseux wall graphs (use a nonzero real phase;
for a complex solution take a real part on this real diagonal).
No frequency variation or extra source is used. The frequency can
itself be an eigenfrequency of any of the tested solids.

## 5. Rational sublevels with holes or nested islands

Let \(R\) be a nonconstant rational map of degree \(n\) on the
sphere, with a regular unit level and \(|R(\infty)|>1\) (infinity
is allowed as its value). Select a nonempty collection of whole
sublevel components whose union is an admissible bounded solid \(D\)
with the **whole** open complement \(\mathbb C\setminus\bar D\)
connected. Define finite subsets of the parameter sphere by
\[
 T_{\rm pole}=\{0,\infty,R(\infty),1/\overline{R(\infty)}\},\qquad
 T_{\rm all}=T_{\rm pole}\cup V_R\cup\{1/\bar v:v\in V_R\},
\]
where \(V_R\) now includes all spherical critical values. The set
\(T_{\rm pole}\) consists of target values, not physical poles of
\(R\). For any
matching \(C^2\) rival, **every point outside \(R^{-1}(T_{\rm all})\)
is analytic**, and the same Puiseux conclusion with denominator
dividing \(L_n\) holds off \(R^{-1}(T_{\rm pole})\). For \(C^\infty\)
rivals only the latter, at most \(4n\) sites in the finite plane
can be nonanalytic. Thus infinitely many nonanalytic points on
a \(C^2\) reference reject *every* admissible selected array from
this rational class, with no uniform degree limit.

To verify the extension, use the joint splitting cover for
\(R(Z)=t,\ R^*(H)=1/t\), deleting the fibres over \(T_{\rm pole}\).
Both sets of physical-coordinate projections are holomorphic off
the deleted fibres: poles of the **coordinates** occur only at
\(R(\infty)\) or its reflected reciprocal. Removing 0 and infinity
as well is harmless. The remaining critical points have the same
local inverse description as before. All of the unit circle is still
present and ordinary. The enlarged exterior afforded by the inset
source curves contains the full closed superlevel and each unselected
closed sublevel component, regardless of nesting of *unselected*
curves. Indeed all walls of the selected solid have matching
homogeneous Dirichlet data and are analytic regular levels.
Connected exterior is explicitly assumed for this solid. On a
one-sided lift a projection strictly below the level cannot switch
sublevel components. These are the only physical domain facts used
in sections 1-4; (2), (3), the sided-loop closure and the terminal
construction now apply with the indicated additional finite punctures.
This is a sufficient exceptional list, not a minimal one.

**Where it stops.** At \(P(p)=0\) some reciprocal coordinates go
to infinity and the holomorphic-kernel terminal argument is no
longer valid. Away from these sites the theorem controls regularity,
not the *location* of an unmodified analytic rival. Infinite
monodromy after long sequences of excursions is not ruled out.
