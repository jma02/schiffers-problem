# A rough planar scatterer cannot have a free algebraic soft arc

Use one prescribed traveling plane, one fixed \(k>0\), and the full
complex sound-soft far field in the plane. All obstacles below are
bounded \(C^2\) solids with connected exterior. Two applications of
[first-contact transfer](soft-characteristic-first-contact.md) give
the following results without a low-frequency or spectral hypothesis.

1. If the physical obstacle has **no open real-analytic boundary
   arc**, its total field has no open real algebraic zero arc in its
   exterior. In particular it is distinguished from **every
   semialgebraic sound-soft rival**, of any size, position or
   component count.
2. Let an outer obstacle be a regular bounded Jordan component of
   \(\{|R|<1\}\) for a nonconstant rational function \(R\). Every
   strictly contained matching obstacle has walls analytic except at
   an explicit finite set, with convergent Puiseux half-germs there.
   **A \(C^\infty\) matching inner obstacle must be analytic everywhere**:
   even one \(C^\infty\) but nonanalytic point distinguishes it.
   For a polynomial \(R\), every zero in the chosen component must
   be **strictly inside** the inner material, even at only \(C^2\)
   regularity. Other sublevel components need not be absent.

Neither theorem excludes an arbitrary analytic competitor against an
arbitrary analytic reference. Unlike the [whole-sublevel pocket
test](soft-pocket-lemniscate.md), the second statement concerns an
actual outer solid containing rival material, not a source-free
pocket. The first has neither a nesting nor a closed-pocket premise.

## 1. What can stop an algebraic arc?

Complexify a physical free algebraic zero arc in independent
characteristics \(z=x_1+ix_2,\ w=x_1-ix_2\). Take an irreducible
complex component containing an open subarc and its compact
normalization \(C\). One can start at a smooth real point regular
for both projections. Indeed there are only finitely many
intersections, singularities and critical values after reduction;
the coordinate functions on this component are nonconstant because
the arc is real and nonconstant. Write \(Z,H:C\to\widehat{\mathbb C}\)
for its two meromorphic coordinate functions. From a regular real
mark choose a path for \(Z\) in the **actual exterior** to beyond a
large disk and then to infinity. Avoid the finite set of projected
poles of \(H\), ramification of either map, and exceptional starting
marks by small detours (omit the values at infinity on the finite
path). The inverse of \(Z\) lifts the path from the prescribed
germ. This step does not assume that the second coordinate stays
in a bounded pocket.

If the reflected point \(\overline H\) first hits a physical wall
along a finite regular prefix, \(Z\) is free and \(H\) unramified.
The first-contact lemma applied to a nonzero real phase of the
physical total forces an ordinary analytic wall germ at the hit.
Thus a wall with no analytic arcs cannot stop any such finite path.
The complex zero identity persists by continuation of the actual
layer representation while both coordinates are free. Also continue
the incident-conjugate field, whose characteristic germ is
\(U^\#(z,w)=\overline{U(\bar w,\bar z)}\); both traces vanish as
they did on the real arc. No second illumination is used.

Near the reached pole of \(Z\) one may use the local parameter
\(t\) with \(Z=t^{-l}\), \(l>0\). All sufficiently small
punctured parameter-disk paths from the approach have free primary
coordinate. If the reflected point reached material on *any* of
them, it would give the regular finite hit already ruled out; shrink
the disk to avoid every exceptional finite parameter. If \(H\) has
a finite limit there, that limit cannot lie on the physical wall:
the open mapping theorem would give interior material points
arbitrarily near the tip. Nor can the limit be inside the solid.
Hence a finite reflected endpoint is separated from all sources.

For completeness the wall identity is impossible at this infinity.
Let \(g=(\bar d Z+dH)/2\), using the incident direction as a unit
complex number. On each fixed ray the compact-source outgoing and
incoming kernels are Hankel functions of
\(k\sqrt{(Z-b)(H-\bar b)}\), continued on their actual sheets.
The compact access path fixes finite winding uniformly over the
sources \(b\in\partial D\). If \(H\) stays finite, or the two pole
orders differ, choose a ray where \(-\Im g\) is comparable to the
larger coordinate modulus. The incident growth is exponential in
that modulus; the Hankel series bound costs at most a polynomial
times \(\exp(C\sqrt{(1+|Z|)(1+|H|)})\), of strictly smaller
exponential order. The lifted log arguments stay bounded in angle
on straight parameter rays by the finite Laurent expansions and the
source clearance.

Specifically, on a compact source-free path segment, each source
logarithm changes by the integral of
\(dZ/(Z-b)+dH/(H-\bar b)\); its absolute variation is bounded by
the two path lengths divided by their clearances. A final pole
sector adds bounded angular variation in the choice of lift. The
soft single-layer densities are bounded by boundary regularity, for
both the outgoing wave and its conjugate. No double-layer derivative
estimate is needed here.

If the two pole orders agree, instead choose
\(\sqrt{ZH}\) real positive and tending to infinity; this is a ray
in a regular reparametrisation at the tip. Uniformly over compact
sources \(\sqrt{(Z-b)(H-\bar b)}=\pm\sqrt{ZH}+O(1)\). Each fixed
logarithmic determination gives a bounded linear combination of the
two Hankel branches at the positive large argument with bounded
imaginary shift. Both are \(O(|ZH|^{-1/4})\) by the
[Hankel asymptotics](https://dlmf.nist.gov/10.17).
The continued scattered terms of \(U,U^\#\) therefore both tend
to zero. Their incident values are \(e^{ikg},e^{-ikg}\), whose
product is one. They cannot both be cancelled. Compare the
[single-pole and equal-order estimates](../Schiffer_Ansh/scratchpad/ellipse-algebraic-arcs.md)
for a background with its own analytic continuation parametrisation.
Here all access uses the physical exterior and first-contact
transfer. This proves the free-arc assertion.

For the far-field consequence write \(D\) for the reference, \(K\)
for a semialgebraic rival and \(G\) for the unbounded common exterior.
If they matched, Rellich and continuation give \(U_D=U_K\) on \(G\).
A point of \(\partial G\cap\partial D\) outside \(\bar K\) would
give an open arc of \(\partial D\) nodal for the analytic \(U_K\):
a small exterior wall cap there is connected and meets \(G\).
The planar regular nodal-branch lemma forces an analytic wall germ,
impossible. Thus \(\partial G\subset\bar K\); \(G\) is relatively
closed and open in connected \(E_K\), giving \(G=E_K\) and
\(\bar D\subseteq\bar K\). If \(\partial K\) lay wholly in \(\bar D\),
then \(E_K\) would likewise be closed and open in \(E_D\), giving
equality. Otherwise \(\partial K\) has a free open patch in \(E_D\).
Semialgebraic boundary has a subarc lying on an irreducible
algebraic curve there (use a finite polynomial sign description
and avoid crossings and singularities of the reduced curves).
The shared field has zero trace on that subarc, which section 1
has just ruled out. This also proves the conclusion for a rival
with an algebraic subarc in every open boundary patch.

## 2. Strictly buried material in one rational sublevel component

Write \(\Omega\) for the selected outer solid and assume
\(\bar K\subset\Omega\) gives the same soft data. The physical field
of \(K\) is zero on all of \(\partial\Omega\), since it agrees with
the outer field in \(E_\Omega\) and is analytic through that wall.
For **each** \(p\in\partial K\), connect a regular outer mark to
\(p\) by a path of reflected physical points \(y\) in
\(\Omega\setminus\bar K\), stopping at the first wall hit \(p\).
One can reach any short exterior normal segment at \(p\): from that
segment a physical path to infinity exits \(\Omega\) at a free
outer mark, and a collar of the outer wall is free and connected.
Finite exceptional points may be avoided on the open path.

Now let \(H=\bar y\) be the selected reflected coordinate. Lift
\[
                R(Z)=1/R^*(H),\qquad R^*(H)=\overline{R(\bar H)}
                                                                    \tag{1}
\]
from \(Z=y\) at the starting mark. For \(y\in\Omega\) the primary
coordinate satisfies \(|R(Z)|>1\), so **every finite lift is free
of the entire contained rival**, even if there are other sublevel
components. Avoid critical values, poles and a preimage \(Z=\infty\)
on the finite open prefix by detours in \(y\). At the endpoint
\(Z\) has a finite Puiseux determination or a pole on the local
normalization of (1). This time first contact is at the *prescribed*
point, not just at an unspecified blocker.

At a finite \(Z_*\) it is still free, including when it is a pole
of the rational function. Put \(e=\deg_{Z_*}R\) and
\(s=\deg_{\bar p}(1/R^*)\) (local map degrees on the sphere).
The ramification order of \(H\) on the chosen branch is
\(m=e/\gcd(e,s)\): after analytic coordinate changes (1) is
\(v^e=u^s\). Apply first-contact transfer with this \(m\).
In particular an ordinary \(C^2\) wall is analytic at every point
outside the finite, explicitly known set
\[
 \{p\in\Omega:1/\overline{R(p)}\text{ is a critical value of }R\}.
                                                                    \tag{2}
\]
At any exception it has the two convergent half-germs with denominator
at most \(\deg R\); infinite smoothness removes that exception. The
critical-value list need not be sharp: the accessed branch may be
unramified even over a critical value.

## 3. Infinity at a wall point is impossible, not a leftover exception

Suppose instead the chosen branch \(Z\) tends to infinity as
\(y\to p\) inside the physical exterior cap of \(K\). Its leading
Puiseux term is \(c(H-\bar p)^{-\gamma}\), \(\gamma>0\).
Choose a **straight** near-end ray \(y=p+r e^{i\theta}\) in an open
cone strictly inside that cap, so \(\operatorname{dist}(y,\bar K)
\ge c_0r\). It can be reached on the chosen determination in the
punctured half-cap, avoiding the finitely many bad values. Choose
\(\theta\) in this open interval so the leading term of
\(\Im(\bar d Z)\) is nonzero; the excluded angles are discrete,
even if the opening angle in \(Z\) is small. Its sign need not be
the growing one for the original incident wave. The two identities
for \(U\) **and its continued conjugate** remedy this: one of the
incidents has magnitude at least \(\exp(c_1 r^{-\gamma})\).

For every source \(b\in\partial K\),
\(|(Z-b)(H-\bar b)|\le C(1+r^{-\gamma})\). The modulus logs of
both factors cost at most \(C(1+|\log r|)\), using the cone
clearance for the bounded factor. Its argument variation is
uniformly bounded along the final *straight* segment, even if
\(b=p\). For the primary factor the finite Puiseux expansion lies
eventually in a fixed narrow sector about its leading direction,
uniformly also after subtracting \(b\). The compact prefix had
bounded continued arguments. The entire-plus-log Hankel series on
these actual sheets consequently bounds **both** scattered layers
by \(C(1+|\log r|)\exp(C r^{-\gamma/2})\). Neither a source at
the limiting point nor an incoming Hankel instead of an outgoing
one changes this bound. It contradicts the growing incident.

For a polynomial \(R=P\), a zero \(p\in\Omega\) has only preimages
at infinity in (1). If it lay on \(\partial K\), the argument just
given rules it out. If \(p\notin\bar K\), take the same access with
the full small free disk about \(p\) instead of a cap; the contradiction
is easier. Thus **every such zero lies in \(K\)**. This sharpens
the [earlier closure statement](../Schiffer_Ansh/scratchpad/joint-exterior-winding.md)
without assuming the inner wall analytic around a zero.

**Limits.** No bound on the size of a rival, other than the explicit
strict nesting in sections 2-3, or on the incidence or frequency is
used. Contact regularity is not equality of the two walls. A fixed
analytic buried rival can contain all required polynomial zeros and
pass the tests. The free-arc theorem has a different limitation: one
analytic arc on the reference could supply the first blocker. A
physical counterexample or unrestricted uniqueness still needs to
handle such blockers, not just exclude a selected family of walls.
For actual rational sublevel scatterers a [multi-sheet continuation
argument](soft-lemniscate-continuation.md) also gives finite
exceptional sets for nonnested rivals.
