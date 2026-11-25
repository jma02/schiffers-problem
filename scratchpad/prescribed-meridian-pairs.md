# Prescribed sound-soft illuminations at fixed relative inclinations

Fix a positive wavenumber, a first incidence \(d\), and bounded \(C^2\)
sound-soft obstacles in \(\mathbb R^n\) with connected exterior. Write
\(A_K(e)\) for the full complex far-field pattern of \(K\) under incidence
\(e\). Fix an attainable first pattern \(F\), and define

\[
  B_F=\{e:\exists K\ne L,\quad A_K(d)=A_L(d)=F,\quad A_K(e)=A_L(e)\}.
\]

The [two-wave theorem](../Schiffer_Ansh/two_wave.tex) makes \(B_F\) finite.
Its two inputs are finiteness of the first-pattern catalogue and finiteness
of the directions of agreement for each distinct pair in it. The statements
below use both inputs. They concern exact complex data in the original
experiment.

## All inclinations on one meridian

Suppose \(n\ge3\). A two-dimensional linear plane \(P\) containing \(d\)
is determined by its transverse line \(P\cap d^\perp\). If \(e\ne\pm d\)
is exceptional, it belongs to exactly one such plane,
\(P=\operatorname{span}(d,e)\). Thus **all except finitely many meridian
planes through \(d\) have the following simultaneous property**. Every
nonparallel second incidence in that plane distinguishes all the candidates
in the catalogue of \(F\).

There is a version with the instrument meridian fixed in advance. Prescribe
orthonormal vectors \(a,b\perp d\) with \(a\perp b\). Use the instrument plane
\(P_0=\operatorname{span}(d,a)\). Let \(Q_t\) rotate through angle \(t\)
in the \(a,b\) plane, fixing its orthogonal complement. For each fixed
true obstacle \(D\), **all but finitely many \(t\bmod 2\pi\) work for all
second directions in \(P_0\setminus\mathbb R d\) simultaneously** when
the true obstacle is \(Q_tD\). Indeed covariance gives

\[
 A_{Q_tK}(e)(\omega)=A_K(Q_t^{-1}e)(Q_t^{-1}\omega).
\]

The entire first catalogue for \(Q_tD\) is the rotated catalogue for \(D\).
For \(F=A_D(d)\) a failure requires \(Q_t^{-1}P_0\) to be one of the
finitely many planes spanned by \(d\) and \(e\in B_F\setminus\{\pm d\}\).
Each such plane is attained at most twice modulo \(2\pi\). This bound
includes every inclination, arbitrarily close to the forward or antipodal
axis. The unknown obstacle can be at any location. Rotations here act on
its whole geometry about a fixed origin.

More generally fix an instrument hyperplane \(H\ni d\). For Haar-almost
every rotation \(Q\) fixing \(d\), all nonparallel incidences in \(H\)
work simultaneously for the truth \(QD\). In fact the normal of \(Q^{-1}H\)
is uniform up to sign on the unit sphere of \(d^\perp\). Each nonzero
transverse projection of a bad direction forbids only normals perpendicular
to it, a measure-zero subsphere. A finite union is null. Disintegrating
Haar rotations of all of \(SO(n)\) over the body-frame first incidence gives
the same conclusion for almost every unrestricted orientation. The result
about rolls is stronger along its specified subgroup since it starts at
each fixed orientation, even one with an exceptional first incidence.

## Predesign for an arbitrary law of true obstacles

For any probability law \(\mu\) on admissible shape charts as below,
**all except countably many fixed second directions separate the entire
first catalogue for \(\mu\)-almost every truth**. Here the rival class
includes obstacles outside the support of \(\mu\). In \(n\ge3\) all except
countably many fixed meridian planes work for every nonparallel second
direction on the plane simultaneously for \(\mu\)-almost every truth.

For either assertion let \(T(D)\) be the finite forbidden set of second
directions or meridians for \(F=A_D(d)\). For every integer \(j\ge1\) and
every finite set of prescribed test parameters \(p_1,\ldots,p_s\), all
distinct, summing their indicators gives

\[
  \sum_{i=1}^s\mu\{D:|T(D)|\le j,\ p_i\in T(D)\}\le j .
\]

Consequently at most \(jm\) parameters give truncated probability at least
\(1/m\). Take the countable union over \(j,m\). The remaining parameters
have zero failure probability by continuity of probability under increasing
unions. Countably many specified laws or wavenumbers can be accommodated
by taking the union of their exceptional sets.

For measurability, use the countable \(C^2\) normal-graph charts for
admissible walls, with different components on disjoint tubes. Countably
many smooth reference walls suffice by separability or rational polynomial
approximation of signed defining functions in enclosing boxes.
Each chart is an open portion of a separable Banach space. Work on their
disjoint union with its standard Borel structure. Equal shapes in
overlapping charts are identified in comparisons by Hausdorff distance
zero for their compact filled solids. The direct far-field map is
continuous in these charts, by pulling back the exterior problem to a
fixed bounded truncation with its outgoing Dirichlet-to-Neumann condition.
Equality of two patterns is a closed condition in the target space.
The predicate \(p\in T(D)\) is a projection of a Borel relation with
two chart-coded candidates, using positive Hausdorff distance to express
their distinctness. For meridians also quantify over a nonparallel
incidence in that plane. The predicates \( |T(D)|\ge l \) are projections
of Borel relations using \(l\) distinct parameters and their witnesses.
These analytic projections are universally measurable. The proof applies
to any Borel probability on the charts, taking its completion for the
events in the display. The same reasoning supplies joint measurability
for the preceding Haar argument.

In particular a law invariant under all rotations fixing \(d\) in
\(n\ge3\) has zero failure probability for **each** prescribed
nonparallel pair. Its countable exceptional set of directions is invariant,
and every nonpolar direction has an uncountable orbit. In the plane,
the same finite-set argument gives a countably exceptional set of
relative angles for a fixed arbitrary prior. A special roll about the
first direction cannot be used there, since its stabilizer in \(SO(2)\)
is trivial. For a law obtained just by uniformly rotating a fixed
planar obstacle, the [one-wave angular theorem](../Schiffer_Ansh/scratchpad/soft-angular-exceptional-rivals.md)
already gives uniqueness at almost every orientation from the first wave.

For one genuinely predetermined meridian, roll, or pair, a particular
obstacle may still belong to the corresponding exceptional set allowed
by these arguments. Their finiteness for each first catalogue gives
no common bound or common location of the forbidden parameters across
all admissible true obstacles.
