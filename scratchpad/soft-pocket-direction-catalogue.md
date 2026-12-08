# A fixed pocket has a countable incidence list over all physical backgrounds

Fix a bounded connected open \(W\subset\mathbb R^N,\ N\ge2\), a
frequency \(k>0\), and let \(m\) be the real Dirichlet multiplicity
at \(k^2\) on \(W\) (zero off the spectrum), \(h=\lfloor m/2\rfloor\).
No boundary regularity is required for \(W\). Consider **all**
bounded nonempty \(C^2\) soft backgrounds \(D\) with the whole open
complement \(E_D=\mathbb R^N\setminus\bar D\) connected, and directions \(d\) for which
\(W\subset E_D\) and the one-plane physical total field restricts
to \(H^1_0(W)\). The obstacle may touch the pocket. We normalize
each incoming plane to amplitude one.

1. The set of possible \(d\)'s is at most countable, even without
   bounds on the positions, sizes or topology of the backgrounds.
2. Restricting the background to be convex, the number of possible
   unoriented axes \(\{d,-d\}\) is at most \(2h-1\) if \(h\ge1\);
   if \(h<N\) the sharper bound is \(h\). There are no realizations
   for \(h=0\). The same bounds hold for the **complex dimension of
   the span of all realized scattered far-field columns**, in a
   common fixed physical coordinate system.
3. At multiplicity two, convex backgrounds give at most **one
   oriented direction**. At multiplicity two or three, for each
   allowed oriented direction there is at most **one entire normalized
   far-field column** over convex backgrounds. The backgrounds
   themselves are not asserted unique. In particular a centrally
   symmetric exactly-double pocket is impossible for any traveling
   plane wave in any convex background. The symmetry here is of
   the *pocket*, not the obstacle, and the pocket need not be convex.
4. At multiplicity two or three the **actual background/direction
   pairs** are at most countable without convexity, and finite for
   convex backgrounds, even without assuming any size bound. In
   a bounded enclosure an infinite distinct sequence of these pairs
   can only accumulate on material that separates the whole pocket
   from infinity. In particular **every connected group of Euclidean
   symmetries of the pocket fixes both the incidence and the actual
   background**. No background symmetry is imposed in advance.
5. At all multiplicities, at most \(h\) realizing backgrounds can
   have **pairwise disjoint solid closures**, even for different
   directions and without convexity. At multiplicities two and
   three any two realizers must meet. For a centrally symmetric
   pocket of either multiplicity its centre must lie in the
   convex hull of the background material.

## Compare different backgrounds through just one common passage

Choose \(p\in W\). For any finite group of realizations with a common
open path from \(p\) to the exterior of a ball containing all their
solids, every local real linear relation among their real and
imaginary mode restrictions continues to that whole exterior.
Take one direction from each of \(J\) distinct axes. The \(2J\)
standing incident phases are independent modulo functions tending
to zero at infinity: expand into the distinct characters at the
\(\pm d_j\), and extract each coefficient by its mean inner product
over expanding balls. The cross means tend to zero and every
bounded function tending to zero has zero mean there. The scattered
terms decay uniformly. Hence \(2J\le m\) on a common passage.
This uses the *real* eigenspace, not a doubling of a list containing
antipodal incidences. The Dirichlet Laplacian has compact resolvent
on any bounded open set by zero extension and compact embedding.

For the analogous column rank, choose a complex-linearly independent
list \(A_j\) of scattered far fields. A real relation on the pocket
is \(\Re\sum c_j U_j=0\). Continue it by the same passage. The
standing incident sum is identically zero by the mean argument after
collecting equal characters. What remains is the real part of an
outgoing field, identically zero outside the ball. Varying radius
in its leading outgoing asymptotic forces the whole complex far
field \(\sum c_j A_j\) to vanish. Independence gives \(c_j=0\);
thus this rank is also at most \(h\). This is the rank mechanism of
the [jointly accessible copies test](soft-repeated-pockets.md), here
used with different actual backgrounds and different incidences.

There are **countably many passages sufficient for every possible
single realization**. Use a fixed rational \(p\in W\), an integer
ball about the origin enclosing \(\bar D,\bar W\) strictly and a
polygonal path with rational vertices from \(p\) to outside that
ball, compactly contained in \(E_D\). Connectedness and positive
clearance of one compact path furnish a rational one. A passage
consists of this polygon and radius; all realizations admitting
it share the unbounded component of their finite common exterior
containing \(p\). By the preceding rank count at most \(h\) axes
occur per passage (otherwise take \(h+1\) witnesses). Countable
union proves claim 1. The same proof puts all possible columns in a
countable union of complex vector spaces of dimension at most \(h\).
There is no measurability assumption on a space of variable obstacles.

For the packing assertion take pairwise disjoint realizing
\(K_j=\bar D_j\). Their simultaneous exterior is connected. For
instance by Alexander duality each compact \(K_j\) has vanishing
\(\widetilde H^{N-1}(K_j)\), since its complement is connected in
the sphere. The same holds for the finite disjoint union (degree
\(N-1>0\)); removing infinity from its connected open complement
does not disconnect it in dimension \(N\ge2\). Now the individual
outgoing columns are linearly independent: if \(\sum c_j w_j^\infty=0\),
Rellich gives zero for the sum of outgoing waves in the common
exterior. Near the whole of \(K_i\) with \(c_i\ne0\), the regular
function \(-\sum_{j\ne i}c_jw_j/c_i\) continues \(w_i\) through its
solid, since a small neighbourhood of \(K_i\) misses all the other
solids. An entire outgoing wave is zero, impossible for a nonempty
soft plane scatterer. See also [independence of spatially disjoint
source columns](../Schiffer_Ansh/scratchpad/soft-volume-lattice-and-remote-radiation.md).
Column rank on the common passage now gives \(J\le h\). A maximal
disjoint subfamily thus supplies at most \(h\) compact solids whose
union every possible background must meet. At \(m=2,3\), reflect a
background through the centre \(c\) of a symmetric pocket. The new
background realizes the same pocket, so the two material closures
intersect at some \(x\); \(x,2c-x\in\bar D\) put \(c\) in its convex
hull. If \(c\in W\) this also rules out a convex background at a
triple eigenvalue. Pairwise intersection does not imply a common
material point across all realizers.

## A common random ray removes the countable loss for convex backgrounds

For each convex realization \(D\), the free rays from \(p\) have
spherical probability **strictly greater than one half**. Indeed
strict separation of \(p\) from the compact convex solid puts its
angular shadow in a cap \(n\cdot b\ge\delta/M>0\), where \(\delta\)
is a separating distance and \(M=\max_{x\in\bar D}|x-p|\).
The missing fraction below a hemisphere need not be uniform.
Take an arbitrary finite list of \(J>0\) different axes and one
witness per axis. A uniform direction \(b\) gives on average more
than \(J/2\) witnesses with the *same* free ray \(p+[0,\infty)b\);
every such sublist has size at most \(h\). Thus \(J<2h\). Apply
the same argument to any linearly independent list of columns.
The random object here is an auxiliary escape ray, **not the
measured illumination**. Both conclusions are deterministic.

Any \(J\le N\) compact convex solids avoiding \(p\) admit a common
free ray: find a nonzero \(b\) with \(n_j\cdot b\le0\) for all
their separating normals. Use a vector orthogonal to their span
if its rank is \(<N\), and otherwise solve \(n_j\cdot b=-1\).
Applying the common-passage bound to \(h+1\) witnesses proves the
sharpening for \(h<N\). It would be erroneous to apply joint access
to arbitrarily many convex solids: in the plane take the three
radius \(0.9\) disks at equally spaced points of the unit circle.
Their union contains the triangle's boundary (half an edge has
length \(\sqrt3/2\)) but misses its centre. This is a geometric
access control, not a scattering collision.

## Antipodes, far-field uniqueness and a two-wave consequence

At \(m=2\) two opposite incidences in convex backgrounds would
have a common ray. Write \(U=I_d+w,\ V=I_{-d}+w'\). In the
pocket \(\Re U,\Im U\) are independent and span the entire real
eigenspace. Thus \(V=\alpha U+\beta\bar U\) on it, with constant
complex coefficients. Comparing the two incident characters along
the joint exterior gives \(\alpha=0,\ \beta=1\). Now \(w'=\bar w\)
near infinity is both outgoing and incoming, so both far fields
vanish. A nonempty soft obstacle cannot have zero plane column,
by Rellich and the nowhere-zero incident trace. Nor can an empty
background produce a nonempty Dirichlet pocket for a traveling
plane. Since at most one axis is allowed, at most one orientation
survives. Central inversion of any purported realization about a
centre of \(W\) gives another convex realization of the very same
pocket with the opposite direction (divide out its translation
phase), proving the symmetry exclusion.

For the same direction at \(m\le3\), if the two far columns differ,
\(V-U\) is nonzero and purely outgoing near infinity on a joint
passage. Its two real phases are independent even modulo the two
phases of \(U\): compare \(\Re(cU+b(V-U))=0\) there, first the
standing plane to force \(c=0\) and then the outgoing coefficient
to force \(b=0\). Four independent modes are impossible, proving
the column assertion. Without convexity the very same conclusions
hold *per passage*, not automatically over all passages.

At \(m=2,3\), each fixed corridor gives finitely many directions,
and just one normalized column for each. Apply the [one-wave finite
soft fiber theorem](finite-soft-fiber.md) to that column and
direction: only finitely many **admissible obstacles** can realize
it. This theorem is global for bounded \(C^2\) solids with connected
exterior: [the enclosure](first-pattern.md) needed by its counting
proof is supplied by any one realization of the same datum. Outside
a large ball its scattered field has modulus less than one, which
contradicts the zero trace at any rival's farthermost point outside
the ball by comparison from the unbounded common exterior.
This last conclusion uses finiteness, not an assumption of
single-wave uniqueness. For convex backgrounds the column and
direction counts are finite globally; in general take the countable
union over passages. If a sequence of pairwise distinct pairs in a
fixed enclosure has solid closures converging in Hausdorff distance
to a compact \(K\), then \(W\) misses \(K\), since its open points
have neighbourhoods disjoint from every solid. If \(W\) could
escape to infinity in \(\mathbb R^N\setminus K\), a single compact
polygonal passage with positive clearance and an enclosing ball
would serve every late pair. This contradicts finiteness on that
passage. The limit need not itself be a regular scattering obstacle.
At arbitrary \(m\) the same separation statement holds for sequences
with **distinct axes**, using only their finite number per passage.

Let a connected group act by Euclidean symmetries of this fixed
\(W\), continuously in its Euclidean isometries. Transporting a
realization rotates the incidence and moves its solid; divide out
the constant translation phase. The image of the group in the
metric space of (compact solid, direction) pairs is connected.
A countable connected metric space is a point (take distances from
a fixed point). Thus when \(m=2,3\) every transported solid and
direction are unchanged. For example a 3D pocket of revolution at
one of these resonances forces even an initially arbitrary background
to be rotationally symmetric about its axis and the illumination
to be axial. The physical total is then invariant by direct
uniqueness, so the rotation-invariant eigenspace on the pocket must
itself have real dimension at least two. This uses only an exact
symmetry; approximate symmetry has no such consequence here.

For a countable library of fixed pocket templates, there is a
countable set \(M\subset[-1,1]\) of exceptional **relative cosines**
such that any two prescribed incidences with \(d_1\cdot d_2\notin M\)
cannot share a discrepancy pocket similar to **any** library member,
even allowing arbitrary translations, rotations and positive scales
and unrestricted backgrounds. Indeed for each unscaled template
enumerate its countably many Dirichlet eigenfrequencies \(\kappa\)
and the countable list in claim 1 at each \(\kappa\). Take pairwise
dot products *within* each list and then the countable union. If the
physical pocket were \(a+\rho QW\), pulling both physical fields
back gives frequency \(\rho k\) on the fixed template, directions
\(Q^\top d_j\), and harmless nonzero constant incident phases.
Their dot product is unchanged. This is a scale- and pose-independent
two-wave obstruction, not a universal exceptional set for all
shapes. Neither countability nor the convex bound identifies a
particular allowed angle for a nonsymmetric arbitrary pocket.
