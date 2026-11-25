# Recovering the greatest compatible hard obstacle with finitely many waves

Fix \(N\ge2,\ k>0\), **any fixed reference obstacle** \(D\) in the PDF
and any \(N-1\) linearly independent initial directions. Outside a
measure-zero, meagre set of additional incident directions, every hard
obstacle matching all \(N\) patterns is **contained in \(D\)**. The rival
is completely unrestricted in shape and size. Thus \(D\) is the unique
greatest member of this fiber under inclusion. This is a one-sided result,
not injectivity of a prescribed list. The exceptional directions here
can depend on the *reference*, not just on its first \(N-1\) patterns.

If \(\partial D\) has no relatively open analytic patch, the conclusion
is **equality against arbitrary rivals**: the [exposed-patch argument](exposed-patch.md)
in the opposite direction already forces \(D\) to be contained in every
rival. In particular the reference need not lie in a finite-dimensional
model. For an empty reference zero scattering already distinguishes it.

## 1. The first patterns give a countable list of point-normal tests

Write \(u_j\) for the reference total fields in \(E_D\) and
\(Z_j=\nabla u_j/(ik e^{ikx\cdot d_j})\). Form
\[
    H(x)=\det(\Re Z_1,\ldots,\Re Z_{N-1},\Im Z_1).
\]
This analytic function is **not identically zero** in \(E_D\). Choose a ray
\(\omega\) outside the span of all \(d_j\) where the first far field is
nonzero, and radii with the appropriate relative wave phase. Then
\(\Re Z_j\to d_j\) while \(r^{(N-1)/2}\Im Z_1\to c\omega,\ c\ne0\), as
in [the rank test](exposed-patch.md). Any exterior wall patch satisfying
all the initial Neumann conditions lies in \(H=0\).

Make a countable list **in this fixed exterior and for this fixed field**.
For each multiindex \(\alpha\), take a countable basis of smooth graph
patches of the regular zero set of \(D^\alpha H\) in \(E_D\). On each
choose one interior point \(p\) and its unit normal \(n\) (either sign).
Every \(C^2\) hypersurface patch on which \(H\) vanishes contains one such
smaller patch: choose a point of minimum order of \(H\) on the surface.
A derivative one order short vanishes on the patch and has nonzero
gradient at that point. Its regular zero set and the surface coincide
locally. This includes walls lying entirely in the singular zero set of
\(H\) itself. The list need not consist only of physical wall patches.

## 2. Each test can be defeated by a generic new incidence

For any \(p\in E_D,\ |n|=1\), the map
\[
                   d\longmapsto n\cdot\nabla u_D(p,d)
\]
is analytic and not identically zero. For nontriviality use the outgoing
Neumann Green function \(G_D(x,p)\) for a point source in the reference
exterior. Its dipole \(n\cdot\nabla_p G_D(x,p)\) has a nonremovable
singularity at \(p\): the free dipole has its usual directional leading
singularity and the correction reflected by \(D\) is smooth there.
The far field of this dipole at \(\hat x\) is a nonzero dimensional
constant times \(n\cdot\nabla u_D(p,-\hat x)\). For clarity, this mixed
reciprocity identity follows by applying Green's second identity to
the point-source total Green function and the plane-wave total field
on the exterior truncated by a sphere, removing a small ball about \(p\).
The obstacle contribution is zero, the inner ball evaluates the plane
wave's **total** field at \(p\), and two outgoing contributions have
vanishing limiting Wronskian. The remaining incident-plane-wave pairing
is the outgoing Green function's far field at the opposite direction
by its exterior far-field representation. Differentiate in \(p\) away
from the obstacle (the scattered correction solves a smooth-in-source
boundary problem). An identically zero far field would make the dipole
zero off \(p\) by Rellich and continuation in \(E_D\setminus\{p\}\),
contradicting the singularity. Analyticity in incidence follows from
the direct linear boundary problem with analytic incident data.

The zero set of a nontrivial analytic scalar on the connected direction
sphere is closed, null and nowhere dense (use its squared modulus).
Avoid the countable union of these sets over the point-normal list and
the initial directions. This supplies the extra wave. If \(D'\not\subset D\)
matches the patterns, some exposed patch of \(\partial D'\) lies in
\(E_D\), adjacent to the unbounded common exterior. By comparison it
satisfies *all* the reference Neumann conditions. It contains one of
the listed patches, but the last wave has nonzero normal derivative at
that patch's selected point. Contradiction.

## What has and has not been reconstructed

The [previous probe attempt](probe-cover.md) counted patches belonging to
the rival but could not count the rivals themselves. To prove containment
one need not count any rivals: one new wave rejects every listed patch
in the **reference exterior**. If a rival is strictly smaller, its wall
need not be visible in that exterior; reversing the proof would require
avoiding the exceptional sets of potentially uncountably many *other*
reference fields. Nor is its null set necessarily countable for \(N>2\):
the symmetry-plane control below gives a whole circle of zeros.

The greatest-element reconstruction is a mathematical selection statement:
for any fixed unknown \(D\), one randomly sampled extra direction (with
a density) almost surely leaves \(D\) as the greatest compatible shape.
It is not an efficient algorithm or a guarantee that all compatible
shapes other than the greatest are absent.

**Worked:** the extra plane wave excludes all protruding candidates
simultaneously, at an arbitrary frequency in every dimension.
**What failed:** analyticity in several angular variables does not give
finitely many zeros, and information on the reference exterior does not
exclude a strict inward rival. `normal_probe.py` checks both the dipole
identity and an uncountable symmetry-induced exceptional set for a single
normal test.
