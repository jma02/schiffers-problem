# Prescribe both directions; rotate the reference about the first

Fix \(N\ge3,\ k>0\) and **any prescribed pair** \(d_0,d_1\) with
\(d_1\notin\{\pm d_0\}\). For each fixed admissible sound-soft \(D\),
the rotated shape \(RD\) is identified **against every admissible
sound-soft competitor** by this same fixed pair for Haar-almost every
\(R\) in the rotation group fixing \(d_0\). The good rotations are
also residual in that group. There is no shape-class, size or frequency
restriction. This does not prove the assertion for a particular
orientation such as \(R=I\).

## Proof

In body coordinates the initial data are always those of the same
obstacle \(D\) and initial incidence \(d_0\). The
[countable-exception result](two-soft-waves.md) gives a countable set
\(E\subset S^{N-1}\) of bad second directions for the *entire* first fiber,
not just for a pair of rivals. Rotation covariance is
\[
       A_{RD}(\hat x,d)=A_D(R^{-1}\hat x,R^{-1}d).
\]
Thus any forbidden orientation is in the preimage of \(E\) under
\(R\mapsto R^{-1}d_1\). This map from \(SO(N-1)\) onto the latitude
\(\{d:d\cdot d_0=d_1\cdot d_0\}\cong S^{N-2}\) pushes Haar probability
to normalized surface measure there. For \(N\ge3\) this orbit has
positive dimension. The preimage of a point is a closed null set with
empty interior (a coset of a proper lower-dimensional stabilizer).
Taking the countable union proves the claim. In 3D, where the
latitude orbit is a circle and the stabilizer of \(d_1\) is trivial
in this group, there are **at most countably many bad azimuth angles**.

Translations of the entire identified reference preserve the conclusion:
if a competitor matched a translated shape, translating *both* back
multiplies their far fields by the same nonzero phases. Thus an unknown
location is not a hidden restriction. Small rotations suffice too:
every nonempty open arc or group neighborhood has positive Haar measure.
In particular, for these exact prescribed directions, references
globally distinguishable against all rivals are **dense** in each
\(C^2\) embedding chart (rotate the embedding itself). This is stronger
than injectivity merely *within* a dense class. For an axially invariant
reference about \(d_0\), \(RD=D\) for every group element, so not even
an exceptional orientation remains; see also [the two-type axial proof](axial-data.md).

## What the orbit argument requires

Measure-zero angular exceptions on the full direction sphere would
*not* be sufficient here: a whole prescribed latitude has zero spherical
measure. It matters that these particular exceptions are **countable**.
There is no positive-dimensional stabilizer orbit on \(S^1\), or for
\(d_1=\pm d_0\). A counterpart for arbitrary higher-dimensional hard
obstacles would require more than the null sets in [the hard probe
test](outer-recovery.md).

For an exact algebraic control take the reciprocal toy product in
[the operator experiment](operator-control.md), using bad axes
\(e_3\) and \((\sin\theta,0,\cos\theta)\). Rotate about \(e_3\) by
\(\phi\), keeping the two measurement directions fixed. The second
column's rightmost multiplication factor at \(t=0,L=1\) is
\[
   \sin^2\theta\,[1-(\cos^2\theta+\sin^2\theta\cos\phi)^2]
        =\sin^4\theta\,\phi^2+O(\phi^4).
\]
Here only the multiplier and reciprocity structure are being tested
on the 3D direction sphere, not an acoustic realization. At
\(\theta=\pi/3\), `normal_probe.py` checks the scaled values approach
0.5625. An arbitrarily small rotation can separate the columns without
providing a *linear* gap in the azimuth.

**Worked:** both waves can be prescribed in advance and held fixed,
with arbitrary competitors for a dense set of globally identifiable
references and for almost every azimuth of each fixed reference.
**What failed:** density, and probability one on each orientation orbit,
do not cover an arbitrary specified orientation. Antipodal measurements
give no azimuthal freedom at all.
