# Compress two soft patterns into one coherent illumination

Fix \(N\ge2,\ k>0\), a sound-soft reference \(D\), and two distinct
directions \(d_0,d_1\). Throughout, both reference and rivals are as in
the PDF: bounded open obstacles with \(C^2\) boundary and **connected
exterior** \(E_D=\mathbb R^N\setminus\bar D\). Suppose the two patterns **jointly** identify
\(D\) against all admissible soft rivals. Then for almost every complex
\(z\) (also for a residual set of \(z\)), **one** full pattern for the
single incident field
\[
                    e^{ikx\cdot d_0}+z e^{ikx\cdot d_1}
\]
already identifies \(D\) against all those rivals. There are such
direction pairs for *every* reference, with arbitrary \(d_0\), by
[the two-soft-waves result](two-soft-waves.md). There is no size or
topology restriction. The experiment uses two plane-wave components at
the same frequency, not one plane wave. The statement concerns one
unknown fixed reference, not a common good \(z\) for every possible \(D\).

Here and below the fields being continued are the *total* fields.

The obstacle fields for the two individual inputs are denoted by \(f_0,f_1\);
the reference field for that single illumination is \(f_0+z f_1\).
For a preselected false rival, excluding a bad scalar would be easy by
linearity. The issue is the uncountably many possible rivals and their
unknown domains of continuation.

## 1. Generic continuation of a pencil is simultaneous continuation

Starting beyond the reference, use finite chains of rational open balls
with overlapping consecutive balls. Allow any rational starting ball
lying in the known exterior far enough away; there are only countably
many such chains. Continuation means single real-analytic solutions on
each entire ball agreeing on overlaps. For any chain, if \(f_0+z f_1\)
continues along it at **two different** scalar values, then both \(f_i\)
continue along it: take linear combinations of the two continuations.
Thus exclude, for each chain, its unique exceptional value if exactly
one parameter continues. The union is countable. For any remaining
parameter, every chain along which its field continues carries *both*
individual fields, with unique germs along that particular chain.
Neither individual field can continue to the identically zero germ
on the last ball: the identity theorem backwards through the overlaps
would contradict its plane wave plus decaying field on the starting ball.
This does not assume that either reference field is globally single-valued
inside the obstacle or that they continue to the boundary of every rival.

## 2. Generic continued hypersurface zeros are common zeros

For each chain supporting both fields, on its last ball consider
\(q=-f_0/f_1\) where \(f_1\ne0\). Treat this real-analytic function as
a map to the **two-real-dimensional** plane. Exclude its critical values,
of Lebesgue measure zero by Sard's theorem. This set is also meagre:
exhaust its relatively closed critical set by countably many compact
pieces; each image is closed and null. Take the countable union over
chains. If a \(C^1\) hypersurface patch satisfies \(f_0+z f_1=0\)
for a remaining \(z\), then both fields vanish there. Indeed wherever
\(f_1\ne0\) on the patch the derivative of \(q\) kills its entire
tangent hyperplane and so has real rank at most one. This would make
\(z\) an excluded critical value.

## 3. A *single countable list* captures rivals across all good scalars

For every scalar \(z\) outside the two exceptional sets, consider **all**
obstacles \(D_z\) realizing the corresponding reference pattern. The
union over these \(z\) is at most countable. To see the stronger
across-parameter assertion, use the countable tight rational volume
witnesses of [the soft fiber proof](two-soft-waves.md); we show two
distinct obstacles anywhere in this union cannot fit the same witness.

Take \(D_z,D_w\) with good parameters (possibly equal), and a nonempty
comparison component \(\Omega\) in \(E_{D_w}\) after swapping as necessary.
Use the *physical* \(w\)-field for \(D_w\) on it. This vanishes already
on its own obstacle. At a boundary patch of \(\Omega\) in \(E_{D_w}\)
exposed to the unbounded common exterior of \(D_z,D_w\), take a small
rational ball contained in \(E_{D_w}\) covering the chosen point, inside
a single boundary chart of \(D_z\). Use a smaller local half-chart there
whose connected exterior side meets the chain overlap.
Reach that ball from infinity along a chain in the unbounded common
exterior, with just the last ball crossing the exposed patch. The
\(w\)-field continues along this chain because \(D_w\) realizes it
physically. By step 1 **both** reference germs continue there. On the
common exterior side the corresponding \(z\)-combination is the physical
field for \(D_z\), by uniqueness along *that same path* from infinity.
Thus its value on the exposed patch is zero, and by step 2 both
continued germs vanish there. In particular the physical \(w\)-field
vanishes there. Repeat locally for every exposed point. No continuation
through the hidden boundary of \(D_w\) has been assumed.

Consequently the nonzero \(w\)-field is a Dirichlet eigenfunction on
\(\Omega\) at \(k^2\), even though \(D_w,D_z\) were tested with
**different** illuminations. If it vanished in \(\Omega\), continuation
in the connected \(E_{D_w}\) would force zero at infinity, contradicting
the nondecaying sum of distinct incident exponentials there. If the two shapes
fit the same witness the discrepancy volume is less than the Faber-Krahn
threshold, a contradiction. Assign each realization its first fitting
witness. This proves the across-parameter countability.

Now take any other member \(D'\) of this *one countable list*. It can
match \(f_0+z f_1\) for at most one \(z\), because matching two different
weights would match both individual far fields, contrary to the joint
identification hypothesis. Remove those at most countably many additional
scalars. This proves the conclusion. More generally, without joint
injectivity, for a generic \(z\) its fiber at this reference equals
exactly the fiber of the two separately measured patterns.

## Check the two exceptional mechanisms separately

Even genuine free-space plane waves illustrate why a drawn circle of
scalars is not the plane. For \(f_0=e^{ix}, f_1=e^{iy}\) the ratio
\(-e^{i(x-y)}\) has rank one everywhere. Every \(|z|=1\) gives
noncommon *nodal lines* of the mixture; every \(|z|\ne1\) has none.
Hence it is invalid to infer from Sard that almost every *relative phase
at equal amplitudes* works. For a continuation control take instead
the 3D fields \(e^{ix}+\Phi\), \(e^{iy}+2\Phi\), \(\Phi=e^{ir}/r\).
Exactly \(z=-1/2\) cancels the source singularity of the mixture.
This is an analytic control, not a pair of physical obstacle solutions.
Both effects are checked independently in `pencil_control.py`.

**Worked:** simultaneous continuation, two-real-dimensional Sard
regularity and a local volume witness together reduce uncountably many
weighted experiments to a countable list of obstacles, without equating
data for *different* illuminations. **What failed:** a good complex
mixture is not a good single plane wave, and the exceptional set might
include \(z=0\) or all weights with a prescribed magnitude.
