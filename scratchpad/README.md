# Problem 1: do finitely many incident plane waves identify the obstacle?

**Status: no general proof or counterexample.** The data are the *complex*
far field in all observation directions at one fixed \(k\), for each of the
specified incident directions separately. A finite set of incident
directions does not give an open set in the product of spheres, so the
analytic-continuation remark in the PDF does not give the answer.

**Current focus: sound-soft, one prescribed plane wave.** In every
dimension an [arbitrary fixed pocket has at most countably many
realizing incident directions](soft-pocket-direction-catalogue.md) over
all backgrounds; at an exact double eigenvalue at most **one oriented
direction** is possible over convex backgrounds. In the plane,
[univalent polynomial images of lemniscate lobes](soft-mapped-pocket-angular-type.md)
would require a returning measure with factorially decaying Fourier
coefficients in both directions. This excludes a [fixed analytic,
non-lemniscate doublet with positive cut capacity](soft-mapped-cassini-doublet.md).
No
[individual bounded rational lemniscate lobe](soft-lemniscate-pocket-growth.md)
at a regular level off infinity can be a planar pocket, even if
the other lobes are blocked by the actual obstacle. For a real
lemniscate *scatterer*, its [continuation atlas](soft-lemniscate-continuation.md)
restricts all matching rivals, not just nested ones. A [first-contact
test](soft-characteristic-first-contact.md) also distinguishes a planar
wall with no analytic arc from [every semialgebraic soft rival](soft-algebraic-wall-blockers.md).
A fixed analytic planar pocket must have [a positive-capacity obstruction
to Schwarz reflection](soft-pocket-schwarz-capacity.md). This excludes
[quadrature domains and isolated essential reflection singularities](soft-pocket-schwarz-examples.md)
at all frequencies. [Keeping several reflection branches](soft-pocket-lemniscate.md)
also excludes connected rational lemniscates that pass the single-valued
test. There is a [same-column far-field consequence](soft-one-column-antipodal-gap.md).
On the [planar exact double-resonance locus](soft-pocket-resonance-locus.md),
impossible pocket geometries are dense, even keeping inner walls fixed.
The [escape-path criterion](soft-pocket-shadow.md) handles attached
as well as detached pockets and needs no shape bound on the background.
Density does not rule out the limiting geometry. A hypothetical
discrepancy cannot be [a solid ellipsoid or a confocal shell](soft-confocal-pocket-operator.md)
in any dimension, even if it touches the physical obstacle. Two tests
on a general proposed pocket use [only interior modes](soft-pocket-angular-rank.md)
or, for a smooth sphere-parametrised wall, [only their normal derivatives](soft-pocket-trace-rigidity.md).
The earlier [pocket-mode test](soft-pocket-outgoing-completion.md) uses a single
real mode at an exact double Dirichlet eigenvalue to determine the
missing outgoing quadrature when its standing-wave continuation is
known. It excludes some detached pockets even after imposing exact
lossless energy balance. It does not settle unrestricted uniqueness.

**One-wave uniqueness for generic references:** fix any single \(k,d\)
in advance. In every dimension \(N\ge2\), a residual set of nonempty
shapes is determined against **every** admissible competitor, for
[Dirichlet](single-soft-generic.md) and [Neumann](single-hard-generic.md).
Even the constant type (soft or hard) need not be supplied. This holds
in the \(C^2\) and the smooth embedding topologies. It is genericity of
the **reference**, not a restriction on the competitor or a uniqueness
theorem for every reference. No second illumination or derivative is
measured.

**Results for a fixed reference, not a generic shape:** almost every
single incidence [detects precisely which physical boundary points
admit analytic continuation](incidence-continuation.md), for either
condition. For a fixed hard obstacle, \(N\) generically chosen directions
[preserve every boundary component with even one nonanalytic point](hard-components.md).
If each component has such a point, those \(N\) waves identify the
obstacle against every hard rival, without a size bound.

**Prescribed sequences for sound-hard obstacles:** fix the directions
in advance, dense in an open angular aperture (in 2D any infinite
sequence of distinct directions suffices). At every fixed reference
and \(k>0\), [some finite prefix excludes every protruding rival](hard-positive-trace.md).
It identifies the reference if every boundary component has a nonanalytic
point. Regardless of the reference shape, a finite prefix also excludes
[every distinct convex rival](hard-inward-resolvent.md). A hypothetical
sequence of distinct rivals matching longer and longer prefixes must
have reach tending to zero and unbounded near-field amplification at the
measured frequency. No universal prefix length follows.

The [many-channel test](hard-many-return-channels.md) strengthens this:
even after discarding any fixed number of large responses, the remaining
gain must diverge, for sources in a fixed free collar rather than inside
hidden chambers. In the plane each fixed-index gain must grow at least
exponentially in the number of distinct matched directions.

**One prescribed sound-soft wave, no shape restriction:** every attainable
pattern has [only finitely many possible obstacles](finite-soft-fiber.md)
at the given \(k,d\), in any dimension. For each such first pattern only
**finitely many** second directions fail to separate the entire list.
The proof does not show that the list has only one member or that one
pair of directions works for every possible pattern.

**Probability versus a prescribed design (sound-soft):**

| Quantifiers | What the bound means |
| --- | --- |
| One fixed \(k,d\); every attainable first pattern \(A\) | Its fiber is **finite**, not known to be a singleton. There is no universal numerical fiber-size bound here. |
| Fix \(A\), then draw one further direction with an absolutely continuous law | **Two waves total** identify every member of that fiber with probability one: its set of bad second directions is finite. The exceptional set depends on \(A\). |
| Fix any infinite sequence of distinct directions in advance; then fix \(D\) | Some finite prefix identifies \(D\). The proof does not bound that length uniformly over all \(D\). |
| One fixed \(k,d\) and a 3D reference satisfying [the capacity bound](capacity-control.md) or [the dilute-array bound](cluster-enclosure.md) | **One wave**, no probability qualifier and no restriction on any admissible **soft rival**. These hypotheses on the reference are not necessary conditions for uniqueness. |

The residual-reference result is category-theoretic, not a probability-one
statement about random shapes. The hard-obstacle results have their own
quantifiers; a two-wave bound for all fixed first data in every dimension
is not being claimed for them.

**With the directions prescribed in advance:** in \(N\ge3\), *any two
nonparallel directions* identify a [residual set of sound-soft
references against every admissible rival](global-generic.md). This is
genericity in shape, not a guarantee for a possibly exceptional reference.
For the original *single* plane wave, either boundary condition, every
hypothetical discrepancy must contain a [loop of nonzero phase
winding](phase-obstruction.md) at the specified frequency.

**Finite measurements at any frequency:** for planar sound-hard data,
[all but countably many second directions distinguish every realization
of the first pattern](two-hard-waves-2d.md). An independent
[volume-witness proof](two-soft-waves.md) gives countability for
sound-soft data before the stronger finiteness result above. These are
exact-data measurement counts, not assertions for an arbitrary fixed last
direction, and do not imply uniqueness from that first wave alone.

**A necessary condition on every one-wave counterexample:** for either
boundary condition in any dimension, a collision must split
[to first order when the frequency changes](frequency-crossing.md).
Knowing the pattern *and its frequency derivative* would give uniqueness;
the derivative is not part of Problem 1.

**A prescribed one-wave result at an analytic reference:** in 3D a hard
ball with \(0<ka\le1\) [is uniquely identified against all hard and
soft rivals](hard-sphere-equator.md), even strictly inward rivals with
no core assumption. A separate [multipole obstruction](finite-multipoles.md)
shows that *every* nonempty sound-soft obstacle, in odd dimension at
any frequency, scatters a plane wave in infinitely many angular degrees.

**A finite-data distinction:** for every fixed sound-soft obstacle, *some*
finite prefix of any sequence of distinct incidences identifies it against
all admissible obstacles. The first pattern bounds the size of every
competitor; the resulting number of waves depends on that pattern, not just
on \(k\). This does not answer the question for an \(m\) fixed in advance.
In 3D there is also an explicit one-pattern certificate. For example, at
\(ka=1\) the data of a soft ball of radius \(a\) identify it even against
arbitrary nonspherical competitors of unknown size. [Proof and certificate](first-pattern.md)

**Further progress:** one plane wave distinguishes all single planar
ellipses (including disks), with unknown foci, at every frequency and
incidence. Separately, one Neumann pattern gives a size bound on arbitrary
competitors, but shrinking that bound does *not* rule out a multiple
Neumann eigenvalue. Testing the actual wave instead gives
[one-sided containment for any fixed 3D hard reference at low frequency](low-frequency.md),
and first gave a [hard-ball test with an inner core](hard-ball.md).
Experiment 33 removes that core entirely throughout \(0<ka\le1\).

## What the arguments establish

| Extra information about the candidates | Conclusion |
| --- | --- |
| The reference is a body of revolution in \(N\ge3\); rival arbitrary | One axial wave detects the symmetry; one nonparallel wave completes identification. For a ball any two nonparallel waves work, at any size. [Axial data](axial-data.md) |
| Hard reference in any \(N\), no shape prior | After \(N-1\) independent waves, one more generic direction excludes *all protruding* rivals. In 3D, [nonaxial first-pattern intensity](frobenius-data.md) reduces the count to two. [One-sided result](outer-recovery.md) |
| Both are single planar ellipses, not necessarily confocal | One wave suffices at any \(k\); even Dirichlet versus Neumann can be distinguished. [Foci and confocal shells](ellipses.md) |
| The reference is a 3D hard ball, \(0<ka\le1\); rival arbitrary, type unknown | One prescribed wave identifies the ball and its type. [Equatorial disk and sphere flows](hard-sphere-equator.md) |
| 3D soft reference with \(k\,\operatorname{cap}(\bar D)/(4\pi)\le1/6\); rival arbitrary soft | One prescribed wave suffices with no diameter bound, even on the reference. [Capacity proof](capacity-control.md) |
| 3D soft reference in sufficiently dilute balls of radii \(a\), \(ka\le1/10\); rival arbitrary soft | One prescribed wave suffices with no total capacity or component-count restriction. [Coupled estimate](cluster-enclosure.md) |
| A known regular \(p\)-parameter shape family | Almost every preselected \(2p+1\) incidence/observation pairs distinguish the entire family, for either condition. Not every prescribed list. [Dimension argument](finite-models.md) |
| Both boundaries have no relatively open real-analytic patch, \(N=2,3\) | One plane wave suffices, Dirichlet or Neumann, at any \(k\). [Exposed-boundary argument](exposed-patch.md) |
| Both are bodies of revolution about the same axis in 3D | One non-axial plane wave suffices, Dirichlet or Neumann, at any \(k\). Even one discrepancy component with this symmetry is impossible under data equality. [Angular-energy argument](angular-obstruction.md) |
| Sound-soft, both inside a common ball \(B_R\) | A sufficient finite-data condition is \(k^2<\lambda_{r+1}(B_R)\), where \(r\) counts independent real fields. For one wave in 3D this recovers \(kR<4.493409\ldots\). [Multiplicity argument and antipodal caveat](finite-waves.md) |

These are partial results, not claims of novelty. The notes give derivations
and relevant earlier work. In particular the 3D sound-soft common-axis and
small-ball conclusions are known. The exposed-boundary argument uses the
outgoing wave to extract a second real tangent direction from one complex
Neumann measurement in 3D.

## Reproduce the experiments

Run from the workspace root:

- Experiments 1-4: `python3 -I scratchpad/experiment.py` (standard library, \(k=1\)).
- Experiments 5-6: `python3 -I scratchpad/ellipse_experiment.py` in an environment with NumPy and SciPy (tested with Python 3.10, `numpy==2.2.6`, `scipy==1.15.3`).
- Experiments 7-8: `python3 -B scratchpad/hard_support.py` (standard library).
- Experiment 9 is exact algebra; no numerical solver is used.
- Experiment 10: `python3 -I scratchpad/ball_compatibility.py` (same NumPy/SciPy environment as 5-6).
- Experiments 11-14: `python3 -I scratchpad/wall_diagnostics.py` for the quantifier, parallel-line and winding controls (same environment); the compactness arguments are analytic.
- Experiments 15-17 use proof and exact geometric controls rather than numerical sampling.
- Experiment 18: `python3 -B scratchpad/radial_crossing.py` (standard library). Experiment 19 is a category argument. Experiment 20: `python3 -I scratchpad/operator_control.py` (NumPy).
- Experiment 21: `python3 -I scratchpad/axial_trace.py` (NumPy/SciPy). Experiments 22-23: `python3 -B scratchpad/normal_probe.py` (standard library).
- Experiment 24: `python3 -I scratchpad/bracket_probe.py` (NumPy). Experiment 25 uses a compactness argument and exact counterexamples to the wrong compactness assumption.
- Experiment 26: `python3 -I scratchpad/phase_current.py` and `python3 -I scratchpad/hard_ball_phase.py` (standard library, including a rational certificate).
- Experiment 27: `python3 -I scratchpad/pencil_control.py` (standard library).
- Experiment 28: `python3 -I scratchpad/soft_chamber_control.py` (standard library). The checks exercise an exact multi-plane-wave control and the finite-hull argument; finiteness for one plane wave is proved separately.
- Experiment 29: `python3 -I scratchpad/shape_wall_control.py` (NumPy/SciPy). This compares mixed shape derivatives with independent deformed-disk solves and tests the subleading planar kernel term.
- Experiment 30: `python3 -I scratchpad/hard_jet_control.py` (NumPy/SciPy). Tests real control of the compatible second-order field derivatives and compares disjoint Neumann shape variations with direct solves.
- Experiments 31-32: `python3 -I scratchpad/incidence_barriers.py` (NumPy/SciPy). Compares fixed and moving source singularities and tests tangential rank on an actual hard sphere.
- Experiment 33: `python3 -I scratchpad/sphere_equator.py` (standard library, exact rational certificate) and `python3 -I scratchpad/sphere_equator_check.py` (independent NumPy/SciPy check).
- Experiment 34: `python3 -I scratchpad/multipole_obstruction.py` (NumPy/SciPy). Tests angular truncation on a soft wall and the two independent hard-monopole constraints.
- Experiments 35-36: `python3 -I scratchpad/capacity_control.py` (NumPy/SciPy). Compares static and dynamic layer potentials and solves a coupled scattering test for a dilute cloud.
- Experiments 37-38: `python3 -I scratchpad/hard_trace_control.py` (NumPy/SciPy). Tests a synthesized Neumann trace, a divided gradient frame, thin resonant annuli and the approaching Green-function pole.
- Many-channel test: `python3 -I scratchpad/wall_dipole_control.py` (NumPy/SciPy). Checks wall-dipole flux, reciprocity, exact angular cancellations and the cost of converting far to near fields.
- Soft pocket test: `python3 -I scratchpad/soft_pocket_completion.py` (NumPy/SciPy). Checks optical normalization on a physical disk, local versus exterior incoming coefficients, a tuned doublet and a nonsymmetric wall variation.
- Soft angular tests: `python3 -I scratchpad/soft_confocal_control.py` (NumPy/SciPy). Checks the conormal trace kernel defect, physical rotation jets and two confocal triaxial walls for one coherent illumination.
- Soft conormal/copy tests: `python3 -I scratchpad/soft_relabel_control.py` (NumPy/SciPy). Compares charts for the same resonant wall and checks rigid-copy far fields and shift multiplicities.
- Soft pocket-edge test: `python3 -I scratchpad/soft_pocket_edge_control.py` (NumPy/SciPy). Checks three independent eigenvalue controls against a pullback Ritz solve and tests a two-sided singular chart of a genuine disk.
- Soft Schwarz-capacity test: `python3 -I scratchpad/soft_schwarz_capacity_control.py` (NumPy/SciPy). Checks atomic growth, Hankel winding, reflected strip area, Cassini branching, the antipodal gap and a coherent periodic doublet.
- Soft contact and transport tests: `python3 -I scratchpad/soft_first_contact_control.py` (NumPy/SciPy). Checks the missing characteristic edge, noncommuting cubic root permutations, exact anchor-shift order, tail row sizes, a boundary-root cone and a fractional wall germ.
- Soft mapped-pocket tests: `python3 -I scratchpad/soft_mapped_pocket_control.py` (NumPy/SciPy). Checks dipole splitting in two parity pencils, Schwarz monodromy, the two-stage characteristic inverse and the angular tail tests.

Floating-point results are diagnostics. The conditional proofs do not depend on them.

### 1. Deliberately manufacture a resonance

For a sphere of radius \(a\), the outgoing partial-wave coefficient is
\(c_\ell(a)=-Bj_\ell(a)/(Bj_\ell(a)+iBy_\ell(a))\), where \(B\) is the
value or radial derivative and \(j_\ell,y_\ell\) are spherical Bessel
functions. Fix \(a=2\) and pick \(b\in(5,6)\) by requiring
\[
 Bj_1(a)By_1(b)-By_1(a)Bj_1(b)=0.
\]
At the exact root, the shell \(a<|x|<b\) supports an eigenfunction at
eigenvalue **one** for each of the three degree-one spherical harmonics:
use the radial factor \(By_1(a)j_1(r)-Bj_1(a)y_1(r)\). The two spheres thus
have the **same nonzero** scattered field for the same regular dipole
illumination \(j_1(r)Y_1^1(\hat x)\). Even this complex illumination can
have independent real and imaginary parts. But it is **not a plane wave**.

| \(B\) | Outer radius \(b\) | Matched dipole gap \(\lvert\Delta c_1\rvert\) | \(\lvert\Delta c_6\rvert\) | Plane-wave RMS gap, degrees 0-14 |
| --- | ---: | ---: | ---: | ---: |
| Dirichlet | 5.422885139856 | < \(2\cdot10^{-15}\) | 0.169678 | 4.209625 |
| Neumann | 5.903724186025 | < \(2\cdot10^{-15}\) | 0.286533 | 3.288236 |

For plane incidence the far-field difference is
\(-i\sum_\ell(2\ell+1)\Delta c_\ell P_\ell(\hat x\cdot d)\). Orthogonality
makes the RMS squared, with observation directions averaged over the
sphere, \(\sum_\ell(2\ell+1)|\Delta c_\ell|^2\). Thus the truncated RMS
is a lower bound in exact arithmetic; the missing degrees cannot cancel
the discrepancy. Spherical degree and azimuthal order are not the same:
for an axis perpendicular to \(d\), the degree-six term has a nonzero
order-six component, and \(6>b\) in both examples.

**Worked:** constructed an exact ambiguity for a dipole. **What failed:**
the plane wave also excites the unmatched degrees; the ambiguity does not transfer.

### 2. Try the angular proof on a slightly nonround obstacle

Take the *entire* real Helmholtz solution in spherical coordinates
\[
 w(r,\theta,\phi)=j_0(r)+\epsilon j_5(r)\sin^5\theta\cos(5\phi).
\]
The angular factor is a degree-five spherical harmonic. For small
\(\epsilon\) the simple radial zero at \(\pi\) deforms to a smooth closed
Dirichlet surface. For the tested \(\epsilon=0.2\), the zero lies between
3 and 3.3 on every ray: on that interval \(j_0'<-0.25\), and the alternating
Bessel series gives \(|j_5|<0.038,\ |j_5'|<0.074\). The perturbed scalar
therefore changes sign and remains strictly decreasing across the interval.

At the equator, \(\phi=0\), the zero is at \(r=3.154386059\); the full
trace is below \(2\cdot10^{-15}\) in magnitude, but its zero-order
azimuthal projection \(P_0w=j_0(r)\) is about **-0.00405564** there.
The order-five modes really are present despite \(5>3.3\). Even when a
field extends across the entire discrepancy, projecting it need not
preserve the Dirichlet condition. This falsifies a proposed step in the
general proof, **not** the uniqueness conjecture.

**Worked:** a small analytic deformation tests the disputed projection
step directly. **What failed:** even the zero angular mode lost the
boundary condition; the rotational proof cannot just be perturbed.

### 3. Check the mechanism supplying two Neumann gradients

Use the hard sphere of radius 2 and observe along \(\omega\perp d\). Compute
the gradient of the full plane-plus-scattered field by spherical Hankel
recurrence, not by substituting the leading far-field term. Set
\(Z=\nabla u/(i e^{ix\cdot d})\) and take the two components in the ordered
basis \((d,\omega)\). Choose radii so that the leading scattered term in
\(Z\) is imaginary. The [rank argument](exposed-patch.md) predicts
\(r\det(\Re Z,\Im Z)\to |u_\infty(\omega,d)|=1.062390854\ldots\).

| \(r\) | 17.796 | 187.442 | 1883.902 |
| --- | ---: | ---: | ---: |
| Scaled determinant | 1.008466 | 1.057913 | 1.061951 |

The script checks the Bessel Wronskian independently of the scattering
matches and repeats the gradient calculation with degree cutoffs 18 and 24.

**Worked:** the outgoing/incident interference supplies a second real
gradient direction. **What failed:** independence of the two real *fields*
alone does not imply this rank, and rank somewhere does not exclude a
closed analytic boundary elsewhere.

### 4. Can a single pattern certify uniqueness against arbitrary competitors?

For data generated by a soft sphere, evaluate the [enclosure test](first-pattern.md)
at \(R=4\). If the weighted harmonic norm \(L_A(4)\le1\), every candidate
fits in that ball and the one-wave multiplicity bound applies.

| Generating radius \(a\) | Sum, degrees 0-14 | Omitted tail bound (rounded up) | Test |
| --- | ---: | ---: | --- |
| 1.0 | 0.400017 | \(4.2\cdot10^{-17}\) | Pass |
| 1.5 | 0.779569 | \(2.8\cdot10^{-14}\) | Pass |
| 2.0 | 1.293631 | \(2.9\cdot10^{-12}\) | Inconclusive |

The tail bound is analytic; the displayed partial sums are floating point.
The \(ka=1\) example also has an entirely analytic proof. A failed test is
not evidence of a second obstacle.

**Worked:** the test passes with room to spare at radii 1 and 1.5.
**What failed:** at radius 2 the low modes alone exceed the threshold at
\(R=4\); increasing the cutoff cannot rescue that particular certificate.

### 5. Can the continued field distinguish two different focal pairs?

Use a noncircular ellipse at \(kc=5\) (focal half-distance \(c\)), level
\(t=0.55\), incidence angle 0.37 radians from its major axis. Its semimajor
axis already exceeds the 2D one-wave small-ball cutoff in wavenumber units.
Follow the local inverse elliptic coordinates on loops around either focus
or both. Evaluate the *scattered field* at the resulting lifts by continuing
its separated radial ODEs. This tests sheet dependence, not blind recovery
from a noisy far field. See [why the continuation exists](ellipses.md).

| Boundary | Change around \(+c\) | Change around \(-c\) | Change around both |
| --- | ---: | ---: | ---: |
| Dirichlet | 9.126197 | 10.963218 | 0 |
| Neumann | 14.527226 | 10.693363 | 0 |

**Worked:** the two lifts give different field values, stable between
orders 32 and 40. Two turns return to the initial lift; this is a control
on path tracking, not independent evidence for identifiability.
**What failed:** order 24 gave a physical boundary residual near \(10^{-14}\)
but missed a continued value difference by \(1.7\cdot10^{-4}\). Refining
the continuation itself mattered. We also used the radial Wronskian to
normalise the small first-kind solution rather than divide two inaccurate
high-order values.

### 6. Can a second ellipse with the *same* foci mimic the first?

For the same inner ellipse, tune the outer confocal level until the
even order-one Mathieu mode satisfies the outer condition too. Evaluate
the entire inner solution's trace on this candidate boundary; for
Neumann use \(\partial_t u\), a positive metric factor times the unit
normal derivative. The norms use uniform elliptic angle, not arclength.

| Boundary | Outer level | Matched mode residual | Order-eight residual | Full angular RMS (order 40) |
| --- | ---: | ---: | ---: | ---: |
| Dirichlet | 1.0926344123 | < \(10^{-14}\) | 0.320174 | 1.004814 |
| Neumann | 1.0968765446 | < \(10^{-14}\) | 1.348999 | 4.915223 |

**Worked:** we deliberately matched a separated channel in a genuinely
nonround shell. **What failed:** the high angular modes of a plane wave
cannot all satisfy both boundary conditions. The shell energy proof,
rather than the observed mismatch, rules out *every* second level.

### 7. Switch approaches: does one hard pattern bound arbitrary competitors?

Use the gradient of the scattered field on the outside of a ball. Test
supporting planes whose normals are tilted towards either \(d\) or \(-d\).
For hard sphere data at \(ka=2,\ k=1\), the [gradient majorant](hard-support.md)
is 1.07249 at \(R=4\) (fails), 0.72593 at \(R=5\) (outer bound 7.270),
and 0.54681 at \(R=6\) (outer bound 7.167, rounded up). The degree tail
bounds in the latter two tests are below \(6\cdot10^{-9}\).

**Worked:** tilted supporting planes bound transverse extent even from
one wave, with no convexity assumption on a rival. **What failed:** the
two axial planes give only a slab, and even the improved ball is an
enclosure, not an identification.

### 8. Stress-test a Neumann small-ball uniqueness shortcut

Put an analytic three-lobed strictly convex obstacle inside a disk; the
annulus has three narrow necks. A trial field whose phase changes in the
necks has small Neumann Rayleigh quotient \(Q\). Conjugate rotational
characters guarantee a genuine eigenvalue of real multiplicity at least
two below or at \(Q\). [Construction and scaling proof](hard-support.md)

| Minimum gap | \(10^{-4}\) | \(10^{-6}\) | \(10^{-8}\) | \(10^{-10}\) |
| --- | ---: | ---: | ---: | ---: |
| Trial \(Q\) | 0.1596763 | 0.0159979 | 0.0015998 | 0.0001600 |

**Worked:** rescaling by the *actual* eigenvalue gives an arbitrarily
small nested convex pair with a multiple eigenvalue exactly at the
prescribed \(k^2\). **What failed:** size plus multiplicity cannot prove
Neumann uniqueness. The trial quotient is not the actual eigenvalue, and
the construction does not match exterior plane-wave data.

### 9. Switch to generic measurements in finite shape models

Count the dimension of the collision set over *both* shape parameters
and all measured angle pairs. The [result and exact toy test](finite-models.md)
apply the \(2p+1\) experiment bound. For instance, arbitrary positive
planar radial profiles with Fourier degree at most \(L\) need at most
\(4L+3\) generic waves for either boundary condition.

**Worked:** the exceptional lists have measure zero even after accounting
for all pairs in the fixed model. **What failed:** pairwise measure-zero
reasoning alone does not do this; an explicit one-parameter polynomial
toy model has an open set of bad two-sample lists. There is no fixed
finite parameter bound for the whole class in the PDF.

### 10. Return to the necked gap: does the *actual* Neumann field fit?

Every matching gap has zero volume mean for the total field. For hard
3D ball data at \(ka\le0.1\), the [continuation bound](hard-ball.md) instead
gives \(\Re u>0.0435\) throughout the relevant slab outside the half-radius
core. Thus no rival can protrude outside the ball, and a rival containing
that core must coincide with the ball. This excludes the tiny 3D necked
examples of experiment 8 despite their exact spectral resonance.

As a direct check, integrate the continued hard-sphere field over a sphere
minus a triaxial ellipsoid of relative semiaxes \(0.90,0.75,0.60\), with
incidence oblique to all three axes. At \(ka=0.1\), increasing the harmonic
cutoff from 6 to 12 and refining the volume quadrature gives means
\(0.9946631082-0.0003296567i\) and \(0.9946631081-0.0003296567i\).

**Worked:** zero mean tests exterior-wave compatibility and eliminates
rivals that the eigenvalue test could not. The same sign method gives
outer containment for arbitrary fixed 3D hard references at sufficiently
small \(k\) by a static-layer estimate. **What failed:** positivity of an
exterior field gives only one direction of containment. Even for the ball,
the proved continuation bound is not uniform down to the center.

### 11. Count candidates *after* the first soft pattern

Surround each candidate by rational inner and outer approximations with
less than one Dirichlet wavelength-volume between them (the exact
Faber-Krahn threshold is in [the note](two-soft-waves.md)). No two
realizations fit the same witness. There are countably many witnesses,
and each fixed false pair has only finitely many bad incidence directions.

**Worked:** all but countably many second directions separate all
realizations simultaneously, independently of size or topology. **What
failed:** a reciprocal analytic two-candidate toy fiber gives a different
bad second direction for each first pattern; a single preassigned list
does not follow by interchanging the quantifiers.

### 12. Collapse a planar Neumann discrepancy to its boundary

Two close boundaries enclose strips. Normalizing their absolute width
by the total gap volume produces a positive boundary measure rather than
the zero function. The limiting tangential flux equations constrain all
measured traces to a common second-order ODE wherever the density persists.
[Strip calculation](planar-strips.md)

**Worked:** with two incidences, any non-isolation by this mechanism must
concentrate at finitely many common critical zeros of the traces. **What
failed:** an atom at such a zero satisfies the limiting equations. Bounds
in units of gap volume alone do not exclude it.

### 13. Replace the uncertain strip by the fixed exterior field

A nearby protruding arc must either leave the true boundary or go
around an entire component. At a departure point a vanishing real field
has a leading even harmonic polynomial of bounded order; its crossing
angles cannot tend to zero and a distinct tangent branch cannot depart.
For an entire floating arc, rescale its height to one. Two independent
incidences supply a nontrivial real combination with a critical zero on
the wall; its limiting polynomial cannot have zero normal derivative on
both parallel lines. [Boundary proof and countable-fiber argument](three-hard-waves.md)

**Worked:** local *outer* exclusion suffices: area is a strict local
maximum at each realization relative to its fiber, hence there are at
most countably many realizations. **What failed:** a test only at the
center of the second line misses odd orders. For the exact order-three
Bessel field at height 0.01, the scaled derivative is zero there but
reaches 8.40 elsewhere on the line; the relative error against the
leading polynomial over the test points is \(2.07\cdot10^{-5}\).

### 14. Reduce the planar hard argument to one initial wave?

For one complex trace the two real components can have nonzero Wronskian
everywhere. A surviving outer layer then requires a positive common
weight for their tangential ODE and nonzero phase winding around that
boundary component. [Proof and limitation](hard-wall-2d.md)

**Worked:** the physical hard disk at \(ka=8.2\) has sign changes in
its Wronskian (computed range \([-22.62,22.62]\)); that winding
alternative does not occur here. **What failed:** the leading weighted
ODE is not sufficient for accumulation. A tuned *vortex*, not a plane
wave, has winding two and satisfies the exact limiting ODE on the unit
circle; its next hard circle is at 3.13297, not arbitrarily close.
Its field-value Jacobian off the wall is nonzero at second order:
\(J(1+h)/h^2\) tends to \(-8\). No zero-winding theorem for arbitrary
plane-wave hard obstacles was established.

### 15. Count planar hard alternatives without excluding winding

Mark a reference boundary component if its wave extends analytically
through some patch. The planar departure result from experiment 13 still
applies to a single complex wave. On a marked component the determinant
of its two real gradients is analytic across one patch; off the boundary
it is not identically zero, by outgoing interference. On a suitable
fixed normal its zero is isolated. An unmarked component cannot acquire
an outward arc from a rival with the same mark: that arc itself would
extend the rival's field. [Marking and countability proof](two-hard-waves-2d.md)

**Worked:** within each component-mark stratum no sufficiently close
realization protrudes, so each realization is a strict local maximum of
area there. Second countability counts them all. The third wave of
experiment 13 can therefore be dropped. **What failed:** neither the
marks nor the exceptional second directions can be read off stably by
this proof. The method counts possibilities; it does not show the first
pattern already has just one realization.

### 16. Put all rivals of one soft pattern inside a finite envelope

Grow the filled union of a list of matching obstacles, adding another
one only when it protrudes. Every increment contains a Dirichlet
discrepancy at eigenvalue \(k^2\), so consumes at least \(v_k\) of volume.
The first-pattern enclosure makes the process finite.
[Proof and slitted-annulus control](finite-envelope.md)

**Worked:** some bounded-length finite list already generates the
outer envelope of *all* realizations, and strictly nested chains have
bounded length. **What failed:** infinitely many geometries can have the
same two-member filled hull. A narrow window closing can add a large
cavity to the hull; this is not a packing bound on all obstacles.

### 17. Try to generalize planar hard countability without angles

With \(N\) independent incident waves in \(N\) dimensions the determinant
of suitable normalized real gradients is nonzero at infinity; it vanishes
on any exposed hard wall. Continuation along rational-ball chains and
regular zero patches of derivatives produce a countable set of probes.
[Probe-cover attempt](probe-cover.md)

**Worked:** outward alternatives are detected by a common countable
collection of realizations carrying exposed patches. **What failed:**
the patch belongs to the *other* obstacle and does not generally specify
its entire boundary. In \(N>2\), a plane wave propagating along the
intersection of two planes also defeats the planar small-angle test at
arbitrary crossing angles. Neither argument counts the unrestricted
higher-dimensional hard fiber.

### 18. Differentiate a hypothetical exact collision

If the full far-field difference and its frequency derivative both
vanished, the discrepancy would contain \(u\ne0\) and \(v\) with the
same homogeneous boundary condition, satisfying
\((-\Delta-k^2)u=0,\ (-\Delta-k^2)v=2ku\). Testing each equation
against the other gives \(2k\int|u|^2=0\), even for a rough hard gap.
Outside an enclosing sphere it is the *difference* that has zero
zeroth-order field, so its derivative there is genuinely outgoing.
[Proof and controlled resonance test](frequency-crossing.md).
For nested rivals one [scalar slope functional](nested-delays.md)
even has a strict sign.

**Worked:** the dipole matches from experiment 1 split linearly,
with coefficient-slope magnitudes 3.644546 (soft) and 4.746691 (hard).
Independent volume quadrature and boundary differences agree to better
than \(4\cdot10^{-8}\). **What failed:** differentiating along the sphere
of incident directions does *not* give the volume source \(2ku\).
Neither the slope nor the sign is extracted from the one-frequency data.

### 19. Keep a single incidence prescribed; vary only shapes

In any \(C^2\) embedding neighborhood, having a Lipschitz Hessian on
some graph disk is a countable union of nowhere dense conditions.
Consequently an obstacle with no analytic patch is typical in the
sense of Baire category. At equal data every such candidate must be
contained in *all* its rivals: an outward patch would have to contain
an analytic subpatch. [Residual shape result and precise scope](prescribed-generic.md)

**Worked:** the same prescribed wave distinguishes every two members of
a residual infinite-dimensional shape class (soft in all dimensions,
hard in 2D and 3D). **What failed:** this does not exclude a larger
exceptional rival for a typical reference. Projecting a meagre set of
pairs onto one factor may give the entire factor.

### 20. Test whether energy conservation forces angular propagation

Construct two *abstract*, unitary, reciprocal scattering operators
with analytic kernels, the same nonzero columns on any prescribed finite
list, an infinite-rank difference, and simple radial splitting there.
Their difference can vanish to arbitrarily high angular order on that
list. The common square-integrable nullspace of the **difference** has
dimension one, independent of how many measured Dirac columns agree.
[Continuum construction](operator-control.md)

**Worked:** on 72- and 144-point circle grids the matched column gaps
were below \(2\cdot10^{-16}\) in kernel normalization; other columns
differ by 0.1373, and all three tested radial slopes were nonzero.
**What failed:** unitarity, reciprocity and the proved radial behavior
alone do not disallow a finite angular collision. The toy operators
do not realize homogeneous boundary conditions on actual obstacles.

### 21. Can a first pattern enforce rotational symmetry on an arbitrary rival?

An axially invariant pattern for an axial incidence forces the reference
field in the connected exterior to be axially invariant. A transverse
boundary patch projects openly onto the meridian plane. In the hard case
the two real meridian gradients span that plane on a dense part of such a
patch; its normal would have to be entirely azimuthal. This would propagate
a straight line along the bounded boundary. [Proof and two-wave conclusion](axial-data.md)

**Worked:** an axial plus a nonparallel wave identifies a body of revolution
against *arbitrary* rivals at any size or frequency. **What failed:** at
one point of a deformed radius-7 sphere the reference normal residual
is below \(2\cdot10^{-15}\) although the test normal's azimuthal component
is 0.196. Nearby it is 0.106. Transversality must be tested on a patch.

### 22. Defeat countably many hard wall patches without counting obstacles

After \(N-1\) independent incidences an exterior analytic determinant
detects every exposed Neumann patch. A generic additional incidence
invalidates one point-normal test in each patch simultaneously: the
corresponding dipole Green function cannot have identically zero far
field. [Greatest-element proof and quantifiers](outer-recovery.md)

**Worked:** against any fixed reference all matching hard rivals must be
contained in it. In the sphere control the scaled finite-distance dipole
agrees with the plane-wave derivative to \(5.51\cdot10^{-4}\) at radius
10000, down from 0.0536 at 100. **What failed:** a full great circle of
incidences still passes one symmetry-plane normal test, and a strictly
inward rival has no patch in the reference exterior to test.

### 23. Hold both soft directions fixed and rotate the reference

The exceptions for the second wave after the first soft datum are
*countable*, not just null. In \(N\ge3\) a nonparallel prescribed direction
has a positive-dimensional orbit under rotations fixing the first.
[Orbit argument](prescribed-azimuth.md)

**Worked:** for almost every such orientation, including orientations
arbitrarily close to the given one, the fixed pair identifies the shape
against every rival. **What failed:** an exceptional orientation can still
be the one supplied. In the exact azimuth toy at angle \(\pi/3\) the gap
is quadratic in the rotation, with coefficient 0.5625, not linear.

### 24. Can the 3D Lie bracket be detected from one measurement?

For the normalized real gradients \(X,Y\), the first surviving coefficient
of \(\det(X,Y,[X,Y])\) at infinity is proportional to the azimuthal
derivative of the *intensity* \(|A|^2\). Thus one pattern satisfying this
data test, plus one generic extra wave, excludes all protruding hard
rivals. [Formula, derivation and controls](frobenius-data.md)

**Worked:** on two separated hard spheres the refined boundary fit gave
a predicted limit of \(-0.00064257\); independently differentiating the
field gave \(-0.00064395\) at radius 10000. **What failed:** phase alone
can vary around a shifted symmetry axis with determinant still zero. Even
at radius 2500 the small coefficient had a 0.89% pre-asymptotic error.

### 25. Upgrade fixed-design density to generic global identifiability

Cover *all* potential competitors by countably many compact strata of
regular level sets, permitting \(C^{1,1}\) limits. In each stratum,
existence of a rival at positive Hausdorff distance is a closed condition.
The dense references distinguished even against these limit shapes make
that condition nowhere dense. [Proof, regularity and Neumann variant](global-generic.md)

**Worked:** any two prescribed nonparallel soft waves in \(N\ge3\) globally
identify a residual set of references; the rivals need not be generic.
**What failed:** bounded \(C^2\) shape parameters are *not* compact in
\(C^2\). A high-frequency boundary ripple, or smooth approximations to
\(x|x|\), demonstrate why passing to \(C^{1,1}\) limits must be justified.

### 26. Test conservation of phase current at the actual fixed \(k,d\)

Each nonzero component of a hypothetical gap field must contain a loop
of nonzero phase winding. Moreover its phase-energy measure pushes to
uniform measure on the circle. The proof uses nodal cutoffs and does not
need a smooth seam. [Proof and certified hard-ball example](phase-obstruction.md)

**Worked:** exact rational bounds show \(|u^s|<0.996421\) everywhere
outside the \(0.97a\) core of a hard 3D ball at \(ka=1\). No rival can
protrude; one containing that core equals the ball. In the square control
the weighted second phase moment tends to zero, unlike the unweighted
moment \(-0.410\). **What failed:** a plane wave plus an outgoing monopole
already has a vortex ring; radiation alone does not eliminate winding.

### 27. Replace two measurements by one coherent illumination?

For a fixed soft reference, if two directions jointly identify it,
almost every **complex weight** in a coherent superposition gives a
single full pattern identifying it. A countable analytic continuation
argument removes exceptional cancellations; Sard's theorem forces mixed
nodal hypersurfaces to be common hypersurfaces. Small-volume witnesses
then count the possible rivals *across* generic weights.
[Proof and quantifiers](coherent-pencil.md)

**Worked:** all sizes and topologies are allowed, and unknown rivals need
not extend through their own walls. **What failed:** two waves of equal
amplitude can have whole nodal lines for *every* relative phase, and
one special weight can cancel a source singularity. This result does
not give the particular weight zero, i.e. a single constituent plane wave.

### 28. Count all soft realizations of one prescribed plane wave

A filled pair hull, viewed from either member, cannot cut a connected
region where its physical total field is nonzero. Each bounded such
region uses at least the Faber-Krahn volume. The hard case for the count
is when many pairs give the *same* hull. Three pairwise-equal hulls force
a \(C^1\) outer boundary; a smaller soft obstacle cannot partly peel
away from this boundary, even at a high-order field zero. Each opening
then uses an entire disjoint enclosed region. An induction on filled
volume gives [a finite bound on the entire fiber](finite-soft-fiber.md).

**Worked:** the result holds for arbitrary size, topology, and frequency;
there are now only *finitely* many exceptional second directions per first
pattern. The control checks all 32,767 subfamilies of 15 unions of actual
soft nodal ovals for a **six-wave sum**, including five distinct obstacles
with identical pair hulls. **What failed:** volume growth alone misses
that configuration, and restricting the value expansion to two nearly
touching walls loses control when the gap is smaller than the error. A
gradient estimate up to the physical boundary is essential. Finite does
not mean one; the ovals are not a counterexample for a single plane wave.

### 29. Can a false soft wall persist when the reference shape changes?

Keep the real plane wave and \(k\) fixed. A false exterior zero
hypersurface supplies a complex zero at a simple real-part crossing
of one of countably many rational line segments. If that crossing
persisted on a shape neighborhood, two independent boundary displacements
would force a point-source Green function to agree with a multiple of
the conjugate total field, contradicting its pole. [Derivation, including
the planar logarithmic term](single-soft-generic.md)

**Worked:** one prescribed wave identifies a residual set of references
against *all* soft rivals in every dimension. For any smooth reference
a simple crossing can already be broken by a first- or second-order
shape variation. Independent centered differences on perturbed disks
converged to the predicted mixed response, with error
\(1.73\cdot10^{-7}\) at the finest step. **What failed:** the first
variation alone leaves a phase ambiguity; in 2D the principal kernel
term cancels as well. The next, logarithmic term survived, with a
numerical slope of 4.41003 versus 4.41. None of this excludes a wall
that exists only at an exceptional, unperturbed reference.

### 30. One prescribed hard plane wave against all rivals, generically

A Neumann wall must be tangent to both real gradients and every
iterated bracket. [The hard-wall proof](single-hard-generic.md) first
shows that in every shape neighborhood some smooth base allows real
normal displacements to control all compatible field derivatives up
to any specified finite order at a selected exterior point. A mixed
shape variation and a point-source contradiction prove this density
without adding incident waves.

**Worked:** one prescribed plane wave identifies a residual set of
hard references in all dimensions against arbitrary rivals. A common
residual set even admits recovery of the constant boundary type
as well as the shape. A hard-disk check resolved all ten real second-jet
coordinates and matched the predicted mixed variation to
\(7.09\times10^{-6}\). **What failed:** the first square determinant
locates a possible wall but provides only one condition; it cannot by
itself exclude a moving wall. An additional bracket supplies a second
independent condition. A rank calculation at a disk does not prove
jet control, let alone uniqueness, at every exceptional reference.

### 31. Can a single physical incidence hide a continuation barrier?

Fix the reference, not the incidence. The incident-angle dependence
is entire on every continuation ball for all directions, provided a
positive-measure set of directions reaches that ball. A harmonic
expansion and a trigonometric Remez estimate give the propagation;
countably many ball chains and branch comparisons handle loops.
[Continuation dichotomy and pointwise boundary probes](incidence-continuation.md)

**Worked:** for a conull residual set of single incidences of *each*
fixed reference, the physical field extends through a wall point exactly
when the wall is analytic there. Thus even an isolated nonanalytic
point must remain in every inward rival. **What failed:** continuation
of the other incidence germs does not impose the other boundary
conditions on a rival. A bounded common pocket can also carry a
different branch. In the source control a coefficient of \(10^{-14}\)
gives an apparent radius of 18.33 at order 10 instead of the true 2;
real-angle analyticity on a finite strip alone allows genuinely
moving poles.

### 32. Propagate a single protected point over a whole hard component

For a fixed hard obstacle the real tangential gradients from \(N\)
generic directions span off a set of dimension at most \(N-3\)
(empty in 2D). This set cannot separate the boundary component.
One nonanalytic point forces contact with an inward rival and
uniqueness of the tangential flows propagates the contact.
[Fixed-reference theorem and an example analytic except at one point](hard-components.md)

**Worked:** every component containing even one nonanalytic point is
preserved, without a rival-shape restriction. A strict alternative must
change a globally analytic component and introduce a new component
that is not globally analytic. **What failed:** a countable list of
entire analytic walls does not count all possible \(C^2\) inward walls.
The sphere control also shows why dropping a direction is not free:
two hard incident waves in 3D lose rank on a whole equator, whereas
three coordinate incidences at \(ka=0.8\) have sampled minimum second
singular value 1.2027.

### 33. Close the inward-rival gap for hard balls with \(0<ka\le1\)

On the punctured inner equator, all even angular orders of the continued
ball field except the monopole reinforce the negative real radial
derivative; the odd orders give an independent axial derivative. The
continued field blows up on approaching the center along this disk.
An exterior or boundary ray cannot carry that blow-up, so every hard
rival contains the disk. Its rim is on the sphere, where a meridian
gradient propagates contact up to both poles.
[Proof, including the opposite boundary type](hard-sphere-equator.md)

**Worked:** one prescribed wave now identifies the whole ball without
assuming a known center, symmetry, or an inner core for the rival.
The exact bounds on 256 closed \(ka\)-intervals give an equatorial
rank margin above 0.395. **What failed:** exterior meridian rank is
not everywhere nonzero; the direct calculation gives opposite signs
at \(kr=1.8\) and 5 for \(ka=1\). The separate exterior phase bound
must not be replaced by a global rank argument.

### 34. Can a finite set of outgoing multipoles create a false wall?

In odd dimension a finite spherical expansion removes the outgoing
exponential and leaves a rational amplitude. Its unit-modulus locus
would force an algebraic patch on any soft wall. The remaining
plane/spherical phase cannot satisfy the resulting polynomial equation
on an interval. [All-shape soft obstruction and hard monopole test](finite-multipoles.md)

**Worked:** at any frequency no nonempty soft obstacle in odd dimension
can have an exactly terminating angular far field about even one center.
Nor can an arbitrary hard obstacle in 3D produce a pure monopole.
**What failed:** partial sums of a true soft-ball field give tiny
but nonzero wall errors. For a hard monopole each pair of axis tests
can pass at \(R=S=\pi/2\), but that choice violates flux conservation;
the flux requirement and the forward trace instead force \(R=1\).
Our proof does not rule out general finite hard multipoles on arbitrary
nonalgebraic walls.

### 35. Replace the small enclosing ball by a small Newtonian capacity

For any 3D sound-soft reference with \(k\,\operatorname{cap}(\bar D)/(4\pi)
\le1/6\), **every single incident direction works** against arbitrary
soft rivals. The static and dynamic source potentials are uniformly
close in terms of capacity; a superlevel of the reference's equilibrium
potential confines the whole comparison hull. Its volume is too small
for an interior eigenfunction. [Diameter-free argument](capacity-control.md)

**Worked:** the same deterministic criterion applies to smooth connected
spheroids of unbounded diameter and to many tiny components at arbitrary
separations. The direct sphere calculation at \(kc=1/6\) gives a
relative energy perturbation 0.1618 versus a proved bound 0.5086.
**What failed:** small volume allows flat disks of large capacity; and a
Taylor approximation across the full diameter need not be accurate.
The Neumann condition does not force a zero on a protruding wall.

### 36. Handle large total capacity one component at a time

A local static-energy estimate controls the actual coupled surface
charges of a dilute soft scatterer. A small inverse-distance row sum
keeps all other partial fields small near each piece. Every matching
soft rival is confined to a union of disjoint balls, each individually
too small to contain a discrepancy. [Cloud theorem](cluster-enclosure.md)

**Worked:** the resulting one-wave guarantee is uniform in component
count even for a sequence of references whose **total capacity tends
to infinity**. A seven-ball control gave a coupled wall error below
\(5\cdot10^{-14}\). **What failed:** pretending the same seven
scatterers act independently left a wall error of 0.0162. Small nearest
neighbor interaction by itself does not bound a sum of many interactions.

### 37. Exclude protrusions without randomizing any hard incidence

Finite combinations of the prescribed plane-wave totals approximate 1
uniformly on any fixed Neumann boundary. Bulk dipole tests trap all
competitors in a thin outer neighborhood; the real-positive combination
excludes every remaining protrusion, including when the two solids
jointly enclose fluid pockets. Only globally analytic boundary components
can be replaced, away from a whole inner collar independent of the rival.
[Containment, compact-class exact recovery and reach escape](hard-positive-trace.md)

**Worked:** at \(ka=12\), 16 disk incidences gave a normalized trace
with sampled real part at least 0.933. With a reach lower bound on the
rival a finite prefix gives equality, not merely approximate recovery.
**What failed:** thin gaps alone can have a double Neumann eigenvalue
at the measured energy. Nor may one transfer the reference field
across a wall facing a hidden pocket. The flux subtraction uses the
whole complement of the unbounded common exterior in the true fluid.

### 38. Force unbounded amplification in any surviving inward sequence

A point pole approaching a changed true wall would have to lose its
singular normal derivative there. For a sequence of rivals separated
from that wall, this contradicts any uniform bound on their responses
to bounded volume sources. No such source is measured: mixed reciprocity
uses the actual plane-wave columns. Convex rivals have the needed
bound even as their curvature diverges or they flatten. [Resolvent
obstruction and convex-rival corollary](hard-inward-resolvent.md)

**Worked:** any fixed hard reference is identified against every convex
hard rival by a reference-dependent finite prefix, at any frequency.
**What failed:** an almost sealed chamber tuned to the prescribed \(k\)
really can have unbounded gain while its exterior stays connected.
This provides no equal plane-wave columns, and its interior forcing
does not demonstrate the required amplification of remote sources.

### Many-channel follow-up: fixed normal dipoles on a changed wall

A point of a replaced reference wall is in the rival's fluid. A dipole
placed there, normal to the reference wall, has zero far field at the
negative of each matched incidence. Its local Green flux is nevertheless
exactly one. Several separated marks give independent fluxes, so no
fixed-dimensional space of exceptional responses suffices. [Proof,
planar exponential bound and higher-dimensional sampling condition](hard-many-return-channels.md)

**Worked:** the dipole locations, source loads and flux circles stay
fixed as more columns match. In 2D even clustered angles give the
exponential bound. **What failed:** a full-resolvent singular-value
count alone is insufficient. A sequence of nearly sealed smooth
dumbbell cells in one fixed enclosure has arbitrarily many divergent
channels at the very same frequency for loads *inside* the cells.
This gives no collision for the prescribed incident waves.

### Soft pocket follow-up: reconstruct the missing quadrature

An exact double Dirichlet eigenvalue allows both phases of the physical
field, but does not make them a traveling-wave solution. If one real
pocket mode is a standing plane plus a known real Herglotz wave, it
fixes the possible incidence axis and scattered far field. For a
regular wave from finitely many real monopole weights, this determines
the full exterior wave explicitly. [Optical and one-point tests;
exact doublets with no Euclidean symmetries](soft-pocket-outgoing-completion.md)

**Worked:** strictly convex analytic proposed pockets can retain their
exact double eigenvalue and pass the lossless optical theorem, yet fail
the imaginary Dirichlet trace at one point for both possible incidences.
In the finite-array control the companion error fell to \(2\cdot10^{-10}\)
while the missing trace stayed 0.06. **What failed:** fitting incoming
coefficients on a circle surrounding only the pocket can mislabel
even a pure outgoing field scattered by an actual disk. For arbitrary
pockets there is not yet a proof that a real mode has the required
continuation, and a source array is not an impenetrable obstacle.

### Sound-soft follow-up: test a pocket without continuing its modes to infinity

A single plane wave forces [two independent families of rotational
derivatives](soft-pocket-angular-rank.md) on every interior ball of a
discrepancy. On a smooth wall parametrised by the sphere, the outgoing
continuation of the modes is not needed even for the [finite conormal
Gram test](soft-pocket-trace-rigidity.md). Its rank must be at least two.
Making the full Fourier trace normal would rule out the pocket, but
the diagonal of its commutator shows this happens only for ellipsoids
with an appropriate parametrisation.

**Worked:** a global Cartesian operator preserves Dirichlet traces on
confocal quadrics. Every interior eigenfunction of a solid ellipsoid
has a smooth Herglotz density. Even for a shell, where entire extension
can fail, a true returning density must lie in a finite smooth angular
space: it cannot be a single plane wave. [Proof and spectral bound](soft-confocal-pocket-operator.md)

**What failed:** this reasoning cannot exclude a coherent superposition
in place of the prescribed plane. In every triaxial pencil there is
one smooth positive density producing exactly zero scattering from
infinitely many nested ellipsoids. A direct quadrature at \(k=1\) gave
two short radii \(2.55044,5.97956\); increasing the angular cut from
6 to 14 reduced the off-grid wall error from \(9.2\cdot10^{-6}\) to
\(2.8\cdot10^{-15}\). Exchanging two axes instead gave an error
of \(0.376\). The numerical check is not the existence proof. For
arbitrary pockets a full-rank Gram test is consistent with a physical
field, but does not establish one.

### Sound-soft follow-up: exclude a pocket without splitting its resonance

At every analytic planar Dirichlet pocket with an exactly double
eigenvalue \(k^2\), there are arbitrarily close analytic pockets
retaining **the very same double eigenvalue and spectral indices**
which no physical soft obstacle can carry, even at a different
frequency. Three outer wall displacements pin the full symmetric
cluster matrix, independently of zeros of the normal derivatives;
inner holes can stay fixed. A fourth perturbation introduces a
one-sided complex natural boundary. Following the physical escape
path outward while its reflected characteristic stays in the pocket
rules out a zero wall. Other wall portions may touch the obstacle.
[Proof on the resonance locus](soft-pocket-resonance-locus.md) and
[explicit near-disk example and two-sided negative control](soft-pocket-shadow.md).

Two independent checks sharpen the scope. [Transport of a signed
conormal](soft-adapted-conormal.md) makes the rank test reject a known
nonelliptical doublet; generic charts of that identical wall have full
rank. In each fixed chart there are at most four defective origins
at a doublet. [Translated copies in a single physical field](soft-repeated-pockets.md)
require multiplicity at least twice their number when the pulled-back
fluid regions have a common path to infinity; two copies already fail
at a doublet in any convex background.

**Worked:** a conformal Ritz control changed an unpinned \(0.00914\)
spectral split to a doublet within \(1.1\cdot10^{-13}\) of the target
in the 68-mode calculation. The independent Hadamard matrix agreed
to \(7.1\cdot10^{-9}\). On the other wall, signed transport gave a
\(2\cdot10^{-16}\) least measured response instead of \(0.0275\) in
a perturbed chart. Exact pinning and exclusion are proved analytically.
**What failed:** full conormal rank is not evidence of realizability;
some of the forbidden domains have full rank for *every* chart.
A badly continued parametrisation alone proves nothing when its two
characteristic coordinates are both singular. Density at exact
resonance is not exclusion of each individual pocket.

### Sound-soft follow-up: constrain the reflection of a fixed pocket

On an analytic planar pocket \(W\) the wall Schwarz function agrees
with \(\bar z\). If a physical traveling plane produces this pocket,
every compact interior cut off which the wall germs become one
meromorphic function has planar \(H^1\) capacity at least \(c>0\),
uniformly over cuts for that fixed configuration. An angular measure
containing even one atom forces the same obstruction. [Lifted-strip
proof](soft-pocket-schwarz-capacity.md). This excludes multiply
connected quadrature pockets and conformal disk maps meromorphic in
the whole finite parameter plane. For a proper \(m\)-sheet cover the
necessary condition is \(m\log(e+m){\rm Cap}(K)\ge c\) when no sheet
can leak through the pocket wall into the primary exterior.
[Rational lemniscates and a sharp Cassini cut](soft-pocket-lemniscate.md).

**Worked:** the incident atom grows exponentially along parallel
complex-coordinate paths. Tracking the *variation* of the source
logarithms bounds the continued Hankel layers by a polynomial times
\(e^{C\sqrt T}\) on enough paths, even at a wall attachment. For a
single measured column \(F\), one actual soft component in either
excluded class forces a [strict antipodal inequality](soft-one-column-antipodal-gap.md)
at every frequency; \(-\omega\) is an observation, not a second
illumination.

**What failed:** there are [exact periodic coherent doublets](soft-pocket-schwarz-examples.md)
with positive reflection-carrier size which cannot be pockets of a
single plane wave at the retained eigenvalue. At a Cassini oval the
size is exactly the capacity of the segment joining the two foci,
yet keeping the two reflection branches excludes the oval. General
algebraic walls need not keep every reflected sheet in the fluid.
After 23 circuits a principal-sheet Hankel calculation missed by
\(33.17\); with the continued logarithm the error was
\(1.1\cdot10^{-8}\). The coherent doublet's held-out companion trace
dropped from \(4.16\cdot10^{-6}\) to \(1.16\cdot10^{-11}\) on refinement;
neither number is an exact eigenvalue or wall certificate.

### Sound-soft follow-up: continue through a sheet change or a first wall hit

For one selected bounded lobe of a regular rational lemniscate
\(\{|R|<1\}\), with \(|R(\infty)|\ne1\), continue the interior
Dirichlet mode instead of trying to keep both wall coordinates
clear of the physical material. On every tested path one characteristic
edge with the other coordinate held fixed grows more slowly than
\(e^{\eta S}\) for every positive exponential rate (in the sense
of a \(C_\eta e^{\eta S}\) bound). The prescribed plane has positive
rate on its own growth ray. This [excludes even one detached or
attached lobe](soft-lemniscate-pocket-growth.md) against arbitrary
backgrounds. Different admissible selections of components from
one fixed level can never match.

For an actual planar scatterer formed by selected polynomial
sublevel components, any equal-data \(C^2\) rival must have analytic
walls off a [finite known set](soft-lemniscate-continuation.md).
If the rival is \(C^\infty\), only the polynomial's own zeros
can be nonanalytic. This does not require nesting. If the rival is
strictly inside a single rational sublevel Jordan solid, every
\(C^\infty\) rival wall must be analytic everywhere; for a polynomial,
every enclosed zero must actually be in the rival's **open** material,
not just in its closure. A separate [algebraic-arc theorem](soft-algebraic-wall-blockers.md)
rules out all semialgebraic rivals of any planar reference with
nowhere-analytic boundary.

**Worked:** a finite regular contact determines both [physical
characteristic edges](soft-characteristic-first-contact.md), because
one real quadrature regenerates its conjugate edge on the correct
path. Loops can permute the two algebraic root lists differently;
integral equations retain the old histories instead of relabelling
the returned values as physical. On a cubic the two tested loop
orders give opposite three-cycles. The anchor recentering identity
agreed to \(2.1\cdot10^{-15}\); reversing the operator order missed
by \(0.58\). These numerical checks are not the exclusion proof.

**What failed / remains:** a local real scalar field can have a
\(C^2\), non-\(C^3\) wall with an \(x^{5/2}\) half-germ on a
two-sheet cover. It is not a physical collision. The shape
restrictions concern the exact given geometry; no uniform growth
bounds as rational levels approximate an arbitrary wall have been
proved, and non-lemniscate discrepancies remain possible by these
tests.

### Sound-soft follow-up: half-order growth and an unrestricted incidence list

The [mapped-pocket proof](soft-mapped-pocket-angular-type.md) bounds a
moving characteristic shift by first solving on a triangle and then
reconstructing the opposite edge on the full square. The cost depends
on the square root of the product of the two path lengths, rather than
on either length alone. This yields \(Ce^{C\sqrt{r}}\) on four access
rays and bounds both signs of the incoming angular Fourier moments by
\(CB^{|j|}/|j|!\). Even a smooth beam supported on a proper arc fails
this necessary condition; the disk's uniform returning density does not.
For a [non-lemniscate image oval](soft-mapped-cassini-doublet.md) the
quadratic leading control \(s(e)=-e^2+O(e^3)\) keeps the dipole
exactly double. The upper-triangle and full-square reconstruction
check reduced its endpoint error from \(2.73\,10^{-5}\) to
\(1.71\,10^{-6}\) on fourfold mesh refinement.

The [direction catalogue](soft-pocket-direction-catalogue.md) does
not assume an analytic wall or regular seams. Group physical
realizations by a common escape passage and count the standing
incident modes and outgoing columns separately. At multiplicity
two or three even the background/direction pairs are countable;
every connected Euclidean symmetry group of such a pocket must fix
its background. With convex backgrounds, hemisphere packing gives
a deterministic finite bound in every multiplicity. These tests
are for a *fixed pocket*. They do not eliminate the one possible
direction of a nonsymmetric convex-background doublet or make the
uncountable collection of all possible discrepancies countable.

## What is still missing

The missing condition is still compatibility with the **specified plane
wave plus an outgoing field**, not the existence of two interior
eigenfunctions. The one-wave inward question is now settled for 3D
hard balls through \(ka=1\), but remains for larger hard balls and
general nonball references.
For the generic \(N\)-direction hard experiment, any such strict rival
would have to alter a globally analytic component of the reference.
The 3D bracket now gives a data-dependent test against larger hard
rivals, but it need not exclude a closed tangent surface or a strictly
inward one. Even a **finite** fiber and finitely many bad second
directions for each soft first pattern still allow a distinct pair
matching a prescribed direction. Experiments 29-30 confine all members
of any nontrivial fiber to an exceptional set of shapes, but do not show
that this set contains no collisions. The deterministic capacity and
dilution tests do not cover arbitrary dense high-capacity soft obstacles.
For arbitrary planar hard data
the fiber bound remains countable. There is no proof that all these
fibers are singletons or that every prescribed finite experiment is
injective.
