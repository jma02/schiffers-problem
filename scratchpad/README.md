# Problem 1: do finitely many incident plane waves identify the obstacle?

[Project overview](../README.md) · [Counterexample](../counterexample/README.md) · [Finite-list proof](../finite-list/README.md) · [Detailed results index](results-index.md)

**One missing calibration factor.** The [projective finiteness proof and review](unconditional-round/362-projective-finiteness.md) treat dimensions two and three and distinguish recent connected and disconnected counterexamples.

**Current one-wave result.** The [proof audit](unconditional-round/343-one-wave.md) describes a proposed exact sound-soft counterexample with several material components and an exact list attaining the chamber bound. Start with the [walkthrough](../counterexample/one_wave_walkthrough.pdf). The case of one connected body and the question of several directions fixed in advance remain open here.

The data are the *complex*
far field in all observation directions at one fixed \(k\), for each of the
specified incident directions separately. A finite set of incident
directions does not give an open set in the product of spheres, so the
analytic-continuation remark in the PDF does not give the answer.

For a prescribed bounded chamber and fixed \(k\), at most countably many incident directions can realize that chamber across all admissible \(C^2\) backgrounds. Each rational path from the chamber to infinity permits at most half its real eigenspace dimension in distinct incident axes. The possible chamber itself still depends on the obstacle. This argument and its supporting notes were brought in from the fixed-wave-results branch at 1a73100. [Fixed-chamber proof](soft-pocket-direction-catalogue.md)

The remaining sound-soft notes from that branch explain why fitting the required modes inside a chamber can leave the scattering question undecided. A planar chamber with analytic walls and an exactly double eigenvalue at the measured frequency can be perturbed arbitrarily little, with the same double eigenvalue, to a chamber that no traveling plane wave can realize in the exterior of any admissible smooth obstacle. The proof leaves open whether the original chamber is realizable. The imported numerical controls illustrate the deformation and the wave-continuation tests. [Proof for a prescribed double eigenvalue](soft-pocket-resonance-locus.md) · [Worked example](soft-pocket-shadow.md) · [Numerical control](soft_pocket_edge_control.py)

**Unrestricted sound-soft finite list.** One fixed traveling plane wave gives a [finite candidate list](finite-soft-fiber.md). A list of length \(L\) requires one inclusion-minimal member with at least \(\lceil\log_2 L\rceil\) distinct bounded nonzero chambers of its own total field. A comparison tree can use this one member for all the splits along its longest branch, even if members have multiple material components. [Proof and scattered-energy cost](one-candidate-carries-a-finite-list-path.md) · [Measured spectral bound at every depth](finite-list-private-material-on-every-path.md) · [Testing whether a sublist exhausts the full list](finite-list-leaf-lengths.md) · [Volume required for each split](third-dirichlet-eigenvalue-finite-list.md)

**Which differences survive the removal of whole components?** In any dimension, deleting every component with zero individual far field gives a uniquely specified reduced candidate. Every member with this same reduction is obtained by choosing pairwise disjoint detached zero walls in its exterior. For nested candidates each outer component's pattern is the sum of those of the inner components it contains. Relations among two candidates' individual patterns can exclude a common lower candidate and force their fields to differ inside a bounded joint-fluid pocket. A wall integral decides agreement in each specified pocket. A single emitting component enclosed by another emitting component remains a possible last pair. [Whole-component choices and their exact count](removing-components-from-the-unrestricted-one-wave-list.md) · [Angular relations and required material overlap](what-component-patterns-force-in-a-common-lower-obstacle.md) · [Wall-integral test for trapped fluid](exact-wall-flux-test-on-one-trapped-pocket.md)

**A high-frequency count for a fixed catalogue.** Any two matching candidates with smooth connected walls and exteriors require two exterior resonances counted across the pair within \(e^{-ck}\) of the measurement wavenumber, even when their walls cross. Thus a tied sublist of length \(l\ge2\) needs at least \(l\) resonances counted across that sublist. If one candidate has none, the other \(l-1\) candidates each need two. The constants depend on the catalogue. [Arbitrary positions and explicit list bound](two-exterior-resonances-for-any-one-wave-pair.md) · [Complex wall evaluation, quasimodes and a measured backscatter alternative](two-exterior-poles-at-a-buried-one-wave-match.md)

**The last strictly nested pair.** At shell multiplicity two in every dimension, and at multiplicity three in the plane, a positive definite combination of interior intensity differences excludes every incident direction. If there is no such combination, the two shapes match for exactly one recoverable direction. A second planar test compares sign changes of the measured conormal with the zeros of a trial field on the inner wall. An analytic outer wall also forbids a scalar Schwarz reflection of the two physical phases. [All-dimensional doublet test](all-dimensional-convex-test-for-a-nested-doublet.md) · [Planar convex test](convex-intensity-test-for-a-planar-nested-pair.md) · [Sign changes from one wall to the other](sign-variation-between-a-buried-wall-and-a-measured-conormal.md) · [Seventh-order reflection obstruction](a-seventh-order-obstruction-to-scalar-schwarz-reflection.md)

At an exact shell resonance, angular averages and one exterior value of the scattered field can exclude a proposed buried wall even when the whole first excited eigenspace has the expected multiplicity. The limiting tests with bounded outer-wall traces admit a precise description in terms of interior eigenfunctions. A strictly outward moving wall also cannot trace any real algebraic curve of far-field columns; two isolated endpoints can still have the same column under that restriction. [Bounded traces and the resonant-pair test](bounded-outer-traces-for-a-buried-resonance.md) · [Outgoing fields along a moving wall](algebraic-curves-of-moving-one-wave-columns.md)

**Exact length from one verified planar obstacle.** If no rival can protrude, cyclic sign changes of the observed wall normal derivative can exclude partial fillings at arbitrarily high material spectral index. Once every partial filling is excluded, the complete list has length \(2^r\), where \(r\) is the number of material components with identically zero individual radiation pattern. Independently, when the field continues through a component away from certified common material, its nonzero regions give an exact list of buried replacements. This applies even when the singular set touches a candidate wall. [Planar count and complete-deletion formula](incident-width-and-alternating-conormals-for-a-partial-filling.md) · [Enumeration from the inward field](exact-partial-fillings-from-a-singular-continuation.md)

At the same incident wave, four receiver readings with different intensities force positive mass of both signs of the wall normal derivative after a known phase rotation at one of two receiver directions. The total scattered intensity has infinitely many spherical harmonic degrees for every admissible nonempty obstacle. On a complete candidate wall, one of any two nonparallel reference directions detects all four products of the incident test phases and the physical normal derivatives. A multiplicity-dependent finite bound also works on a single open patch for all possible chamber modes. [Four-receiver inequality and componentwise radiation](anisotropy-and-signed-conormal-mass-of-partial-fillings.md) · [Two measured quadratures](one-exceptional-reference-axis-for-the-measured-conormals.md) · [Arbitrary shell multiplicity](how-many-reference-planes-can-hide-a-conormal.md)

**A sign test on the last pair.** Subtract the incident phase from the phase of a Dirichlet mode's wall normal derivative. Its real projection in every direction must take both signs on the boundary of any smooth filled component with connected exterior, and on the two oriented walls of any planar shell with one hole. A violation excludes deleting that component or matching that proposed planar pair at any eigenvalue index. If one verified obstacle admits a nonnegative exterior projection \(P^\mathsf{T}MT\) of its two physical quadratures against the two incident quadratures, no rival can protrude or delete any whole component. A third material eigenvalue at or above \(k^2\) on every component then gives a singleton. [Boundary sign theorem and planar shell proof](opposite-conormal-signs-on-every-removable-component.md) · [Interior projection and volume above unit scattered amplitude](opposite-phase-volume-at-unit-scattered-amplitude.md)

All certified regions of field agreement, including disconnected pockets, can be removed before counting discrepancy modes. If every remaining component has third eigenvalue above \(k^2\), the list has at most one member. At equality a variable component must be wholly filled or wholly empty. Pointwise inequalities for the two measured normal derivatives can also exclude every filling in a proposed material interval. [All-depth count on the unknown regions](list-bound-after-removing-all-agreeing-fluid.md) · [Pointwise conormal tests](order-of-the-two-measured-conormals.md) · [Independence of the two determinations at opposed wall contacts](real-phase-spaces-at-opposed-wall-contacts.md) · [Winding on strong and weak scattering sets](strong-and-weak-scattering-on-small-amplitude-surfaces.md)

**Eliminating the last pair.** Let \(\lambda_3<k^2<\lambda_4\) for a connected reporting enclosure with a spare exterior ball. On a certified inward patch, let \(r^2\) be the squared distance of the normalized third enclosure eigenfunction from the allowed measured traces in \(L^2\) of that patch. If \(r^2\ge(k^2-\lambda_3)/(\lambda_4-\lambda_3)\), the full list has one member. More generally a finite matrix bounds the full list length. A positive lower bound on every candidate's material volume also raises the threshold, even when the locations of that material differ. [Three-mode test and finite matrices](measured-trace-test-with-finitely-many-enclosure-modes.md) · [Which interior patches qualify](measured-interior-traces-bound-the-full-one-wave-list.md) · [Material-volume threshold for every list depth](material-volume-forces-a-gap-at-the-last-pair.md)

The basic residual count \(R=N_\Omega^<(k^2)-a-n_{\le0}(M)\) always satisfies \(R\ge N_{D^\circ}^<(k^2)+3b(D)\) for every matching obstacle \(D\). Here the first term counts modes in the material and \(b(D)\) counts its bounded nonzero fluid chambers. Even one true solid with three interior modes below \(k^2\) prevents \(R\le2\), whatever the enclosing ball. At residual three, incomparable rivals must have continuations whose *joint* complex values in the mismatched fluid take both signs under every nonzero real linear functional. This also tests an incomparable pair after earlier splits have used part of the count. [Material-mode lower bound](one-candidate-carries-a-finite-list-path.md#charging-the-material-and-the-chambers-together) · [Joint sign test](both-signs-in-the-mismatched-fluid.md) · [Last split on a longer path](mismatched-pockets-at-the-last-split.md)

For any proposed matching pair, groups of differing material components that can be changed independently give actual additional candidates. Every obstacle with a rival has one for which all the differences belong to a single connected group. Under the all-path spectral hypotheses, a measured residual count \(N_\Omega^<(k^2)-a-n_{\le0}(M)\le5\) leaves at most two candidates. If they are incomparable by inclusion, their fields must differ in a bounded component of the fluid outside both. [Pair reduction](independent-disagreements-of-a-finite-list-pair.md) · [Two-sided spectral test](finite-list-spectral-budget-review.md)

For a verified component, the field continued just inside its wall restricts the eigenfunctions a buried rival would have to supply. Fewer than three strictly lower modes in the restricted space exclude every nonempty filling. The same count bounds the number of buried fillings that may cross one another. A certified enclosure of the remaining material also gives an upper bound for the hidden field from its measured boundary work. [Interior spectral test and frequency intervals](inner-collar-mode-test-for-a-hidden-filling.md) · [Hidden energy and separate counts for each enclosure](observable-upper-bound-for-a-nested-filling.md)

At the simple third eigenvalue of an isolated filled component, at most one incident direction can evade the earlier radiation test. At that direction the extending real phase has two or three nodal domains. In the three-domain case, having both same-sign domains reach regular outer-wall patches excludes all strictly buried rivals in a neighborhood of the crossing. In the two-domain case both physical phases stay bounded and the second phase must pass trace and flux tests on the interior nodal interface. [Nodal-domain alternatives](two-and-three-nodal-domains-at-the-exceptional-direction.md) · [Planar phase and stream test](the-companion-on-both-sides-of-a-third-mode-nodal-line.md) · [Exact regular surface model](exterior-cauchy-data-for-a-passive-nodal-screen.md) · [Limit of an eigenvalue-only test](nodal-screens-realizing-the-last-doublet.md)

The original datum can also certify a positive minimum material volume for every candidate even when the occupied locations differ. Distinct continuations on two known fluid patches can force this through a weighted graph cut. Returns of the continuation around closed curves supply additional tests on the full list. [Minimum material volume](separating-continuation-sheets-by-material-volume.md) · [Forced wall intersections](forced-line-hits-bound-the-one-wave-list.md) · [Spectral count from continuation around loops](continuation-monodromy-and-the-twisted-one-wave-index.md)

If the measured field has a real quadrature extending through the hidden region, each possible material occupies whole scalar nodal domains. Two or fewer hidden nodal domains force a singleton. With three, the sole possible pair consists of the full hull and a single filled nodal domain. In the plane an incomparable pair trapping fluid must also have a cycle in the graph of its open material overlaps. [Nodal-domain count for the full list](hidden-scalar-cells-bound-the-one-wave-list.md) · [Topology required for a trapped pocket](open-material-overlap-and-trapped-fluid.md)

Every bounded chamber needed by the finite-list argument requires scattered intensity above any fixed fraction of the incident intensity. At half intensity the integrated excess exceeds \(|C|/72\), uniformly over all chambers \(C\). A proposed pair can also be tested by matching its normal derivative across every exposed patch, allowing different physical continuations in trapped pockets. [Uniform intensity bound and best plane fit](uniform-excess-at-every-subunit-intensity.md) · [Half-intensity proof](a-universal-half-intensity-gap-for-one-wave.md) · [Exact test for a proposed rival](one-wave-conormal-test-on-every-exposed-patch.md) · [Planar contour count](winding-on-small-level-contours-and-the-finite-list.md)

**One prescribed wave identifies every planar sound-soft obstacle contained
in a closed disk of radius \(1.90/k\).** Only the true obstacle has a size
restriction. Testing the pressure together with its tangential derivative at
a rival wall confines all candidates to a polygon with at most two Dirichlet
eigenvalues below or equal to the squared wavenumber. [Proof and reproducible bounds](unconditional-round/165-wall-support.md) · [Pressure-only rectangle at 1.36](unconditional-round/164-rectangle.md) · [Shifted disk at 1](unconditional-round/161-shifted-enclosure.md)

**One-wave uniqueness for generic references:** fix any single \(k,d\)
in advance. In every dimension \(N\ge2\), a residual set of nonempty
shapes is determined against **every** admissible competitor, for
[Dirichlet](single-soft-generic.md) and [Neumann](single-hard-generic.md).
Even the constant type (soft or hard) need not be supplied. This holds
in the \(C^2\) and the smooth embedding topologies. It is genericity of
the **reference**, not a restriction on the competitor or a uniqueness
theorem for every reference. No second illumination or derivative is
measured.

**One prescribed hard wave at low frequency:** if a hard obstacle in
\(N=2,3\) has no relatively open analytic boundary patch, then at every
\(k<k_0(D)\) and for every direction one pattern identifies it against
all hard rivals. Two one-sided results combine: non-analyticity forces
the reference inside every rival, and low frequency forces every rival
inside the reference. The 2D low-frequency half is new.
[Proof and the 2D seeding reduction](low-frequency-identification.md)

**Results for a fixed reference, not a generic shape:** almost every
single incidence [detects precisely which physical boundary points
admit analytic continuation](incidence-continuation.md), for either
condition. For a fixed hard obstacle, \(N\) generically chosen directions
[preserve every boundary component with even one nonanalytic point](hard-components.md).
If each component has such a point, those \(N\) waves identify the
obstacle against every hard rival, without a size bound.

**One prescribed sound-soft wave, no shape restriction:** every attainable
pattern has [only finitely many possible obstacles](finite-soft-fiber.md)
at the given \(k,d\), in any dimension. For each such first pattern only
**finitely many** second directions fail to separate the entire list.
The proof does not show that the list has only one member or that one
pair of directions works for every possible pattern.

**Probability versus a prescribed design (sound-soft):**

| Quantifiers | What the bound means |
| --- | --- |
| One fixed \(k,d\); every attainable first pattern \(A\) | Its fiber is **finite**. The [new counterexample draft](unconditional-round/343-one-wave.md) gives examples of arbitrarily large finite fibers. |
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

## Necessary conditions for prescribed sound-soft illuminations

**Smooth walls with prescribed isolated nonanalytic points.** A triple of internally tangent disks and its finite conformal covers give connected, piecewise analytic reference walls determined by every one-wave experiment against unrestricted rivals. The constructions approximate any smooth Jordan wall in any finite smoothness norm, retaining its full jet at any finite set of marked points. [Pinched collars and the full-jet construction](tangent-circles-and-a-single-nonanalytic-wall-point.md)

For solid ellipsoids and for flat ellipsoidal plates in every dimension, the comparison with arbitrary compact variational Dirichlet sets leaves exactly filling bounded exterior cavities and additions of zero Sobolev capacity. The plate result includes a single planar straight segment with arbitrary off-line rivals. [Compact-rival proof](ellipsoids-and-plates-against-arbitrary-compact-rivals.md)

The physical-edge argument extends to **every planar Lipschitz Jordan wall with no analytic open arc**, including walls with no differentiable open patch. For a mixed array with \(s\) separated Lipschitz components of this kind or analytic annular midpoint components, any \(\lceil s/2\rceil\) waves on distinct unoriented axes suffice against all admissible rivals. One predetermined wave therefore identifies any qualifying two-component reference at every positive frequency. [Lipschitz proof](one-wave-for-lipschitz-jordan-walls-without-analytic-arcs.md) · [Square matrix and the two-component case](a-square-monodromy-matrix-for-natural-core-arrays.md)

**For every planar sound-soft Jordan obstacle with a \(C^{1,\alpha}\) wall containing no analytic open arc, every one-wave list is a singleton among all admissible rivals.** The frequency and incidence are arbitrary. The two measured quadratures and the Dirichlet data on the physical wall force an analytic subarc if an exterior zero arc approaches the wall in just one characteristic coordinate. Radiation excludes the other possible ends of a zero curve. This also gives a wave count for arrays of such obstacles mixed with the analytic midpoint walls below. [Full uniqueness and mixed arrays](one-wave-determines-a-planar-wall-with-no-analytic-arc.md) · [Boundary reflection proof](mixed-characteristic-zeros-force-an-analytic-physical-edge.md) · [Array wave count](prescribed-waves-determine-separated-natural-core-arrays.md)

**One prescribed traveling wave determines each planar annular midpoint wall with a full outer natural boundary against every admissible rival.** This holds at every positive frequency, including for disconnected rivals. The real and imaginary quadratures force a common zero arc that approaches the continuation barrier to lie on the true wall. Every other possible complex zero curve would have an end at infinity incompatible with radiation. For compact variational Dirichlet rivals the exact ambiguity consists of sets of zero Sobolev capacity added outside the reference. [One-wave uniqueness and proof for compact rivals](a-natural-core-excludes-unrestricted-zero-arcs.md) · [Local argument using both quadratures](two-schwarz-graphs-at-a-shared-physical-core.md)

If even one planar algebraic arc of the reference wall has a common pole in its two characteristic coordinates, every matching rival has one-dimensional Hausdorff content bounded below uniformly over all frequencies, directions, and placements. A noncircular elliptic arc suffices. There are corresponding estimates for algebraic wall sections in higher dimensions and obstructions to concentration near thin sets. [Content bounds](material-content-for-an-algebraic-wall-section.md) · [Collapsed limits and spatial sections](algebraic-wall-arcs-and-collapsing-rivals.md)

**Fix an ellipsoid in any dimension and a finite upper frequency \(M\). Every sufficiently close \(C^2\) normal graph with one nonanalytic point has a singleton one-wave list at every \(0<k\le M\) and every direction.** Closeness here is in maximum wall displacement alone. The graph can be nonconvex and its derivatives can be arbitrarily large. A disconnected or nonconvex rival can have arbitrary size. On the entire positive frequency axis the marked, illuminated version below holds for a neighborhood in a fixed finite \(C^m\) norm, including for walls with only that many continuous derivatives. The proof does not quantify \(m\) or the tolerances. [Displacement theorem, extensions to arrays and finite-order proof](finite-regularity-near-ellipsoids.md)

For any fixed smooth positively curved planar reference and incident direction, all matching rivals at high frequency lie within radius \(O(\sqrt{k})\). If an illuminated nonanalytic mark forces the reference to be a component of every match, the possible detached material occupies at most \(O(k^{5/2})\) distinct nonzero chambers across the entire list. [Fresnel estimate and count](fresnel-confinement-of-planar-rivals.md)

**One wave identifies near-ellipsoid references with a strictly illuminated nonanalytic mark among all connected rivals.** Fix an ellipsoid in \(\mathbb R^n\) and an illumination margin. Throughout a sufficiently small smooth neighborhood, every positive frequency and every incidence meeting the mark condition work separately. Any matching disconnected rival retains the whole reference as a component. A regular simplex of marked normals covers every single incidence. Conversely, the \(n+1\) prescribed *waves* of a regular simplex identify any nearby reference with even one mark anywhere, against all rivals including disconnected ones. The neighborhood sizes are qualitative. [All dimensions](one-prescribed-wave-near-any-ellipsoid.md) · [Two explicit planar families](three-marked-normals-near-a-disk.md)

**For an unchanged planar \(C^2\) obstacle whose boundary has no real-analytic arc, a single prescribed wave rules out every rival with a wall arc satisfying a nonzero entire equation.** The same exclusion holds for any of the mixed arrays in the reconstruction below. It includes algebraic arcs of all degrees and transcendental graphs such as \(y=\sin x\). A distinct connected rival of a connected nowhere-analytic reference would have to strictly enclose it and have a real-analytic wall with no such arc. [Wall-arc exclusion and meromorphic interior parametrizations](no-algebraic-zero-arc-outside-a-physical-natural-boundary.md) · [Containment and regularity](measured-cores-of-mixed-smooth-and-analytic-arrays.md) · [Conformal maps with polar exceptional sets](polar-singularities-of-rival-interior-maps.md)

**One prescribed wave recovers planar arrays whose components have nowhere-analytic walls or arise from conformal disk charts with a full natural boundary.** The set where the physical field cannot be reached from infinity records each smooth component itself and an analytic core for each disk-chart component. Within the class, each analytic core recovers its wall. The admissible charts approximate smooth Jordan walls in any prescribed finite smooth norm. Annular charts give distinct nested obstacles with the same continuation set at every wave, exhibiting the limitation of this invariant for arbitrary rivals. [Disk-chart proof](physical-natural-boundary-determines-the-analytic-wall.md) · [Mixed arrays and collar-clearance hypothesis](measured-cores-of-mixed-smooth-and-analytic-arrays.md) · [Identical cores for distinct walls](distinct-analytic-walls-with-the-same-physical-core.md) · [Exterior-map capacity test](analytic-capacity-of-a-rival-exterior-map.md)

For positively curved smooth candidates with marked nonanalytic points, an upper bound on the principal radii relative to a fixed analytic template can select the true body from the finite list in every dimension. In the plane, a curved locally symmetric boundary also rules out an orthogonal crossing unless the other wall is locally straight along its normal. [Ordering by principal radii](ordering-smooth-candidates-by-their-principal-radii.md) · [Orthogonal crossings](orthogonal-rivals-at-a-curved-symmetry-point.md) · [Exceptional locations of similar obstacles](exceptional-centers-of-similar-obstacles-at-all-frequencies.md)

**One prescribed traveling wave at any positive frequency identifies every convex planar sound-soft body bounded by finitely many straight segments and circular arcs, among all such bodies.** The pieces can join at any angle or tangentially. This includes mixed walls, nested comparisons and unknown numbers of pieces and radii. At the last possible shared corner, the two reflected circle paths close on the same branch of the field. Their far-field constraint is incompatible with the local corner equation. [Full theorem and final junction](one-wave-for-all-convex-line-and-circle-walls.md) · [Geometric reduction](one-wave-for-convex-walls-with-tangent-straight-sides.md) · [Circular vertices](one-wave-for-intersections-of-planar-disks.md)

**An open dense set of finite planar convex lists is separated by every single wave, uniformly over Hausdorff perturbations of all list entries.** Each list has one positive tolerance for every frequency and direction. The variations include arbitrary convex bodies with corners. Every tuple of distinct disk templates also admits such neighborhoods. For each fixed convex body, an open dense set of rivals admits such product neighborhoods with that fixed body. Every fixed finite list of planar convex \(C^1\) bodies is distinguished at every frequency by all directions outside one finite set depending on the list. Even for two rough, strictly nested convex bodies there are only finitely many possible matching frequency-direction pairs. [Robust neighborhoods and density proof](hausdorff-neighborhoods-separated-by-one-wave-at-all-frequencies.md)

**Every smooth obstacle lies on a one-parameter deformation for which every sufficiently small nonzero parameter gives a singleton one-wave list.** Each deformed obstacle is identified by every single prescribed traveling wave at every positive frequency, against all admissible \(C^1\) planar rivals or \(C^{1,\mathrm{Dini}}\) rivals in higher dimensions. The inward deformation can retain the entire sequence of minimum-volume enclosing ellipsoids, their touching components, and prescribed finite-order wall jets. The construction selects the deformation by a Baire argument. It leaves uniqueness for the original obstacle at parameter zero open. [Proof of the simultaneous statement](isolated-marks-and-singleton-one-wave-lists.md)

**Finitely many wall contacts give a deterministic ordering of the entire one-wave list.** Take the minimum-volume enclosing ellipsoid of the candidate, record its volume and the number of components touching it, remove those components, and repeat. If the true wall has nonanalytic germs at a finite set of contacts certifying each ellipsoid and representing each touching component, its sequence is strictly smallest among all matching candidates. This holds at every positive frequency and incidence in every dimension, including for disconnected and nonconvex rivals. Every smooth array can be approximated from inside by one analytic except at the chosen contacts, preserving the actual sequence of ellipsoids. [Proof and exact contact counts](finite-ellipsoid-contacts-order-connected-candidates.md)

For convex component arrays in three or more dimensions, connected curves of marked contacts give an ordering by *individual* component ellipsoid volumes, allowing independent affine changes of every component. A separate support-direction comparison in two or more dimensions gives a strict majority rule even at the half-area endpoint. Arrays with arbitrarily many independently rotated components can also use prescribed sets of marked normals of Hausdorff dimension zero. [Independent affine arrays](one-wave-for-independent-affine-arrays-with-marked-contact-curves.md) · [Majority rule](analytic-support-directions-order-the-one-wave-list.md) · [Finite-regularity proof](singular-normals-of-a-supported-helmholtz-wall.md) · [Planar construction](cantor-support-directions-for-independently-placed-components.md) · [Zero-dimensional marks in all dimensions](hausdorff-zero-marks-for-arbitrarily-many-planar-components.md)

Two exposed circular wall arcs crossing transversely at any angle rule out equal one-wave data at every positive frequency, for arbitrary arc radii. Equal-area crossing pairs can have simultaneous exact double eigenvalues in their two opposite discrepancy lobes and agree with a compatible model through any prescribed finite wall-jet order. The full physical continuation distinguishes them. A rotationally symmetric discrepancy chamber also imposes a lower bound on the multiplicity, even for asymmetric candidates, and a chord-length estimate measures the scattered-field energy required in a discrepancy. [Circular crossings at every angle](finite-reflection-cycle-at-crossing-circular-arcs.md) · [Simultaneous doublets and high-order wall contact](analytic-crossing-lobes-with-late-bending.md) · [Rotational test](cyclic-discrepancy-chambers-without-global-obstacle-symmetry.md) · [Chord-length estimate](chord-length-cost-of-a-one-wave-discrepancy.md) · [Disk sign ceiling](a-ceiling-on-the-disk-conormal-sign-test.md) · [Pocket amplification](both-physical-phases-amplify-at-a-buried-pocket.md)

**A single prescribed wave separates rough enclosing obstacles from rivals with any sufficiently small analytic limiting pocket throughout every bounded frequency band.** Fix a smooth positively curved enclosing template \(Q\) and an analytic Jordan pocket template \(P\). Suppose the enclosing solids converge in filled Hausdorff distance to \(aQ\), and the fluid between the two candidates converges in Dirichlet energy to a translated copy of \(rP\). One fixed lower bound on \(a/r\), depending only on the two templates, suffices. For each frequency ceiling, every sufficiently advanced pair is then distinguished at all frequencies up to that ceiling and in all incident directions. The chamber may be perforated throughout and its resonance can have arbitrary multiplicity. The proof transfers the limiting mode's nodal crossings to paths through the actual fluid, then compares their count with the signs of the enclosing wall's physical conormal. [Perforated-pocket theorem](transferring-nodal-crossings-through-perforated-planar-pockets.md) · [Boundary zero count and smooth reference pockets](analytic-pocket-sign-count-at-arbitrary-multiple-resonances.md)

**A fixed size ratio gives one-wave separation on every bounded frequency band for a buried disk limit.** Let the rough enclosing Jordan solids converge in filled Hausdorff distance to a sufficiently large positively curved reference shape, and let the chambers between the two candidates converge in Dirichlet energy to a disk. For each finite \(K\), all sufficiently advanced pairs are distinguished at every \(0<k\le K\) and every incident direction. The required size ratio is independent of \(K\), while the stage of convergence can depend on it. In a separate explicit perforated family one can retain an exact double eigenvalue at any prescribed frequency while all incident directions distinguish the obstacles. [Full bounded-band proof](a-large-rough-enclosure-separates-a-buried-disk-on-every-bounded-band.md) · [Rough exact-resonance construction](rough-enclosures-with-perforated-resonant-pockets.md)

**One prescribed plane wave gives a deterministic test even when a buried rival has an exact double eigenvalue.** If the planar fluid between two nested candidates converges in Mosco sense to a disk at angular order \(\ell\), then for every sufficiently advanced matching pair every real phase of the enclosing wall's normal derivative has at most \(2\ell\) cyclic sign changes. Four alternating samples disqualify an angular-order-one rival at any radial index. The outer wall may move and material may perforate the pocket. A closed curve following the current of the two shell modes controls all phases at once. The proof also covers asymmetric analytic limiting pockets with an exact doublet. At the first dipole of \(m\) equal disks the bound is \(4m-2\). [Disk proof](all-wall-phases-for-a-perforated-disk-limit.md) · [Asymmetric pockets](wall-phase-counts-at-an-asymmetric-cavity-doublet.md) · [Several pockets](measured-wall-signs-at-several-hidden-disks.md)

For an actual fluid disk \(B_R\) in the chamber there is a sufficient finite-geometry test. When \(T=kR\ge2\) and the outside fluid area divided by \(R^2\) is at most \((100T)^{-32T}\), every matching wall phase has at most \(2\lfloor T\rfloor\) sign changes. At bounded frequencies one can also use small total opening length and a lower energy bound for the surrounding fluid. Localizing the openings yields sharper tests from their cyclic order and, for a connected Jordan rival, from the one outlet communicating with the outer wall. [Explicit area estimate](finite-area-sign-bound-for-a-buried-disk.md) · [Small total opening length](measured-wall-signs-at-a-hidden-disk-resonance.md) · [Ordered openings](sign-changes-from-a-pocket-to-the-measured-wall.md) · [One communicating outlet](one-sign-at-the-outlet-of-a-buried-planar-pocket.md)

Two shrinking openings \(60^\circ\) apart split every circular doublet in a fixed band under the surrounding mixed energy bound, for arbitrary relative opening strengths. A localized opening also splits analytic multiplets under the jet conditions in the proof. Moving the pocket geometry can restore an exact doublet even with a single opening. Three local inner-wall displacements realize this at a prescribed frequency in an asymmetric shell while every incident direction still distinguishes the physical obstacles. [Two separated openings](separated-openings-split-circular-cavity-doublets.md) · [Analytic multiplets](one-localized-opening-splits-analytic-planar-cavity-multiplicities.md) · [Moving doublets](moving-pocket-doublets-and-the-direction-of-an-opening.md) · [Three local controls](three-local-wall-controls-retune-a-single-opening.md) · [Radiation at multiple openings](radiation-at-a-protected-multi-opening-doublet.md)

**One prescribed wave identifies explicit asymmetric analytic ovals against every star-shaped planar rival on a growing frequency band.** For \(f_m(t)=t+m^{-A}(t^2+i t^3+t^m)\), \(A>6\), and all sufficiently large \(m\), the shape \(f_m(\mathbb D)\) is identified at every \(0<k\le c_A m/\log m\) and every direction separately. The proof first forces containment, then uses an escaping curve on which the physical field is nonzero to exclude strict enclosures. Both the degree threshold and the constant in this two-sided result are asymptotic. A separate unit-scale symmetric oval with \(m=1000\) has explicit one-sided cutoffs of \(28.58\) for star-shaped rivals and \(182.45\) for convex rivals. [Growing band and two-sided proof](upstream-escape-for-polynomial-wall-perturbations.md) · [Wall-node and containment proof](polynomial-wall-nodes-order-all-star-shaped-rivals.md) · [Explicit cutoffs](forced-radial-segments-for-polynomial-ovals.md)

For an unrestricted planar rival \(K\) of one of these polynomial ovals, enlarge \(K\) by the known wall resolution \(h\) and fill each enclosed hole. If \(K\) misses any of the true material, one component of the resulting added region must have third Dirichlet eigenvalue at most \(k^2\). This gives a direct rejection test on the proposed rival, including disconnected ones. It gives two-sided uniqueness on the growing band for connected rivals whose \(h\)-offset has connected exterior. A separate spectral argument excludes a nearly closed C-shaped rival when its circular fluid pocket communicates through one sufficiently short arc and the region outside that pocket has its first mixed eigenvalue above the frequency band. The opening splits every disk doublet, even if it has arbitrarily small clearance. [Filled offsets and escape paths](offset-and-escape-tests-for-unrestricted-planar-rivals.md) · [Splitting from a short opening](one-small-opening-splits-circular-cavity-doublets.md)

A shared analytic perturbation also gives a \(C^2\)-dense family of two- and three-dimensional solids in which every distinct pair is separated by every one-wave experiment. Members may have several components, polynomial normal deformations and independent affine placements. An explicit degree-56 radial polynomial yields a three-dimensional template whose affine images of any common volume are distinguished at every frequency. In three dimensions the linking numbers of material and accessible exterior loops also bound the genus of any enclosing matching wall. [Analytic families](one-wave-on-every-affine-image-of-an-analytic-template.md) · [Explicit affine template](polynomial-templates-with-one-wave-affine-volume-uniqueness.md) · [Linking and genus](linking-of-vortices-across-a-matching-wall.md)

**A deterministic ordering selects the true obstacle from the entire one-wave list on a dense class of connected or disconnected solids.** Fix a direction and mark one supporting point of each component where no analytic Helmholtz germ can vanish on its wall. Sort the component heights from largest to smallest. Every different equal-data rival has a strictly larger vector in lexicographic order. Local inward changes can install the marks while preserving each height. For a connected truth, marks at a diameter pair or balanced contacts with its minimum enclosing sphere give selection by diameter or circumradius followed by volume, without any prescribed orientation. All statements hold at every positive frequency and incidence. [Support order, density and asymmetric examples](ordering-the-finite-list-by-component-supports.md)

For nested candidates without a symmetry assumption, one prescribed wave separates every sufficiently advanced pair whose tested shell approaches a ball, box or planar ellipse and retains a connection across the outside wall. This holds throughout any compact positive frequency band, including at arbitrarily multiple cavity eigenvalues. The outer reference body can be asymmetric; the shell can have long thin extensions and the interior passage can have perforations of bounded cutoff energy. [Exposed limiting chamber and entire continuation](an-exposed-limit-of-a-nested-discrepancy.md)

For a ball-shaped cavity sharing an outer wall patch, a collision forces proximity to a reference eigenfrequency and forces the inner wall close to at least one of finitely many prescribed points. If the shell contains \(B_{R-h}\), both the squared-frequency detuning and the \(n\)th power of the smallest site clearance are bounded by \(C(h+|W\setminus B_R|)\). A separate measured-data estimate gives a positive far-field gap at every frequency in a compact band for exposed balls or boxes, even when an additional hidden cavity is at a simple resonance. [Quantitative screening and moving openings](quantitative-screening-at-a-resonant-cavity.md) · [Visible and hidden cavity test](visible-cavities-and-hidden-resonant-dimensions.md)

A single \(C^2\) wall point with a specified rational graph rules out every properly contained admissible rival at every frequency in dimensions three and higher. The note constructs strictly convex examples with trivial Euclidean symmetry and any prescribed finite order of differentiability. Its obstruction is a fixed-sign polynomial factor forbidden in the leading harmonic Taylor term of a physical field. [Rational wall germ and explicit examples](rational-wall-germs-and-buried-scatterers.md)

At the first planar shell resonance the two physical phase charges must obey a quantitative minimum separation computed from the actual shell eigenspace. In a shell where the total is zero-free, a band of magnetic eigenvalues must lie strictly below the tested energy at every nonintegral flux. For comparison, allowing a local self-adjoint differential boundary condition on the smaller wall can reproduce any prescribed finite bank exactly. Its nonzero Dirichlet trace explains the limitation of that boundary model in the sound-soft problem. [Magnetic eigenvalue and charge tests](magnetic-band-gap-from-a-single-wave-shell.md) · [Local differential boundary model](local-lossless-differential-law-on-a-buried-wall.md)

One angular part of a single oblique incident wave identifies any two regular closed \(M\)-fold symmetric solids in the same cylinder of radius \(a\) when \(ka\le j_{\lfloor M/2\rfloor,1}\). Their axial lengths, component counts and relative positions along the axis are unrestricted. The rotation is shared by the pair. For a fixed smooth reference with that symmetry, the same test gives a positive measured gap between an arbitrary buried symmetric obstacle and every sufficiently squeezed outer solid, including asymmetric outer walls. [Exact cylinder test](one-angular-part-for-finite-cyclic-lists.md) · [Uniform gap using one angular part](one-angular-component-separates-buried-cyclic-scatterers.md)

The rotation test can be applied inside a single slab of a connected three-dimensional obstacle. Its two ends can run through common circular necks into arbitrary different remote pieces. Consequently a finite candidate list is distinguished if each pair differs in one qualifying slab, even when the complete solids have no global symmetry and the axis differs between slabs. For a dihedral group with \(M\) mirror lines the alternating measurement admits the larger threshold \(ka\le j_{M,1}\) for directions off the mirrors. The finite reflection-group calculation also gives an explicit octahedral test. [Connected local pieces and proof](one-angular-part-for-finite-cyclic-lists.md#connected-obstacles-with-different-rotation-axes-on-different-segments) · [Mirror and octahedral tests](one-traveling-wave-for-finite-reflection-groups.md)

At a ball, \(p\) distinct prescribed incidences give a positive measured gap between every compact buried scatterer and every sufficiently squeezed outer solid whenever \(2p\) exceeds the number of ball eigenvalues strictly below \(k_+^2\). This includes antipodal waves and gives one wave through and slightly beyond the first dipole. For any smooth solid of revolution, a single incidence away from the axis separates any buried scatterer with the same rotational symmetry throughout any compact positive frequency band, even with trapping and an asymmetric outer wall. [Spectral count, arbitrary burial and general reference solids](a-measured-gap-for-arbitrary-buried-scatterers.md)

**At any prescribed frequency and in every dimension, one traveling wave identifies all regular closed solids in a common connected Lipschitz enclosure whose walls lie in a sufficiently thin inward boundary layer.** The interior core may be fluid for one candidate and solid for another, even at an arbitrarily multiple cavity resonance. The result also allows a small positive capacity of wall inside the core. For exactly localized walls there is a finite eigenvalue test and an explicit width for balls and squares. The same wave covers an arbitrarily large array of possible occupied cells under the open-cell support condition. [One-sided proof and explicit tests](one-wave-for-walls-in-an-inward-collar-at-any-frequency.md)

A reference deformation supported on a preassigned open wall patch gives a two-sided layer of one-wave identification throughout a whole bounded frequency band, including all its degeneracies. A rectangular example gives explicit dimensions. For an outer solid with an arbitrary buried rival, a collision requires at least two eigenvalues strictly above one in a finite matrix of harmonic extension energies. For a long cylinder in its first transverse band, a rival matching a wall near the outer boundary must put a positive capacity of wall in two separated interior slabs. [Two-sided layer and rectangular bounds](one-wave-in-two-sided-layers-at-a-multiple-resonance.md) · [Capacitary matrix and slab tests](two-capacitary-directions-and-interior-cross-sections.md)

In the planar disk a true solid made of at most \(M\) star-shaped pieces is distinguished from every smooth rival in the disk through \(kR\le j_{1,1}+10^{-33}/M^4\). This includes rivals contained in the truth and permits disconnected solids on both sides. The positive margin is explicit and small. [Shared-component harmonic measure and proof](star-shaped-pieces-through-the-disk-dipole.md)

Two independently moving smooth walls within \(Mh^3\) of nominal parallel walls spaced by \(h\) are distinguished by every single incidence for \(k^2\le\pi^2/h^2+E\), for each fixed \(E\) and all sufficiently small \(h\). The comparison allows folds and unbounded curvature on both walls. It includes any prescribed finite number of shell eigenvalues as \(h\) tends to zero, including exact double levels. [Effective operator, interior probe and finite lists](two-rough-walls-at-the-first-transverse-band.md)

A near-spherical outer solid in three dimensions is distinguished at every frequency by one prescribed incidence from any buried star-shaped solid having a whole segment of star centers of fixed length. In all dimensions \(n\ge3\) there are corresponding results for a disk of star centers of dimension \(n-2\), star-shaped solids of revolution, and dense forests of radial spikes with angular capacities distributed over a spherical mesh. The spike comparison permits all positive strengths of the limiting inverse-square potential. [Star centers and revolution](squeezed-spheres-and-star-kernels-of-codimension-two.md) · [Dense spike arrays](squeezed-spheres-and-dense-radial-spikes.md)

**One prescribed wave identifies a true obstacle of capacity at most \(1-\eta\) times its enclosing ball's capacity against every regular closed rival in that ball, throughout \(0<kR\le j_{n/2,1}+\epsilon(n,\eta)\).** This holds in every dimension \(n\ge2\), including disconnected solids. At a sequence of collisions approaching the endpoint both candidates must saturate the ball capacity. The smaller member of a nested pair must impose the full Dirichlet condition on the limiting sphere while losing capacity on interior compact sets. A bounded total capacity spread among arbitrarily many sufficiently small pieces guarantees a strict deficit. [Proof, capacity convention and array estimate](full-screen-limit-at-the-ball-dipole.md)

In the plane, an exposed nonanalytic wall point of a matching finite list forces every candidate to possess a nonanalytic wall there, after removing material components common to the whole list. The residual filled union has only finitely many corners. The wall-point test can distinguish a pair even when every positive parallel body passes the subanalyticity test. [Common nonanalytic wall points and example](nonanalytic-marks-on-the-filled-planar-union.md)

For a smooth outer solid in three dimensions whose wall is a topological sphere and whose exterior is simply connected, the dimension of the scalar outer conormal kernel equals one plus the nullity of an explicit outgoing Robin problem. The one-dimensional subspace is generated by the actual physical conormal. It is the whole kernel for a ball at every frequency. For any fixed connected smooth solid in dimensions three and higher and fixed incidence, additional solutions are confined to a discrete set of frequencies. The remaining test for a nested collision is whether the physical conormal belongs to the shell eigenspace's conormal traces. [Conormal equation and proof](outer-conormal-kernel-and-directional-robin-problem.md)

At **every frequency**, any convex enclosing rival matching a fixed smooth obstacle in two or three dimensions lies within a bounded distance of the forward incident ray, including when the inner obstacle traps rays. Two prescribed distinct incidences therefore confine all simultaneous convex enclosing rivals to one frequency-independent ball. In the plane, for each \(b<R\), one prescribed wave at each positive frequency separates every star-shaped solid in \(B_b\) from every smooth outer solid squeezed between concentric disks of radii \(R-\epsilon\) and \(R+\epsilon\), for some \(\epsilon>0\) depending only on the two radii. [Forward-ray and volume estimates](volume-and-width-of-a-trapping-obstacles-enclosing-rivals.md) · [Uniform circular squeeze](one-wave-for-squeezed-circles-and-buried-star-shaped-solids.md)

The spherical squeeze separates every buried convex solid in every dimension \(n\ge2\), and every buried star-shaped solid that is the union of at most \(M\) convex pieces if the width can depend on \(M\). On each compact positive frequency band the outer and inner classes have a positive uniform \(L^2\) far-field gap for a sufficiently small squeeze. A fixed Lipschitz solid also has a positive far-field gap from sufficiently fine arrays of bounded summed capacity in a sufficiently thin collar of its boundary. For a smooth limiting wall and vanishing interior capacity, full screening from one prescribed traveling wave persists at simple cavity resonances. [All-dimensional spherical squeeze](squeezed-spheres-and-buried-convex-solids.md) · [Lipschitz gap](full-screen-limit-at-the-ball-dipole.md) · [Smooth cavity resonances](smooth-interface-traces-at-cavity-resonances.md)

For strictly nested planar Jordan obstacles a single prescribed field must also contain isolated phase vortices in its shell when its boundary conormal phase has stationary points. For example, one such point with nonzero conormal on each wall forces vortices of both winding signs between them. The counts add along nested chains of the deterministic candidate list. [Vortex count from both endpoint walls](wall-phase-turning-and-isolated-shell-vortices.md)

**For every \(m\ge4\), any \(m\) distinct prescribed planar directions identify every compact regular closed sound-soft solid with connected exterior among all such rivals in a common disk of radius \(R\) when \(kR\le\sqrt{\lambda_{3m}(B_1)}\).** The eigenvalues are Dirichlet and counted with multiplicity. For six and seven directions the proof gives positive margins above \(9.76102313\ldots\) and \(9.93610952\ldots\), respectively. A transparent standing-wave relation costs additional eigenfunctions in the obstacle material. A compactness argument rules out concentration on the whole enclosure circle even when orientations merge. [Proof and endpoint tests](six-and-seven-prescribed-waves-in-a-disk.md) · [Rank lost to antipodal relations](antipodal-rank-from-a-curved-nodal-factor.md)

In dimension \(n\ge3\), every list of \(m\ge1\) distinct directions works for arbitrary regular closed solids with connected exteriors in a common closed ball through \(kR\le\sqrt{\lambda_{2m+1}(B_1^n)}\). The earlier chamber count gave the strict inequality. The new proof includes equality, and gives a uniform positive margin whenever a transparent relation occurs. In three dimensions three or four waves give a positive margin above \(5.7634591968\ldots\), and six, seven or eight give a positive margin above \(6.9879320005\ldots\), for all angle choices. [Closed-ball theorem and spherical harmonic proof](prescribed-waves-in-a-higher-dimensional-ball.md)

**Six fixed planar directions identify explicit connected analytic obstacles of arbitrarily large electrical diameter against every compact regular closed rival with connected exterior.** Each example contains an arbitrarily long straight segment, is less than \(1.04\) wavelengths wide, and has empty star kernel. The same directions work for all lengths and can even be chosen in arbitrarily narrow opposite arcs. Fourteen directions give connected examples of unbounded electrical diameter in three dimensions. For the planar three-axis geometry the proof identifies every obstacle supported on a regular zero level of any real standing wave on the axes, with arbitrary coefficients and phases. A transparent superposition restricts the possible walls, and the simple ground state of each remaining region excludes the last rival. The eight-direction construction gives transverse width at most one wavelength. [Six directions and the dimension lift](six-fixed-waves-for-long-connected-obstacles.md) · [An eight-direction family](fixed-waves-for-arbitrarily-long-connected-nodal-obstacles.md) · [Other standing-wave families](generic-extra-waves-for-transparent-planar-solids.md)

Six is the minimum for the transparent-superposition method on a smooth closed planar wall. No nonzero complex sum on five or fewer directions can vanish along such a wall. Thus any five distinct far-field columns of a sound-soft obstacle with an accessible closed \(C^1\) wall component are complex-linearly independent. A five-term sum can vanish on a curved open arc, and the note classifies that exceptional configuration. The six-direction uniqueness result also covers singular walls with transverse nodal crossings when each band has at most one saddle height, including an explicit cornered example. [Five-wave impossibility and sharp open-arc example](five-plane-waves-and-closed-planar-walls.md) · [Six-wave theorem at singular heights](six-native-waves-at-isolated-saddle-heights.md)

In every dimension \(n\ge3\), any \(2n+1\) distinct far-field columns of a single obstacle with a closed \(C^1\) wall component on its connected exterior are complex-linearly independent. A transparent finite superposition therefore requires at least \(2n+2\) directions, even at a multiple interior eigenvalue. In three dimensions this gives a lower bound of eight for the method, while fourteen suffice in the long connected construction. [Closed-hypersurface proof](minimum-wave-count-on-a-closed-hypersurface.md)

At every size, one prescribed traveling wave identifies all bounded \(C^1\) obstacles whose open real-analytic wall patches are planar, among obstacles in that class, in any dimension. This permits nonconvex and disconnected obstacles and surfaces with both flat faces and curved nonanalytic regions. For arbitrary candidate shapes, the squared norm of the physical scattered field on any discrepancy chamber strictly exceeds half its volume. This gives a candidate-specific finite-list bound and a sufficient test for one-wave uniqueness. [One-wave class theorem](one-wave-flat-and-nonanalytic-wall-patches.md) · [Energy test for the finite list](scattered-energy-cost-of-a-finite-list-split.md)

For a finite list of \(C^2\) candidates matching one wave in any dimension, let \(\delta_i\) be the fraction of directions in which candidate \(i\) has no component with a unique, real-analytic, strictly positively curved support point. Then \(\sum_i\delta_i\le1\). A class with \(\delta_i>1/2\) therefore has at most one member per datum, with no restriction on size. The filled union of a matching list is a Lipschitz obstacle reproducing the same far field. After deleting components common to all, its positive outer parallel bodies are globally subanalytic, and it has only finitely many positive critical distances. [Support-direction count, filled union and offsets](parallel-surfaces-of-matching-obstacles.md)

**Any two distinct prescribed plane waves identify every planar compact regular closed sound-soft obstacle with connected exterior in a common disk throughout \(kR\le j_{3,1}+\epsilon\), where \(j_{3,1}=6.3801618959\ldots\) and \(\epsilon>0\) is universal.** Each obstacle is the closure of its interior and can be disconnected. Opposite directions and arbitrarily close directions are included. Every collision would require seven Dirichlet modes in a discrepancy chamber, including four at the measurement frequency. At the disk threshold even a capacitary limit of such chambers with seven low modes can have multiplicity at most two. The proof gives no numerical value for the margin. [Variational proof for rough obstacles](few-prescribed-waves-for-planar-regular-closed-solids.md) · [Strict margin and spectral proof](two-prescribed-waves-above-the-disk-sextupole.md) · [Seven-mode count for arbitrary chambers](two-wave-disk-bound-by-native-eigenfunction-products.md) · [Multiplicity transfer using one physical wall arc](planar-multiplicity-from-one-dirichlet-arc.md)

At unrestricted size, six fixed planar incidences in arbitrarily narrow opposite arcs identify every finite selection from an explicit family of quasiperiodic nodal ovals against arbitrary rivals. Each selection may have arbitrarily large diameter and arbitrarily many components. The same note gives a lower bound for chamber multiplicity when several incident directions approach a common axis and its opposite. [Angular derivatives and the six-wave family](antipodal-angular-jets-on-a-planar-wall.md)

For arbitrary lists of **three, four and five** distinct waves, the respective planar disk bounds are \(j_{1,2}+\epsilon_3\), \(j_{2,2}+\epsilon_4\), and \(j_{5,1}+\epsilon_5\), with reference values \(7.01559\), \(8.41724\), and \(8.77148\). At the three-wave threshold any limiting obstruction would concentrate on a circular interface. Multiplying its traces by \(e^{i\theta}\) and \(e^{-i\theta}\) contradicts a strict inequality among the radial derivative jumps. The margins are positive and qualitative. [Disk bounds for three to five waves](three-to-five-prescribed-waves-in-a-disk.md) · [Three-wave interface proof](three-prescribed-waves-above-the-second-disk-dipole.md) · [Four-wave quarter-circle proof](four-prescribed-waves-above-the-second-disk-quadrupole.md)

At a prescribed frequency one can build smooth strictly nested obstacles whose shell eigenspace has **any specified finite multiplicity**, with every eigenfunction continuing across a common wall into an infinite strip. In the construction every individual plane wave distinguishes the pair. This identifies exactly where extrapolating a chamber multiplicity count alone to unrestricted electrical size loses the physical scattering condition. [Construction and plane-wave test](high-multiplicity-smooth-membranes-with-a-common-wall-arc.md)

In every dimension, an open planar supporting patch of a bounded \(C^1\) true wall distinguishes it from every rival lying strictly on the interior side of the supporting plane, at every frequency and for every nonzero entire Helmholtz incident field. This includes all traveling waves and their nonzero finite superpositions. Reflection across the support plane would force a matching field to have zero scattering, and the entire incident field would then vanish on a closed smooth wall with a planar patch. A local tangent argument excludes such a wall. [Flat supporting patch and arbitrary entire incidence](high-multiplicity-smooth-membranes-with-a-common-wall-arc.md)

For \(n\ge3\), a smooth cylindrical or conical wall patch exposed to the common exterior distinguishes the obstacle from a rival strictly inside the associated infinite cylinder or cone. This holds at all frequencies for every nonzero finite coherent sum of plane waves. The trace along each straight ruling reduces to a one-dimensional exponential sum, and the flux in the exterior of the cylinder or cone determines the scattered field. [Cylindrical and conical patches](cylindrical-and-conical-support-patches.md)

For planar \(C^2\) candidates at **any electrical size**, a split in the deterministic list costs at least \(3m+1\) enclosure modes for every prescribed list of \(2\le m\le5\) distinct directions. If the chosen reporting enclosure has \(N\) modes strictly below \(k^2\), this gives at most \(2^{\lfloor N/(3m+1)\rfloor}\) candidates, and at most \(1+\lfloor N/(3m+1)\rfloor\) connected candidates under the same enclosure and spare-ball hypotheses. One can subtract verified exterior modes and charge material components when a standing wave is transparent. [Updated finite-list and connected-list bounds](finite-list-for-prescribed-columns.md)

In a common planar enclosing disk of radius \(R\), every prescribed single wave identifies **a connected true \(C^2\) obstacle among all admissible rivals**, including disconnected rivals, through \(kR\le j_{1,1}+\epsilon\) for a universal positive margin. Each individual exterior is connected. The additional proof eliminates a rival formed by adding a detached component, using the conformal map of the unchanged obstacle and a relative Green-function estimate on a small-area fluid domain. The full connected-true margin is qualitative. If the filled union is connected or the two solids have no entire connected component in common, the explicit choice \(\epsilon=10^{-22}\) works. [Detached-component exclusion](strict-disk-enclosure-gap-against-detached-additions.md) · [Explicit bound](explicit-single-wave-margin-above-the-disk-dipole.md) · [Initial connected-pair reduction](strict-disk-enclosure-gap-for-connected-pairs.md)

For a planar sound-soft obstacle symmetric about a diameter of the enclosing disk, a wave sent along that diameter identifies it among **all** admissible rivals through \(kR=j_{2,1}\approx5.1356\). Arbitrarily many components are allowed on both sides. The finite-list bound forces any rival to inherit the mirror, and the third reflection-even disk eigenvalue then excludes the remaining pair. The same identification follows from mirror symmetry of the data if the true solid meets that diameter in an empty or connected set. [Axial accessibility and reflection](axial-gaps-and-exchanged-generators.md) A connected true obstacle with nontrivial rotational symmetry has a strict margin above \(j_{1,1}\) for arbitrary incidence against unrestricted rivals. [Mirror and rotational symmetry proofs](axial-mirror-and-detached-disk-chambers.md)

For any sequence of collisions approaching the first disk dipole from above, the separately exposed shared components intercept over 15.7% of exterior harmonic measure from infinity in the limit inferior (over 25.9% for nested pairs). For a connected obstacle plus one detached addition, the added component has harmonic measure \(O(\sqrt{(kR)^2-j_{1,1}^2})\), and the physical field inside it is exponentially small in the reciprocal of that square root in unit-disk coordinates. [Harmonic measure and the limiting angles](harmonic-measure-of-shared-components-at-the-disk-threshold.md) · [Quantitative screening](complete-harmonic-screening-on-disk-arcs.md) · [Detached chamber and the size of an open gap](exponential-darkening-of-a-detached-disk-chamber.md)

For a fixed list of \(L\) distinct smooth obstacles with connected walls, a common high-frequency match at **any \(m\) distinct prescribed directions** requires at least \((L-1)m\) exterior Dirichlet resonances across the list within \(e^{-ck}\) of the measured wavenumber. The count is uniform even when the directions cluster faster than any prescribed rate. For a strictly nested pair the inner obstacle alone supplies all \(m\) poles. [Clustered-wave proof](coalescing-illuminations-and-the-finite-list-resonance-count.md)

For a smooth positively curved true body, any rival confined strictly behind one of its transverse support planes that reproduces the single far-field column to a sufficiently small fixed positive error must generate an exponentially large field on a specified sphere outside the rival. The rival may trap rays and may vary with frequency. For star-shaped rivals whose enclosure misses positive area of the true projection, every nonempty open forward window of angular scale \(1/k\) already gives a uniform positive measurement gap. [Reflected rays and angular momentum](reflected-rays-and-buried-rival-far-field-gaps.md) · [Forward-aperture estimate](forward-aperture-and-missing-projected-area.md)

For a specified strictly nested pair the interior layer potentials of the shell give an exact finite calculation of matching complex plane waves. At shell multiplicities two and three at most one simple complex incidence can survive. A lossless reciprocal boundary model on a buried ball realizes a real root at the first doublet, which shows why a universal exclusion would have to use additional properties of a Dirichlet inner wall. [Invariant interior layers and boundary models](invariant-interior-layers-and-a-reciprocal-doublet.md) · [Sign transitions of the outer boundary form](angular-inertia-of-the-outer-dtn-form.md)

In a planar enclosing disk of radius \(R\) there is a universal \(\epsilon>0\) such that every single plane wave separates every distinct nested pair with connected outer solid through \(kR=j_{1,1}+\epsilon\). There is also a uniform interval for a convex true obstacle against arbitrary admissible rivals in that disk. In three dimensions, a chain of nested sphere-topology zero walls with nowhere-zero conormal requires a distinct compact charged vortex component in each intervening shell. [Disk enclosure proof](strict-disk-enclosure-gap-for-nested-pairs.md) · [Closed vortex cycles](closed-vortex-cycles-between-zero-walls.md)

For a fixed smooth convex obstacle of positive principal curvatures in \(\mathbb R^n\), the \(n+1\) vertex directions of **any regular simplex** force every matching \(C^2\) rival strictly inside the true obstacle unless the two are identical, once \(k\) exceeds a threshold for the true body. A single nonanalytic boundary point excludes this last possibility, even for disconnected rivals. For an analytic true wall, the distance of any surviving rival from that wall grows in units of \(\log(2+k)/k\) as \(k\) increases in fixed length units. One finite enlargement of the simplex also identifies all marked shapes in a smooth compact family of positively curved templates, at all positive scales, poses and frequencies, against unrestricted \(C^2\) rivals. A prescribed antipodal pair confines every protruding part to a shrinking neighborhood of the points where the incident rays graze the wall. [Simplex theorem and a marked example](simplex-illuminations-for-a-positively-curved-wall.md) · [Quantitative interior clearance](simplex-burial-depth-and-frequency-slopes.md) · [Two opposite waves](antipodal-confinement-at-the-true-silhouette.md)

If the true obstacle fits in a ball of radius \(R\), a single preset bank of at most \(C_n(1+kR)^{n^2/(n-1)}\) directions identifies it against all bounded regular closed rivals with connected exterior. Only the true obstacle has the radius restriction. Its center is arbitrary, and the true obstacle can be any regular closed solid with connected exterior. There is also a size-only threshold above which every tuple of distinct directions works, even if they cluster. For compact screens, the surviving additions lie quasi-everywhere in the measured common nodal set after filling bounded cavities. [Size-only polynomial count](polynomial-illumination-count-from-true-radius-alone.md) · [Proof for rough solids and screens](finite-waves-for-arbitrary-regular-closed-solids.md)

For a fixed smooth obstacle, even one that traps rays, a preset angular grid of mesh \(1/(4\lceil\log(2+k)\rceil)\) confines every matching bounded \(C^2\) rival to a ball independent of \(k\ge1\). The grid is independent of the obstacle. The radius depends on the true obstacle. Adding directions up to a total of \(O_K((1+k)^n)\) then identifies it by the enclosing-ball eigenvalue count. Two arbitrary distinct directions already give radius \(O_{K,d_1,d_2}(k^{(n-1)/(n+3)})\). [Logarithmic grid and eigenvalue count](logarithmic-angular-grid-for-all-rivals.md) · [Two-direction bound](two-directions-confine-unrestricted-trapping-rivals.md)

For a fixed pair of distinct obstacles with connected walls, even when they cross, only finitely many frequency-direction pairs can match if both physical conormals grow subexponentially. This includes any two smooth strictly star-shaped obstacles. For a fixed list of \(L\) distinct smooth obstacles with connected walls and arbitrary trapping, a high-frequency match for \(m\) angularly separated directions requires at least \((L-1)m\) exterior resonances across the list within \(e^{-ck}\) of the measured wavenumber, counted with multiplicity. The exponent and threshold depend on the list and angular separation. [Transverse support and the finite set of matches](upstream-support-point-for-arbitrary-fixed-pairs.md) · [Resonance multiplicity proof](exponentially-close-resonances-for-nested-matches.md) · [Exterior growth on fixed plane disks outside the convex hull](exterior-plane-growth-at-fixed-pair-matches.md)

Around each smooth strictly star-shaped obstacle, one neighborhood in the smooth boundary topology is pairwise distinguishable by **every single direction at every positive frequency**. This permits arbitrary smooth normal deformations in the neighborhood. In any dimension \(n\ge2\), for a compact family of strictly star-shaped templates in the smooth topology, one sufficiently fine preset finite grid also distinguishes *all* positive dilates, rotations and translates, at every frequency. For convex templates of positive curvature every sufficiently large collection of distinct incidences works, and a single arbitrary direction suffices once the larger electrical diameter exceeds a family-dependent threshold. [Local result and proof at a curved cap](zero-free-cap-on-a-nonconvex-obstacle.md) · [Uniform result over sizes and placements](scale-and-placement-free-preset-waves.md)

For a true ball of radius \(R\) and any smooth star-shaped rival inside a concentric ball of fixed radius \(b<R\), a single incidence has a positive asymptotic lower bound on the squared far-field discrepancy at high frequency, uniformly as the rival varies. The lower bound in the usual far-field normalization is \(2\omega_{n-1}(R^{n-1}-b^{n-1})\), where \(\omega_{n-1}\) is the volume of the unit \((n-1)\)-ball. [Partial-wave proof and the near-match test for trapping rivals](buried-rivals-ball-partial-wave-gap.md)

For convex obstacles with a common bound on diameter divided by inradius, corners and unbounded curvatures are allowed. For each relative resolution \(\delta>0\), one fixed finite angular net separates every pair at Hausdorff distance at least \(\delta\) times the larger diameter, at every frequency, scale and placement. At large electrical diameter, one prescribed wave already determines the projection perpendicular to incidence to that resolution. [Silhouette and finite-grid proof](convex-silhouettes-without-curvature-bounds.md) · [Fourier estimate on moving boundaries](rough-indicators-for-free-helmholtz-fields.md)

For every compact finite-dimensional model of smooth positive radial graphs about a common center, **one fixed finite set of incident directions identifies the obstacle at every positive frequency**. Every sufficiently fine angular net works, including any rotation of a sufficiently fine equally spaced planar grid. Around every smooth strictly star-shaped obstacle in any dimension \(n\ge2\), one geometry-dependent ball in any fixed finite-dimensional space of smooth normal deformations is pairwise distinguishable by every single wave at every frequency. Both walls may move and cross. On the whole compact radial model the one-wave list has a positive minimum coefficient separation independent of frequency and direction. For strictly nested compact models, including dilations of a nonconvex strictly star-shaped obstacle on a compact positive scale interval, every one-wave list has at most one entry at all sufficiently high frequencies. [Local theorem, compact-model bounds, and proof of the fixed angular grid](finite-dimensional-one-wave-lists-at-all-frequencies.md)

For a fixed smooth obstacle with a polynomial high-frequency bound on its physical conormal, one wave distinguishes all sufficiently thin enclosures of normal height \(h a\), uniformly in \(k,d\), when the positive profiles have a common lower bound and bounded smooth norms. This includes nonconvex strictly star-shaped obstacles. In two and three dimensions the geometry of an enclosure away from a single approaching transverse illuminated patch can be arbitrary when the product of the local thickness profile and the incidence cosine varies there. A fixed **Lipschitz star-shaped inner obstacle and any fixed \(C^1\) strict enclosure** in dimensions two and three have only finitely many matching \((k,d)\) pairs across the whole frequency axis. [Thin enclosures in all dimensions](thin-enclosures-at-all-frequencies.md) · [One close patch](one-close-illuminated-patch.md) · [Transverse support proof for fixed enclosures](transverse-support-gap-for-fixed-enclosures.md) · [Alternative reflected-wave proof for convex enclosures](curved-reflected-ray-at-a-fixed-enclosure.md) · [Support tests for a positively curved inner obstacle](illuminated-support-and-convex-hull-neighborhoods.md)

Even for a trapping planar obstacle, every matching exact parallel shell of sufficiently small width \(h\) must satisfy \(kh>(L/h)^\delta\) for some \(\delta>0\), where \(L\) is wall length. For heights \(h+h^3W_h\) with uniformly smooth \(W_h\) the lower bound is \(c\log(L/h)\). [Growing-frequency bound](growing-transverse-wavenumber-in-parallel-shells.md) · [Bounded bands including transverse thresholds](thin-normal-shells-beyond-the-first-band.md) · [Variable widths with exposed extrema](variable-width-shells-at-exposed-extrema.md) · [First bands and fixed inner geometry](thin-shells-at-a-fixed-nonconvex-obstacle.md)

At arbitrary shell multiplicity a finite matrix of boundary integrals tests the possible matching directions. A deterministic family of nested, individually asymmetric analytic planar ovals has two consecutive exact doublets followed by an exact triple; every individual real plane wave distinguishes each constructed pair at every positive frequency. The circular annulus crossing used in the construction was already recorded by Bobkov. [Matrix test and three-dimensional examples](momentum-at-higher-shell-multiplicities.md) · [Asymmetric planar triple and its circular antecedent](transverse-radiation-and-an-exact-shell-triplet.md) · [Necessary geometry at a planar second eigenvalue of multiplicity three](spherical-map-at-a-first-shell-triple.md)

For every \(M\) there is a fixed pair of strictly nested, individually asymmetric analytic convex ovals whose shell has \(M\) consecutive exact double eigenvalues after the ground state. Each single incident direction distinguishes this pair at every frequency through the last of these doublets. At every one of the doublets, translating the inner oval in any direction moves the two eigenvalues in opposite directions to first order. The bilinear pressure of a matching traveling wave forbids that behavior in the translation perpendicular to incidence. The perturbations compute a condition on the original pair; no second scattering measurement enters. [Construction for \(M\) doublets](asymmetric-annuli-with-indefinite-translation-pencils.md) · [Translation criterion and low angular moments](transverse-translation-at-a-shell-doublet.md)

For a fixed smooth, positively curved planar obstacle and one incident direction, only finitely many strictly enclosing connected rivals can match across the entire positive frequency axis, counting the frequency and rival together. A fixed choice of nonanalytic marks with outward normals positively spanning the plane extends the count to all connected rivals. Convex enclosing rivals have a common minimum clearance from a fixed \(C^2\) true obstacle on each compact frequency band, and their exact frequency and angle locus has finitely many analytic pieces. Near a first-shell match, all smooth exterior zero walls have a common clearance even without convexity or analyticity of the inner obstacle. With a fixed real-analytic *outer* obstacle, one supported nonanalytic mark of a buried rival forces a cap of positive size at every frequency. [All-frequency count and a specified asymmetric oval](all-frequency-list-of-enclosing-obstacles.md) · [Convex enclosures with both wave parameters varying](convex-enclosing-rivals-over-the-wave-parameters.md) · [Local list at an arbitrary first-shell pair](subanalytic-upper-lists-at-nonanalytic-walls.md) · [Fixed outer wall and support gap](nonanalytic-inner-wall-uniform-frequency-gap.md)

Suppose two connected obstacles \(K\Subset D^\circ\) match one prescribed plane wave and their shell \(C=D^\circ\setminus K\) is connected. Let \(r\) count the connected regions of the shell where the inner obstacle's total field is nonzero and \(N\) the Dirichlet eigenvalues of the shell strictly below \(k^2\). In every dimension at most \(r-1\le\lfloor(N-1)/3\rfloor\) other connected matching candidates can both extend outside \(K\) and fail to contain \(D\). Thus four to six lower eigenvalues allow at most one such candidate. Two crossing planar candidates strictly between the endpoints require at least ten lower shell modes. [Assignment to distinct shell interfaces](finite-list-compactified-exterior-separation.md) · [Ordering and symmetry inheritance](first-shell-intersection-and-symmetry.md) · [Crossings and disconnected competitors](finite-list-across-a-nested-shell.md)

For a connected planar obstacle \(K\) whose wall has no open analytic arc, the entire list is determined by the smooth simple closed zero curves of its total field in its exterior. Each choice of curves with disjoint filled interiors and disjoint walls gives exactly one candidate. In particular \(K\) is unique precisely when there are no such curves. A list consisting exactly of \(K\) and one connected enclosing obstacle \(D\) occurs precisely when \(\partial D\) is the only such curve. [Exact two-candidate criterion](zero-curves-and-the-two-candidate-case.md) · [Allowed crossing angles at a given shell index](angles-of-crossing-intermediate-walls.md) · [Spectral cost of a symmetry orbit](symmetry-of-the-finite-shell-list.md)

Fix a smooth planar outer obstacle of strictly positive curvature. At all sufficiently large frequencies it cannot match a strictly smaller obstacle at the first shell resonance, even if both obstacles are asymmetric. Along any sequence of such matches, the number of strictly lower shell modes must grow faster than \(k\ell\log(2+k\ell)\) for any fixed reference length \(\ell\). The estimate is uniform in incident direction and follows from a single connected nonzero region of the smaller obstacle's physical field. [High-frequency shell count](high-frequency-index-of-one-ambiguity-chamber.md) · [Tangent and point-source tests at the first resonance](first-shell-doublet-tangent-at-one-point.md) · [Local deformations preserving the shell doublet](local-deformations-at-an-actual-shell-doublet.md) · [Nonsymmetric neighborhoods of mirror catalogues](nonsymmetric-neighborhoods-of-mirror-shells.md)

In a reflection-symmetric planar enclosure \(\Omega\), a single mirror-symmetric axial far-field column has at most one convex \(C^2\) generator when \(k^2\le\lambda_4^D(\Omega)\). The competing convex obstacles can have arbitrary orientation. Reflection of an asymmetric convex generator would give a nonnested pair and require six enclosure modes. For nested candidates the new step rules out two even real second eigenfunctions on the shell using Kiwan's nodal-line theorem. For shapes sharing a specified axis with interval perpendicular sections, every direction is covered through the fourth eigenvalue and every nonaxial direction through the sixth. [Uniqueness theorem and finite-list extension](mirror-enclosure-single-wave.md) · [Proof on the shell](mirror-even-first-annular-resonance.md)

For a specified strictly nested sound-soft pair in the plane, one scalar equation using the exterior Dirichlet-to-Neumann map of the outer obstacle is necessary and sufficient for a match at the prescribed wave. Compression to a shell eigenspace of dimension \(m\) gives a polynomial of degree at most \(m\) with nonzero constant coefficient. At a doublet there are at most two directions left to test. In every dimension, a semidefinite real matrix with kernel dimension at most one rules out all directions for the pair. This certificate holds at the first doublet of sufficiently thin circular annuli. [Boundary equation, polynomial and sign criterion](outer-dtn-at-a-shell-doublet.md)

For a specified separated nested pair with a two-dimensional shell eigenspace at the measurement frequency, a rank test on the interior single-layer potentials recovers the unique possible matching direction or excludes every direction. For a bounded planar nonzero chamber at any spectral index, peripheral windings bound the number of spatial points with a common phase and stream value, and its number of ends bounds the total multiplicity of current stagnations. [Interior-layer test](finite-list-interior-layer-test.md) · [Phase winding and stream levels](finite-chamber-stream-degree.md) · [Magnetic flux test](zero-free-chamber-stream-and-flux.md)

**The deterministic one-wave list can be counted separately by material components and by exterior nonzero chambers.** Among candidates with at most \(c\) material components and at most \(b\) bounded nonzero chambers for the measured traveling wave, at most \({b+c\choose c}\) reproduce the datum. In particular, if \(L\) connected candidates match, some candidate has at least \(L-1\) bounded nonzero chambers of its own physical field. Its enclosure-fluid spectrum must pay for those chambers. This sharpens the earlier exponential count without requiring the candidates to be nested. Multiple prescribed directions increase the number of eigenfunctions required by every split. [Two-count theorem and spectral test](finite-list-two-counts.md) · [Original spectral-budget and component bound](finite-list-component-and-wall-audit.md) · [Several prescribed columns](finite-list-for-prescribed-columns.md)

Every putative collision produces a strict nested pair at the same wave in the variational class of regular closed solids by filling one bounded nonzero chamber. Its new boundary can have corners, so this passage does not automatically produce two admissible \(C^2\) obstacles. For a smooth nested pair, equality of the single datum is equivalent to matching the measured outer normal derivative to the traces of the shell's eigenfunctions. [One-chamber reduction](one-chamber-nested-reduction.md) · [Conormal test and limits of the angular identities](finite-list-shell-and-overlap-audit.md)

Further deterministic checks concern [transverse planar wall crossings](finite-list-transverse-seam-review.md), [phase monotonicity at a resonance](finite-list-monotonicity-review.md), [cycles of four candidates](finite-list-cycle-review.md), [counting independent fillings of recovered rooms](finite-list-room-count-review.md), [smoothness of a single-chamber filling](finite-list-chamber-regularity-review.md), and [which derivatives reciprocity gives from the original column](finite-list-reciprocity-derivative-review.md).

Around each bounded Lipschitz sound-soft obstacle with connected exterior, an arbitrarily small smooth random deformation is almost surely determined by **each individual plane wave at every positive frequency and incident direction**, against every bounded regular closed sound-soft rival with connected exterior. In a smooth transverse graph chart one compactly supported law works after each deterministic Lipschitz height translation. The probability concerns the deformed true obstacle. Liu's Theorem 2.1 fixes two obstacles and randomizes the wave; the unrestricted deterministic one-wave problem remains open. [All-wave parameter elimination](all-waves-on-lipschitz-shapes.md) · [Fixed-wave proof](prescribed-waves-on-all-lipschitz-graphs.md) · [One regular test patch](one-regular-patch-random-obstacles.md) · [Rough rival comparison](one-wave-rough-closed-rivals.md) · [Liu (2024)](https://arxiv.org/pdf/2408.10132#page=3)

Fix any sequence of distinct incident directions and any finite bound on the wavelength-scaled Sobolev capacity of the **true obstacle alone**. One finite prefix, chosen before seeing the shape or the data, identifies every true obstacle in this class against every admissible rival. Both objects may have arbitrarily large diameter and arbitrarily many components. The proof removes finitely many unbounded scattering responses and counts the independent Dirichlet states that can fit in the region concealed from infinity. [Capacity theorem](uniform-finite-waves-from-true-capacity.md) · [Uniform charge estimates](bounded-capacity-finite-charge-compression.md)

If the true obstacle fits in a ball of electrical radius at most \(A\), the number of directions can be chosen from the dimension and \(A\) alone. **Every** tuple of that many distinct directions works, even with arbitrarily small angular separations. A separate uniform-prefix argument covers a fixed number of wavelength-sized balls at arbitrary separations and gives a rival enclosure for one true support ball. The restriction rank of \(M\) distinct plane waves on any complex hypersurface is at least \(\lceil M/2\rceil\). [Uniform count for all direction lists](finite-waves-uniform-in-angular-collisions.md) · [One-sided enclosure and separated balls](uniform-prefix-from-one-true-enclosure.md) · [Elementary rank proof](plane-wave-restriction-rank.md) · [Exact rank](exact-plane-wave-rank-on-hypersurfaces.md) · [Finite jet bounds](plane-wave-directions-in-a-hypersurface-trace-space.md)

For any fixed true obstacle and frequency, a **single** direction can be drawn from a predetermined compact set of zero logarithmic capacity on any regular real algebraic arc of the direction sphere. Almost every draw for the constructed probability identifies the obstacle against every rival. The same draw works for any specified countable library of obstacles and frequencies. On each algebraic direction curve only finitely many directions permit a protruding rival. [Angular interpolation and the explicit Cantor law](thin-algebraic-incidence-sets.md)

Each single prescribed wave identifies a true solid containing an entire ball, or a fixed-aspect-ratio planar ellipse, with sufficiently small total capacity of its additions. These additions can attach to the primary or be dispersed arbitrarily far away. The electrical radius has any fixed finite upper bound. For an ellipse the main solid can also change on both sides of a thin wall collar while retaining one open wall arc. [Arbitrary additions to a ball](ball-with-diameter-free-small-capacity-additions.md) · [Angular Green estimate](disk-with-small-capacity-additions.md) · [Ellipse proof](ellipse-with-diameter-free-capacity-additions.md) · [Two-sided changes with one intact arc](moving-primary-and-paired-ellipse-arcs.md)

Two **arbitrarily prescribed distinct waves** identify all sufficiently close solid approximations to a closed spherical Dirichlet screen, through its first cavity resonance and below its second eigenfrequency. Three suitably chosen waves do this for any smooth connected closed screen. A finite list covers every cavity resonance in a fixed bounded band, with an eigenvalue count also available for arbitrary compact hard limits. [Two-wave spherical result](two-waves-through-the-first-screen-resonance.md) · [Planar first-resonance interval certificate](disk_first_resonance_far_field.py) · [Three-wave cancellation](three-waves-through-the-first-screen-resonance.md) · [Smooth screen at all resonances](arbitrary-smooth-screen-resonant-illuminations.md) · [Generic counts at compact hard limits](generic-finite-waves-near-arbitrary-hard-limits.md) · [Unchanged filled reference](robust-fixed-solid-illumination-bank.md)

For every finite frequency ceiling and every fixed support ball in dimension at least two, an open dense set of true sound-soft solids in the screened-torsion distance is identified against **every admissible rival** by each individual traveling plane wave throughout the band. Given any bounded nonnegative bulk potential, small perturbations in a single free exterior ball suffice to produce such neighborhoods. On a compact positive band almost every sufficiently small positive amplitude vector in a suitable finite family of disjoint bumps works. The approximation can change the topology of the original solid, and its own uniqueness remains a separate question. [Open dense theorem, independent field variations and finite construction](open-dense-torsion-one-wave.md)

For a connected planar true solid close to a filled disk of radius \(R\) in Hausdorff distance, one wave identifies it against all admissible rivals up to \(kR<j_{1,2}+\epsilon\) for some \(\epsilon>0\). At the endpoint six certified semicircle sign changes for every phase force seven nodal domains, incompatible with the limiting dipole lobe and six Faber–Krahn area bounds. [Endpoint proof](rough-disk-through-second-dipole.md) · [Reproducible all-phase sign test](disk_endpoint_all_phase_signs.py)

Finite-strength particle shells on every ellipsoid in every dimension are identifiable on every fixed bounded band when their capacity density is proportional to the pushforward of angular area. The proof identifies the transmitted core wave at all frequencies. Several confocal shells also admit a sufficient third-eigenvalue test for the actual particles, and the effective confocal layers themselves are distinguished at every frequency. For walls approaching an opaque sphere, a competing obstacle near the first cavity resonance would have to lie within a geometry-dependent shifted frequency window. In the plane, increasing cyclic symmetry removes even that window below the second cavity eigenvalue. [Ellipsoidal shells and multiple layers](finite-confocal-ellipsoidal-shells.md) · [First opaque resonance and cyclic arrays](opaque-sphere-first-resonance.md)

For two disks at axial incidence, every protruding matching rival forces a reflected pair of isolated exterior vortices whose leading harmonic terms in the two real quadratures have equal order and are independent. This implication also holds for a reflection-symmetric planar solid when each component meets the axis. [Vortex and component winding tests](two-disk-exterior-vortex-obstruction.md)

In every dimension \(n\ge2\), each single traveling wave identifies every sound-soft obstacle whose static screened Poisson solution is sufficiently close in \(L^2\) to that of a homogeneous nonnegative bulk potential on a ball. The comparison allows every admissible rival. One neighborhood works for every direction and \(0<k\le k_+\). Consequently a sufficiently fine volume grid of sound-soft particles in any fixed ball is identified at **all capacity strengths per unit volume**, however large the ball is in wavelengths. In \(n\ge3\) sufficiently thin tubes can join the particles into a single smooth ball topologically. A finite-strength closed spherical shell of particles is also covered, including at eigenfrequencies of the enclosed cavity. An array of separated such bulk configurations can have unbounded total diameter and component count. [Bulk theorem, volume grids and connected examples](bulk-potentials-and-one-wave-uniqueness.md) · [Closed spherical shells](finite-spherical-shell-and-bulk.md) · [Many separated configurations](separated-bulk-sound-soft-arrays.md)

For a homogeneous ball filled with a finite repulsive potential, the transmitted field for each plane wave has connected nonzero set throughout space. Below the barrier height the energy inequality suffices. Above it the entire continuation of the interior field has isolated zeros in any real meridian, and rotations of these zeros have codimension at least two. The proof separates the two largest exponentially growing plane waves from the remaining angular spectrum in dimension two, uses Abel inversion in dimension three, and differentiates the meridian fields to reach all dimensions. A bounded radial coating of any profile also produces a one-wave column different from that of every sound-soft obstacle, with the outer surface mass detectable from high angular modes. [Two dimensions](constant-penetrable-disk-zero-set.md) · [Even dimensions](constant-penetrable-even-ball-zero-set.md) · [Three dimensions](three-dimensional-bulk-ball-meridians.md) · [Higher odd dimensions](constant-penetrable-odd-ball-zero-set.md) · [Radial coating and impenetrable obstacle](radial-coatings-versus-sound-soft-obstacles.md)

There is also an explicit pairwise single-wave uniqueness test using just one scalar integral of the screened torsion of each candidate. For every mass budget it covers a uniform neighborhood of **all** finite nonnegative effective measures within that budget, even when the two candidates approximate different measures. [Finite-measure test and different limiting supports](finite-effective-potentials-separate-one-wave.md)

For two separated true disks at any incidence, the convex hull of the radiating material of any rival contains a positive-width neighborhood of the entire segment of centers, uniformly over a compact positive band. For axial incidence, a buried rival changing a disk requires energy strictly above the third even Dirichlet eigenvalue of that disk slit between its center and the first reflected center. Near a single disk at \(kR=j_{1,2}\), all rivals of rough connected perturbations must either be identical or have vanishing area along a sequence converging to the threshold and disk; their capacity can persist only on the rim, a diameter and the first dipole nodal circle. The all-phase argument above subsequently excluded unrestricted rivals across the same threshold. [Two-disk real support and slit bound](two-disk-axial-symmetric-discrepancy.md) · [Single-disk threshold and limiting capacity](rough-disk-endpoint-material.md)

Around **every admissible reference solid in every dimension**, one Mosco neighborhood distinguishes any two of its members from one prescribed wave, uniformly for all directions and \(0<k\le k_+\). In a fixed enclosure the neighborhood can be specified by a single explicit smooth volume integral of each candidate's screened Poisson solution. Both geometries may have disjoint material, arbitrary topology and an unbounded number of components. For an arbitrary compact reference screen, every limiting discrepancy selects whole bounded cavities. A single-wave collision would require a repeated cavity eigenvalue and at least three eigenvalues at or below it. Two distinct directions distinguish all nearby candidates at every frequency in a bounded band around a circular screen. [Local theorem and scalar criterion](mosco-stability-of-nonzero-chambers.md) · [Screen limits, multiplicity and the number of matching waves](mosco-limits-of-hidden-cavities.md)

For **any prescribed polynomial degree** there is a filled-Hausdorff neighborhood of every planar disk or ellipse in which one wave identifies each connected true obstacle having even a short algebraic wall arc of that degree or lower. The same polynomial need only vanish at infinitely many distinct wall points. Every admissible \(C^2\) rival is allowed, including disconnected and transcendental ones. One neighborhood works for every direction and \(0<k\le k_+\). A bounded number of additional components of sufficiently small diameter can be placed anywhere in a fixed enclosing ball. The proof also covers finite-dimensional analytic families of implicit equations, including nonalgebraic ovals with complex branch points tending to the real wall. It transfers a pair of distinct interior continuations from a known reference to nearby true walls, with an asymmetric example around \(k=16\). [Polynomial and disconnected versions](bounded-degree-hausdorff-near-ellipses.md) · [Transcendental wall families and the asymmetric example](holomorphic-wall-equations-near-ellipses.md)

Under Mosco convergence of the Dirichlet energy spaces, the number of bounded exterior components on which the total pressure is nonzero cannot increase in the limit superior. In particular every equal-data rival is contained in the true obstacle near a reference with connected nonzero exterior. At a single \(C^2\) boundary point, nonanalytic signed tangential sections, nonrational angular Taylor coefficients, or failure of a convergent Puiseux expansion on an analytic base curve can also exclude a buried rival. [Chamber compactness](mosco-stability-of-nonzero-chambers.md) · [Single-point wall tests](one-isolated-finite-regularity-mark.md)

For two disjoint disks at any nonaxial incidence, if the meromorphic continuation of a competing wall reaches either center in one characteristic coordinate, that wall is a true circle. At every incidence the two coordinates cannot develop simultaneous poles. In particular a rival having on each component one wall arc meromorphically parametrized on a compact Riemann surface minus a closed countable set agrees with the true disks. Fixed winding and all five characteristic omissions still permit arbitrarily thin analytic collars for nearby obstacles with different data. [Center-attainment theorem and axial exceptions](two-disk-primary-fibers.md) · [Simultaneous poles and compact parameter surfaces](two-disk-joint-infinity.md) · [Marked access cuts](two-disk-marked-access-cuts.md) · [Unilateral monodromy](two-disk-unilateral-monodromy.md) · [Thin conformal collars](two-disk-omissions-and-collar-width.md)

For a nested equal-data pair in a fixed enclosing ball, the zero-extended positive Dirichlet resolvents of the smaller and larger solids differ by at least \(1/(s+k^2)\) on a subspace of dimension three for one wave, with a larger dimension for more measured axes. The same bound applies to a protrusion with connected common fluid. For general common-fluid pockets there are bounds using their volume, their restricted Green operator, or the concentration of discrepancy modes in the rival material. Finite matrices on ordinary enclosing-ball modes suffice for the tests. [Signed resolvent and finite-mode bounds](one-wave-dirichlet-resolvent-gap.md)

Fix a **ball in any dimension \(n\ge2\), or a planar ellipse**, and one fixed open neighborhood crossing its wall. If the filled true solid agrees with the reference in that neighborhood, it may otherwise gain or lose material throughout a sufficiently thin collar of the entire wall. Each single prescribed plane wave then identifies it against all admissible \(C^2\) rivals. The thickness works for every direction and \(0<k\le k_+\), permits arbitrary changes near an additional fixed compact polar set, and requires no uniform bound on curvature or number of components. For a sphere, uniform exponential growth of the reflected physical fields down one clean cone rules out a smaller rival. For a planar ellipse, the two different continuations through the focal segment give a contradiction. [One intact patch and the uniform center estimate](one-intact-arc-and-thin-wall-changes.md) · [Characteristic continuation through an elliptic arc](local-changes-to-balls-and-ellipses.md)

For inward changes to an analytic reference whose exterior nonzero set is connected, a small loss of volume can also suffice, even with deep cuts. A connected modified wall is identified if the retained contact set determines analytic functions on the reference wall. In the plane any infinite contact set suffices. [Inward volume and wall contact](inward-volume-and-wall-contact.md)

For any finite planar disk array, a single algebraic arc on a matching rival component identifies that individual component as a true disk. For two disks, the interior conformal map of a false component would omit both reflection limit points and infinity on its reached exterior branches; it cannot have an entire accessible Jordan arc as a natural boundary. A buried rival changing a disk must exceed its first angular Dirichlet doublet by an explicit positive spectral gap, even if it has many components. [Three omitted values and individual disk recovery](two-disk-exterior-map-omits-three.md) · [Jordan natural boundaries](two-disk-jordan-natural-boundaries.md) · [Explicit spectral gap and emitting components](two-disk-buried-bridge-spectral-gap.md)

Small departures from rotational invariance in a compact shape class force containment of all rivals and identify each marked true component. For certain nonsymmetric three-dimensional star-shaped solids with an indentation on the shadow side of a strictly convex reference, one fixed direction identifies the solid at every positive frequency among connected competitors. [Geometric rotational tests](approximate-rotations-one-wave.md) · [Shadow-side indentations](shadow-indentations-one-wave.md)

Through **every prescribed admissible \(C^2\) obstacle** there is a dense real linear space of smooth graph deformations for which every nonzero admissible displacement is identified by each individual traveling wave, at every positive frequency and direction, against arbitrary \(C^2\) rivals. The undeformed point remains open. In ordinary \(C^2\) graph coordinates the exceptional obstacles are Haar-null. The probability proof gives smooth densities for jointly sampled exterior total fields, including at backgrounds of exactly \(C^2\) regularity. [Dense deformation spaces and the \(C^2\) Hessian proof](random-c2-obstacles-one-wave.md) · [Probability estimates for exterior probes](random-smooth-obstacles-one-wave.md)

A true obstacle invariant under any compact connected group of Euclidean isometries moving the prescribed direction is uniquely identified, without assuming any symmetry of the rival. The proof includes simultaneous rotations of different integral weights. For a four-dimensional solid generated by revolved meridian disks, an axial wave forces every rival to have analytic boundary and identifies the solid whenever each component of the rival meridian has one algebraic arc. [Moving-incidence rotation theorem](weighted-circle-one-wave.md) · [Axial and nonaxial circular meridians](four-dimensional-circular-meridians.md)

On any open arc of a noncircular rational interior oval, an entire planar Helmholtz wave with zero trace must vanish everywhere. For any true obstacle having such an arc or an open circular arc, every equal-data rival must carry a positive amount of radiating material in a fixed enclosing ball, measured by one-dimensional Hausdorff content or logarithmic capacity. The bounds are independent of the frequency, direction and component count. For strictly buried rivals, characteristic loops give integer balance equations for each emitting component; they hold even at interior eigenfrequencies. [Rational ovals and arbitrary rivals](rational-interior-wall-source-balance.md) · [Disk arrays and power ovals](reflected-partial-far-fields.md) · [Algebraic tangent obstructions for entire waves](algebraic-tangent-entire-waves.md) A separate argument at a common pole gives the localized size bound for an open elliptical or finite exterior Laurent arc, at every positive frequency. [Exterior Laurent arcs](exterior-laurent-arc-material-size.md)

For a quadratic power oval, finite spherical area of the continued complex graph of a competing wall arc identifies its entire component. For every power oval, a uniform bound on the number of distinct companion values suffices. For finite-area graphs over exceptional sets of zero length, a nonalgebraic continuation must have a nontrivial connected set of limiting companion values in both coordinate orientations. [Finite-area wall continuation](finite-area-wall-continuation.md) · [Bounded multiplicity](finite-valence-zero-length-products.md) · [Limiting companion values](cantor-cluster-fibers.md) · [An integrability condition for inverse branches](mixed-slope-flux-removability.md)

For **every** single prescribed wave and positive frequency, a matching
\(C^2\) rival to any finite array of disjoint planar disks contains the
entire compact set of measured reflection singularities strictly in its
interior, including all nonperiodic limit points. Every component of the
rival has real-analytic boundary everywhere. The same strict inclusion
holds for all polynomial power ovals; the only possible exceptional wall
point is the cover's branch value in the true exterior. At any fixed
direction, for both classes, an uncountable set of ambiguous frequencies
would give an open interval carrying a real-analytic family of actual
competitors, even when they are disconnected. [Arbitrary disk arrays](disk-array-all-limit-interiors.md) ·
[Power ovals](power-oval-all-limit-interiors.md) ·
[Reflection trace estimates](power-oval-invariant-disk-traces.md) ·
[Exact frequency sets](disconnected-rival-frequency-intervals.md)

For two disks the native field also has inverse-distance gradient growth
at both isolated-word accumulation points viewed from the gap. At any
disk-array limit admitting a cone free of other marks, the Dirichlet
energy of the continued field grows on the order of the logarithm of
inverse distance on each smaller cone. For a
power oval, every convex rival contains a band-uniform neighborhood of
the full convex hull of the measured marks. [Two-disk gradient](two-disk-limit-gradient.md) ·
[Energy growth](limit-point-cone-energy.md) · [Convex clearance](power-oval-convex-band-clearance.md)

In degree two it suffices for a rival arc's Schwarz graph to continue on
one angular sector wider than \(\pi/2\) over one isolated mark. This
forces the true component for an arbitrary meromorphic companion on that
sector, including for incidence on the symmetry axis. Compact path
certificates also distinguish all rivals for all but finitely many
single-wave directions at each fixed frequency. [Wide sector and cut forests](quadratic-oval-wide-projection.md) ·
[Sector asymptotics](quadratic-oval-sectorial-ends.md) ·
[Riemann-map singularities](quadratic-oval-riemann-map-natural-boundary.md) ·
[Finite path certificates](quadratic-oval-finite-nonzero-networks.md)

For the quadratic oval \(f(t)=t+t^2/K,\ K>4\), one prescribed wave at any
frequency identifies the entire true component if either complex coordinate
of one rival arc can be continued meromorphically, together with its companion,
to even one of the isolated measured marks. The sign-even terms of orders
three, five and six exclude every other pairing of marks, including at
incidence along the symmetry axis. Thus one wave distinguishes this obstacle
from all rivals having, on each component, one arc with a meromorphic
parametrization on a compact Riemann surface minus a closed countable set.
For polynomial power ovals of degree at least three the omitted limit set
has positive logarithmic capacity, permitting any closed polar exceptional
set on the parameter surface. [Attained isolated mark](quadratic-oval-attained-isolated-marks.md) ·
[Pole expansion](quadratic-oval-local-pole-graph.md) ·
[Axial sixth-order proof](quadratic-oval-axial-finite-pairs.md) ·
[Positive-capacity continuation obstruction](power-oval-rival-continuation.md)

At any fixed positive frequency, all but finitely many individual real
incident directions identify each polynomial power oval, or each finite
array of disjoint disks, against arbitrary admissible \(C^2\) rivals.
The exceptional count is bounded on compact positive frequency bands.
Three generic directions identify every similarity of a fixed such
reference at every frequency. Four generic directions work simultaneously
for the entire power-oval family, including unknown degree, shape, pose
and scale. For arrays of at most \(M\ge2\) disks, \(3M-1\) generic
directions suffice simultaneously. These claims use the full complex far
field for each of the selected incident waves separately.
[Finite single-wave exceptions](power-oval-finite-one-wave-exceptions.md) ·
[Reflected Green-function pole and fixed angular configurations](power-oval-reflected-source-directions.md)

For a general fixed shape in two or three dimensions, three generic
directions force any matching rival inside the true solid simultaneously
at all frequencies and poses. In the plane full identification follows
when each true boundary component has a nonanalytic germ.
[Quadratic continuation and connected-rival frequency tests](quadratic-oval-fixed-angular-configurations.md) ·
[All-pose containment and marked-wall identification](protruding-rivals-angular-configurations.md) ·
[Uniform material cores and convex rival families](quadratic-oval-band-convex-rivals.md)

For every \(k>0\) and every prescribed direction \(d\), one complex far-field
column distinguishes the polynomial image of the unit disk under
\(f(t)=c+a[(b+t)^m-b^m]\), \(a\ne0,\ b>m\ge2\), from every other
admissible \(C^2\) semialgebraic rival, of any degree or component count.
Even for an arbitrary rival, one open algebraic boundary arc determines
its whole component as the true oval. In degree two, every rival also
contains a measured sequence of singular points and its limit in its
interior. Several nonalgebraic classes of rival arcs are excluded there.
[Power ovals and semialgebraic rivals](polynomial-power-ovals.md) ·
[Single algebraic arc in degree two](quadratic-oval-algebraic-rival-rigidity.md) ·
[Single algebraic arc in higher degrees](power-ovals-single-algebraic-arc.md) ·
[Interior singular points](quadratic-oval-unrestricted-rival-marks.md) ·
[Transcendental rival arcs](quadratic-oval-transcendental-rival-arcs.md)

For a planar Jordan body with a regular finite Laurent exterior map,
every prescribed \(d\) distinguishes it among all \(C^2\) semialgebraic
rivals outside a locally finite set of positive frequencies. This includes
nonconvex obstacles with trapped rays. For any real-analytic, strictly
positively curved planar body, a quantitative high-frequency conclusion
also holds against arbitrary \(C^2\) rivals. Along every equal-data sequence
missing the true component, the distance from each fixed compact illuminated
arc to the rival, multiplied by \(k/\log(2+k\ell)\), tends to infinity
for any fixed reference length \(\ell>0\).
[Locally finite exceptional frequencies](thin-laurent-level-standing-waves.md) ·
[Logarithmic separation at an illuminated arc](many-wavelength-inward-gap.md)

The strictly convex planar wall with exterior map
\(F(\zeta)=\zeta+(i/100)(e^{1/\zeta}-1)\) differs in one prescribed
far-field column from every rival with even one algebraic boundary arc,
at every positive frequency and with no degree bound. The exclusion also
covers an arc obtained by multiplying its displacement from any center
by the exponential of a nonconstant real algebraic function along it.
One wave also
recovers the three complex parameters \(a,c,\epsilon\) of the family
\(a[\zeta+\epsilon(e^{1/\zeta}-1)]+c\), \(0<|\epsilon|<1/50\), among
its members. [Infinite inverse covering and parameter identification](transcendental-exterior-all-algebraic-arcs.md) ·
[Exponential deformations at all centers](exponential-rational-wall-arcs.md)

For a finite exterior Laurent map, the measured column supplies a
nonzero entire equation of finite exponential type containing every
possible rival wall. A connected real-analytic Jordan rival with an
algebraic arc must be a nested circle level of the same map. Only
finitely many radii remain at fixed data. All straight rival arcs are
excluded. At other rival arcs, continuation and the growth of the
incident plane exclude every exponential radial deformation of an
algebraic arc by a nonconstant real algebraic function. The placement
and degrees of that arc are arbitrary.
[Entire equation and growth tests](entire-equation-for-rival-walls.md) ·
[Reduction to circle levels](algebraic-rivals-are-laurent-levels.md) ·
[Exponential deformations](exponential-rational-wall-arcs.md) ·
[Transcendental lemniscates and boundary regularity](nonalgebraic-rival-wall-patches.md)

In odd dimensions, a physical one-wave column whose centered spherical
harmonic norms have limiting lower factorial decay exponent at least
two determines a ball among arbitrary admissible obstacles. In all
dimensions an explicit logarithmic correction to the two-factorial
bound still suffices. For the planar quadratic oval \(z=t+t^2/K\),
\(|t|=1,\ K>4\), one wave determines the segment \([-1/K,0]\).
The scattered field continues outside it, and every compact convex set
outside which the field continues must contain it. Every physical
rival's convex hull therefore contains this segment. Growth at its
two endpoints distinguishes them and determines all of \(c,a,K\) for
an unknown member \(z=c+a(t+t^2/K)\) of the quadratic family. More
generally, at an accessible pole of a complexified wall graph the
column determines its principal part. Two matching pole germs with
the same constant term agree throughout. At a shared accessible pole of
order greater than one the measured field and its conjugate determine
the constant term as well.
[Ball criterion and angular-exponent proofs](one-wave-ball-decay-exponents.md) ·
[Location constraints for singularities](even-dimensional-wall-monodromy.md) ·
[Quadratic-oval identification](quadratic-oval-endpoint-growth.md) ·
[Local pole comparison](measured-schwarz-pole.md)

For a planar obstacle given by a finite exterior Laurent conformal map,
the finite critical values of that map test an arbitrary rival's
algebraic wall arcs. A nonlinear algebraic arc of given shape and
orientation has only finitely many possible translations in any
equal-pattern rival, over **all** frequencies and incident directions.
A straight arc must lie on a reflection axis of the critical values.
At degree five an explicit strictly convex example excludes every rival
having any line or conic arc, however short, at every positive frequency.
[Branch values and the finite-placement proof](algebraic-arc-translation-test.md) ·
[Bounded-degree rivals and explicit coefficients](one-wave-bounded-degree-patches.md) ·
[Separation from rational interior ovals](laurent-exterior-against-quadrature-patches.md)

For \(m\) prescribed directions on different unoriented axes, at least
\(m+1\) of the \(2m\) real radiation signatures are independent at every
obstacle and frequency. The sharper count from parallel chords is
\(2m-1\) for generic lists, including the explicit meridian angles
\(3^{-1},\ldots,3^{-m}\) radians. The same proof also bounds the rank
when both orientations of some axes are measured.
[Direction-only rank bound and sharp paired example](reflection-count-radiation-rank.md) ·
[Three-atom exclusion](three-traveling-atoms.md)

After fixing a first pattern, all but finitely many second directions
on any prescribed great circle still identify the obstacle if it moves
by an arbitrary unknown translation before the second measurement.
For a smooth positively curved convex template in the plane or in
three dimensions, outside a finite set of directions one wave
distinguishes every pair of positive dilates simultaneously at all
positive frequencies.
[Unknown translations](translated-columns-on-algebraic-curves.md) ·
[Homothetic catalogue at all frequencies](homothetic-single-wave-all-frequencies.md)

In all dimensions, a physical one-wave column has positive \(L^2\)
distance from the family generated by two real-site monopoles, permitting
arbitrary strengths and locations. In the plane an explicit analytic
strictly convex obstacle also gives maximal angular growth at every
choice of origin, for every frequency and direction.
[Two-source exclusion](planar-two-monopole-exclusion.md) ·
[Analytic oval and angular growth](analytic-wall-angular-growth.md)

At a fixed positive frequency, every nonempty soft obstacle has **at most
one real incident direction** for which the measured far field is
proportional to its antipodal conjugate. At all other directions both
real components supply independent radiation signatures. Two distinct
prescribed directions, including an opposite pair, always supply at
least three signatures. In a strictly nested collision this forces the
outer obstacle to have at least four more modes strictly below the
measured energy than the inner obstacle has at or below it.
[One-direction theorem](unique-deficient-direction.md) ·
[Two-direction rank and spectral consequence](two-direction-radiation-rank.md)

The far field of a prescribed plane wave lies outside the range of the
same obstacle's far-field operator on integrable angular densities,
including at interior resonances. One prescribed wave therefore
distinguishes all pairs whose scattering-operator difference is normal.
[Range theorem and its operator consequences](traveling-atom-range.md) ·
[Two incident atoms and analytic corrections](two-traveling-atoms.md)

If distinct obstacles share a prescribed column, every rotated Hermitian
part of the difference of their scattering matrices has both positive
and negative eigenvalues. Two nonantipodal shared columns require at
least two of each sign. [Proof and numerical range criterion](collision-numerical-range.md)

For any fixed shape and any dilation center inside its convex hull, only
finitely many unequal dilations can share a column in even one direction.
For two fixed connected shapes there is also a finite exceptional set
of unequal placements on every translation line, simultaneously for
all directions. In three dimensions one generic real direction
distinguishes an entire compact connected analytic one-parameter family
of connected obstacles.
[Dilation theorem](complex-incidence-shape-projection.md) ·
[Translation and analytic-family theorems](evanescent-incidence-compactness.md)

An algebraic boundary patch can force rank two even at a multiple
interior resonance. For planar algebraic arcs with a nonisotropic end
at infinity, every equal-column rival has a frequency-independent
positive lower bound on its one-dimensional Hausdorff content.
Six explicitly prescribed planar waves also identify any translated
finite selection of the specified periodic ovals against arbitrary rivals.
[Algebraic patch](algebraic-quadrature.md) ·
[Rival size bound](algebraic-wall-content.md) ·
[Six-wave example](six-wave-periodic-ovals.md)

There are constraints on what sources can generate one physical column.
In odd dimensions at least three, finitely many point multipoles of
finite order cannot generate it. An entire real quadrature additionally
imposes a measured cross-section bound.
[Finite-source obstruction](finite-point-source-exclusion.md) ·
[Cross-section test](entire-phase-glancing-test.md)

For one traveling wave, each proper nesting with connected outer solid
increases the number of Dirichlet eigenvalues strictly below the measured
energy by at least three. For arbitrary pairs, equality requires the
filled union to have at least three more modes at or below that energy
than at least one of the individual obstacles.
[Spectral counts and interface proof](nested-spectral-index.md)

In the plane, any two distinct prescribed directions identify obstacles
strictly enclosed in a disk of radius $R$ through $kR=j_{0,2}$,
approximately 5.520078. The proof counts sign domains of a real combination
of the measured fields. It also gives an area test for long, thin shells.
[Planar proof and volume gap](planar-prescribed-wave-index.md)

For a fixed pair, complex incident directions of coincidence have finite
total multiplicity. Near a strictly nested coincidence, finitely many
one-column readings bound the detuning of two shell eigenvalues under a
specified analytic family of deformations. In dimensions three and higher,
strictly nested analytic obstacles can have arbitrarily large multiplicity
at the second shell eigenvalue while every traveling wave distinguishes them.
[Complex-direction proof](complex-incidence-collision-ideal.md) ·
[Moving-wall estimate](moving-shell-double-resonance.md) ·
[Resonant examples](nested-shell-second-multiplicity.md)

The first column also determines a finite exceptional set for the choice
of a second direction. In dimensions three and higher, every nonparallel
direction on a meridian works simultaneously outside finitely many meridian
planes for those data. [Finite catalogue theorem](../Schiffer_Ansh/two_wave.tex)
· [Meridian argument](prescribed-meridian-pairs.md)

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
soft rivals](hard-sphere-equator.md), and so is a [2D hard disk with
\(0<ka\le1\)](disk-equator.md), even strictly inward rivals with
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
| The reference is a 2D hard disk, \(0<ka\le1\); rival arbitrary, type unknown | One prescribed wave identifies the disk and its type. [Planar analogue](disk-equator.md) |
| Planar hard reference with real-analytic boundary, one wave, rival arbitrary hard | Only finitely many outer hulls; finitely many rivals contain it; all but finitely many second directions exclude every protruding rival. [Analytic hulls](analytic-hulls.md) |
| Planar hard reference with analytic boundary satisfying the finite nondegeneracy criterion (S1)–(S2); rival arbitrary hard | One wave excludes every protruding rival. All 24 tested hard ellipses pass (floating point). [Ellipse hulls](ellipse-hulls.md) |
| Planar hard reference whose exterior Neumann arcs (common gradient lines of \(\Re u,\Im u\)) enclose no bounded region; rival arbitrary hard | The rival lies inside the reference. For the disk this plus two interior conditions gives uniqueness; numerically all hold for \(ka\le10\), certified only for \(ka\le1\). [Neumann arcs](neumann-arcs.md) |
| Hard reference in \(N=2,3\) with no relatively open analytic boundary patch; \(k<k_0(D)\); rival arbitrary hard | **Every** prescribed direction identifies it with one wave. Explicit class, not residual; \(k_0\) depends on \(D\). [Low-frequency identification](low-frequency-identification.md) |
| 3D soft reference with \(k\,\operatorname{cap}(\bar D)/(4\pi)\le1/6\); rival arbitrary soft | One prescribed wave suffices with no diameter bound, even on the reference. [Capacity proof](capacity-control.md) |
| Planar sound-soft reference in a closed disk of radius \(R\) with \(kR\le1.90\), arbitrary admissible soft rival | One prescribed wave suffices. [Proof and certificates](unconditional-round/165-wall-support.md) · [Earlier 0.92 estimate](quantitative-trace.md) |
| The reference is a 2D soft disk, \(0<ka<j_{1,1}=3.8317\); rival arbitrary soft | One prescribed wave identifies it; computer-assisted (no exterior zeros, then \(\lambda_2\) monotonicity). [Soft disk](soft-disk-2d.md) |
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
- Experiment 37: `python3 -I scratchpad/disk_equator.py` (0 ≤ ka ≤ 0.62, full test), `python3 -I scratchpad/disk_equator.py 1 256 3/5` (interior tests on [0.6,1]) and `python3 -I scratchpad/disk_exterior.py` (exterior on [0.6,1], about one minute on 8 cores). All standard library, exact rational intervals. `scratchpad/disk_equator_probe.py` is a NumPy/SciPy diagnostic.
- Experiment 38 is a proof combining earlier notes; no new numerics.
- Experiment 46: proofs in `scratchpad/pocket-shapes.md`; `python3 -I scratchpad/pocket_shapes_check.py` is a floating-point check of the spheroid functions.
- Experiment 45: `python3 -I scratchpad/soft_disk_cert.py 8` (certificate, NumPy float intervals, about 15 s on 8 cores) and `python3 -I scratchpad/soft_disk_cert_check.py` (SciPy checks).
- Experiment 44: `python3 -I scratchpad/soft_small_2d_cert.py` (standard library, exact rational, under 1 s); `scratchpad/soft_small_2d.py` is the floating-point threshold search.
- Experiment 43: `python3 -I scratchpad/ellipse_criterion.py` (NumPy/SciPy, about 10 min; floating point). `scratchpad/ellipse_neumann_arcs.py` holds the MFS solver.
- Experiment 40: `python3 -I scratchpad/pocket_search.py 16` (NumPy/SciPy, about 1–3 h on 8 cores; floating-point search, not a proof).
- Experiment 39: `python3 -I scratchpad/disk_allka_probe.py` (NumPy/SciPy, floating-point evidence only, about 12 s).
- Experiment 51: `python3 -I scratchpad/quantitative_m2_cert.py` (standard library, exact rational certificate, under 1 s); `.venv/bin/python -I scratchpad/quantitative_m2_cert_check.py` (independent NumPy/SciPy checks and negative controls).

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

### 37. Transfer the hard-ball proof to the plane

Only the coefficient algebra of experiment 33 depends on the dimension.
In 2D the monopole is logarithmic. A \(\ln^2\) lower bound on the
degree-two field replaces the \(r^{-3}\) blow-up, and the monopole ratio
tends to \(1/2\). [Proof and two certificates](disk-equator.md)

**Worked:** one prescribed wave identifies a hard disk with
\(0<ka\le1\) against arbitrary hard and soft rivals. The inner rank margin
is at least 0.468 and the circle slope over \(ka\) at least 0.362.
Treating orders 0–2 exactly in \(\cos\theta\) gives \(|u^s|\le0.9747\) on the
whole exterior, on 64 exact ka-bins. **What failed:** the plain triangle
bound only reaches \(ka=0.62\). A first version of the certificate had
the wrong initial value \(\tilde y_2=\tilde y_1+P_0\) (it should be
\(+P_0/2\)). It produced an enclosure 3% *below* the true \(\gamma\) at
\(z=0.2\), and only the pointwise SciPy comparison caught it. Beyond
\(ka=1\) the monotonicity of \(w_1\) fails, so the interior argument
itself must change.

### 38. Combine the two one-sided containments

Experiment 19 puts a reference with no analytic patch inside every hard
rival, at any \(k,d\). The [low-frequency note](low-frequency.md) puts
every rival inside a fixed 3D reference at small \(k\), for any \(d\).
Together they give equality. A planar version of the low-frequency layer
estimate extends this to 2D: the \(\ln k\) constant of the 2D kernel
multiplies only the \(O(k^2)\) density mean.
[Theorem, planar estimate and seeding reduction](low-frequency-identification.md)

**Worked:** one prescribed wave identifies every hard obstacle without an
analytic patch in \(N=2,3\) at sufficiently low frequency, for every
direction, against all hard rivals. In 2D, uniqueness for an arbitrary
hard reference then reduces to seeding each arc of \(\partial D\) between
zeros of \(\partial_s u\). The disk proof of experiment 37 is exactly this,
with two arcs, the two semicircles. **What failed:** \(k_0(D)\) is not uniform over
the class. Globally analytic references gain nothing unless blow-up seeds
are found on every arc. In 3D one wave gives two real tangent fields that
can lose rank on separating curves, so the seeding reduction does not
transfer.

### 39. Replace the exterior phase bound by exterior Neumann arcs

A rival's exposed hard wall must be a common gradient line of \(\Re u\)
and \(\Im u\) for the reference field. In 2D: if these exterior Neumann
arcs do not enclose a bounded region, every hard rival lies inside the
reference. This holds for any planar hard reference.
For the disk the only such arc should be the symmetry axis. That
reduces the one-wave disk theorem at **any** \(ka\) to three explicit
Bessel-series conditions. [Criterion, conditional theorem, evidence](neumann-arcs.md)

**Worked:** in floating point all three conditions hold with wide margins
for \(0.5\le ka\le10\). Off the axis, \(Z_H\) meets the gradient direction
only at isolated points, which stay put under grid refinement. The inner
determinant never changes sign, and \(\min|\partial_\theta u|/\sin\theta\) is
at least 0.95. **What failed / remains:** nothing beyond experiment 37's
\(ka\le1\) is certified. A certificate of "no exterior Neumann arc" needs
interval root isolation for \((H,e\cdot\nabla H)\) plus an asymptotic tail.
Soft rivals at large \(ka\) are not handled.

### 40. Attack the unconditional soft problem through pockets

A soft one-wave collision needs a nodal pocket of the reference field: a
bounded region in its exterior on whose boundary both \(\Re u\) and
\(\Im u\) vanish. [Dead ends, barriers and leads](unconditional-leads.md)

**Worked:** pockets whose eigenfunction extends to an entire solution
are impossible, because the scattered field would be entire and
radiating. This excludes disk and ellipse pockets (Bessel and Mathieu
eigenfunctions). The Schwarz-function reflection principle points to
quadrature-domain pockets next. Lossy potentials have invisible pockets
trivially; whether lossless potentials with \(q\ge0\) do is open, and a
yes would rule out every proof based on uniform estimates, via
homogenized soft clouds. A normalized search (`pocket_search.py`,
validated Nyström solver) found residual at least 0.287 over 16 local
optima at moderate size. **What failed:** linear orthogonality,
reciprocity and degree counting all reduce to the known
eigenvalue or winding facts. A first search without scale normalization
"succeeded" only by sending the pocket's area to \(10^7\).

### 42. Analytic hard references: finitely many hulls after one wave

Exposed hard walls lie in the analytic set \(\{H=0\}\),
\(H=\det(\nabla\Re u,\nabla\Im u)\). For a reference with analytic boundary this
set continues across \(\partial D\). Its complement in the enclosing ball
has finitely many cells, and every rival's protrusion is a union of
cells. [Theorem and proof](analytic-hulls.md)

**Worked:** for a planar hard reference with real-analytic boundary, one
wave allows only **finitely many** filled pair hulls over all hard rivals,
so only finitely many rivals contain \(D\). With one more wave, all but
**finitely many** second directions exclude every protruding rival. A
Runge/point-source blow-up argument rules out a wall that is Neumann for
every incidence. In 3D the same holds when
\(\det(X,Y,[X,Y])\not\equiv0\), with a proper analytic exceptional set in
\(S^2\). **What failed:** the cell count is not explicit. Non-analytic
references fall outside the argument (\(H\) is only Hölder at the
boundary). Inward rivals, and choosing among the finitely many hulls with
a single wave, remain open.

### 43. Exclude the protruding hulls with the single wave

The cells of experiment 42 are bounded by common gradient lines of
\(\Re u\) and \(\Im u\). Such an arc can leave \(\partial D\) only where
\(\partial_su=0\). A closed one must pass through an interior critical point
\(p\) of \(\Re u\), where it is the gradient line of \(\Im u\); that line is a
Neumann arc only if \(\tau(p)=n^T\mathrm{Hess}(\Re u)(p)\,t=0\).
[Criterion and ellipse verification](ellipse-hulls.md)

**Proved:** protruding hulls are excluded by the single wave for every
planar hard reference at \(k<k_0(D)\) (Theorem B, via experiment 38). They
are also excluded for every obstacle \(C^2\)-close to a disk with \(ka\le1\),
including near-circular ellipses, at any incidence (Theorem C,
from the certified margin \(|u^s|\le0.975\) and domain continuity).
**Worked:** one wave excludes every protruding hard rival of an analytic
planar reference whenever \(\partial_su\neq0\) on \(\partial D\) and
\(\tau\neq0\), \(\nabla\Im u\neq0\) at the finitely many interior critical points
of \(\Re u\). For incidence along a symmetry axis there is an amended
version, which adds a Morse condition at the two axis points. All 24 hard
ellipses tested pass (\(a\in\{1,2,3\}\), \(b/a\in\{0.5,0.8\}\), angles
0°/30°/60°/90°, \(k=1\)), using a validated MFS solver.
**What failed:** an apparent wave of failures (\(\tau\approx10^{-17}\)) came from
critical points *on* \(\partial D\), where \(\tau=0\) is forced; the reduction
already covers them. The verification is floating point, not a
certificate. Inward rivals remain open.

### 44. One soft wave identifies every small planar obstacle

The 2D analogue of experiments 4 and 35. Split the physical charge into
a zero-mass part and an exact monopole \(Q\mu_{\rm eq}\), and use the
positive-definite log-energy. Bound the dynamic-minus-static kernel on a
Green-function cutoff, then bound every Hankel coefficient of \(u^s\).
[Theorem, proof and certificate](soft-small-2d.md)

**Worked:** if a planar soft obstacle lies in a disk of radius \(R\) with
\(kR\le0.08\), one wave identifies it against **all** soft rivals. The rival
can have any size or topology; no common ball is assumed. The bound
\(\sup_{k|x|\ge3.8}|u^s|\le0.928\) is certified in exact rational
arithmetic. A farthest-point argument puts every rival in that disk, and
the two independent real Dirichlet eigenfunctions force
\(k\rho\ge j_{1,1}\), which is a contradiction. **What failed:** a
diameter-free, capacity-only version. Unlike 3D, the 2D kernel
difference grows like \(\log(kr)\), so remote components with opposite
incident phases defeat the global static comparison; a cluster argument
would be needed.

### 45. The 2D soft disk for every ka < j_{1,1}, computer-assisted

Certify that the exterior total field has no zeros. Then every soft rival
lies inside the disk, by an open-closed argument in the exterior. An
inward rival would give two independent real Dirichlet eigenfunctions
at \(k^2\) on \(D\setminus\overline{D'}\), so \(\lambda_2(D)\le k^2\), i.e.
\(ka\ge j_{1,1}\). [Theorem, proof, certificate](soft-disk-2d.md)

**Worked:** one plane wave identifies a sound-soft disk among **all** soft
obstacles for every \(0<ka<j_{1,1}=3.8317\). Float interval arithmetic
with outward rounding certifies \(u\neq0\) on the exterior for
\(2^{-7}\le ka\le3.875\) (835,637 boxes, about 15 s on 8 cores). An analytic
lemma covers \(ka\le0.01\). The outward step alone is certified up to
\(ka=6\). Independent SciPy checks and a negative control pass.
**What failed:** nothing in the range. Beyond \(j_{1,1}\) the obstacle is the
inward step, not the numerics. An earlier floating-point "vortex"
finding (experiment 39 §4) was a series-truncation artifact.

### 46. Pocket shapes that no soft obstacle can carry

A soft one-wave collision needs a discrepancy component (attached or
disjoint) on whose boundary the reference field vanishes. If every
Dirichlet eigenfunction of that shape extends to an entire Helmholtz
solution, the scattered field would be entire and radiating, which is
impossible. [Theorems and proofs](pocket-shapes.md)

**Worked:**
* **Theorem A (any dimension).** No pocket can be a ball, a prolate or
  oblate spheroid, an ellipse (2D), a compact Euclidean Coxeter polytope,
  or any product or reflection chamber of these (cylinders, half-balls,
  wedges, boxes). Spheroids get a self-contained proof via an
  invariant-theory argument, with a floating-point Helmholtz check.
* **Theorem M (3D, any number of centres).** The plane wave plus finitely
  many finite-order outgoing multipoles vanishes on no surface patch.
  This extends experiment 34. The proof is via Ax's theorem
  (power-series Schanuel). As a corollary, pocket fields whose
  continuation has finitely many finite-order point singularities are
  impossible, so spherical-shell pockets are excluded.
  **Independently reviewed (`pocket-shapes-review.md`): correct; one
  irreducibility remark added, other fixes are wording.**

**What failed / open:** general algebraic or quadrature-domain pockets
(singularities on focal curves); infinite-order singularities; the 2D
analogue of Theorem M (Hankel functions are not exponential times
algebraic).

### 47. Triaxial ellipsoids cannot be pockets

Exact sympy identities give the ellipsoidal Stäckel operators as commuting
global polynomial operators. Hence every Dirichlet eigenfunction of a triaxial
ellipsoid is a sum of separated products of one Lamé-type ODE solution that
is analytic at all three finite singular points, so the eigenfunction extends
to an entire Helmholtz solution. With Theorem A, no ellipsoid (or half-,
quarter-, octant-ellipsoid) is a pocket in R^3. Identities rerun and confirmed;
proof read by me but not by a separate reviewer.
[Proof and checks](pocket-curves.md)

### 48. Complexified nodal curves (negative result)

A pocket wall and an analytic \(\partial D\) complexify to common components of
\(Z(u)\) and \(Z(u^*)\) in \(\mathbb C^2\), on which \(u^s u^{s*}=1\) exactly (the only
place the plane wave enters). Proved: on the principal sheet such a curve cannot
reach complex infinity outside thin characteristic cusps. Failed: the cusps,
the other sheets of \(\zeta\eta=0\) (where the problem becomes one with a
non-plane-wave entire incident field, which does have pockets), and any link
between the pocket's curve and \(\partial D\)'s (the disk and \(J_0\) models show
they are distinct components). **The lead gives no shape-independent constraint.**
Side result (proved, checked by me): in 2D no soft obstacle has an annulus
pocket, or any pocket whose eigenfunction has finitely many Fourier modes about a
point. [Write-up](complex-nodal-curves.md)

### 49. Theorem M in 2D (via a Bessel Ax–Schanuel theorem)

Theorem M2: in 2D, a plane wave plus finitely many finite-order Hankel
multipoles at finitely many centres vanishes on no arc (unless the multipoles are
all zero). Corollaries: no 2D soft obstacle has a scattered field equal to a finite
multipole sum, and no 2D pocket eigenfunction continues single-valued with
finitely many finite-order point singularities. **Status: proved modulo**
Binyamini–Kiro–Kozma–Pila, *Counting Bessel zeros and applications*,
arXiv:2610.28477v1, Theorem 1.4 (an Ax–Schanuel theorem for Bessel functions
and exponentials; unrefereed v1). That theorem rests on Blázquez-Sanz–Casale–Freitag–Nagloo,
arXiv:2102.03384, Theorem A. Algebraic arcs (lines, circles, conics) need only
the Kolchin-based Theorem 3.2 of the same preprint; one-distance cases need only
Kolchin 1968. Both papers were confirmed to exist; the hypothesis check was
done by the agent and has not been reviewed independently.
[Proof](theorem-m2d.md), checks: `theorem_m2d_checks.py`.

### 50. Quantitative Theorem M2 (negative) and a uniform bound below j₀,₁

Truncation + effective M2 cannot prove "no pockets outside the circumscribed
disk": on a nodal arc the truncated sum equals minus the tail on a complex
neighbourhood, so Remez/Bernstein/zero-count bounds are vacuous, and the
best-approximation rate (Bernstein–Walsh) is exactly the continuation rate, so the
comparison is circular. BKKP is also non-effective. **Theorem U (proved):** for
kR₁ < j₀,₁, every soft D with D̄ ⊂ B_{R₁} has H¹ norm of u and all Hankel
coefficients β_n bounded independently of D (coercivity with the outgoing DtN map;
Faber–Krahn makes j₀,₁ the natural threshold). The bound implies a uniform
zero-free region for kR < j₀,₁. Its tabulated radii and proposed **kR < 0.37**
uniqueness threshold were exploratory 20-digit mpmath calculations: review
found an omitted forcing tail and an unproved tail-weight estimate.
Experiment 51 supplies a stronger exact certificate. Open: whether
sup_D sup_{|x|=R₁}|u^s| is finite for kR ≥ j₀,₁. [Write-up](quantitative-m2.md)

### 51. Exact one-wave uniqueness for every soft reference with kR < 0.92

Minimize the interior Helmholtz energy at fixed outer trace, then complete
the square in Green's identity. The trace lies in an explicit weighted
Hilbert-space ball. Its center cancels half of the incident trace, giving
a sharper obstacle-independent scattered-field estimate than experiment 50.
[Proof and certificate](quantitative-trace.md)

**Worked:** at \(kR_1=23/25\), mixing parameter \(\lambda=3/2\), and
\(k\rho=19/5<j_{1,1}\), exact rational intervals prove
\(\sup_{|x|\ge\rho}|u^s|<999/1000\). This encloses every soft rival in
\(B_\rho\); two independent real Dirichlet eigenfunctions exclude a
discrepancy. One prescribed wave therefore identifies every planar soft
reference with **\(kR<0.92\)**, with no size restriction on its rival.
The certificate includes all three infinite tails and proves the required
Bessel-zero inequality without tabulated zeros. Independent derivation,
rational replication, exact-disk diagnostics and negative controls pass.

**Still open:** the constant is not optimized, and this method does not
settle unrestricted-size references, hard rivals, or the large-radius
uniform-bound question from experiment 50.

## What is still missing

The missing condition is still compatibility with the **specified plane
wave plus an outgoing field**, not the existence of two interior
eigenfunctions. The one-wave inward question is now settled for 3D
hard balls and 2D hard disks through \(ka=1\), but remains for larger
ones and for general nonball references.
At low frequency the remaining hard case is references *with* analytic
arcs, for example globally analytic ones other than balls.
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
