# The second direction for an exact planar list

**Verdict.** Formally verified for the constructed patterns. The only exceptional direction can be the first incidence itself, even when the first list has exactly $2^q$ regular closed matches. For each distinct second incidence, including the opposite one, every jointly attained compact list is a full interval of closed sets. See the [five-page walkthrough](../../counterexample/one_wave_separation.tex).

## Statement and scope

Use the [classical conventions](358-exact-fibers.md), including connected complement, continuous extension by zero, the outgoing condition and the full complex far-field function with uniform expansion. A compact set can carry thin material. The open obstacle class has one-sided $C^2$ boundary and may have several components.

[Schiffer.problem_one_separation](../../verification/lean/ProblemOneSeparation.lean) chooses the pattern $F$ after the prescribed planar $k>0,d\in S^1,q\ge 1$ and before the second measurement. The **same** witnesses give the exact first list, its analytic walls, the singleton exceptional set $\{d\}$ and the following assertions for every $e\ne d$ and every second pattern at the same $k$.

1. At most one open candidate and at most one regular closed compact candidate survive.
2. All compact matches of both measurements have the same two zero-extended fields $v,f$, hence the same interior.
3. For a nonempty joint list $\mathcal S$, let $L=\bigcap_{J\in\mathcal S}J$ and $Z=\{v=f=0\}$. The [interval theorem](../../verification/lean/OneWaveJointInterval.lean) gives
   $$
   \mathcal S=\{K:K\text{ closed},\ L\subseteq K\subseteq Z\}.
   $$
   The endpoints are compact and every intermediate closed set automatically has connected complement. Uniqueness among arbitrary compacts is equivalent to $L=Z$. A regular closed match, if one exists, equals $L$.

[Schiffer.Incidence.exact_separated_fibers](../../verification/lean/ProblemOneSeparation.lean) gives the corresponding assertion for the actual forward map on the measured domain of Dini solids. It is injective on the surviving first list exactly when the direction changes. The second map is defined on the candidates admitting a solution there. General forward existence for arbitrary solids is separate.

## Proof record

- The [radial template](../../verification/lean/OneWaveRadialTemplate.lean) has its next zero strictly inside radius four, by a [series bound](../../verification/lean/OneWaveRootFour.lean) and a small inner radius. We retain this through refitting and scaling. The difference between extreme choices is covered by [separated compact pieces](../../verification/lean/OneWaveSmallGaps.lean), each in a disk of radius $4/k$.
- On any nonempty open fluid region, the [four real components](../../verification/lean/WaveTwoQuadratures.lean) of the two total fields are independent. Here the compact material must have nonempty interior. For opposite incidences the bare planes would be dependent over the reals. An outgoing purely imaginary scattered combination vanishes, and two distinct plane waves cannot cancel along the whole wall.
- With both fields zero on the entire boundary, an open region supports [four independent Dirichlet fields](../../verification/lean/WaveTwoGap.lean). In a square of side $8/k$ the fourth Dirichlet level is $\pi^2k^2/8>k^2$. The [formal estimate](../../verification/lean/OneWaveSquareRank.lean) uses a slightly larger square, three moment constraints and a [one-dimensional inequality](../../verification/lean/OneWaveSineGap.lean). The [energy approximation](../../verification/lean/OneWaveSquareCut.lean) handles irregular boundaries. The moments are imposed on the limiting field only.
- The connected nonzero set of the largest first choice avoids both rivals. This gives [agreement of the second fields](../../verification/lean/OneWaveCrossExterior.lean) throughout the reference exterior. Any remaining [disagreement](../../verification/lean/WaveTwoDisagreement.lean) yields a nonempty open set with simultaneous zero boundary. Each component fits in one small piece, a contradiction. This proves [equality everywhere](../../verification/lean/OneWaveJointFields.lean).
- The [intersection](../../verification/lean/WaveJointMinimum.lean) works by locality and connectedness of the union of the rival exteriors. Adding common zeros cannot cut off a component from the nonzero reference region. Such a component would itself be a forbidden two-wave gap. This removes the connected-complement condition from the *description* of the interval, while verifying it for every member.

The [local theorem](../../verification/lean/WaveTwoLocal.lean) also applies independently of this construction. In particular any two distinct incident directions suffice on the planar class confined to a common closed disk of radius $4/k$. A separate one-sided test allows a compact enclosure of just the competitor if its union with the first material has connected exterior and the added region has the separated small-piece cover.

## Verification and limits

The [prior project argument](../../Schiffer_Ansh/two_waves/two-prescribed-symmetries.md) already gives the second-direction conclusion for the regular examples, with a sharper spectral test. The compact interval and the formal proofs use the square estimate. No priority claim is made.

Independent reviews tested the antipodal case, the requirement of nonempty interior, trapped common fluid, thin screens, the trisection estimate and the limit of the projected errors. A fresh reconstruction obtained the same disagreement obstruction from the unbounded common exterior and supplied the additional argument excluding holes. That strengthened the result from a least support with admissible enlargements to the full closed interval.

Lean 4.24.0 compiled the public statements. A clean build, axiom audit and kernel replay at `a6bcb00` checked 7,000 declarations across 365 modules. The only axiom dependencies were `propext`, `Classical.choice` and `Quot.sound`. The two illustrated guides compiled in six and five pages respectively.

The proof does not establish a residual common exterior zero or exclude all such zeros. It gives no unrestricted theorem for two prescribed waves, connected material alone, or higher dimensions. It concerns noiseless patterns. The illustrations are schematic.
