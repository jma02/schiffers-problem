# 362. One plane wave with one unknown complex multiplier

[Proof in twelve pages](../../finite-list/projective_column.tex) · [Calibrated finite-list theorem](../../finite_list_short.tex) · [A second wave without a direction label](361-unlabelled-waves.md)

## Verdict

Complete paper argument, subject to further review. The whole projective theorem has not been verified in Lean. The result closes the infinite-list case left open by the earlier [gain reduction](48-projective-data.md) and [planar tests](49-planar-forward-data.md).

Fix dimension $n=2$ or $3$, a wavenumber $k>0$ and an incident unit vector $d$. Let $D$ be any nonempty bounded open set with a one-sided $C^{1,\mathrm{Dini}}$ wall and connected exterior. Multiple components are allowed. For the unit plane incident on this sound-soft obstacle, let $F_D$ denote its full complex far-field pattern. For any nonzero function $F$ on the observation sphere,
\[
    \#\{(D,\alpha):\alpha\in\mathbb C\setminus\{0\},\ \alpha F_D=F\}<\infty.
\]
All observation angles use the same factor. Both the direction and the frequency are given. Only relative phase across the observation sphere is needed together with the relative magnitudes. Intensity data alone are a different problem. There is no claim of a bound independent of the pattern or of uniqueness of the gain.

An equivalent experiment fixes a countable dense set of receiver bearings and divides the whole recording by its first nonzero value on that set. Every physical plane column is nonzero. The resulting ratio function has the same finite list. The large exact planar examples give at least $2^q$ candidates for a suitable ratio function for each positive integer $q$. A new gain could contribute further candidates.

## What was already in the repository?

Suppose the incident field is $A e^{i\phi} e^{ikx\cdot d}$. Its absolute complex value is unknown. Across space its ratios are known because $k$ and $d$ are known. At the receivers, the unknown factor $A e^{i\phi}$ cancels from every ratio to a nonzero reference bearing. If source and receiver both have an unknown global calibration, only their product enters the model. There is no separate identification of those two factors.

- In the calibrated problem, fixing $\alpha$ fixes the ordinary far field. The [original finite-list theorem](../../finite_list_short.tex) applies separately to each such pattern.
- For one unknown complex multiplier, commit `72d103a` proved [at most countably many candidates](41-curves-of-data.md). Commit `d1f1485` then gave [finitely many above every positive volume](48-projective-data.md). Both are dated December 1, 2026. That second argument explicitly left open a zero-volume limiting core. The [planar continuation](49-planar-forward-data.md) excluded zero capacity.
- The [mixed-field theorem](../../Schiffer_Ansh/two_waves/one-mixed-field-for-all-directions.md) in `b19a68b` concerns the dimension of entire fields vanishing on a fixed patch. This is a different quantifier from counting obstacles for a fixed line of scattered patterns.
- Commit `a49a7c4` removes the positive-volume cutoff in dimensions two and three. This is the step beyond the earlier arguments I found in this history. It is not a claim about all possible prior proofs.

Losing just the magnitude or just the phase is easier. On page two, $\operatorname{Im}(\bar\alpha Q)=-k\|F\|_2^2\ne0$ puts $\alpha$ on a real affine line missing the origin. A known phase gives at most one point of that line. A known magnitude gives at most two. An unknown complex multiplier leaves a continuum at this stage.

## The main inference

The calibrated theorem gives finiteness at each exact gain. A union over infinitely many gains would need a separate argument.

1. Normalize the common scattered field by the incident phase and its forward Green flux. All constant wall values $c_j$ now have a common nonzero imaginary part. Distinct constants keep exposed walls disjoint. Overlap of two solid components forces one strictly inside the other. A polygonal path in a fixed exterior has only finitely many possible last crossings, by ordinary one-variable analyticity. The compact version uses a lower volume for any wholly visible component and the finite intersection property for nested components. Thus the solids converge to their common compact intersection $K$.
2. The normalized fields $W_j$ extend by their constant wall values into the solids. Their sources for $\Delta+2ik\partial_1$ have mass one. If the wall constants diverge, a conjugate energy test gives a positive probability on a zero-volume core. If they stay bounded, pass to a weak $H^1$ limit $W$, put $g=W-c$ and test by the conjugate of $1-g/(c_j-c)$ inside each solid. Again the limiting source is a probability. This proves $c_j-c>0$ eventually. A pair of tests with $x_1$ times the real and imaginary parts proves $|K|=0$. Neither a smooth core nor uniform geometry of the sequence is assumed.
3. Put the origin furthest forward on $K$, so $y_1\le0$ on its support. In the convergent case, for one fixed late wall with positive offset $\delta$ the real field $\Re(p g)$ is at least $3\delta\sin(kx_1)$ near the origin on the positive axis. Compare on the cap cut at $x_1=-\pi/(2k)$. The small-volume maximum principle controls the artificial cut.
4. For $n=2$ a transverse tangency bounds every wall value by a planar kernel estimate. The axial zeros of $\Im W-m$ yield, by Rolle and positivity, the moment $\int |y_1|/|y|^2\,d\mu<\infty$. In space the analogous tangency estimate has an unbounded kernel. Instead use the concavity of $\int(t-y_1)/|td-y|\,d\mu$ on the axis. Its deficit at the crossings controls the axial slope of $\Im W$. A second-order comparison on one wall tangent perpendicular to the axis forces boundedness of $\int(t-y_1)/|td-y|^3\,d\mu$ along the crossings. This also excludes unbounded wall values in space.
5. The resulting moment $\int |y_1|/|y|^n\,d\mu<\infty$ and the absence of a front atom give one common Cartesian quadratic expansion of $\Im(p g)$ on all strictly outward rays. The source in the singular term carries the small factor $\sin(ky_1)$. Its values on the successive exits force the constant and linear terms to vanish and the quadratic to be positive semidefinite. The kernel equation makes the trace zero. Thus $\delta_j=o(t_j)$ along the axial exits. This contradicts step 3.

## Verification and controls

- Independent reviews of the geometry checked the last-point argument, unordered nested families, possible mutual hiding and linked tori in space. Disconnected material is allowed throughout.
- Separate reviews checked the conjugate energy test, Sobolev zero condition on $K$, sign of the source and the two different domains for the imaginary and real equations. We changed the mass calculation to a reporting-sphere flux of $\nabla W_j+2ikd W_j$. The earlier wall version needed an integrated cancellation of a normal term.
- An independent derivation from the planar limiting hypotheses recovered the singular moment and a simpler comparison with a sine on a cut domain. The proof uses a separate fixed wall for the lower bound. Taking that wall to vary with the exit would lose the contradiction.
- For an atom exactly at the front in 3D the concavity test alone sees a constant, and its second derivative vanishes. The transverse tangent estimate detects the atom. The proof takes a second-order Taylor expansion of a function whose full gradient vanishes. A differentiable wall curve suffices, even without a second derivative of the curve.
- Zero volume by itself does not imply zero capacity. An earlier approach needed a smooth patch, an isolated component or an open interval of prime ends on a conformal chart. An accessible point need not provide the required interval. The present argument uses supporting rays on the fluid side and avoids those hypotheses.
- The TeX source compiled twice with no unresolved references or layout warnings. Pages were inspected at the intended paper size. The analytic argument still relies on standard exterior Dirichlet theory, Rellich and continuation, trace and Sobolev compactness, Faber–Krahn, and the elementary outgoing kernels.

### Lean coverage

- [GainCalibration](../../verification/lean/GainCalibration.lean) proves that each candidate matching the ratios has exactly one compatible multiplier. [GainMeasurement](../../verification/lean/GainMeasurement.lean) applies the calibrated finite-list theorem to the actual far-field map. For nonzero data, finiteness of the possible obstacles is equivalent to finiteness of the possible multipliers.
- Given the flux equation, [GainFlux](../../verification/lean/GainFlux.lean) proves the normalization identity and the bounds for known phase or known magnitude.
- [GainDeficit](../../verification/lean/GainDeficit.lean) compares the three-dimensional curvature kernels for $t/4\le v\le t$, also after integration. Under integrability, positivity, those comparisons and a weighted deficit at most $Ct^2$, it gives $G(t)\le32C$ and $\int_0^t G\le16386Ct$.
- [GainWall](../../verification/lean/GainWall.lean) derives the tangential Hessian identity along a differentiable curve with continuous velocity at the crossing, given proportional first differentials and locally constant restrictions. [GainTangent](../../verification/lean/GainTangent.lean) derives the uniform moment bound from the identity and four derivative estimates.
- [GainRays](../../verification/lean/GainRays.lean) derives the contradiction from shrinking positive exits, the wall values and offset signs, the common outward expansion, the trace identity and the axial lower bound.

Lean 4.24.0 built all seven modules. A separate clean rebuild of those seven against the existing dependencies passed kernel replay for 43 declarations. The axiom audit found only `propext`, `Classical.choice` and `Quot.sound`.

These are separate implications. In particular, deriving a limiting source from a hypothetical infinite family, obtaining the derivative and moment estimates from its potential, and proving the common expansion and axial lower bound still require the paper argument.

## Relation to recent preprints

[Peijie Yin, Theorems 1 and 3](https://arxiv.org/pdf/2612.35174) gives a planar counterexample and finite preimages for calibrated measurements in a real-analytic obstacle class. [Chengyu Wu and Jiaqing Yang](https://arxiv.org/abs/2612.38266) give counterexamples with disjoint analytic components in dimensions two and three. [Huaian Diao, Hongyu Liu and Longyue Tao, Theorem 1.4 and Remark 1.3](https://arxiv.org/pdf/2612.39303#page=4) give connected examples with reentrant corners in all dimensions at least two. The last examples fall outside the one-sided $C^1$ hypothesis.

These are statements from December 2026 preprints. The comparison distinguishes exact agreement, agreement up to one complex scale, and connectedness of the material. It does not claim priority or independent verification of those preprints. The question restricted to one connected smooth sound-soft body remains separate.

## What remains

Can there be two genuinely different complex gains on one realizable line? What controls the number of gains? The proof gives no explicit bound. The three-dimensional concavity changes sign in higher dimensions, even for the leading Newtonian kernel. The calibrated finite-list theorem still applies in every dimension at least two.
