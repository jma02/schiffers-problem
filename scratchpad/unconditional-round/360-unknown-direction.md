# Unknown direction on the exact lists

[Six-page guide with proofs](../../counterexample/one_wave_receivers.tex) · [Prior classification](359-second-direction.md)

## Verdict and hypotheses

Fix $k>0$, $d\in S^1$ and $q\ge1$. Choose the nonzero first pattern and the $2^q$ exact matches constructed in the [sharpness proof](358-exact-fibers.md). The first wave and its complex pattern are known. Throughout, turning the incident direction keeps the obstacle fixed.

- **Full second pattern.** [Lean proof](../../verification/lean/ProblemOneSource.lean). For a known second frequency $\kappa>0$, one common second recording $aP_i(e)=bP_j(f)$ with $a\ne0$ forces $e=f$ and $a=b$. Here $P_i(e)$ is the full unit-amplitude pattern of the second wave, and the two rivals can even be compact with thin additions. At $\kappa=k$ and $e\ne d$, it also forces equal interiors. Regular closed rivals coincide.
- **Three real readings.** [Lean proof with explicit forward hypotheses](../../verification/lean/ProblemOneSensors.lean). Restrict the first list to the $2^q$ regular closed matches. Keep $\kappa=k$ and fix unit amplitude. For each fixed phase $\phi$, almost every triple of real settings $s_j$ gives the following estimate, with $P_i(t,s)$ the pattern for incident direction $d_t$ obtained by rotating $d$ through $t$. Write
  $Y_i(t)_j=\Re(e^{-i(\phi+s_j/4)}P_i(t,s_j))$. For a single constant $c>0$,
  $$
  \|Y_i(t)-Y_j(u)\|_\infty\ge c
  \begin{cases}
  |t-u|_* & i=j,\\
  |t|_*+|u|_* & i\ne j,
  \end{cases}
  $$
  where $|t|_*$ is shortest angular distance to zero. The checked version uses bounded representatives and signed steps in $[-\pi,\pi]$. Each setting includes its phase, so a real lift of each bearing is chosen. The corresponding upper bound follows on paper from bounded derivatives.
- **Optimality.** [Lean proof](../../verification/lean/ReceiverTorus.lean). No two closed $C^1$ planar curves through a common value have this lower bound between branches. Even arbitrary smooth real observations respect this obstruction if they depend only on the patterns. The proof leaves open weaker injectivity and inverse estimates with higher powers of the distance.

## Dependencies

1. The [shared wall](../../verification/lean/OneWaveSharedWall.lean) is exposed to the exterior of the largest choice. By the [common exterior argument](../../verification/lean/OneWaveCrossExterior.lean) all compact matches leave the connected nonzero exterior of the largest choice free. Equality of weighted scattered fields extends from infinity to the wall and tests the two incident planes directly. This is the step permitting different second angles. A common far field alone does not equate their total fields.
2. The derivative wave is $ik(x\cdot d_t^\perp)e^{ikx\cdot d_t}$. The [wall test](../../verification/lean/WaveTurnWall.lean) forces equal coefficients in any proportionality of derivative patterns at a common incidence. At the original incidence, equality on two distinct interiors would produce [four independent quadratures](../../verification/lean/WaveTurnGap.lean) in a small disagreement region. The same square estimate as in the [two-wave proof](359-second-direction.md) gives [independent tangents](../../verification/lean/OneWaveAngularRank.lean).
3. The [incidence argument](../../verification/lean/ReceiverThree.lean) does not use scattering. A smooth two-parameter family with analytic periodic receiver profiles admits a single triple that detects every nonzero profile. The quarter-turn phase prevents a whole profile from being invisible. Each zero of a nontrivial real reading has finite order. For each tuple of orders, implicit graphs of the preceding derivatives suffice. Countably many smooth images of dimension at most two are null in three settings. [Value comparisons](../../verification/lean/ReceiverFamily.lean) work for even a countable family. [Velocities and tangent lines](../../verification/lean/ReceiverTangent.lean) use the same lemma. [Uniform constants](../../verification/lean/ReceiverStability.lean) use finiteness of the list.
4. The obstruction uses the [periodic integral of the weighted Jacobian](../../verification/lean/ReceiverTorusIntegral.lean) and [localization by a bump](../../verification/lean/ReceiverSign.lean). The lower bound would force a single transverse intersection. Its contribution cannot cancel in that integral.

## Review and limits

Independent checks reconstructed the triple-selection argument by multiplicity strata and the planar obstruction by Jordan separation. The analytic proof uses the two possible signs of angular increments, including the period seam. Two tangent circles show why one intersection alone does not imply a contradiction. A single circle needs only two real coordinates. An empty scatterer would have zero tangent and lacks the exposed wall. A disk tests the sign in the derivative via rotation. Neither the first measurement nor the list is perturbed in the stability estimate.

[AngularData](../../verification/lean/OneWaveSensorData.lean) assumes the forward scattering experiments on each fixed solid and their parameter dependence. Page six gives the classical argument from the bounded exterior Dirichlet operator. Refitting the walls for a different incidence would not supply this fact. General fixed-wall forward existence is not part of the new Lean proof.

Pinned Lean 4.24.0, clean source rebuilds, axiom audits and kernel replays passed at `642b074` (7,076 declarations, 377 modules) and `73a223a` (7,186 declarations, 391 modules). The axiom dependencies were `propext`, `Classical.choice` and `Quot.sound`. The illustrated source compiled to six pages and was inspected.

Related project arguments include [simple angular separation](228-simple-agreement.md), [receiver functionals](333-receiver.md), the [adaptive one-reading result](../../finite-list/one_real_reading.tex) and the [finite-receiver construction](../../Schiffer_Ansh/two_waves/two-prescribed-finite-receivers.md). No priority claim is made.
