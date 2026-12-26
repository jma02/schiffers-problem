# 356. Exact counts below the constructed obstacles

## Verdict and quantifiers

[Schiffer.problem_one_below](../../verification/lean/ProblemOneMany.lean) is a formally verified physical theorem. The [three-page walkthrough](../../counterexample/one_wave_containment.tex) gives its argument and two diagrams. The wave number $k>0$, incident direction $d\in S^1$ and integer $q\ge1$ are arbitrary. As in [the unboundedness theorem](355-many-sites.md), all lists use the one-sided $C^2$ open class and classical exterior fields. The observation is complex and given in every direction.

There exist a nonzero pattern $F$, a common total field $u$ and an inclusion embedding $T\mapsto D_T$ of the subsets of $I=\{1,\ldots,q\}$ into the matches for $F$. The constructed walls are real analytic. Every $T$ satisfies

$$
\{D\in\mathcal L(F):D\subseteq D_T\}=\{D_S:S\subseteq T\},
\qquad b(D_T)=b(D_I)+q-|T|.
$$

Here $b$ counts bounded components of nonzero total field in the fluid. Exactly $2^{|T|}$ candidates lie in $D_T$, including $D_T$ itself. In particular $D_\varnothing$ is minimal among **all** matches. At $q=1$ the larger obstacle contains just itself and its smaller partner. At $q=2$ there are precisely four below the top. Existence of other matches outside the top is not decided by these counts.

## Proof and controls

1. Choose [consecutive simple radial roots](../../verification/lean/OneWaveConsecutive.lean) with $a<1/2$ at unit frequency. The separation inequalities hold at all angular orders for this very same pair. The old existence proof of a simple outer root somewhere in $[2,10]$ did not give consecutiveness.
2. The [uniform shell argument](../../verification/lean/OneWaveShellStable.lean) uses sign and radial derivative control in the two collars and a positive minimum between them. [The moving equations](../../verification/lean/OneWaveMoving.lean) retain the actual walls witnessing this convergence. [The site theorem](../../verification/lean/OneWaveSite.lean) now supplies a core in the unit disk and no zeros in the open gap. [Connectedness of that gap](../../verification/lean/OneWaveShellConnected.lean) follows by interpolating the two radial boundary distances.
3. [The same array and coefficients](../../verification/lean/OneWaveMany.lean) provide all the exact zero walls. In the [scaled experiment](../../verification/lean/OneWaveManyOpen.lean) one function gives the total fields by restriction. The zero extensions used to count chambers are taken separately for the different masks.

4. [The shell alternative](../../verification/lean/OneWaveShellRival.lean) uses only that the rival lies below the top. When the rival misses a point of an outer wall, agreement from the top exterior continues through a small ball into the zero-free shell. The whole shell misses the rival closure. When no point is missed, connectedness of the rival exterior forces the whole outer piece to be filled. The argument allows coincident patches and tangencies.
5. [The classification lemma](../../verification/lean/OneWaveMask.lean) places the rival inside a particular choice with possible missing material in the fixed disks and small cores. [The actual scaled pieces](../../verification/lean/OneWaveSmallAssembly.lean) are pairwise disjoint and compact. Each lies in a disk of diameter $2/k<\pi/k$. A strict deletion traps a nonzero chamber in one such piece, contradicting [the strip bound](../../verification/lean/OneWaveSmallDeletion.lean). The argument does not require a smooth gap boundary or a bound on the number of rival components.
6. [Nested matches](../../verification/lean/OneWaveChamberOrder.lean) lose precisely the chambers in the open difference. Every strict step loses at least one. [Equality of the count](../../verification/lean/OneWaveChamberExact.lean) uses coverage by the connected nonzero shells to bound the loss from above. Inclusion alone would give only the lower estimate.

## Verification and open step

An independent review reconstructed the classification, including touching rivals and separately chosen rival fields, then compared it to the public theorem and re-elaborated that theorem. Kernel replay passed for 5,754 declarations in the 279 registered modules at this stage. The only axiom dependencies were `propext`, `Classical.choice` and `Quot.sound`.

The [exterior test](../../verification/lean/OneWaveExteriorTest.lean) shows that $b(D_I)=0$ suffices for $|\mathcal L(F)|=2^q$ without any containment assumption on rivals. A countable collection of singular exterior zeros suffices, and so does [nonzero access to all but a small area](../../verification/lean/OneWaveAccess.lean). Neither sufficient condition is asserted for the particular disk array constructed in the Lean theorem. The remaining target is to verify one such condition while retaining the exact inner equations. The [unrestricted exact-count draft](../../counterexample/one_wave_exact_count.tex) uses an additional physical perturbation. Its global conclusion does not follow from the order embedding or from the local chamber formula.
