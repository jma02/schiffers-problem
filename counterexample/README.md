# Can two obstacles give the same far field?

[Main proof in LaTeX](../one_wave_pair.tex) · [Six-page PDF](../one_wave_pair.pdf) · [Illustrated walkthrough](one_wave_walkthrough.pdf) · [Editable walkthrough](one_wave_walkthrough.tex)

The counterexample starts with **one prescribed plane wave**. For each $k>0$ and $d\in S^1$, the planar construction gives two distinct sound-soft obstacles with the same complex far field in every observation direction. Both have connected exteriors. The material may have several components.

[The Lean theorem for open obstacles](../verification/lean/ProblemOne.lean) proves existence for every prescribed wave. [The full geometry](../verification/lean/OneWaveOpen.lean) specifies the two Jordan domains and the common disks. The [proof map](../verification/lean/README.md#planar-counterexample) follows the construction from the radial fields through the disk response to the two physical solutions. The proof is existential and leaves the number of disks unspecified.

## The step that makes the two obstacles indistinguishable

Keep the same set of disks $A$ in both experiments. Change just the central piece from $K$ to a larger domain $W$ with $\overline K\subset W$. For the smaller obstacle, the outer curve $\partial W$ lies in fluid. The construction arranges that

$$
U_{A\cup K}(x)=0 \qquad (x\in\partial W).
$$

Outside $A\cup W$ this field already satisfies the wave equation, the new boundary condition and the radiation condition for the original incident wave. Uniqueness of the forward problem therefore gives the same exterior field for both obstacles.

[`OneWave.Open.extra_wall`](../verification/lean/ProblemOne.lean) proves this boundary identity and gives an entire bounded nonzero chamber in the gap.

The hard part is making **both real and imaginary parts** vanish on the whole curve while keeping the prescribed plane wave at infinity.

## Read the six-page argument

| Pages | What to check |
|---|---|
| [1](../one_wave_pair.tex#L58) | Identify the two obstacles and the part of the fluid on which their fields agree. |
| [2–4](../one_wave_pair.tex#L144) | Start with two circular zeros of a model field. Solve for both walls and the outgoing correction as the local input varies. Check the [high angular orders](../one_wave_pair.tex#L212) and the [bounded inverse](../one_wave_pair.tex#L278). |
| [5–6](../one_wave_pair.tex#L343) | Use a finite collection of disks to produce an admissible local input. Check that the [wave scattered back by the disks](../one_wave_pair.tex#L406) is included in the same solution. |

The six-page argument exhibits **at least two** candidates. It does not have to classify all possible obstacles. The [proof audit](../scratchpad/unconditional-round/343-one-wave.md) records the estimates, controls, rejected arguments and remaining review questions.

## From one pair to a whole list

For a walkthrough of the full proof, start with [When the finite-list bound is attained](one_wave_sharpness.tex). For three sites, for example, there are exactly eight matches indexed by the subsets of $\{1,2,3\}$. One field gives all eight exterior solutions. A choice enlarging two sites has one bounded chamber left and contains exactly four matches.

1. The [many-site construction](one_wave_construction.tex) uses a shared disk array. Each site has a choice of two nested walls. The [simultaneous solve](../scratchpad/unconditional-round/355-many-sites.md) accounts for all the returned waves.
2. The [containment proof](one_wave_containment.tex) rules out further matches inside the largest choice. The [one-disk argument](one_wave_one_disk.tex) then recomputes the walls and excludes all bounded chambers in its exterior. [Schiffer.problem_one_exact](../verification/lean/ProblemOneExact.lean) proves the unrestricted exact count for the resulting patterns.
3. [Schiffer.problem_one_compact](../verification/lean/ProblemOneCompact.lean) classifies even compact rivals with a classical solution continuous to the boundary. The [verification ledger](../scratchpad/unconditional-round/358-exact-fibers.md) explains the role of thin additional material. The [longer draft](one_wave_exact_count.tex) also treats a variational trace, which is a separate mathematical statement.

The least match has exactly $q$ bounded nonzero chambers for $2^q$ candidates. This gives equality in the [finite-list bound](../finite-list/README.md).

For these examples the only bad second direction is the original one. The [second-wave walkthrough](one_wave_separation.tex) explains the four-field argument and shows why even compact matches with thin additions share the same interior after a turn. See the [proof and checks](../scratchpad/unconditional-round/359-second-direction.md).

**What if the second angle is unknown?** A common exposed disk fixes the direction and a nonzero complex multiplier from a full second recording. At the original frequency and known amplitude, [three real readings](one_wave_receivers.tex) suffice even with unknown angle. They give a uniform lower bound on the distance between explanations, with every copy of the first direction treated as one point. Two smooth readings cannot give this bound. The [verification record](../scratchpad/unconditional-round/360-unknown-direction.md) separates the classical forward theory from the Lean proof.

| Further question | Supporting papers |
|---|---|
| What changes in higher dimensions? | [Higher-dimensional construction](one_wave_dimensions.tex) |
| How few common pieces of material suffice? | [One reflector](one_wave_reflector.tex) and [the exact count with one reflector](one_wave_two_components.tex) |
| Can the disks be identical? How large is an array with many sites? | [One ring](one_wave_ring.tex) and [linear-size arrays](one_wave_linear_size.tex) |
| Can one obstacle be ambiguous at several inputs? | [Prescribed exceptional inputs](one_wave_exceptions.tex). The rival may change with the input. |
| What changes for sound-hard walls? | [Separate Neumann construction](one_wave_hard.tex) |

## Evidence and scope

The [computer-assisted argument](one_wave_certificate.tex) treats two specific arrays with 500 and 1,790 disks. The [simulation](../numerics/README.md#one-wave-construction-and-controls) uses a different, 367-disk array. The [verification record](../verification/README.md) explains which estimates are checked by interval arithmetic and which deductions have Lean proofs.

These drafts still need specialist review. The construction leaves open uniqueness for connected material and the general problem for two directions fixed in advance.

[Project overview](../README.md) · [Finite-list proof](../finite_list_short.tex) · [Full results index](../scratchpad/results-index.md)
