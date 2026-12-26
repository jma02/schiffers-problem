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

The [illustrated containment proof](one_wave_containment.tex) and [Schiffer.problem_one_below](../verification/lean/ProblemOneMany.lean) classify every match that fits inside any constructed choice. Enlarging $j$ sites gives an obstacle containing exactly $2^j$ matches. Each enlargement removes one bounded component of nonzero fluid. See the [scope of this count](../scratchpad/unconditional-round/356-contained-matches.md).

At three sites the choices are indexed by the eight subsets of $\{1,2,3\}$. One total field solves the scattering problem for all eight obstacles. The inclusion $D_S\subseteq D_T$ holds exactly when $S\subseteq T$. The [Lean theorem](../verification/lean/ProblemOneMany.lean) gives this construction for every positive number $q$ of sites and every prescribed planar wave. Its proof includes scattering between sites and the return from a shared array of disks. The [verification record](../scratchpad/unconditional-round/355-many-sites.md) explains how the tolerances are chosen.

Read the [longer construction](one_wave_construction.tex) first. It sets up several sites where the inner or outer wall can be chosen independently. The [exact-count argument](one_wave_exact_count.tex) then addresses a different question. Could a new wall elsewhere produce a further candidate? Excluding such walls is what turns $2^q$ examples into an exhaustive list. Compare the [finite-list theorem](../finite-list/README.md).

The [five-page alternative](one_wave_one_disk.tex) uses a fixed third angular mode at the start and one additional disk at the end. Its [formal verification record](../scratchpad/unconditional-round/357-one-disk.md) separates the checked implication from its realization by the physical array.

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
