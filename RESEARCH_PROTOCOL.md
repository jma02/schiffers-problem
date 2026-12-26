# Research protocol for one-wave Schiffer uniqueness

**Current handover.** The [verification ledger](scratchpad/unconditional-round/358-exact-fibers.md) records a Lean proof that the planar uniqueness conjecture below is false and that the finite-list bound is attained. The [original pair](scratchpad/unconditional-round/343-one-wave.md) and [earlier handover](scratchpad/unconditional-round/341-review.md) preserve the stages of the investigation. The checkpoints below describe how to test a proposed proof against the exact hypotheses.

## The mathematical contract

Fix \(n\ge2\), \(k>0\), and a prescribed real \(d\in S^{n-1}\). An admissible obstacle is a nonempty bounded open solid with one-sided \(C^2\) boundary and connected exterior; the solid may be disconnected. We identify it with its regular closed material set \(D=\overline{\operatorname{int}D}\). In the exterior the total pressure is \(U_D=e^{ikd\cdot x}+w_D\), where \((\Delta+k^2)U_D=0\), \(U_D=0\) on the wall, and \(w_D\) is outgoing. The datum is the exact **complex** far-field pattern \(F_D(\hat x,d;k)\) for every observation direction. The conjecture is
\[
  \forall n,k,d,D,K,\qquad F_D(\cdot,d;k)=F_K(\cdot,d;k)\ \Longrightarrow\ D=K.
\]
A disproof requires one pair of distinct admissible obstacles satisfying this exact experiment. An adaptive second plane, a derivative in frequency, a size restriction, a generic incidence, approximate pattern agreement, a different source, or a variational solid with an inadmissible wall changes the mathematical statement. Each can be a valuable theorem when its hypotheses are explicit. The finite-list baseline holds also for one-sided \(C^{1,\mathrm{Dini}}\) walls. A later step inherits this regularity only if its proof works there. [Problem setup](problem_setup.pdf) · [Finite-list theorem and definitions](finite_list_short.tex#L145)

## What counts as progress

Use the deterministic finite list as the starting point. If a datum is ambiguous, inside the filled union of any matching pair there is an inclusion-minimal pair join containing exactly two candidates. Only one of its material components varies. Other candidates may extend outside that enclosure; the two selected candidates may differ from the starting pair. A proof eliminating every such enclosure would establish the conjecture. For example, it suffices to construct a third admissible match **inside the filled union of each proposed matching pair**. The geometry must justify both its wall regularity and its far field. [Exact-two reduction](finite-list/finite_list.tex#L9385)

Give priority to an argument that removes a possible last pair, builds one, or demonstrates why an entire proposed method cannot decide between those possibilities. A smaller numerical upper bound, stronger measurement theorem, or new special class has its own ledger entry. Record exactly what it changes for a list with two members. Include a work already in the repository or literature whenever it supplies a dependency or a stronger version of a claim.

## The investigation cycle

1. Select a named unresolved implication. State its quantifiers, the information actually observed, and a criterion that would establish or refute it. Check earlier rejected routes for the same implication before commencing.
2. Give independent teams different mathematical tasks. Natural divisions are geometric construction of a third admissible obstacle, analytic exclusion using the original incident field, and explicit attempts to realize a counterexample. Share the control objects below. Each team returns its strongest surviving statement, its first unjustified inference toward the mission, and a reference or reproducible calculation.
3. Route substantive claims to someone other than the claimant. Assign concrete failure modes, including loss of an exterior component, irregular boundary traces, hidden changes of incidence, exchanging a limit and a derivative, nonuniform estimates, and accidental use of a second measurement. When a critical lemma survives this pass, give a fresh investigator only its statement, hypotheses and controls for reconstruction. Record which arguments were genuinely reconstructed. Agreement is evidence of review; the written mathematical argument carries the conclusion.
4. Formalize a critical deduction when feasible. Record the compiler version, command, theorem covered, and mathematical inputs supplied as hypotheses. For computation, distinguish a floating-point illustration, a coverage or bookkeeping check, and a rigorous certificate with controlled error. Treat a failed check as a research finding until it is resolved.
5. Update the ledger. For each claim give its status, dependencies, control that could have broken it, outcome of that control, remaining obligation, and location of the proof. Retain a failed branch and its failure point. Reopen it only with a new hypothesis to test, a new estimate, or a logical distinction that addresses that failure.
6. At a checkpoint compare the remaining obligation directly with the original quantifiers. Close a route when independent passes return the same obstruction and no new evidence. Stop an investigation that has saturated, identify what it would take to restart, and report the unresolved conjecture. The general objective is achieved only by a complete proof for the stated class or an exact admissible counterexample.

## Shared controls

| Control | What the argument must distinguish |
|---|---|
| Free incident plane, with zero scattered field | Its modulus is constant at every direction and frequency. Nonzero-scattering arguments must account for this case. A nonempty sound-soft wall rules it out. |
| One physical sound-soft ball or disk, and two identical copies | The true match must pass all necessary tests. A proposed contradiction that also excludes it has lost the distinctness assumption. |
| Two strictly nested smooth confocal ellipses with an exact double Dirichlet mode | Two independent real modes can vanish on both walls and pass extensive local tests. The modes in this example decay at infinity. The prescribed unit plane supplies the missing nondecaying incoming component. [Construction](scratchpad/unconditional-round/17-confocal-doublet.md) |
| A crossing pair with a bounded component of common fluid | Rellich equality reaches the common exterior connected to infinity. Continuing into a bounded pocket requires its own argument. |
| A corner, screen, or collapsing passage | Check the actual wall class, trace, connectivity, and any uniform geometric estimates. A limiting screen may support an eigenmode that the admissible prelimit does not. |
| Near-equal computed patterns and the certified planar thresholds | Similar far fields do not prove exact agreement. Distinguish a radius bound on the true obstacle from a common radius bound on the entire list. [Planar uniqueness certificate](scratchpad/unconditional-round/335-native-transfer.md) · [Two-candidate certificate](scratchpad/unconditional-round/329-enclosure-pair.md) |

## Handover

Each research handover gives a verdict about the target, an exact statement and proof of the main advance, a verification record, failed routes, unexpected consequences, remaining uncertainty, and the next discriminating test. Separate manuscript proofs, conditional implications, completed formal checks, numerical evidence and open conjectures. Use an existing research note for a detailed derivation and link it from the ledger. [General handover and ledger](scratchpad/unconditional-round/343-one-wave.md) · [Chronological research index](scratchpad/unconditional-round/README.md)

For the earlier nested-pair question, give the investigators the full shell eigenspace. Require them to say which quantities are computed from the proposed walls and which are measured. Record whether the spatial test point is chosen before or after the geometry. A single shell mode can reproduce every prescribed jet in a finite bank of interior sites while each plane separates the obstacles. In contrast, once the two geometries are given, one suitably chosen point suffices. The construction now supplies the opposite test. For its selected distinct pairs there must be exact agreement, including in the two-dimensional shell eigenspace. [Test, physical control and verification record](scratchpad/unconditional-round/342-interior-jets.md)
