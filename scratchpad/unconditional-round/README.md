# Ten approaches to uniqueness from one prescribed plane wave

Fix a positive wavenumber and a real incident direction. The target is to prove that two compact sound-soft obstacles with the same full complex far field must coincide, in every dimension \(n\ge 2\). The target class in this assessment has one-sided \(C^2\) walls and connected exterior. The solid may have several components. The finite-list reduction also covers \(C^{1,\mathrm{Dini}}\) walls. Extension of any later argument to that regularity requires its own justification.

## Starting point

The short paper bounds the number of compatible obstacles. The extended manuscript goes farther: given a hypothetical matching pair, take an inclusion-minimal filled union of a matching pair inside its filled union. Exactly two admissible candidates lie in the selected enclosure, and only one material component varies. Either one candidate fills it and the other uses a strictly buried filling (possibly empty), or both switch ownership of the exposed boundary at a transverse crossing. Other matching candidates may extend outside the enclosure. A contradiction for both alternatives gives uniqueness. In particular, constructing a third admissible match **inside that enclosure** would suffice. [Finite-list proof](../../finite_list_short.tex) · [Two-candidate reduction in the extended manuscript](../../finite_list.tex)

I ranked methods by coverage of these alternatives, ability to exploit the specified traveling incidence and radiation condition, and whether there is an identifiable step left to prove. A low-effort route to another special case can still have a low rank for the full problem. The ranks are judgments about research priorities.

| Starting rank | Method assigned | Proposed way to reach the full result |
|---:|---|---|
| 1 | Exterior-to-chamber Cauchy data | Find a compatibility condition for the two real cavity modes that the physical plane-wave forcing violates. |
| 2 | Third admissible filling | Force a further candidate by changing the material inside the minimal enclosure. |
| 3 | Incoming angular distribution | Exclude the single incident atom from the incoming traces of globally continuable cavity modes. |
| 4 | Common singularities of the exterior continuation | Recover enough forced material from the exterior germ to eliminate the varying component. |
| 5 | Mixed reciprocity and point sources | Transfer the known column to point-source experiments and test whether the singularity forces separation. |
| 6 | Rigidity at a transverse switch | Use both real boundary jets and continuation to eliminate the crossing alternative. A separate nested argument is required. |
| 7 | Momentum and stress | Seek a sign-definite contribution of the additional material to the measured momentum flux. |
| 8 | Phase current and topology | Turn independent real quadratures in trapped fluid into a topological contradiction with the incident plane. |
| 9 | Frequency or incidence continuation | Show that a putative exact match cannot occur at an isolated parameter, or extract a one-frequency contradiction from the derivative. |
| 10 | Complex-direction growth | Use all available complex observation directions at the prescribed real incidence to expose unequal sound-soft walls. |

## Comparison with established results

Stefanov and Uhlmann give fixed-incidence, fixed-frequency uniqueness under a small-volume bracket on the candidates. Liu derives a probability-one comparison after the two obstacles have been fixed. Liimatainen, Lin and Ola's 2026 planar interior result constructs boundary data that separate two given configurations. The chosen input in that result can depend on the pair. None of these quantifier orders removes a single exceptional prescribed plane for the arbitrary exterior problem here. [Stefanov–Uhlmann](https://www.math.purdue.edu/~stefanop/publications/obst.pdf) · [Liu](https://arxiv.org/abs/2408.10132) · [Liimatainen–Lin–Ola](https://arxiv.org/abs/2610.12206)
