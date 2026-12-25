# What a crossing of walls costs

## A. Verdict

The component cover relative to any reference and the count of matches above it have Lean proofs in the classical scattering problem. The more general bounds below combine a geometric proof on paper with Lean proofs of the counting implications. They refine the [whole-component argument](349-component-covers.md).

## B. Statement

Fix one plane wave at $k>0$ in dimension $n\ge2$, its entire complex far field and the nonempty list of matching solid sound-soft obstacles with connected exterior and one-sided $C^{1,\mathrm{Dini}}$ walls. Alternatively take the original open $C^2$ class throughout. Count material components after closure in the open class. Write $b(M)$ for the number of bounded connected components of the exterior nonzero set of the total field, $h$ for its maximum over all inclusion-minimal matches, and $L_s$ for the number of matches with at most $s$ material components. Put $B(h,s)=\sum_{i=0}^s\binom hi$.

For every reference match $M$ the following two statements hold.

1. At most $b(M)$ whole components cover every rival extending outside $M$. Each label comes from the comparison family and extends outside $M$. The same statement holds for any subfamily containing $M$.
2. Among candidates containing $M$, all cutoffs $s\ge1$ have a common bound $(a+1)B(b,s-1)$ for some integers $a,b\ge0$ with $a+b\le b(M)$. In particular at most $\lfloor (b(M)+2)^2/4\rfloor$ have one or two pieces. A least match makes this a bound on the full list.

For the full list, $L_1\le h+1$. At $s\ge2$ the [general proof](../../finite-list/component_profiles.tex) gives

$$
 3L_s\le3B(h,s)-\binom{h+1}s+4\binom h{s-2},\qquad
 L_s\le B(h,s)-\binom{h-3}{s-2}\quad(h\ge3)
$$

where the first inequality also holds for $h<3$. The second is strict relative to the binary bound at every $2\le s<h$. The integer recurrence gives sharper values. At $h=20$ the first three cutoffs give 21, 142 and 902, compared with 21, 211 and 1,351 for binary comparison.

## C. How to reproduce the proof

Start with [the reference-cover argument](../../finite-list/component_cover.tex) and [the one- and two-piece proof](../../finite-list/two_component_count.tex). Following the fluid branch outside $M$ keeps $M$ as a witness until all survivors are inside it. In the upper family, every new component $P$ can be tested as $M\cup P$ alone. The reference cover must name each distinct $P$. Choose $x\in M$ to encode the component at $x$ and up to $s-1$ others.

At a crossing with $t$ distinct component owners, a candidate missing a neighborhood of the crossing leaves $2t-1$ separate chambers for every minimal witness inside the free group's filled union. In a two-plane through the common vertical each strict sector gives a different pattern of membership in the filled pair unions. Each membership bit is fixed along any nonzero chamber. One sector is common exterior. An owner group has to spend $t$ chambers when there is a free group, and $t-1$ otherwise. An owner decision fixes one component, even after a uniform replacement.

If the frontier consists of separated whole components, choices in those carriers can be assembled independently. One carrier is required. Freeze minimal fillings elsewhere and count only components inside the variable region. Every smaller match must retain the fixed fillings. The chamber counts in disjoint regions can be added because the minimal fillings realizing them can be combined. The complement of the required carrier contributes at most a succession of optional binary choices, by summation by parts. A smooth required outer piece can be added back at the end of a comparison. These steps give one sequence bounding all cutoffs simultaneously.

For any fixed $s\ge2$ and $b(j)=B(j,s-1)$, the numerical maximum obeys

$$
 F_s(0)=1,\qquad
 F_s(h)=\max\{2b(h-1),3b(h-2),2b(h-2)+F_s(h-3)\}\quad(h>0).
$$

Omit negative arguments. Section 6 of the general paper proves this reduction from arbitrary numbers of owners by polynomial comparisons. The best value at cutoff two is $\lfloor(h^2+h+7)/3\rfloor$ for $h\ge2$. At cutoff three it is $(h^3+3h+c_{h\bmod 3})/9$ for $h\ge5$, where $c=(63,68,58)$. Smaller values are $1,2,4,8,14$ at cutoff three.

## D. Verification

- [Reference covers](../../verification/lean/FiniteReferenceCover.lean), [single insertions](../../verification/lean/FiniteUpperInsert.lean) and [upper candidates](../../verification/lean/FiniteUpperCount.lean) are checked for the specified classical fields with uniform far-field expansion. General forward existence is outside these statements.
- The [Lean proof map](../../verification/lean/README.md#counting-after-the-geometric-reduction) records the numerical assumptions. [Exact maximization](../../verification/lean/FiniteProfileOptimum.lean) uses the unreduced recurrence and proves its maximum at every cutoff, with closed formulas at cutoffs one through three. The passage from physical walls to profiles and the shorter evaluation rule are paper proofs.
- In the clean build for these results, `make check-lean` replayed 4,781 declarations in 211 modules, with safe declarations depending only on `propext`, `Classical.choice` and `Quot.sound`. Run `make check-profiles` for the independent exact integer comparison through budget 400 and cutoff 402. Run `python3 verification/check_profiles.py --count 20 3` for the example.
- Independent reviews checked the cost for a free witness, vertical sections, trapped fluid, replacement in a fixed carrier, the order of quantifiers on minimal witnesses, the stopping rule, the residue-class formula and both limiting regimes. A review prompted the explicit induction with frozen material and a separate check of the one-piece case.

## E. Failure points

A minimum in a chosen sublist need not be minimal in the full list. We take the maximum over full-list minima even if some have more than $s$ pieces. A generic plane may miss the all-fluid cone, so the proof chooses one through the common vertical. The empty filling of a local carrier is not excluded by a plane-wave argument once another carrier has been frozen. The induction requires a variable carrier for which the product forbids that filling. Finally the new pieces in a comparison replacement need not remain connected. The code tracks active pieces only.

## F. Consequences

The optimized bound has leading term $2h^s/(3s!)$ at fixed $s\ge2$. The ratio of this bound to $B(h,s)$ tends to $2/3$ also for $2\le s=o(h)$. The complete list without a component limit retains the $2^h$ bound. No originality or physical sharpness claim is made.

## G. Uncertainty

All counts are upper bounds. Producing a numerical sequence that attains the maximum says nothing about solving the scattering problem for all its walls. Agreement in an unbounded common exterior gives no permission to continue equality into a bounded pocket.

## H. Next question

The numerical bound treats the owner groups independently. Tracking repeated whole components in a graph [lowers the two-piece coefficient to $1/4$](352-two-component-square.md). The formulas above describe the maximum of the earlier numerical comparison.
