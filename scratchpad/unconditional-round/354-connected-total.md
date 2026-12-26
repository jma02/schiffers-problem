# 354. Counting the entire list from its connected members

## A. Verdict

Lean proves the unrestricted bound and the size restrictions near equality for both physical lists. The [three-page total count](../../finite-list/connected_total.tex) and [upper-range proof](../../finite-list/connected_equality.tex) present the argument. The auxiliary [circle construction](../../finite-list/circle_pencil.tex) is a paper proof about real-analytic continuation.

## B. Statements

Fix $n\ge2$, one positive wave number, a unit incidence direction and an attainable full complex far field. Use **all** nonempty sound-soft compact solids equal to the closures of their interiors with connected exterior and one-sided $C^{1,\mathrm{Dini}}$ boundary. Alternatively take all nonempty bounded open $C^2$ obstacles with connected exterior. A match admits the prescribed classical exterior total field with zero boundary values and the uniform outgoing expansion in the [field definition](../../verification/lean/WaveClassical.lean).

Let $L$ count the matches, $r$ count the connected matches and $L_s$ count those with at most $s$ material components. Let $h$ be the greatest number of bounded components of the nonzero exterior field over the inclusion-minimal matches in that list. No match is required to lie inside every other one. Write $k=h+1-r$ and $B=2^k$ in this note.

- Always $r\le h+1$ and $L\le 2^h$. For $r\ge1$ we have $L\le rB$. When $r=h+1$, all matches are connected.
- If $r\ge2$ and $2L>(2r-1)B$, each match has exactly one entire material component that belongs to the list in its own right. For every integer $j\ge0$, $L_{j+1}-L_j\le r\binom{k}{j}$, with equality for every $j$ if $L=rB$.
- Under the same strict inequality and $r\ge2$, if $k\ge1$ there is an integer $0\le a<k$ with $2L=(2r-1)B+2^{a+1}$. Thus no total lies strictly between $(r-1/4)B$ and $rB$.

## C. Proof and dependencies

The [induction](../../verification/lean/FiniteTotalCount.lean) works on complete enclosures. Each connected member admits at most $k$ distinct single additions by the two-component graph. In a smooth hull the optional components cost $d$ chambers, and restoring the required carrier adds one choice. The smaller list has $r-1$ connected choices. This gives $(r-1)B+2^d$. If $d=k$, projection to the required carrier supplies a matching component of every member.

At a crossing let $m$ of the $t$ owners be connected matches, $\ell=t-m$ and $z=r-m$. Keeping one owner and the free members costs $t-1$ chambers. Keeping the free group alone costs $2t-1$. For a nonmatching owner, a connected free rival enclosed by its group allows deletion of the common component into the free group. If there is no such rival, separate exterior charges pay for all $z$ rivals. This is the [hidden rival alternative](../../verification/lean/FiniteTotalHidden.lean). When $z>0$ the free and nonmatching terms together are at most $zB(2^{1-t-\ell}+\ell 2^{-\ell})$. For $\ell>0$ the parenthesis is at most $3/4$. The extra charge in the presence of a free group handles $z=1$. When $z=0$ the ordinary sector bounds leave only a crossing with all owners connected and no free members above the threshold. The [arithmetic](../../verification/lean/FiniteGapArithmetic.lean) uses integers throughout.

The [extension groups](../../verification/lean/FiniteRosterCounts.lean) partition a list above threshold. A member cannot have two matching components, because the separated choices would permit the empty match. Every group consists of all independent sets of the intersection graph of its allowable additions. [Joint realization](../../verification/lean/FiniteRosterRealization.lean) of disjoint additions uses the whole-owner hull. Every group exceeds half a block and uses $k$ labels. Every graph edge costs a quarter of a block, so at most one graph has edges. A graph with more than half of its subsets independent can have only a star or two disjoint edges after isolated vertices are removed. Direct counting gives the stated sizes.

## D. Verification record

[`Wave.classical_total` and `Wave.open_total`](../../verification/lean/FinitePhysicalTotal.lean) return a maximizing inclusion minimum, [`JointCounts`](../../verification/lean/FinitePhysicalTotal.lean) and [`TopProfile`](../../verification/lean/FiniteTopProfile.lean) together. The open theorem transfers actual material components in both directions through closure. The numeric statement uses the exact layer cardinality directly. Each physical theorem supplies the full list and the crossing estimates. No hypothesis of an already known connected matching component occurs in either theorem.

Independent checks attacked the free-group charge, proper-sublist completeness, disjoint simultaneous additions, and the open-closure bijection. A second derivation of the graph estimate deletes the two endpoints of a forbidden edge, as in the [Lean proof](../../verification/lean/FiniteIndependentGap.lean). A separate Lean check instantiated the public unique-existence conclusion. Run `make check-lean` after the [project setup](../../verification/lean/README.md#replay).

The clean Lean 4.24.0 check at this revision rebuilt 256 modules. Kernel replay passed for 5,577 declarations. The safe declarations depend only on `propext`, `Classical.choice` and `Quot.sound`.

## E. Failed shortcuts and controls

- A connected match contained in another candidate need not be an entire component. Nested choices distinguish the two conditions. The proof uses a whole component at every insertion.
- A partition into subset codes alone cannot force the size gaps. At $r=2,k=3$, remove only the triple from one of two eight-element families. This leaves 15, a forbidden count. Completeness and gluing force the triple back whenever its three members are pairwise disjoint.
- With $h=10,r=6$, the only totals above 176 allowed by the theorem are 177, 178, 180, 184 and 192. At 192 the component counts are 6, 30, 60, 60, 30, 6. At $k=0$, the original connected candidates already exhaust the bound.

## F. What else the argument gives

A single connected rival hidden in a crossing group gives an injection into the free group. The resulting dichotomy controls the entire list even when no component cap is available. The [circle example](../../finite-list/circle_pencil.tex) realizes every permitted upper-range count in a model that only requires analytic continuation and zero wall values. This example proves no acoustic lower bound.

## G. Scope and uncertainty

The chamber number $h$ is intrinsic to the list. The result does not give a reconstruction algorithm for $h$ from measured samples. The Lean statements concern classical solutions and include neither general forward existence nor the local extension that counts variable pieces while a separate assembly is held fixed. There is no assumption of a common size bound. No originality claim is made.

## H. Next question

Can a genuine one-wave list realize an upper-range size short of $r2^k$? The exact [independent-site construction](../../counterexample/one_wave_exact_count.tex) realizes $2^h$ when all matches have multiple components. An asymmetric list would require new geometry or a new way to fit zero walls to the same traveling wave.
