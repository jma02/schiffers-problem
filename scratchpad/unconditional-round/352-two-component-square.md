# A square bound without a least match

## A. Verdict

The [paper argument](../../finite-list/two_component_square.tex) bounds all candidates having one or two material components, allowing many incomparable minimal matches. [Lean proves the weighted square theorem for both physical lists](../../verification/lean/FinitePhysicalSquare.lean). The further variable-component estimate with a fixed outside assembly in Section 8 remains a paper proof. The more restricted [bound above one specified match](../../verification/lean/FiniteUpperCount.lean) already has a Lean proof for the classical fields.

## B. Statement

Fix $n\ge2$, a positive wave number, one incident plane wave and its full complex far field. Let the nonempty list consist of all matching nonempty compact sound-soft solids equal to the closure of their interiors, with connected exterior and one-sided $C^{1,\mathrm{Dini}}$ walls. Alternatively take the bounded open $C^2$ class throughout. Let $L_i$ count candidates with at most $i$ material components. For a candidate $M$, let $b(M)$ count bounded connected components of its exterior on which its total field is nonzero, taking components of the nonzero set. Set $h=\max b(M)$ over every inclusion-minimal match of the full list, including those with more than two components.

Then for every integer $w\ge0$,

$$
 L_1\le h+1,\qquad 4(L_2+wL_1)\le(h+w+2)^2.
$$

In particular $L_2\le\lfloor(h+2)^2/4\rfloor$. If $2L_1\ge h+2$, taking $w=2L_1-h-2$ gives $L_2\le L_1(h+2-L_1)$. At $h=20$ the binary, [crossing](350-component-profiles.md) and square bounds for $L_2$ are respectively 211, 142 and 121.

## C. Proof map

1. Work in a filled union with local chamber budget $H$ for every enclosed global minimum. Use whole components as vertices. Each two-piece candidate gives an edge and each connected one gives $w+1$ edges to auxiliary vertices shared by all connected candidates. Write $x,y$ for the connected and total counts under this cutoff. The graph has $Y=y+wx$ edges.
2. A triangle would let us omit every variable piece by the product of separated fillings. That would give the forbidden empty filling. For any chosen edge with assembly $D$, choose one global minimum $M\subseteq D$. Outside $D$, discard owners of exposed patches until only candidates in $D$ remain. Inside each component of $D$, use the reference comparison at $M$ while keeping all other components of $M$ fixed. These charges use disjoint chambers of the same $M$. In a variable component discard its full label and substitute a component of the minimal filling, saving one label if the empty filling is possible. The saving and $w$ spare labels suffice for any necessary auxiliary vertices. This gives at most $H+w$ vertices hitting every other edge while avoiding the chosen endpoints.
3. Put $T=H+w+2$. Adding the endpoints gives a cover containing both neighborhoods. If $T\ge8$ and $4Y>T^2$, the graph lemma forces $4(\Delta+1)\le3T$ for the maximum degree $\Delta$. The proof removes a largest neighborhood, intersects the residual covers, and counts the missing adjacencies needed to pay for two disjoint edges in the extremal residual graph.
4. At a crossing with $t\ge2$ different owners and a nonempty free group, the latter has budget $H-2t+1$ and weighted count $B$. The remaining weight is at most $t(T-t-1)$ by the chamber comparison, and at most $t\Delta$ by the original edges. Use the first for $T\le4t$ and the second for $T>4t$ under the assumption $4Y>T^2$. Induction gives $4Y\le T^2+1$ in either case. A square is zero or one modulo four, proving the result.
5. Without a free group the inequality reduces to $4t(T-t)\le T^2$. Two required separated carriers give a grid. One required carrier with $t$ optional single additions passes the weight $w+t$ to the inner comparison. Each such addition costs one chamber outside that carrier. Restoring the enclosing component proves the weighted bound by induction.

## D. Verification record

- [Localized reference cover](../../verification/lean/FiniteLocalCover.lean) proves $g+b(W)\le b(M)$ when all compared matches lie inside a matching $W$, at the level of classical scattering solutions. The exterior chamber count of $W$ is reserved.
- [Graph bound](../../verification/lean/FiniteDegreeGraph.lean), [cover reduction](../../verification/lean/FiniteDegreeCover.lean) and [degree drop](../../verification/lean/FiniteDegreeDrop.lean) prove the graph estimates, including $Y\le T(T-\Delta)$. [Weighted induction](../../verification/lean/FiniteQuarter.lean) and [graph crossing](../../verification/lean/FiniteQuarterGraph.lean) check the comparison given its graph and geometric input. The initial graph-only run replayed 5,021 declarations in 219 modules. The clean build including the physical reduction replayed 5,365 declarations in 241 modules. Safe declarations used only `propext`, `Classical.choice` and `Quot.sound`.
- Independent reconstruction checked the local budget, pockets in intermediate filled unions, minimality of the frozen assembly, the charges for literal subunions, the small $T$ split and the two distinct graph estimates. An arbitrary feasible frozen assembly need not be retained. In a separated product first pass to minimal fillings under it and transport all variable choices by gluing.
- Run `make check-profiles` for the [graph controls](../../verification/check_degree_graph.py) and the earlier [profile controls](../../verification/check_profiles.py). The graph check enumerates 583 triangle-free graphs up to isomorphism through eight vertices. Six exceed the square estimate at their minimum admissible $T\ge6$. The weighted recurrence passed through $H=150$, using the connected estimate to bound the unbounded range of weights.

### Physical proof

The physical proof chooses a witness from every inclusion-minimal match before restricting the list to a component cutoff. It permits a different minimum below each chosen edge. [The chamber budget](../../verification/lean/FiniteHullBudget.lean) applies even when a minimum is in the current enclosure and in no individual candidate in the comparison. [The physical graph](../../verification/lean/FinitePhysicalGraph.lean) obtains the avoiding covers and triangle condition from this budget. [The smooth case](../../verification/lean/FiniteSmoothCount.lean) covers both the grid and nested alternatives.

[The crossing proof](../../verification/lean/FiniteCrossingBudget.lean) uses pairwise fluid charts. A generic two-plane cuts the $t$ tangent hyperplanes in distinct lines. Their $2t$ sectors give different membership patterns, including $t$ on the exterior side of any specified owner. For an enclosed witness $M$, use the pair exterior of $M$ with each original representative. Its membership is constant on chambers of $M$. A connected local box for just two original walls gives the correct pair signs on the retained fluid side, even if the full collection has no designated common vertical. Discarding the possible all-fluid pattern thus charges $2t-1$ for the free branch and $t-1$ for retaining one whole owner group with the free branch. [The induction](../../verification/lean/FiniteOwnerInduction.lean) uses these costs at every crossing.

An independent statement audit checked the two wall classes, the extended component cardinality, every conversion to finite cardinality, recovery of open sets from their closures, and the common witness for all weights. The theorem assumes an attained pattern and counts obstacles admitting the specified classical exterior solution with uniform expansion.

## E. Negative tests

A balanced blow-up of the five-cycle has $Y=5r^2$ and $T=4r$, so the cover hypotheses alone allow $4Y>T^2$. Doubling one vertex of a five-cycle gives $Y=7$, $T=5$ and $\Delta=3$, ruling out the degree conclusion at small $T$. Also, if an empty variable choice is allowed, four independent optional pieces already give ten nonempty subsets of size at most two at budget four, above the proposed nine. These are controls for the abstract implications.

## F. Further consequences

In a separated comparison the argument applies locally after fixing outside material $Q$, provided every enclosed match retains $Q$ and $Q$ by itself fails to match. This allows a required collection of components to be analyzed inside a larger configuration. The degree estimate also constrains the catalogue of possible single additions to a matching component.

## G. Uncertainty

The bound is for the stated component cutoff and the stated budget. It does not determine how many full-list minima are physically possible, imply a universal bound of two, or prescribe a second direction independent of the measurement. Balanced grids attain the numerical bound. Their scattering realization at arbitrary sizes is unproved.

## H. Next question

When one owner can match on its own, any of its three-piece extensions also gives two one-piece additions. The degree estimate bounds this common catalogue. Track its cost across several component cutoffs.
