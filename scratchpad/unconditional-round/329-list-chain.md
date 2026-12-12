# A finite list forces a chain of matching solids and repeated returns of one column

Fix the prescribed plane and its measured pattern \(F\). If the admissible
list has \(L\ge2\) members, there exist nested matching solids
\[
 K_0\subsetneq K_1\subsetneq\cdots\subsetneq K_h,\qquad
 h\ge\lceil\log_2 L\rceil .
\]
The first solid can be chosen admissible and inclusion-minimal. The last is
the filled union of the whole list. Every intermediate solid has connected
exterior and a one-sided Lipschitz boundary. The chain can contain variational
matches whose walls have a corner where two of the original walls meet.
Strict inclusion allows contact along part of the walls. For a list of
\(L_c\ge2\) connected candidates there is a chain of at least \(L_c-1\)
strict steps ending at their filled union.

## Constructing a single nested chain

Use the binary comparison tree in the finite-list proof, and choose a
root-to-leaf path with \(h\ge\lceil\log_2 L\rceil\) edges. Let \(D\) be its
leaf. A child either enlarges the common exterior strictly or leaves it
unchanged. Reverse the strict enlargements along the path. The complements
of the common exteriors then increase strictly, starting at \(D\) and ending
at the filled union of all candidates. Each such complement carries the
common far field in its exterior, with variational Dirichlet boundary data.
The finite-family frontier theorem gives the Lipschitz regularity.
[Comparison tree](../../finite_list_short.tex#L422) ·
[Matching filled unions](../../finite-list/finite_list.tex#L2640) ·
[Lipschitz frontiers](../../finite-list/finite_list.tex#L3958)

There is also one strict step for each edge where the exterior stayed the
same. At such an edge the one-chamber-per-step proof identifies a whole
material component of \(D\) that can be replaced by a proper subset drawn
from the discarded candidate. The component is strictly reduced since the
discarded candidate has open fluid inside it. The regions of replacement
are distinct and have disjoint free collars. The proof glues the discarded
field across each such collar to the original field. The same gluing and
exterior-connectivity argument works for any subset of replacements. Start
with all replacements made, and restore the components one at a time. This
produces an increasing chain of admissible matches ending at \(D\).
Concatenate the two chains. Each tree edge accounts for exactly one strict
inclusion. If a smaller admissible match lies inside the initial solid, one
may prepend an inclusion-minimal such member, by finiteness.
[Independent replacements](../../finite_list_short.tex#L542)

For connected candidates follow the growing-exterior branch at each split;
the other branch is a singleton. This yields \(L_c-1\) strict growth steps
and the same conclusion. [Connected tree](../../finite_list_short.tex#L599)

## What one plane must do along that chain

For each adjacent pair use the fixed-volume barrier on the newly added
material. Increase its strength uniformly to infinity with the inner solid
hard, and then use the limiting outer solid as the hard background at the
next step. Every stage begins and ends at exactly \(F\) in far-field
normalization, hence at the same normalized column in scattering-matrix
normalization. Only the prescribed plane is used. Denote each stage's
work by \(A_j>0\) and one-column cost by \(E_j\).

In the plane, for each stage choose two small positive strengths and two
orthonormal angular coordinates as in the planar shell theorem. Write
\(D_j\) for the two-by-two matrix of the two projected differences from
the common initial column. Then
\[
 \sum_{j=1}^h E_j\ \ge\ 2\pi h+
       \frac{\pi^2}{4}\sum_{j=1}^h
            \frac{\lambda_{\min}(D_j^*D_j)}{A_j}\ >\ 2\pi h.
\]
There are finitely many steps, so the same two sufficiently small distinct
strengths can be used for every step. Each stage may use its own angular
coordinate pair; their union is a finite set. The integral cost on the
concatenated path is the sum of the stage costs by reparametrization.
In dimension \(n\ge2\) the strict conclusion also holds if each shell
profile can be perturbed by an arbitrarily small positive redistribution.
[Uniform planar theorem](329-uniform-planar.md) ·
[Small-contrast choice](329-uniform-return.md#what-a-matching-pair-can-test-at-small-positive-contrasts) ·
[Higher-dimensional filling](329-shell-spectrum.md)

This locates the remaining problem in the finite-list argument. An upper
bound on the total cost along these comparison paths would bound their
length; in particular a bound of \(2\pi\) would exclude even the first
return. The stages and their computed costs depend on the comparison
solids. Filling the entire region uniformly in a single stage follows a
different curve and need not visit the intermediate matches. Even one
uniform stage can have arbitrarily large cost on distinguishable disks.
[Explicit limitation](329-uniform-annulus.md)
