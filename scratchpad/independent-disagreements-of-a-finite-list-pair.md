# Independent changes between smooth generators of one column

Fix a traveling plane wave \(e^{ikd\cdot x}\), \(k>0\), in dimension
\(n\ge2\), and its complete complex far field. A generator is a nonempty
bounded regular closed sound-soft solid with compact one-sided \(C^2\)
boundary and connected exterior. For two distinct generators \(D,H\),
discard their common whole material components and draw the following graph
on their remaining closed material components.

* Join components whose closed sets meet.
* For every bounded component \(P\) of the joint exterior on which the two
  physical total fields differ, join all vertices meeting \(\partial P\)
  to each other.

**Pair theorem.** If the graph has \(m\) connected components, independently
choosing the material of \(D\) or \(H\) in each, with their common material
kept fixed, gives exactly \(2^m\) distinct smooth generators among these
choices. In particular a full fiber of size \(M\) satisfies
\(m\le\lfloor\log_2 M\rfloor\) for every pair. In a two-member fiber
the graph is connected. This statement allows trapped joint fluid and
arbitrarily many material components in either generator.

There is also a version using geometry alone. Form the filled union
\(L=\mathbb R^n\setminus O\), where \(O\) is the unbounded joint exterior.
Its connected components are finitely many disjoint compact sets.
One can switch independently on each component of \(L\) on which the
solid fillings differ. It suffices to know that the fields agree on \(O\).
The graph theorem allows cutting through every bounded pocket where the
fields agree as well.

## Gluing the physical fields

The proof works for a finite family \(D_1,\ldots,D_s\) from the same fiber.
Write \(U_i\) for its physical total fields. Each solid has finitely many
closed material components with pairwise disjoint closures, by compactness
and the one-sided boundary charts. Removing any selection of pairwise
disjoint whole components taken from these solids leaves connected fluid.
Indeed Alexander duality in \(S^n\) makes the degree-\((n-1)\) cohomology
of each original solid zero because its exterior is connected. Since the
solid is a finite disjoint union, the same group vanishes on each component
and on every such disjoint selection. Duality back gives connected exterior
for the selection. Outside an enclosing ball, paths through infinity can
be rerouted on a sphere since \(n\ge2\). All compacta in this argument
are smooth solids with boundary. [Hatcher, Corollary 3.45](https://pi.math.cornell.edu/~Hatcher/AT/ATch3.pdf)

Let \(C\) be the union of the whole components shared by every member, put
\(X=\mathbb R^n\setminus C\), and let \(A\subset X\) be the union of all
remaining closed material components. Identify repeated components among
the vertices. The joint fluid is \(X\setminus A\). Call a connected
component of it agreeing if all \(U_i\) agree there. By analytic
continuation it suffices to check any open subset of that component.
Rellich's lemma gives agreement on the unbounded component. Let \(W\)
be the union of the agreeing components and \(B=X\setminus W\). Thus
\(B\) is relatively closed and consists of \(A\) and all disagreeing
pockets.

Each disagreeing pocket \(P\) has nonempty boundary in \(X\), since \(X\)
is connected and \(P\) is bounded. This boundary belongs to \(A\).
Its relative closure therefore joins every material vertex it touches.
The graph components describe exactly the connected components of \(B\).
To see this even for infinitely many pockets, group the vertices and their
incident pockets by graph component. Each group is connected, since the
closure of each pocket in \(X\) meets its incident vertices and is
contained in the group. Each group is relatively open in \(B\). This is
immediate inside a pocket. At a material point \(x\), take a ball in
\(X\) avoiding every vertex outside its group, using the finite number
of vertices. For any pocket point in the ball, the straight segment to
\(x\) hits \(A\) for the first time at a point of an incident vertex in
the same ball. Thus all pocket points of \(B\) in the ball belong to the
same group. The groups partition \(B\) into finitely many relatively open
and closed sets \(B_j\).

For each \(B_j\) choose an index \(i(j)\). Retain \(C\) and the components
of \(D_{i(j)}\) in \(B_j\). Within a group the chosen components are
disjoint, and any contact between vertices in different groups would
have joined them. The assembly has smooth boundary and connected exterior
by the preceding topological argument. On \(W\) use the common field.
At a free point in \(B_j\) use \(U_{i(j)}\). There is a neighborhood in
\(X\) missing every other \(B_\ell\), so throughout its free part this
definition equals the same physical solution, including on \(W\).
The same observation gives zero trace on every selected wall in \(X\).
At a wall of \(C\) every \(U_i\) tends to zero from its fluid side.
A collar there misses all remaining material vertices and lies, locally
on its exterior side, in one joint-fluid component. Thus the assembled
solution has the zero trace there as well. Near infinity it equals the
original incident-plus-outgoing field.

A wholly empty assembly would give an entire outgoing scattered solution,
hence a zero measured far field. Rellich would then make the incident plane
wave alone satisfy the zero boundary condition on each nonempty original
solid, which is impossible. Every assembly is consequently an admissible
generator. For a pair, the two local fillings of every \(B_j\) are
distinct. Otherwise each whole component of that filling would already
have been shared and removed in \(C\). This proves the count. To recover
the coarser filled-union statement, use \(C=\varnothing\) and cut only
along \(O\) in the same proof. The groups then form the components of
the compact \(L\), and groups with identical local fillings make no
contribution to the exponent.

## What one remaining disagreement entails

For any fixed candidate \(D\) with at least one rival, take a rival \(H\)
minimizing the number of whole material components in the symmetric
difference of their component lists. If its graph had two or more
components, switching just one from \(D\) to \(H\) would give a distinct
rival with strictly smaller difference. Thus **every nonunique smooth
candidate has a rival with connected disagreement graph**, even when the
complete list has more than two members.

A cluster containing vertices of only one owner consists of a single
material component. Indeed any bounded joint pocket \(P\) has a boundary
point in \(E_D=\mathbb R^n\setminus D\), since \(P\) is a proper open
subset of connected \(E_D\). Such a point lies on an unshared \(H\) wall.
The reverse argument gives an unshared \(D\) wall as well. Consequently
no disagreeing pocket joins vertices of a single owner alone, and distinct
components of one owner never touch. In a nested pair \(D\subsetneq H\)
there are no pockets at all. Each graph component then consists of one
unshared component of \(H\) and exactly the unshared components of \(D\)
it contains, possibly none. A nested rival minimizing the component-list
difference among nested rivals can therefore be reached by changing just
one such outer component. All unchanged components remain present in
both solids.

For a finite input family let \(p_j\) count its distinct material fillings
on \(B_j\). The proof gives \(\prod_jp_j\) different generators, with
each original member included. For the full finite fiber this is an exact
product formula. In particular, if its cardinality is prime, its material
choices vary on only one graph component. The graph uses the candidates'
entire material components and compares their fields inside joint fluid.
The intrinsic room decomposition instead obtains its regions from the
measured nonzero exterior. The pair theorem can be applied using two
members alone, without first reconstructing the rooms. A connected
disagreement graph still allows several mutually contacting components
and incompatible pockets. Excluding this remaining case would require
an additional uniqueness argument. [Intrinsic room product](../Schiffer_Ansh/scratchpad/recovered-room-product-audit.md) · [Earlier patching under a wall-collar hypothesis](../Schiffer_Ansh/scratchpad/soft-collar-patching-audit.md) · [Matched and mismatched pockets](../Schiffer_Ansh/scratchpad/planar-pocket-hull-switch.md)
