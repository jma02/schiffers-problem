# Equal-volume soft obstacles and the radiation of a removable wall

Fix any \(k>0\) and one traveling plane wave. The datum is the full complex scattered far field. Candidates are regular bounded open solids in \(\mathbb R^n\), \(n\ge2\), with compact \(C^2\) walls and connected exterior. The collar hypothesis on a candidate says that its total field is nonzero on some open exterior collar of each wall. Only the first experiment's lattice statement requires it on every candidate of the class.

## Experiment 1. Equal volume selects an antichain at the original frequency

If a connected true obstacle \(D\) has the collar property, it is identified among **all connected rivals of the same volume**, at every frequency. In fact the [glued wall theorem](soft-collar-nested-reduction.md) makes a connected \(K\) comparable with \(D\) even when its own field has collar zeros. A strict inclusion of regular solids would make the volumes different.

For the full finite class \(\mathcal L\) of collared generators of one datum, the same theorem makes intersections and unions ordinary admissible members. With \(m\) the room packing bound of the [binary fiber theorem](soft-fiber-binary-bound.md), any prescribed-volume slice has at most
\[
                    {m\choose\lfloor m/2\rfloor}                         \tag{1}
\]
members. More precisely let \(P\) be the set of join-irreducible elements of the finite distributive lattice \(\mathcal L\). Its members are indexed by the order ideals of \(P\). To see this representation directly, each element is the join of the join-irreducibles below it by finite descending induction. Distributivity makes a join-irreducible \(p\) join-prime, since \(p\le x\vee y\) gives \(p=(p\wedge x)\vee(p\wedge y)\). Every down-set is thus the set of join-irreducibles below its join. A linear ordering consistent with the partial order gives a chain of ideals of length \(|P|\). Along its strict inclusions the open shells between successive solids are disjoint and each contains one connected discrepancy room, so \(|P|\le m\).

If \(D_\varnothing\) is the minimum, then
\[
           |D_J|=|D_\varnothing|+\sum_{p\in J}w_p,\qquad
           w_p=|D_{\downarrow p}|-|D_{\downarrow p\setminus\{p\}}|>0 .    \tag{2}
\]
Indeed add a maximal missing element \(p\) last within its ideal, and use inclusion-exclusion for volume on the two smaller lattice members \(J\setminus\{p\}\) and \(\downarrow p\). Their intersection is exactly \(\downarrow p\setminus\{p\}\). Each weight is the geometric volume of the newly opened difference and is at least the chamber volume cost. The sharp data-specific bound given these weights is the coefficient count \(\#\{J\text{ ideal}:\sum_{p\in J}w_p=V-|D_\varnothing|\}\). Each such family is an antichain. For an antichain of subsets of an \(s\)-element set, count permutations whose first \(|J|\) elements are \(J\). Each permutation contributes at most once, hence \(\sum_J {s\choose |J|}^{-1}\le1\), proving (1). In particular the volume identifies every lattice member if the weights have distinct subset sums, a deterministic property. If only the true shape is collared, (1) applies to a collared subfiber, and the preceding connected comparison still applies to arbitrary connected rivals.

**What worked.** Volume is a strictly increasing additive valuation on the actual lattice. Its equal-value set is much smaller than the full power-set bound and reduces to a singleton along a chain. **Limit.** Two changes in separate regions can have exactly the same volume. Neither positivity nor smoothness forbids that cancellation.

## Experiment 2. Which separate components can be erased is an exact one-wave observable

Suppose a reference generator \(L\) has known filled components \(\Omega_1,\ldots,\Omega_s\), for example a recovered smooth largest wall. Its exterior and wall Cauchy traces are determined by the datum and the proposed geometry. Let \(q_i=\partial_\nu U|_{\partial\Omega_i}\) with normal pointing out of the solid. Write \(w_i\) for the outgoing single-layer contribution with density \(q_i\), with the common sign chosen so that \(U=I+\sum_i w_i\) outside. This representation follows by taking the zero extension of the physical total inside all the solid components. Let
\[
            F_i(\omega)= c_{n,k}\int_{\partial\Omega_i}
                    e^{-ik\omega\cdot x}q_i(x)\,dS_x                       \tag{3}
\]
with the corresponding nonzero constant. A closed surface in the free exterior separating this component from the others gives the same \(F_i\) by its outgoing Kirchhoff integral of the known Cauchy pair. In particular no scattering experiment isolating the component is required.

The nonzero \(F_i\) are linearly independent. Given a vanishing linear combination, its associated outgoing field is zero in the connected exterior of the filled union by Rellich and continuation. For a fixed index with nonzero coefficient, \(w_i\) can be filled across \(\overline{\Omega_i}\) using the regular negative sum of the other weighted potentials there, divided by this coefficient. They agree in a full exterior collar of that wall. The filled \(w_i\) is an entire radiating solution, hence zero. This proves independence. The argument applies equally to outgoing distributions supported in any such disjoint compact rooms. In particular the individual patterns are uniquely determined in the corresponding source classes from their sum.

For each \(i\), the following tests are equivalent:

1. \(F_i=0\).
2. The measured total extends through the entire room \(\Omega_i\) as a regular Helmholtz field matching its exterior germ.
3. The complex conormal \(q_i\) belongs to the Neumann-trace image of the Dirichlet eigenspace on \(\Omega_i\) at \(k^2\), after allowing complex coefficients.
4. The obstacle obtained by deleting \(\overline{\Omega_i}\) produces the same traveling-wave column.

If \(F_i=0\), Rellich makes \(w_i=0\) outside \(\Omega_i\) and \(I+\sum_{j\ne i}w_j\) supplies the regular fill. An extension vanishes on the old wall, giving the conormal in 3. Conversely a matching Dirichlet eigenfunction glues across the wall by equality of conormals, and solves the direct problem after erasure. If erasure preserves the column, the new physical field supplies the extension, while the portion on the erased room is a Dirichlet eigenfunction; Green's formula against every plane wave makes (3) zero. Any subset of zero-pattern rooms can be erased simultaneously using the regular fills. Every nonempty original physical obstacle has at least one nonzero partial pattern, since its full far field cannot vanish.

For an erased room the two real phases of the regular fill are independent by continuation to the original pure traveling wave at infinity. Its real Dirichlet eigenspace must therefore have dimension at least two. In particular a component with a simple eigenvalue at \(k^2\), or one whose spectrum avoids \(k^2\), necessarily contributes nonzero radiation. Stronger tests use the actual conormal in 3, at every \(k\), even with a multiple eigenvalue.

**What worked.** Each component's full far pattern and its exact conormal trace distinguish an indispensable room from a removable one. Distinct rooms cannot cancel each other's outgoing patterns. **Limit.** The partial patterns are defined relative to proposed or recovered separating walls. A positive total far field does not by itself put nonzero radiation in every room.

## Experiment 3. Satellites in a volume-preserving comparison

Let the true \(D\) be connected and collared, and let \(K\) be an arbitrary equal-volume generator. If \(K\ne D\), at least one *whole connected component* of \(K\) is individually removable without changing the datum. Indeed neither solid contains the other by regularity and equal volume. In the union decomposition of the glued wall theorem, the connected \(D\) sits in a single filled room. If \(K\) filled that room, it would contain \(D\), forbidden. Therefore \(D\) fills it, and any portion of \(K\) outside \(D\) belongs to a separate room, filled by a whole component of \(K\). Since \(D\) is absent from that room, its physical solution supplies a regular continued field across it. Restricting to the exterior collar identifies the physical germ of \(K\) there. Experiment 2 makes the component removable and its partial pattern zero. There is still at least one component of \(K\) inside \(D\), by nonemptiness of the glued intersection.

Consequently a connected collared true obstacle is identified at its known volume against every competitor whose components are individually indispensable. This includes all equal-volume competitors whose component Dirichlet eigenspaces at \(k^2\) have dimension at most one, with unrestricted component count, separation and total size. Indispensability of a proposed rival can itself be tested by the single datum in (3). The same conclusion applies if the rival has the smallest component count among all generators of the datum before the volume constraint, since removing a redundant component would lower that count.

For a known disconnected target, a nonzero partial pattern on an outer room of the glued union forces *both* candidates to occupy that room. Otherwise the candidate absent there gives the regular fill and test 2. In particular active disjoint outer rooms give lower bounds on the number of components of every generator in such a confined fiber. A zero-pattern outer room always admits complete removal from the filled generator, even if some alternative realization has buried obstacles there.

**What worked.** Equal volume, a connected true obstacle and one nonzero collar localize every possible ambiguous competitor to a geometrically distinct component with exactly zero full radiation. **Limit.** Once two candidates occupy several active rooms, equal-volume growth on one and shrinkage on another remains possible under the lattice and radiation tests.
