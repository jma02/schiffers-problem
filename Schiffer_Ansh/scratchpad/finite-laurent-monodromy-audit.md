# The single-wave field distinguishes every inverse sheet of a finite Laurent exterior map

Fix $k>0$ and an incident direction. Assume a planar Jordan solid has a conformal exterior map
\[
 f(t)=at+a_0+\sum_{j=1}^p b_j t^{-j},\qquad a b_p\ne0,\quad p\ge1,
\]
regular and one-to-one through the physical unit circle. The measured datum is the complete complex angular far-field column of the physical soft or hard scattering problem. Finite critical values or points may coincide or have higher ramification.

## Proof

The unbranched part of $f$ over the finite plane minus its critical values $P$ is a connected covering of degree $p+1$, as its total space is the sphere minus finitely many points. Choose a distant ordinary base point and mark the physical inverse near $t=\infty$. Over $z=\infty$ there are exactly two points. At $t=\infty$ the local degree is one, and at $t=0$ it is $p$. Consequently a large based positively or negatively oriented loop circling all finite critical values acts as a single $p$-cycle on the other sheets and fixes the marked sheet. This includes $p=1$, when there is just one other sheet. The full monodromy acts transitively, and this element of the marked sheet's stabilizer is transitive on the remaining sheets. The monodromy is therefore doubly transitive; no assertion that it is the full symmetric group is needed.

The angular Fourier argument in Experiment 1 of [the Laurent continuation note](algebraic.md) supplies a single real-analytic total-field lift $U$ on $\mathbb C^*$ for either homogeneous wall condition. In particular its projection through each regular inverse gives a genuine germ of a planar constant-coefficient Helmholtz solution. A lifted real-plane path avoiding the branch values continues this germ, by local analytic uniqueness on overlapping open disks. The relation of yielding the same germ at the base point is invariant both under every monodromy permutation and its inverse. Double transitivity implies that if any two sheets give the same germ, all sheets do. Equivalently, a block containing the native sheet and any other sheet contains the whole long cycle; transitivity then propagates a singleton native block to all sheets.

In the collapsed case one gets a single-valued Helmholtz solution on the entire punctured finite plane. It is bounded near each missing value: every inverse branch near a finite value stays in a compact union of neighborhoods of points in $\mathbb C^*$, and $U$ is bounded there. A bounded Helmholtz solution on a punctured planar disk is removable, for instance by eliminating the singular Bessel radial modes or by the standard removable point argument. Subtracting the incident wave then gives an entire outgoing field, zero by exterior uniqueness and continuation. This contradicts the soft trace of the nonvanishing plane wave. It also contradicts its hard trace, since at a support maximum in direction $d$ the regular true wall has normal parallel to $d$. Thus all regular inverse sheets produce pairwise distinct real-analytic field germs.

Now take two same-column generators in this class, with unknown degrees and arbitrary critical-value multiplicities. Work over the common ordinary base $\mathbb C\setminus(P_1\cup P_2)$. Removing further finite fibers preserves connectedness. By Rellich the native fields agree on a disk near infinity. Continuing along each path pairs the two lifts. For any two paths with the same endpoint, the first lifts give the same sheet exactly when the continued field germs there agree, and likewise for the second lifts. This makes the pairing independent of the chosen path, onto and invertible. It is a based isomorphism of the two coverings, holomorphic in local inverse charts even though the field germ used to select them is only real analytic. In particular the loop conjugacy classes agree, determining the finite branch-value set and all local ramification cycle lengths. A loop circling a multiply ramified value may fix the native sheet; its action on *all* continued germs detects it.

The covering isomorphism and its inverse extend across the finitely many omitted points and the two points above infinity. A small punctured source neighborhood maps into one component of the preimage of a small target punctured disk. Compactness of the target parameter sphere and finiteness of the fiber put it in a local bounded coordinate, so the extension is removable. The extensions are inverse to one another by identity on the dense ordinary locus. The resulting Möbius map fixes $t=\infty$, by the *marked* exterior lifts along a common ray, including when both poles are simple. Since the only other point above infinity is zero, it fixes $t=0$ as well. It is $t\mapsto c t$ with $c\ne0$, and
\[
 f_1(t)=f_2(ct).
\]
This conclusion even compares one soft and one hard generator, since each independently excludes collapse. At a common level both wall conditions would then give zero Cauchy traces of the nontrivial exterior total field, so labels cannot differ on an identical physical curve.

## What is determined and where the proof stops

The measured column determines the complex constant $a_0$ and each complex coefficient $A_j=a^j b_j$. The physical contour therefore belongs to the canonical finite list of admissible radii of
\[
 z=\zeta+a_0+\sum_{j=1}^p A_j \zeta^{-j},\qquad |\zeta|=r .
\]
Here $r=|a|$ is the usual logarithmic capacity. The finiteness argument from Experiment 3 is unaffected by critical multiplicities, including for a finite union of both possible boundary labels. Either a prescribed capacity or a prescribed area identifies the unique remaining geometric level whenever it exists, since on admissible contours
\[
 |D_r|=\pi\left(r^2-\sum_{j=1}^p j\,|A_j|^2 r^{-2j}\right)
\]
is strictly increasing in $r$. The branch proof alone gives no unconditional uniqueness of an otherwise unspecified radius for every finite Laurent map.

A disk ($p=0$) is separate: its physical continuation is single-valued off its center, as follows from the polar Fourier series for the circular exterior. Consequently it cannot match a $p\ge1$ Laurent generator: remove its center as one further puncture in the comparison, preserving the latter's transitivity and its distinguishable sheets. The fixed-\(k,d\) datum here is complex; replacing it by its modulus would lose the native-germ identification through Rellich.

**What worked.** The loop at infinity already provides the long cycle that forces the physical solution to see every sheet. The holomorphic coordinate identification and the pole markings survive arbitrary finite branch collisions. **Limit.** Exterior conformality and the single-valued smooth lift on the entire parameter punctured plane are essential; the two-pole permutation argument alone does not establish continuation for a non-Laurent parametrization.


## Two non-generic tests

Take $0<u<1/3$ and $f(t)=t+2u^2/t-u^4/(3t^3)$. Its derivative is $(1-u^2/t^2)^2$; the only finite critical parameters are $\pm u$ and each has local degree three. Their values are $\pm 8u/3$. The exterior perturbation of the identity has Lipschitz constant at most $2u^2+u^4<1$ on the closed exterior, by the difference-of-inverse-powers inequality, so the physical contour is a regular analytic Jordan curve. Both finite generators are even three-cycles. The monodromy is inside $A_4$ and double transitivity forces at least $4\cdot3=12$ permutations, so the group is *exactly* $A_4$. This verifies that the new argument does not covertly require full symmetric monodromy.

For a distinct collision let $u=1/10$, $v=1/5$ and
\[
 f(t)=(t-u)^2(t-v)^2/t^3 .
\]
This has the same degree-four pole profile. Two different simple critical points map to the single value zero, whose loop is a product of two disjoint transpositions. Expanding shows $\sum_{j=1}^3 j|b_j|=(u+v)^2+2uv+4uv(u+v)+3u^2v^2<1$, giving the same elementary closed-exterior injectivity and regularity check. Both examples are covered at every fixed frequency and incident direction for either physical wall condition.
