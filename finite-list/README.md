# How many obstacles can match one measurement?

[Main proof in LaTeX](../finite_list_short.tex) · [PDF](../finite_list_short.pdf) · [Five-page walkthrough](finite_list_walkthrough.pdf) · [Walkthrough source](finite_list_walkthrough.tex) · [Notebook for your own notes](finite_list_notebook.tex)

**Theorem 1 is the main result.** Read [Sections 1–4](../finite_list_short.tex#L38) for the complete argument. The experiments and additional bounds begin on page 12. The much longer [reference manuscript](finite_list.tex) collects extensions.

## The statement

Fix $n\geq 2$, $k>0$ and a unit vector $d$. The incident wave is $e^{ikx\cdot d}$. A candidate is a nonempty bounded sound-soft solid with connected exterior and one-sided $C^{1,\mathrm{Dini}}$ boundary, which includes the $C^2$ case. The solid may have several components. All candidates give the same full complex far field $F$ for this one wave.

A **chamber** of a candidate $D$ is a connected component of the fluid where its total field $U_D$ is nonzero. Let $b(D)$ count the bounded chambers. Both real and imaginary parts have to vanish to separate chambers.

For every attainable $F$, [Theorem 1](../finite_list_short.tex#L166) says that the list is finite. If its length is $L$, some inclusion-minimal candidate $H$ satisfies

$$
b(H)\geq \lceil \log_2 L\rceil.
$$

Inclusion-minimal means no candidate is a proper subset of $H$. Other candidates can extend outside $H$. If $L_c>0$ candidates have connected material, one of those has at least $L_c-1$ bounded chambers.

**Example.** Three candidates require two disjoint bounded chambers in the field of **one** candidate. Pairwise comparisons alone could count overlapping regions in different fields. The point of the proof is to make the chambers coexist.

## When the first recording loses a complex factor

The [twelve-page proof](projective_column.tex) treats dimensions two and three. Fix the wavenumber and direction. Even if the receiver records only the ratios of all complex values to one nonzero value, finitely many obstacles remain. The paper proves that there are only finitely many possible overall multipliers. At each one the calibrated theorem above applies. The total number can be arbitrarily large.

Pages two through eight give the geometry, energy argument and lower bound. For the kernel estimate read page nine in the plane or pages ten and eleven in space. Both proofs finish on page twelve. The [audit](../scratchpad/unconditional-round/362-projective-finiteness.md) distinguishes this result from intensity-only data, the calibrated theorem and the connected-material question.

## When the second source is uncalibrated

Keep the first wave calibrated and allow any known positive second wavenumber. The [seven-page argument](unlabelled_waves.tex) proves that two distinct planar $C^2$ obstacles have only finitely many **pairs** of incident directions at which their patterns agree up to a complex multiplier. The second recording therefore determines the obstacle, direction and nonzero complex amplitude off finitely many true directions. This holds even if the rival bearing is allowed to vary freely.

The proof includes an operator test for inclusion that allows interior resonances. Page seven gives the higher-dimensional conclusion for almost every direction and for small turns in a patch of tangents. See the [hypotheses and verification](../scratchpad/unconditional-round/361-unlabelled-waves.md).

## What the connected count tells us about the entire list

Let $h$ be the largest chamber count among the inclusion-minimal matches, and $r$ the number of connected matches. The [unrestricted total](connected_total.tex) satisfies

$$
  L\le 2^h,\qquad L\le r2^{h+1-r}\quad(r\ge1).
$$

The second bound improves the first for $r\ge3$. Each connected match admits at most $h+1-r$ different individual additions. The key step counts disconnected candidates even if no single piece of theirs gives the observed pattern.

For $r\ge2$ put $k=h+1-r$. [Near equality](connected_equality.tex), if $L>(r-\tfrac12)2^k$, every candidate has exactly one whole component that matches on its own. When $k\ge1$, the excess of $L$ above that threshold must be a power of two. At $L=r2^k$ exactly $r\binom{k}{j}$ candidates have $j+1$ components.

| With $h=10$ and $r=6$ | Result |
|---|---|
| Binary bound | 1,024 |
| Refined bound | 192 |
| Only possible totals above 176 | 177, 178, 180, 184, 192 |
| At 192, counts for one through six components | 6, 30, 60, 60, 30, 6 |

The [Lean statements](../verification/lean/FinitePhysicalTotal.lean) treat both obstacle classes. The [circle example](circle_pencil.tex) explains the size gaps and illustrates why these counts alone cannot decide acoustic realizability. See the [proof record](../scratchpad/unconditional-round/354-connected-total.md).

## If candidates have few components

Let $L_s$ count candidates with at most $s$ material components. A single inclusion-minimal match $H$ works for every cutoff $s$. Write $h=b(H)$. Then $L_s\le \sum_{i=0}^s\binom hi$. Suppose a collection of $g$ components covers this sublist, meaning each counted candidate has at least one of them as a **whole** component. The stronger bound is

$$
L_s\le \sum_{i=0}^s\binom hi-\binom{\max(0,h+1-g)}s.
$$

At $h=5$ the binary comparison gives 16 candidates with one or two components. If two pieces cover them, the bound drops to 10. If one piece occurs in every candidate, it drops to 6. The [proof](component_cover.tex) also shows that for any chosen match $M$, at most $b(M)$ whole components cover every rival that extends outside $M$. The [closed-solid theorem](../verification/lean/FiniteComponentCover.lean), [bounded open $C^2$ theorem](../verification/lean/FiniteComponentOpen.lean) and [reference cover](../verification/lean/FiniteReferenceCover.lean) are checked in Lean.

### A square bound for one or two components

Now take $h$ to be the **largest** chamber count of an inclusion-minimal match in the full list. The [square bound](two_component_square.tex) gives

$$
 L_2\le\left\lfloor\frac{(h+2)^2}{4}\right\rfloor,\qquad
 4(L_2+wL_1)\le(h+w+2)^2\quad(w=0,1,\ldots).
$$

The second inequality lets us use the connected count as well. For example, if $h=20$ and $L_1=18$, the first inequality gives 121 and the second with $w=14$ gives 72. If $L_1=h+1$, this rules out two-piece candidates. The [connected-choice argument](connected_choices.tex) goes further and rules out every disconnected candidate in this case.

The proof represents each two-piece match by an edge between its pieces. At a crossing, one component can account for a whole group of matches. Bounding the degrees in this graph controls how big those groups can be. The [proof record](../scratchpad/unconditional-round/352-two-component-square.md) explains the role of each geometric condition and which steps Lean checks.

### What crossing walls save at other cutoffs

The [first crossing argument](two_component_count.tex) explains why two crossing walls can cost a third candidate three chambers. [All component cutoffs](component_profiles.tex) uses the same idea to bound every $L_s$ with a single sequence of comparisons.

| Budget $h=20$ | One piece | Up to two | Up to three | Up to four |
|---|---:|---:|---:|---:|
| Binary bound | 21 | 211 | 1,351 | 6,196 |
| Crossing bound | 21 | 142 | 902 | 4,116 |
| Crossing and degree bounds | 21 | 121 | — | — |

These are upper bounds. The [integer calculator](../verification/check_profiles.py) evaluates the comparison and [Lean](../verification/lean/FiniteProfileOptimum.lean) proves its exact maximum at the first three cutoffs. The [global weighted square theorem](../verification/lean/FinitePhysicalSquare.lean) includes the geometric reduction for one and two components in Lean. For the higher-cutoff profiles that reduction remains a paper proof.

For the sublist of candidates containing a specified match $M$, we can use $b(M)$ itself in place of $h$ in the unweighted square bound. [Lean checks this sublist theorem for the physical fields](../verification/lean/FiniteUpperCount.lean). Applying the full square bound requires no least match.

### The role of the connected count

For $s\ge3$, set $c_3=3$ and $c_s=2s$ for $s\ge4$. The [fixed-cutoff proof](all_component_savings.tex) gives

$$
 s!L_s\le \frac{(h+c_s)^s}{2}-\frac{(h+c_s-3L_1)_+^s}{6}.
$$

At $h=50$ this gives at most 12,406 matches with up to three pieces, down from 13,912 in the crossing comparison. Each bound can be better at different budgets. For example, at $h=20$ the earlier 902 is still smaller than $\lfloor23^3/12\rfloor$.

The [uniform bound](uniform_component_count.tex) gives $L_s\le B(h+C,s)/2$ for a single absolute constant $C$ and every $s\ge2$, with $B(h,s)=\sum_{i=0}^s\binom hi$. Consequently the ratio to the binary bound is at most $1/2+o(1)$ even when $s$ grows with $h$, provided $s/h$ tends to zero. The proof does not specify $C$.

[Counting candidates without a connected matching piece](connected_choices.tex) explains how knowing $L_1$ can lower the bound further. See the [proof and verification record](../scratchpad/unconditional-round/353-component-cutoffs.md).

## Why the list must end

1. **Find a common region.** All candidates share the [nonzero chamber accessible from infinity](../finite_list_short.tex#L303). Its compact complement $H_F$ contains every candidate and every bounded chamber. Here $H_F$ is a region determined by the data, whereas $H$ above is an actual candidate.
2. **Bound the chamber count.** The real and imaginary parts on a bounded chamber are independent Dirichlet eigenfunctions at $k^2$. The [volume estimate](../finite_list_short.tex#L339) puts a positive lower bound on the space each chamber occupies.
3. **Split any finite subfamily.** At an exposed patch, divide candidates according to whether the patch is wall or fluid. Repeating this gives a [binary tree](../finite_list_short.tex#L384). The [shared-wall lemma](../finite_list_short.tex#L661) explains when a local patch determines a whole component.
4. **Count along one path.** A larger common exterior reveals a chamber. When the exterior stays fixed, [replacing a shared component](../finite_list_short.tex#L467) reveals a chamber inside it. The replacements fit together, so a path of length $h$ gives one matching field with at least $h$ distinct bounded chambers.
5. **Pass to all candidates.** A uniform bound $m$ on chambers limits the tree to $2^m$ leaves. Since this holds for every finite subfamily, the [whole list is finite](../finite_list_short.tex#L600). The [Lean proof](../verification/lean/FiniteClassical.lean) gives both witnesses for classical exterior fields, C¹,Dini graph walls, and the paper’s full far-field expansion. The [proof map](../verification/lean/README.md) records its assumptions.

The [proposed counterexample](../counterexample/README.md) illustrates the first nontrivial case. Filling a gap bounded by a zero wall can leave the far field unchanged. In the other direction, [a second incident wave](../finite_list_short.tex#L251) separates the finite list outside a finite exceptional set that can depend on $F$.

## Which size bound applies?

| Information available | Where to look |
|---|---|
| Only the measured pattern | [Volume and spectral bounds](../finite_list_short.tex#L225) |
| Every counted planar candidate lies in the same disk of radius $R$ | [Planar packing](one_wave_packing.tex) gives growth $2^{\Theta((kR)^2)}$ for the maximum count. |
| Only one planar match lies in a disk of radius $R$ | With $A=\max(1,kR)$ the [enclosure argument](one_wave_enclosure.tex) gives $\log_2 L\le CA^4$ and $L_s=O_s(A^{4s-2})$. It uses the [angular estimates](one_wave_native.tex) of the earlier $14/3$ bound. |
| The fluid left in the reference disk has scaled area $V=k^2|B_R\setminus D|$, $kR\ge1$ | The [thin-layer argument](fluid_cutoff.tex) gives $\log_2 L\le C(kR)^2(1+V)^2$ at all frequencies using a [Fourier block estimate](fourier_blocks.tex). It can also use a count of disjoint low-energy regions. |
| The fluid has bounded mixed eigenvalue count below the measured energy with a fixed scaled Robin parameter on the rim | The [Robin test](robin_cutoff.tex) gives a linear angular cutoff and hence $\log_2 L=O((kR)^2)$ for $kR\ge1$. It suffices to bound a packing of regions touching the rim. |
| A fixed reference throughout $K\le k\le2K$, $KR\ge1$ | The [frequency argument](one_wave_frequency.tex) gives a quadratic bound on $\log_2 L$ outside narrow windows. The [fluid spectrum](fluid_spectrum.tex) bounds their number. The centers belong to a larger auxiliary domain. |
| A common ball and rotationally invariant data in $n\geq 3$ | [Symmetric data](one_wave_axis.tex) gives a quadratic exponent without assuming symmetry of the candidates. |

The [single-reading experiment](one_real_reading.tex) fixes a countable sequence of settings in advance. Given the exact first list, choose one setting at which the real predictions are distinct. Every sufficiently late index works for the given list. Its threshold need not be known, and the predicted gaps can shrink as the index increases.

[Project overview](../README.md) · [Receiver experiments](../numerics/README.md#one-incident-wave-and-full-angular-coverage) · [Verification](../verification/README.md) · [Counting ledger](../scratchpad/unconditional-round/350-component-profiles.md) · [Planar ledger](../scratchpad/unconditional-round/351-fluid-bounds.md) · [Full results index](../scratchpad/results-index.md#finite-list-results)
