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

## If candidates have few components

Let $L_s$ count candidates with at most $s$ material components. A single inclusion-minimal match $H$ works for every cutoff $s$. Write $h=b(H)$. Then $L_s\le \sum_{i=0}^s\binom hi$. Suppose a collection of $g$ components covers this sublist, meaning each counted candidate has at least one of them as a **whole** component. The stronger bound is

$$
L_s\le \sum_{i=0}^s\binom hi-\binom{\max(0,h+1-g)}s.
$$

At $h=5$ there can be at most 16 candidates with one or two components. If two pieces cover them, the bound drops to 10. If one piece occurs in every candidate, it drops to 6. The [four-page proof](component_cover.tex) explains both the subtraction and the choice of cover. The [closed-solid theorem](../verification/lean/FiniteComponentCover.lean) and the [bounded open $C^2$ theorem](../verification/lean/FiniteComponentOpen.lean) are checked in Lean.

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
| A fixed reference throughout $K\le k\le2K$, $KR\ge1$ | The [frequency argument](one_wave_frequency.tex) gives a quadratic bound on $\log_2 L$ away from narrow intervals about $O((KR)^2)$ auxiliary spectral frequencies. |
| A common ball and rotationally invariant data in $n\geq 3$ | [Symmetric data](one_wave_axis.tex) gives a quadratic exponent without assuming symmetry of the candidates. |

The [single-reading experiment](one_real_reading.tex) fixes a countable sequence of settings in advance. Given the exact first list, choose one setting at which the real predictions are distinct. Every sufficiently late index works for the given list. Its threshold need not be known, and the predicted gaps can shrink as the index increases.

[Project overview](../README.md) · [Receiver experiments](../numerics/README.md#one-incident-wave-and-full-angular-coverage) · [Verification](../verification/README.md) · [Research ledger](../scratchpad/unconditional-round/349-component-covers.md) · [Full results index](../scratchpad/results-index.md#finite-list-results)
