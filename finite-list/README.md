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

## Why the list must end

1. **Find a common region.** All candidates share the [nonzero chamber accessible from infinity](../finite_list_short.tex#L303). Its compact complement $H_F$ contains every candidate and every bounded chamber. Here $H_F$ is a region determined by the data, whereas $H$ above is an actual candidate.
2. **Bound the chamber count.** The real and imaginary parts on a bounded chamber are independent Dirichlet eigenfunctions at $k^2$. The [volume estimate](../finite_list_short.tex#L339) puts a positive lower bound on the space each chamber occupies.
3. **Split any finite subfamily.** At an exposed patch, divide candidates according to whether the patch is wall or fluid. Repeating this gives a [binary tree](../finite_list_short.tex#L384). The [shared-wall lemma](../finite_list_short.tex#L661) explains when a local patch determines a whole component.
4. **Count along one path.** A larger common exterior reveals a chamber. When the exterior stays fixed, [replacing a shared component](../finite_list_short.tex#L467) reveals a chamber inside it. The replacements fit together, so a path of length $h$ gives one matching field with at least $h$ distinct bounded chambers.
5. **Pass to all candidates.** A uniform bound $m$ on chambers limits the tree to $2^m$ leaves. Since this holds for every finite subfamily, the [whole list is finite](../finite_list_short.tex#L600). The [Lean proof](../verification/lean/FinitePaper.lean) derives this count from one measured pattern for C¹,Dini graph walls. The [same bound with the full far-field remainder](../verification/lean/WaveMeasurement.lean) includes the two witnesses. The [proof map](../verification/lean/README.md) records its assumptions.

The [proposed counterexample](../counterexample/README.md) illustrates the first nontrivial case. Filling a gap bounded by a zero wall can leave the far field unchanged. In the other direction, [a second incident wave](../finite_list_short.tex#L251) separates the finite list outside a finite exceptional set that can depend on $F$.

## Which size bound applies?

| Information available | Where to look |
|---|---|
| Only the measured pattern | [Volume and spectral bounds](../finite_list_short.tex#L225) |
| Every counted planar candidate lies in the same disk of radius $R$ | [Planar packing](one_wave_packing.tex) gives growth $2^{\Theta((kR)^2)}$ for the maximum count. |
| Only the true planar obstacle lies in that disk | [All planar rivals](one_wave_native.tex) bounds $\log_2 L$ by $C\max(1,kR)^{14/3}$, including rivals outside the disk. |
| A common ball and rotationally invariant data in $n\geq 3$ | [Symmetric data](one_wave_axis.tex) gives a quadratic exponent without assuming symmetry of the candidates. |

[Project overview](../README.md) · [Receiver experiments](../numerics/README.md#one-incident-wave-and-full-angular-coverage) · [Verification](../verification/README.md) · [Full results index](../scratchpad/results-index.md#finite-list-results)
