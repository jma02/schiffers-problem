# How the number of prescribed columns reduces the deterministic candidate list

Fix \(k>0\), distinct directions \(d_1,\ldots,d_m\), and their exact complex far fields in all observation directions. Let \(\mathcal F\) consist of all admissible bounded \(C^2\) sound-soft candidates with connected exterior reproducing the data. Let \(\Omega\) be a bounded connected Lipschitz enclosure which contains every candidate in a compact set \(K\) with connected exterior and leaves an open ball free outside \(K\). One exact column already supplies such a ball enclosure. Write \(N_\Omega^<(k^2)\) for its count of strictly lower Dirichlet eigenvalues.

Let \(h\) be the real dimension of the span of the \(2m\) measured physical quadratures on any nonempty open subset of any candidate's exterior. It can be computed from the incident waves and measured far fields. Write \(I_c=\sum_j c_j e^{ikd_j\cdot x}\), \(F_c=\sum_j c_j F_j\). Then
\[
 h=2m-\dim_{\mathbb R}\{c\in\mathbb C^m:\ \Re I_c=0,\quad F_c=0\}.
\]
Indeed a real dependence is zero on the entire connected exterior. Decay at infinity forces its real incident part to vanish, by the mean-square average of the finite exponential sum. The residual outgoing scattered combination is purely imaginary, hence zero by the outgoing and incoming conditions. The converse is Rellich uniqueness. In particular \(h=2m\) whenever the directions contain no opposite pair. Always \(h\ge2\). [Real rank and antipodes](planar-prescribed-wave-index.md)

Define
\[
 t_n(h)=\begin{cases}h+\lfloor h/2\rfloor+\mathbf1_{\{h\ge4\}},&n=2,\\ h+1,&n\ge3.\end{cases}
\]
Then the full candidate list for the prescribed measurements satisfies
\[
       |\mathcal F|\ \le\ 2^{\lfloor N_\Omega^<(k^2)/t_n(h)\rfloor}.
\]
One can replace the exponent by the maximum packing number of disjoint connected open subsets of \(K\) which have a Dirichlet eigenspace of dimension at least \(h\) **at the measured \(k^2\)**, at least \(t_n(h)\) modes through \(k^2\), and at least \(\lfloor h/2\rfloor\) strictly lower modes in the plane or one in higher dimensions. A certified common material core can be deleted from \(K\). One traveling wave gives the three-mode charge. In the plane any list of \(m=2,3,4,5\) distinct waves gives the charge \(3m+1\) per split, including antipodal pairs. For longer lists the same holds whenever they have at most two antipodal pairs, and the displayed rank-sensitive formula covers all lists. [All-angle rank through five incidences](three-to-five-prescribed-waves-in-a-disk.md)

## Why all \(h\) quadratures can be charged on the same region

For \(n\ge3\), a real quadrature relation would require a nonzero transparent standing wave supported on the antipodal pairs. Such a wave requires at least \(n+1\) paired axes on any smooth bounded candidate. Thus \(h=2m\) and each split costs \(2m+1\) enclosure modes whenever at most \(n\) pairs occur. This includes every list of length at most \(2n+1\). For \(r>n\) paired axes, prescribing both real coefficients on any \(r-n\) of them is injective on the transparent subspace, since a difference with those coefficients zero uses at most \(n\) axes. Hence its dimension is at most \(2(r-n)\), giving \(h\ge 2m-2(r-n)\) also for longer lists. The same elementary support argument applies in the plane, with the stronger planar curved-factor bound for \(r\ge3\). [Minimum support on a closed hypersurface](minimum-wave-count-on-a-closed-hypersurface.md) · [Sharpened planar rank](antipodal-rank-from-a-curved-nodal-factor.md)

The one-column binary proof charges each edge of a path to a different connected chamber. It is important to change its definition when there are multiple prescribed columns. A chamber of the first column alone need not have zero trace for the others. For candidate \(i\) use the components of the open subset
\[
       \{x\in E_i:\ \textstyle\sum_{j=1}^m |U_{ij}(x)|^2>0\}.
\]
At every collective exterior \(O\) associated with a sublist, all totals agree on \(O\), and each vanishes on \(\partial O\) wherever it is defined in \(E_i\). This follows from the Dirichlet trace of a candidate owning that piece of frontier and continuity from \(O\). Thus each of the new vector-valued nonzero components is either inside \(O\) or misses \(\overline O\).

If discarding candidates strictly expands the collective exterior from \(O\) to \(O'\), choose a vector-nonzero point in \(O'\setminus\overline O\), where a surviving candidate is fluid. Its entire component stays in this difference and is bounded. On the branch that retains a previously disputed wall component, the alternative case is \(O'=O\). Then the whole outside collar of that component is in \(O\). A discarded candidate fluid on the disputed patch has all its measured totals zero on the marked wall wherever the wall is in its fluid; choose a vector-nonzero point just inside the wall. Its whole component stays on the bounded side. The component charged here is disjoint from every later one since all the retained candidates include that bounded solid. These are precisely the two spatial disjointness arguments in the binary proof, now applied to the joint nonzero set. [Binary splitting and contact propagation](../Schiffer_Ansh/scratchpad/soft-fiber-binary-bound.md)

On a bounded component all measured quadratures have zero trace on its entire boundary. On the true wall use physical Dirichlet continuity; in the true fluid use the definition of the vector-nonzero set. Signed truncation gives membership in \(H^1_0\) even when the new boundary is irregular. All \(h\) independent quadratures are eigenfunctions. A connected chamber has simple ground state and hence a strictly lower eigenvalue. In dimension two the planar nodal-order estimate supplies at least \(\lfloor h/2\rfloor\) strictly lower eigenvalues on this same chamber. [Planar multiplicity argument](planar-prescribed-wave-index.md)

When \(n=2\) and \(h\ge4\), a chamber with just \(h+\lfloor h/2\rfloor\) modes through \(k^2\) would have exactly \(h\) threshold modes, all spanned by the native fields. Their entire eigenspace then extends to the connected physical exterior with a regular Dirichlet arc. At the first index \(1+\lfloor h/2\rfloor\), the planar multiplicity transfer contradicts dimension \(h\). Thus every such chamber contributes the additional mode in the displayed definition, also for these collective-exterior splits. The extra mode may be strictly lower or exactly at threshold. [Full-eigenspace transfer and chamber count](two-wave-disk-bound-by-native-eigenfunction-products.md)

Each split charges \(t_n(h)\) nonpositive variational directions for the form \(\int(|\nabla v|^2-k^2|v|^2)\). The spaces for the disjoint charges on a path are linearly independent and mutually orthogonal for this form. Their direct sum projects injectively to the strictly lower enclosure eigenspace since a vector in the kernel would have to be an enclosure eigenfunction vanishing on the spare open ball. Thus every path has length at most the stated exponent. A finite binary tree of this depth has at most the stated number of leaves. The same packing bound holds when the tree is first built on any finite subfamily.

For a planar list of \(L\) **connected** candidates there is also the linear bound
\[
                 (L-1)t_2(h)+L_0(s)+a\le N_\Omega^<(k^2),
 \qquad s=2m-h,\quad L_0(s)=s+\lfloor s/2\rfloor+\mathbf1_{\{s\ge4\}} .
\]
Here \(a\) is any count of modes through \(k^2\) on an open region certified inside the unbounded joint nonzero component, with a spare open ball in the reporting enclosure outside that test region and the packed chambers. Indeed, successive removal of the sole component owner gives a final candidate with at least \(L-1\) disjoint bounded joint nonzero chambers. Each contains all \(h\) native quadratures. Inside its own material the \(s\) independent transparent real standing waves give an additional disjoint space of \(L_0(s)\) low modes, using the same wall argument when \(s\ge4\). The tests in the certified exterior have disjoint support from both charges. Zero extension and strict projection give the claim. For an arbitrary candidate with \(b\) bounded joint nonzero chambers and \(c\) material components the same argument gives \(b\,t_2(h)+c\,L_0(s)+a\le N_\Omega^<(k^2)\) when these regions are contained in the reporting enclosure with a spare free ball. One can always enlarge the reporting ball to contain them, since one incident traveling wave dominates its scattered field at infinity. [Connected-list ordering and the two-count estimate](finite-list-two-counts.md)

## Subtracting information already present in the measured columns

When \(\Omega\) is smooth and \(k^2\) is outside its Dirichlet spectrum, use all \(2m\) measured real Cauchy traces \(f_i,g_i\) on its boundary, and the ordinary interior Dirichlet-to-Neumann map \(\Lambda_\Omega\) at \(k\). Put
\[
 M_{ij}=\int_{\partial\Omega} f_i(g_j-\Lambda_\Omega f_j),\qquad r=n_-(M).
\]
Let \(a\) be the count of eigenvalues at most \(k^2\) on any certified open subset of the initial collective exterior inside \(\Omega\). The union of nonzero continuations accessible from infinity for the **vector** of measured totals supplies such an exterior certificate. Take \(a=0\) if desired. Then
\[
        |\mathcal F|\ \le\ 2^{\lfloor(N_\Omega^<(k^2)-r-a)/t_n(h)\rfloor}.
\]
As in the two-phase boundary-form argument, zero-fill each physical quadrature from the initial collective exterior and subtract the regular Helmholtz solution with the same enclosure trace. The Gram matrix of the shifted Dirichlet form on these real differences is \(M\). Its negative subspace is form-orthogonal to the test functions on the certified exterior and to every chamber charge. The exterior tests and charges have disjoint supports; adding the negative space preserves independence. Min–max gives the displayed count. This uses only the already prescribed waves. [Single-column boundary-form proof and enclosure hypotheses](../Schiffer_Ansh/scratchpad/collective-exterior-probe-index.md)

These bounds force a singleton as soon as the residual count is smaller than one charge. For an arbitrarily large unknown solid at a prescribed \(k\), the enclosure can support enough modes for a nontrivial last split.

For one prescribed traveling wave, the full nonpositive index of \(M\) can be subtracted at every depth under the exterior-test hypotheses in the [all-path proof](finite-list-private-material-on-every-path.md). Equivalently, each full comparison path can be charged to the [physical chambers of one matching obstacle](one-candidate-carries-a-finite-list-path.md).
