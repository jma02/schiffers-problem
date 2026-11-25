# Count both kinds of decisions in the single-wave finite list

Fix the original traveling plane wave, its frequency, and its full complex far field. For each admissible \(C^2\) sound-soft candidate \(D\) let \(c(D)\) be its number of material components and \(b(D)\) the number of bounded components of \(\{x\in E_D:U_D(x)\ne0\}\), where \(U_D\) is its physical total field. The latter counts connected open sets where the *complex* pressure is nonzero, separated from infinity by zeros or material. Each such region is bounded and costs at least two first-eigenvalue ball volumes. Both integers are finite.

For any nonnegative integers \(c,b\), the number of candidates for this **same single measurement** satisfying \(c(D)\le c\) and \(b(D)\le b\) is at most
\[
                         {b+c\choose c}.
\]
In particular, if one measurement has \(L\) distinct connected candidates, one of them has at least \(L-1\) disjoint bounded nonzero components in its own exterior. In fact they can be ordered so candidate \(j\) has at least \(j-1\). The order refers to a decision tree and does not assume nesting. There is at most one candidate with \(b(D)=0\), irrespective of its component count. These statements permit arbitrary obstacle size and use the originally prescribed wave alone.

## Charging a nonowner decision to every surviving candidate

Apply the binary comparison tree to the subfamily under consideration. For a node \(S\), let \(O(S)\) be the unbounded component of the intersection of all exteriors in \(S\). At every genuine split some members own an exposed frontier patch and the rest have a fluid neighborhood of the split point. On the owner arm, every survivor contains the same complete material component, by the same-side contact theorem and connectedness of its exterior. This component has not been charged earlier on its path: if it had been, every candidate of the node would contain it, in conflict with the nonowners having the marked point in their fluid. [Component counting proof](finite-list-component-and-wall-audit.md)

On the nonowner arm \(S'\), \(O(S')\) strictly contains \(O(S)\); \(O(S')\setminus\overline{O(S)}\) contains a ball. Fix **any** candidate \(D\in S'\). Analyticity excludes vanishing identically in that ball. The component \(A\) of the nonzero set of \(U_D\) containing a nonzero point there lies entirely in \(O(S')\setminus\overline{O(S)}\). Indeed, for either collective exterior the field is zero on its frontier inside \(E_D\). Since \(O(S)\) contains the far exterior, \(A\) is bounded. Along a path the collective exteriors are nested, so all such difference regions for different nonowner decisions are disjoint. Applying this argument afresh to the **same final \(D\)** at every earlier nonowner decision gives distinct chambers of its own field. In the usual spectral packing proof one is allowed to change the candidate used as a witness; here fixing it is essential. [Collective-exterior splitting lemma](../Schiffer_Ansh/scratchpad/soft-fiber-binary-bound.md)

Thus each owner edge consumes a distinct component of the final candidate and each nonowner edge consumes a distinct bounded nonzero chamber of that candidate. A node with either remaining count equal to zero cannot have both children, since one child would force the exhausted count to increase. In a subtree with budgets \(c,b>0\), the two children have budgets \((c-1,b)\) and \((c,b-1)\), with a singleton bound on either axis. Pascal's recurrence proves the displayed result. When \(c=1\), each owner child is terminal. Following the successive nonowner children orders the connected candidates as asserted.

If a verified packing estimate also bounds the depth by \(p\), the joint count can be sharpened by the integer recurrence
\[
 L(p,c,b)=
 \begin{cases}
 1,&\min(p,c,b)=0,\\
 L(p-1,c-1,b)+L(p-1,c,b-1),&\min(p,c,b)>0 .
 \end{cases}
\]
This is an upper bound, with no assumption that the extremal decision words are realized by physical solutions. In the absence of a common bound on \(b(D)\), the component-only estimate is \(\sum_{j=0}^{\min(c,p)}{p\choose j}\). For multiple prescribed columns one can use the joint nonzero set of all measured fields and the stronger per-chamber spectral cost. [Prescribed-column version](finite-list-for-prescribed-columns.md)

## What produces a contradiction for a fixed list

Suppose an alleged sublist of \(L\) connected candidates has individual verified upper bounds \(B_i\) for \(b(D_i)\), sorted as \(B_{(1)}\le\cdots\le B_{(L)}\). Then \(B_{(j)}\ge j-1\) for every \(j\): apply the count to the \(j\) candidates with smallest bounds. For example three connected candidates cannot all have at most one bounded nonzero chamber. For two possible connected candidates the test requires at least one genuine bounded chamber on at least one candidate. The traveling-wave boundary and radiation conditions have to exclude that first chamber to complete the general proof by this route.

These \(B_i\) can be bounded without locating the zeros of the field inside each candidate's fluid. Choose a reporting ball \(\Omega\) sufficiently large that it contains all materials and bounded nonzero chambers, with a spare outer annulus in the unbounded nonzero component. The common far exterior gives such a radius using outgoing decay. Take any open \(W\Subset\Omega\) certified from the datum to lie in the unbounded nonzero component; positive-clearance subsets suffice. Let \(a\) count the Dirichlet eigenvalues of \(W\) at most \(k^2\). For a specified candidate geometry form
\[
 B_D=\left\lfloor\frac{N^<_{\Omega\setminus D}(k^2)-a}{3}\right\rfloor .
\]
Here \(D\) denotes the closed solid and the comparison imposes zero Dirichlet trace both on it and on the sphere. A true candidate must have \(b(D)\le B_D\). Each of its bounded nonzero chambers supplies three independent test vectors at Rayleigh quotient at most \(k^2\), all disjoint from \(W\). Their space and the low eigenspace of \(W\) extend into \(H^1_0(\Omega\setminus D)\), with unchanged energy and zero values on a free outer ball. Projection to the strictly lower comparison modes is injective: any vector in the kernel would be an enclosure-fluid eigenfunction vanishing on that ball, hence zero by continuation on the connected enclosure fluid. This proves \(3b(D)+a\le N^<_{\Omega\setminus D}(k^2)\), including at a resonant reporting radius. For multiple prescribed columns use the vector-valued accessible component and replace three by \(t_n(h)\) from the prescribed-column result.

In particular if \(D_1,\ldots,D_L\) are distinct connected matching candidates and \(N_{(j)}\) are their own enclosure-fluid lower eigenvalue counts in increasing order, they obey the simultaneous inequalities
\[
                   N_{(j)}\ \ge\ a+3(j-1),\qquad 1\le j\le L.
\]
The known common exterior and the same prescribed measurement are used for every entry. This is a constraint on the *whole list* even when every pair separately passes an enclosure test.

For an observed group of rotations about a fixed center preserving the incident direction and the recentered far field, the orbit of any candidate \(D\) consists of matching shapes with exactly its own \(c(D)\) and \(b(D)\), by covariance. The subgroup fixing \(D\) therefore has index at most \({b(D)+c(D)\choose c(D)}\). A connected candidate must inherit each prime-order measured rotational symmetry whose order exceeds \(1+b(D)\), even if there are many unrelated disconnected candidates in the list. The certified bound \(B_D\) above can replace \(b(D)\). The previous permutation argument used the size of the entire matching family. [Finite-rotation permutation argument](../Schiffer_Ansh/scratchpad/finite-rotation-eigenphases.md)

There is also an upper bound on every \(b(D)\) using only the measured column. Take \(\Omega\) to be a sufficiently large nonresonant reporting ball with a zero-free physical collar, let \(A_0\) be the common unbounded nonzero chamber, and keep \(W\) as above with a spare ball in the accessible part outside its closure. For the two-phase measured boundary matrix \(M\) of the preceding linked prescribed-column argument write \(r_0=n_{\le0}(M)\), including zero eigenvalues. Then
\[
       3b(D)+a+r_0\ \le\ N_\Omega^<(k^2)
\]
for **each** candidate. To see this, use as the two defects the phases zero-extended from \(A_0\cap\Omega\) minus the regular enclosure solutions with their outer traces. They have Gram matrix \(M\): the projection onto the nonzero component is locally \(H^1\) by signed truncation or projection in \(H^1_0\), agrees with the full physical field in the outer collar, and can be used as a test in the native variational equality with only the usual outer boundary flux. Each defect is form-orthogonal both to the selected modes on \(W\) and to the three test modes on every bounded nonzero chamber of this **same** candidate. The defect span is linearly independent of the sum of these test spaces, including its null directions. Indeed an equality would force the regular enclosure solution of the corresponding phase combination to vanish on the interior of \(D\), hence everywhere. The remaining combination of physical phases would now vanish on the spare accessible ball and therefore in the connected native exterior, impossible for a nonzero real quadrature of a traveling wave. Min–max in the nonresonant enclosure proves the inequality. This extends the measured-matrix singleton test to the number of chambers of every candidate. [Null directions in the boundary test](finite-list-spectral-budget-review.md)

Putting \(b_0=\lfloor(N_\Omega^<-a-r_0)/3\rfloor\) gives at most \(b_0+1\) connected candidates. For general candidates use the joint recurrence above, with this \(b_0\) even when the component count is unrestricted. Equivalently, when only \(p\) and \(b_0\) are used, padding the terminal words with owner decisions gives \(\sum_{j=0}^{\min(p,b_0)}{p\choose j}\). If \(b_0=0\), the single datum has exactly one physical candidate of any component count.

## An exposed part of every connected list and a determinant test

For a list of \(L\) **connected** candidates, order the members \(D_1,\ldots,D_L\) by successively removing the sole owner. For \(i<L\) there is an open ball in the material of \(D_i\) and in the fluid of every \(D_j\) with \(j>i\). Indeed the split patch is touched by no nonowner in its subfamily; choose the ball on its material side in the small neighborhood shared by their fluids. This proves linear independence of the material indicators \(\mathbf1_{D_i}\): restrict any proposed linear relation to the ball at \(i=1\), then to the balls for successive \(i\), and finally to the last solid. In particular any exact nontrivial signed volume-occupancy identity between different connected geometries excludes their all reproducing one column. This conclusion permits trapped pockets.

There is a version with a lower bound measured in wavelength-scaled volume. Label a physical bounded nonzero chamber by both its open set and the actual field there. Agreement on one open ball implies identity of the labels, by continuation and a first-contact argument in each nonzero chamber. For member \(D_i\) let \(v_i(A)\) be the indicator of possessing label \(A\), and give the finite label space the squared norm \(\sum_A |A|\,|v(A)|^2\). At the split removing \(D_i\) one may choose the nonzero point in the exclusive material ball above. All \(j>i\) have there the field of their collective exterior. Its whole nonzero chamber lies in that exterior, since all its physical quadratures vanish on the collective frontier. Hence this particular bounded label \(A_i\) belongs to **every** \(j>i\), but is absent for \(D_i\). Labels from successive splits are distinct because they lie in disjoint increments of the collective exterior.

The rows \(v_i-v_L\), \(i<L\), restricted to columns \(A_1,\ldots,A_{L-1}\) form a triangular integer matrix with diagonal \(-1\). Consequently the weighted Gram determinant of these rows is at least \(\prod_{i<L}|A_i|\), by Cauchy–Binet. Each volume is at least \(v_k=2|B_1|\lambda_1(B_1)^{n/2}k^{-n}\). The squared distance in this label space is \(d_{ij}=|D_i\triangle D_j|+2|P_{ij}|\), where \(P_{ij}\) is the union of joint-fluid pockets in which the two physical germs disagree. This follows by counting unmatched labels at each point, ignoring the volume-null analytic zeros. Thus every list of distinct connected matching obstacles satisfies
\[
  \det\!\left[\tfrac12(d_{iL}+d_{jL}-d_{ij})\right]_{1\le i,j<L}
                  \ \ge\ v_k^{L-1}.
\]
When all the joint exteriors are connected these \(d_{ij}\) are the geometric symmetric-difference volumes alone. In a general finite family there can be repeated geometric decisions on different branches; connectedness was used to get the triangular submatrix. [Volume identity with possibly mismatched pockets](finite-list-cycle-review.md)
