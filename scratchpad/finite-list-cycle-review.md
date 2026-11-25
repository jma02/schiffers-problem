# What a cycle of four sound-soft candidates can exclude

Fix one traveling plane wave at \(k>0\) and its full complex far field. Let \(K_i\) be bounded \(C^2\) candidate solids with connected exterior in \(\mathbb R^n\), \(n\ge2\). Write \(P_{ij}\) for the union of joint-exterior components on which their physical total fields differ. These pockets are bounded. Define
\[
 d_{ij}=|K_i\triangle K_j|+2|P_{ij}|,\qquad
 v_k=2|B_1|\lambda_1(B_1)^{n/2}k^{-n},
\]
where \(\lambda_1(B_1)\) is the first Dirichlet eigenvalue of the unit ball.

**Four-candidate test.** The quantity
\[
 \Delta=d_{12}+d_{23}+d_{34}+d_{41}-d_{13}-d_{24}
\]
is either zero or at least \(v_k\). If all four physical fields have distinct analytic germs on one common open fluid patch, then \(\Delta\ge4v_k\). Both statements allow mismatched continuations in overlapping pockets.

To prove this, label each bounded component of the nonzero total field by its open set \(A\) **and its analytic field there**. Let \(b_i(A)\) indicate whether this chamber occurs for candidate \(i\). If two fields agree on a ball in their respective nonzero chambers, continuation along any path in either chamber cannot hit the other wall: the value at a first contact would be both nonzero and the zero wall trace. Thus the chambers coincide, including their fields. The unbounded chamber is shared by all candidates. Each bounded chamber has volume at least \(v_k\): its independent real and imaginary parts are Dirichlet eigenfunctions at \(k^2\), and Faber–Krahn on the two signs of a second eigenfunction gives the bound. In a finite list there are finitely many such labels. [Chamber agreement and pairwise volume identity](../Schiffer_Ansh/scratchpad/soft-overlap-volume-and-ambiguity.md) · [Spectral volume bound](../Schiffer_Ansh/scratchpad/soft-fiber-binary-bound.md)

Up to null sets, solid versus fluid contributes one unmatched chamber at a point; two different fluid germs contribute two. Consequently \(d_{ij}=\sum_A |A|(b_i(A)-b_j(A))^2\), even when distinct labels overlap spatially. Expanding the six distances gives
\[
 \boxed{\displaystyle \Delta=\sum_A |A|
           \big(b_1(A)-b_2(A)+b_3(A)-b_4(A)\big)^2.}
\]
Each nonzero integer coefficient costs at least one chamber volume. On a common patch with four distinct germs, choose a point where all four fields are nonzero. Its four chamber labels each occur in exactly one of these candidates, proving the larger bound. The identity uses no disjoint spatial packing across different candidates.

**A consequence for gluing.** Suppose the four consecutive pairs agree on every component of their respective overlaps. A mismatched pocket \(P_{13}\) must lie in \(K_2\cap K_4\): a fluid point of either intermediate candidate would give an open ball of agreement and hence agreement throughout that pocket. Likewise \(P_{24}\subset K_1\cap K_3\). The pockets are disjoint and the signed material count \(m=\mathbf1_{K_1}-\mathbf1_{K_2}+\mathbf1_{K_3}-\mathbf1_{K_4}\) equals \(-2\) and \(2\) there, respectively. Hence
\[
 4(|P_{13}|+|P_{24}|)\le\int_{\mathbb R^n}m^2.
\]
In particular, if the two opposite pairs have identical summed material indicators almost everywhere, agreement on the four edges forces agreement on both diagonals. The fields then glue on the exterior of the fourfold intersection. If these four form the whole fiber, the glued intersection is its least smooth member precisely when it is an admissible solid. Corners or failure of solidity still matter. [Extrema criterion, §4](../Schiffer_Ansh/scratchpad/fiber-extrema.md)

**Why the binary count does not reverse.** Consider the subfamily consisting of two strictly nested solids with connected walls. Its joint exterior is connected, it already has both extrema, and every mismatch pocket is empty. On the branch that opens the outer wall the count charges a bounded chamber of the smaller obstacle's field between the walls. On the branch that keeps the larger solid the very same chamber witnesses the cost of fixing that solid. Adding the two branch costs as disjoint would count that region twice. The cycle \((K,K,L,L)\) has \(\Delta=0\) for every pair, including \(K\ne L\). [Binary split and its two costs, §§2–3](../Schiffer_Ansh/scratchpad/soft-fiber-binary-bound.md)

There is an exact physical check with a different incident field. A smooth Herglotz superposition of degrees zero and three has exactly two concentric Dirichlet balls as its complete candidate list at \(k=1\). Every traveling plane wave distinguishes these balls through its degree-one component. Thus overlap accounting and existence of both extrema are compatible with genuine twofold ambiguity for that illumination. For the prescribed traveling wave, excluding an outer zero wall of the smaller obstacle's **actual** total field remains necessary. [Two-ball example and degree-one check, §§1–3](../Schiffer_Ansh/scratchpad/soft-isolated-two-mode-ball-collision.md)
