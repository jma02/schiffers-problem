# A fourth-power list bound outside the pockets where the continuation changes

Scale \(k=1\). A native planar sound-soft solid \(D\) lies in \(B_a\), \(A=\max(1,a)\), and \(U_D\) is its one prescribed plane-wave total field. Allow other solutions \(K\) of the same full complex far-field datum to have arbitrary position, size and number of components. Fix \(b>a\). Write \(c_D(b)\) for the number of **bounded** connected components of
\[
                 \{x:|x|>b,\ U_D(x)\ne0\}.
\]
In each connected component \(V\) of \(E_K\setminus\overline B_b\), the two analytic fields \(U_K\) and \(U_D\) either agree everywhere or disagree on a dense open subset. Let \(P_b(K)\) be the union of the latter components. The unbounded component is always one of agreement. All of \(P_b(K)\) lies in the measured hidden set \(H_F\). Indeed, the two fields agree on the common unbounded nonzero chamber, so analyticity would give agreement throughout any component meeting it.

The following estimates charge only the outer area in which an actual candidate uses a different continuation. Put \(v=\pi j_{0,1}^2\) and \(L=|\mathcal F(F)|\). Then
\[
 \log_2 L\ \le\ c_D(b)+\frac{|H_F\cap B_b|+
                    \max_{K\in\mathcal F(F)}|P_b(K)|}{2v}.
 \tag{1}
\]
The maximum is over individual matching fields; overlaps between pockets of different candidates incur no extra area. For a choice \(b=O(A^2)\) independent of all rival geometries, \(c_D(b)=O(A^4\log(2+A))\). Consequently
\[
 \log_2 L\le O(A^4\log(2+A))
              +\frac{1}{2v}\max_{K\in\mathcal F(F)}|P_b(K)|.
 \tag{2}
\]
Thus an unrestricted list exceeding the fourth-power term by \(s>0\) requires one actual matching field to disagree with the native analytic continuation in distant fluid regions of area at least \(2v s\), with the fourth-power term understood as \(c_D(b)+|H_F\cap B_b|/(2v)\). The previously proved sixth-power estimate bounds the entire hidden area, which can also include regions of agreement and material. [Native count and connected-joint-exterior case](193-ray-count.md) · [Full hidden-area estimate](226-modulus-area.md)

## The part of the count shared with the native field

Consider one bounded nonzero chamber \(C\) of \(U_K\). Suppose it contains a point in an outer fluid component \(V\) of agreement. The component \(T\) of the truncated native nonzero set containing this point stays in \(V\). To leave along a path in \(|x|>b\), the path must hit \(\partial V\), which there lies on the soft wall of \(K\). The native field is zero at such points by continuity from \(V\). Consequently \(T\subset V\), and agreement makes \(T\subset C\). The component \(T\) is bounded because \(C\) is. Distinct bounded \(K\)-chambers visiting components of agreement use distinct \(T\)'s. At most \(c_D(b)\) chambers of this kind can occur, regardless of the material separating them from the native disk.

Every remaining bounded \(K\)-chamber lies in \(\overline B_b\cup P_b(K)\) and in \(H_F\). Each has area at least \(2v\) because a real pressure quadrature changes sign and its two sign restrictions have Rayleigh quotient one. Thus
\[
 b(K)\le c_D(b)+\frac{|H_F\cap B_b|+|P_b(K)|}{2v}.
 \tag{3}
\]
A longest path in the full binary comparison tree supplies one actual matching obstacle \(K\) with \(b(K)\ge\lceil\log_2 L\rceil\). Apply (3) to precisely that obstacle to obtain (1). For that witness at least \(\lceil\log_2 L\rceil-c_D(b)\) distinct chambers are supported in the inner disk and its own alternate outer components together. [One-field path theorem and chamber area](../../finite_list_short.tex)

For the native bound take one of the initial dyadic circles of the radial count, \(b=1024(m+1)\) with \(m=64\lceil(64A)^2\rceil\). On this circle the native pressure is nonzero somewhere and has \(O(b)\) zeros. Every bounded component of its truncated nonzero set which is itself a whole native chamber is charged to \(b(D)\). Otherwise take a path from it in the full native nonzero set to a point outside that truncated component. It meets \(\partial B_b\) at a nonzero point. Each connected nonzero circle arc belongs on its exterior side to only one truncated component because along a compact subarc, a sufficiently thin outside collar stays nonzero. The finite number of arcs is at most one plus the number of zeros. Thus \(c_D(b)\le b(D)+O(b)\), which with the previous native estimate proves (2). The same arc inequality is available at any chosen reporting circle with finitely many native zeros. [Radial count and angular zero estimate](193-ray-count.md)

## Where the alternate outer areas can occur

For the finitely many individual material components \(K_i\) of \(K\), there is the inclusion
\[
       P_b(K)\ \subset\
       (H_F\setminus\overline B_b)\ \cap\
             \bigcup_i\bigl(\operatorname{conv} K_i\setminus K_i\bigr).
       \tag{4}
\]
In fact any \(x\in P_b(K)\) belongs to a bounded complementary component of \(\overline B_b\cup K\). One \(\overline B_b\cup K_i\) already separates that point from infinity. This is the compact-set separation lemma: the finite closed sets \(\overline B_b\cup K_i\) all have the same connected pairwise intersection \(\overline B_b\); their first Čech cohomology detects the complement class \([x]-[\infty]\) in at least one of them. Every \(K_i\) is a filled Jordan disk. The convex set \(\operatorname{conv}K_i\) and \(\overline B_b\) have connected complement after union, since their intersection is empty or convex. Therefore \(x\) lies in \(\operatorname{conv}K_i\) and outside all candidate material. Moreover this very \(K_i\) has disconnected intersection with every \(\overline B_r\), \(b\le r<|x|\): if the intersection were empty or connected the union would have connected complement. This last persistent disconnection for a single escaping point was used previously at the native disk's dipole threshold. Formula (1) now gives an area price across the whole list at arbitrary size. [Separation proof, including nontransverse contacts](201-last-component.md)

Consider the subfamily of rivals all of whose components have connected or empty intersection with this **one** disk \(\overline B_b\). Its members may have arbitrarily many disconnected joint-fluid pockets with \(D\) inside the disk. The logarithm of its cardinality is at most
\[
 c_D(b)+\min\left\{\frac{|H_F\cap B_b|}{2v},
                         \left\lfloor\frac{N^{\le}_{B_b}(1)}3\right\rfloor\right\}.
 \tag{5}
\]
Here \(N^{\le}\) is the Dirichlet eigenvalue count with multiplicity. Run the ordinary comparison tree on this subfamily. Its path witness can open shared components by substituting whole material components from discarded members. It therefore still satisfies the componentwise intersection condition, even if the witness was absent from the initial subfamily. By (4)'s separation proof its outer fluid has just one component, on which its total equals the native field. A bounded witness chamber missing that component is contained in \(B_b\); its ground state and both pressure quadratures extend by zero to give three trials per chamber in the disk. This gives both entries of the minimum. The same proof works for every subfamily closed under the tree's material-component replacement and satisfying \(P_b(K)=\varnothing\) for all its witnesses. For \(b<j_{1,1}\) the disk count contributes zero, so the count is entirely determined by the truncated exterior chambers.

In particular, at every native size the log count of **all rivals made up of individually convex components** is \(O(A^4\log(2+A))\), without a bound on the number or size of components, global convexity, nestedness, or connectedness of the joint exterior with the native. The native itself can be nonconvex. The proof also applies to any componentwise shape class whose intersection with the chosen disk is known to be empty or connected. For general rivals (2) leaves the areas of their genuinely alternate continuations to be estimated. A large missing convex-hull area on its own does not demonstrate different physical continuation.

## Counting the components visible on a circle and an escape path

At the reporting radius of the [connected-wall count](236-connected-wall-count.md) there is a stronger conclusion for all rivals with \(P_b(K)=\varnothing\). This condition allows disconnected outer fluid: the physical continuation must agree with the native one on each of its components. In particular it holds if each solid component has connected or empty intersection with \(\overline B_b\), including every rival built of individually convex components. The native can have arbitrary geometry. Let \(Z\) be the total zero order on the circle and escape path in that count, \(N=2Z\), and put
\[
 M=\left\lfloor N^{\le}_{B_b}(1)/3\right\rfloor,\qquad
 B(n,h)=\sum_{i=0}^{\min(n,h)}\binom ni .
\]
A *detached* component means a whole material component disjoint from \(\overline B_b\). For every nonnegative integer \(h\),
\[
 \#\{K:P_b(K)=\varnothing,\ \#\text{ detached components}\le h\}
       \ \le\ 2^{N+M} B(b(D),h).                                      \tag{6}
\]
Here \(b(D)\) counts bounded nonzero chambers of the native field. For arbitrary component shapes and counts the following consequences hold.

* Every detached component of such a \(K\) is **individually removable**, and all can be removed simultaneously. Thus the number of inclusion-minimal full-list members with \(P_b(K)=\varnothing\) is at most \(2^{N+M}\).
* For the native-size reporting circle, \(M=O(A^2)\), \(N=O(A^2\log(2+A))\), and \(b(D)=O(A^4\log(2+A))\). Formula (6) still gives \(\log_2 L\le O_C(A^2\log(2+A))\) for all such rivals with at most \(CA^2\) detached components. This includes all componentwise convex rivals having at most that many components of third Dirichlet eigenvalue \(\le1\), with any number of other components.
* If there are no detached components and at most \(q\) material components overall, the cardinality is at most \(B(N+M,q)\). For fixed \(q\) this is \(O_q((A^2\log(2+A))^q)\). In particular the result extends a polynomial count to disconnected componentwise convex rivals with fixed component count and \(\lambda_3(\operatorname{int}T)>1\) on each component. The connected-member theorem itself has no component spectrum assumption.

**Components that meet the disk.** Consider \(K\) with \(P_b(K)=\varnothing\) and a component \(T\) meeting \(\overline B_b\) and extending beyond it. If \(\partial T\) meets the circle, choose an endpoint on the circle of an outside boundary arc. Such an arc exists: the maximum of radius on \(T\) occurs on its boundary, which is one Jordan curve. A small exterior collar around the endpoint lies outside the native disk; it contains outside points where \(U_K=U_D\), so analytic continuation gives equality on the whole local collar. Hence the open boundary arc through that endpoint is a native zero arc with a specified fluid side. If \(\partial T\) misses the circle then \(\overline B_b\subset\operatorname{int}T\). The escape path meets \(\partial T\) outside the disk, once again with the fields agreeing on the collar. At each zero on the skeleton the number of possible oriented smooth germs is bounded by twice its trace order. Two components identified by the same oriented germ have equal fields on its fluid side. Shared-wall continuation in that common fluid component identifies their entire Jordan walls, including when it is bounded. Across all rivals this gives at most \(N\) distinct component identities of this type. [Oriented germs, shared components and analytic trace counts](236-connected-wall-count.md)

**Detached components.** If \(T\) is detached, \(U_D\) is analytic on a neighborhood of \(T\), agrees with \(U_K\) on an exterior collar and vanishes on \(\partial T\). The two native quadratures on \(\operatorname{int}T\) are real-linearly independent by unique continuation and the incident plane at infinity. The ground state is simple, so eigenvalue one of multiplicity at least two has a strictly lower ground state. This gives \(\lambda_3(\operatorname{int}T)\le1\). Glue \(U_D\) across \(T\) to remove this material component. The finitely many disjoint collars permit any collection of removals. The enlarged exterior stays connected, and removing them all cannot produce the empty obstacle: a nonempty soft obstacle with this incident wave has nonzero far field. Newly opened points outside \(B_b\) also carry \(U_D\). Conversely \(D\cup T\) is a matching obstacle, by restricting \(U_D\) to its exterior; joining disjoint filled smooth components leaves that exterior connected.

The number of distinct possible detached \(T\)'s is at most \(b(D)\). For clarity, keep \(D\) permanent and apply the [native deletion argument](193-ray-count.md) to any finite family of distinct attached choices \(D\cup T_i\), with every \(T_i\) disjoint from the disk. On the frontier outside \(D\) one finds an open patch with one owner, since the owner of this patch must own a whole \(T_i\) and each choice has just one additional component. The owner deletion opens a native nonzero chamber outside the previous collective exterior, inside the enlarged one. Such chambers are bounded and distinct at distinct steps. The last step compares with the permanent \(D\) alone. This proves the catalog bound, independently of overlaps among the \(T_i\)'s. The catalog bound permits any \(h\) of its entries as an upper estimate even when two entries cannot coexist.

**Counting the interior choices.** Group the candidates by their chosen components extending outside \(\overline B_b\), both of the preceding types. Within each group the full components, the material outside \(\overline B_b\) and its open fluid \(W\) there are fixed. Every candidate field on \(W\) equals \(U_D\). The group has at most \(2^M\) members. When \(W\) is connected, the ordinary comparison tree proves this directly, since \(W\) belongs to its unbounded collective exterior. For disconnected \(W\), for every nonempty subfamily \(S\) take as \(O(S)\) the union of **all** connected components of its common fluid which meet \(W\). This open set includes all of \(W\), contains the far exterior and increases on passage to a subfamily. Every physical field in \(S\) agrees on each of its components by continuation from the open seed \(W\). This union of components is regular open: a ball inside its closure lies in the regular-open common fluid, so is in a single component meeting \(O(S)\). Each frontier point lies on some member's wall. Therefore the usual wall selection and the zero boundary property hold for this \(O(S)\), and shared-wall continuation applies in the single common component meeting the selected patch. If a split fixes \(O(S)\), the connected collar of the shared component meets \(O(S)\); it belongs throughout to the same component of this union in the retained family. All the fields agree there, as required for surgery. These are the only uses of the unbounded component in the [one-field comparison-tree proof](../../finite_list_short.tex).

Every growing-exterior witness lies in \(B_b\) because outside it the common fluid \(W\) was already in the starting set and the remaining material is fixed. Every locked component at a fixed-exterior step also lies in \(\overline B_b\), since an exterior component in this group is present in every member and cannot separate owners from nonowners. Thus each edge provides a distinct chamber of one matching field in \(B_b\). Three Dirichlet trials per chamber bound the depth by \(M\). Combining the choices of exterior components with this tree proves (6). When the total component count is \(q\) and \(j\) exterior components are fixed, every owner bit forces a different additional whole component in the terminal candidate. There are at most \(q-j\) such bits. Padding leaf words with nonowner bits gives at most \(B(M,q-j)\) interior choices. With no detached components, summing \(\binom Nj B(M,q-j)\) gives \(B(N+M,q)\). [Owner-bit counting at bounded component count](../finite-list-room-count-review.md)

This argument separates two possible sources of larger disconnected lists. Within \(P_b(K)=\varnothing\), any cardinality above the right side of (6) must involve one matching configuration with more than \(h\) individually reversible distant components. For arbitrary geometry the other possibility is a candidate with \(P_b(K)\ne\varnothing\); (4) then identifies a single material component whose intersection with the concentric disks stays disconnected throughout a radial interval.
