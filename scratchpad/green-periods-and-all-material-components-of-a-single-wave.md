# Green periods and all material components of a single wave

Fix an attainable full complex far field \(F\) from one specified traveling plane \(p_d(x)=e^{ikd\cdot x}\), \(k>0\), in dimension \(n\ge2\). Use the bounded nonempty \(C^2\) sound-soft solids \(D\) with connected exterior. A material component is a whole connected component of a solid. It is radiating if its own outgoing conormal layer has nonzero far field. A probe surface in a continuation need not be a zero wall.

## A rank bound that includes the deepest components

Let \(\pi:M\to\mathbb R^n\) be the space of all local real-analytic Helmholtz germs reachable by continuation of the measured total field from infinity, in its usual germ charts. It has its tautological solution \(U\). Each physical exterior \(E_D\) maps continuously and injectively into \(M\) by taking the native germ at every point. Every such germ is accessible because \(E_D\) is connected. Agreement with the germ at infinity determines the lift even if other continuations give different germs over the same spatial point.

Use \(L=-\Delta-k^2\) and \(L\Phi^+=\delta_0\). Let \(c_{n,k}\ne0\) be the coefficient in the free outgoing far field \(\Phi^\infty(\theta,y)=c_{n,k}e^{-ik\theta\cdot y}\). For \(v_\theta=e^{-ik\theta\cdot x}\), define the period map on complex homology by integration of closed forms,

\[
 \mathcal P:H_{n-1}(M;\mathbb C)\longrightarrow C^\omega(S^{n-1}),\qquad
 \mathcal P[\Gamma](\theta)=-c_{n,k}
       \int_\Gamma *(v_\theta\,dU-U\,dv_\theta).
\]

The Euclidean metric, orientation and test functions are pulled back by \(\pi\). The Helmholtz equations make the forms closed. Compact piecewise smooth cycles give analytic functions of \(\theta\). Write \(r=\dim_{\mathbb C}\operatorname{im}\mathcal P\), allowing infinity.

**Theorem.** The number of radiating components in each physical array is at most \(r\). In fact any collection of pairwise disjoint radiating component solids, even chosen from different physical arrays, has cardinality at most \(r\).

For a component \(B\) of an array take a small outward collar and its oriented outer parallel surface in the native exterior, enclosing \(B\) alone. Its lift is a cycle even if no regular continuation through the actual wall exists. Green's identity on the collar gives the period \(-c_{n,k}\int_{\partial B}v_\theta\,\partial_\nu U_D\), the partial far field of \(B\). For pairwise disjoint components \(B_j\), select one owner for each and let \(w_j\) be the corresponding partial outgoing layer. A vanishing linear combination of the far fields gives a vanishing sum \(\sum a_jw_j\) in the unbounded exterior by Rellich. The complement of finitely many disjoint full \(C^2\) component solids is connected, by detours in their disjoint connected exterior collars. If \(a_i\ne0\), the other layers extend the field \(w_i\) through \(B_i\). The resulting entire outgoing solution vanishes, contradicting its nonzero partial pattern. Thus these periods are independent.

Remove individually silent components from each array. Each removed layer vanishes outside its own solid. The remaining layers and the incident field therefore extend the solution through that component, with the same conormals on every retained component. The resulting reduced arrays \(R\) still match and contain only radiating components. Conversely every component removed from an array reducing to \(R\) is a detached closed zero wall of the same native field \(U_R\). If \(b(R)\) counts its bounded nonzero chambers, there are at most \(b(R)\) distinct such wall solids *over all arrays reducing to that \(R\)*. Indeed adding a new distinct wall to a running collection separates two points on opposite sides of a private regular patch with identical previous inside/outside bits. These points lie in different native nonzero chambers. Starting with one bit pattern gives at most \(b(R)\) new walls. Existence of private patches follows from boundary propagation: any two such walls sharing a regular open patch coincide as whole walls. This yields

\[
 \#\{\text{distinct physical material components on the entire list}\}
     \ \le\ \sum_{\text{distinct reduced }R}\big(r+b(R)\big).
\]

When \(r=1\), every reduced array is a connected physical solution. In this case the connected candidate list and its detached silent additions exhaust even the disconnected solutions. [Native closed-wall count and private-patch proof](native-chambers-count-individually-insertable-walls.md)

More generally let \(b\) bound the native bounded chamber count of any candidate. From a prescribed union of whole components, the first-contact argument on a path avoiding those components supplies at most \(b+1\) possible next whole components whenever the union itself fails the forward test. This includes a possible nonextendible terminal. Applied only to prefixes of *actual reduced arrays*, each branch has depth at most finite \(r\). A matching prefix must be a leaf: an actual extension of a matching prefix can add only silent components. Thus there are at most \((b+1)^r\) distinct reduced leaves and at most \(\sum_{j=1}^r(b+1)^j\) distinct radiating components on such branches. The sum of the \(b(R)\)'s bounds all remaining distinct components. Branches count realizable owners of the path marks. A marked local germ by itself does not certify a globally closed wall. Dimensions or Betti numbers of the continuation space can be infinite, in which case the rank estimate alone gives no numerical bound. [Anchored path and terminal argument](../finite-list/finite_list.tex#L2569)

## Exact rank when the maximal continuation has one sheet

Suppose that the maximal continuation space is univalent, so it identifies with \(E_S=\mathbb R^n\setminus S\) for a compact \(S\) and connected \(E_S\). Then \(S\) lies in every physical solid, including possible points on its boundary. This follows directly from the lift of its entire exterior. If \(S\) has \(m<\infty\) connected components \(S_1,\ldots,S_m\), then

\[
           r=m.
\]

If \(S\) has infinitely many connected components, the period map has infinite rank.

For the lower bound take any finite partition of \(S\) into nonempty relatively clopen compact sets \(S_i\). Pick smooth compact cutoffs \(\chi_i=1\) on neighborhoods of \(S_i\), with disjoint supports avoiding the other pieces. For \(w=U-p_d\) let \(g_i=[L,\chi_i]w\), smooth and compactly supported off \(S\), and \(v_i=\Phi^+*g_i\). Define \(w_i=\chi_i w-v_i\) off \(S\) and extend it as \(-v_i\) through every other piece. This gives an outgoing Helmholtz field on \(\mathbb R^n\setminus S_i\). The globally smooth outgoing cutoff \((1-\sum_i\chi_i)w\), extended by zero near \(S\), has source \(-\sum_i g_i\). Outgoing uniqueness gives \(w=\sum_i w_i\) on \(E_S\).

Let \(F_i=w_i^\infty\). Each \(F_i\) is a period: take an outward oriented smooth boundary of a bounded neighborhood of \(S_i\) disjoint from all other \(S_j\). Green's identity makes the contributions of the plane and the other \(w_j\)'s zero. Applying it between this surface and a large sphere identifies the remaining period with \(F_i\). These far fields are independent. A vanishing combination continues to zero throughout the connected \(E_S\) by Rellich. If its \(i\)-th coefficient is nonzero, the other fields extend \(w_i\), and hence \(w\), analytically through a neighborhood of \(S_i\). This would extend the original germ through a boundary point of \(S\), contrary to the maximality hypothesis. Every nonempty clopen piece of compact \(S\) meets \(\partial S\), for instance at its maximum in a coordinate direction, since the other pieces have positive distance. For infinite component count, compact Hausdorff components equal quasicomponents, so finite clopen partitions of arbitrarily large cardinality exist.

For finite \(m\), Alexander duality applied to \(S\cup\{\infty\}\subset S^n\) gives \(\dim H_{n-1}(E_S;\mathbb C)=m\). The dual group is reduced Čech cohomology in degree zero and has dimension \(m\) even for nonlocally contractible pieces. This proves the upper bound. Equivalently, for any smooth cycle in \(E_S\) its winding number is constant on each \(S_i\), and its period is the sum of those constants times \(F_i\), by the same Green identity or duality. For the general compact-set duality, see [Hatcher, Section 3.3, discussion following Alexander duality](https://pi.math.cornell.edu/~hatcher/AT/ATch3.pdf). In particular every physical array partitions the \(S_i\)'s among its radiating components. A component's partial far field is precisely the sum of the \(F_i\)'s inside it, with an empty sum for a silent component. To see this even at wall contact, take the enclosing surface at positive distance from the whole solid. Independence excludes cancellation of a nonempty subsum.

## Counting all whole components by connected unions

The selection formula below allows any compact singular set, even one with infinitely many components. Take the bounded connected components of \(\{U\ne0\}\) in \(E_S\). Call a bounded chamber \(C\) eligible when both real quadratures of its restriction belong to \(H^1_0(C)\). The eligible chambers \(C_1,\ldots,C_\ell\) are finite in number. All bounded nonzero chambers lie in one fixed ball by the far-field asymptotics. In an eligible chamber the two real quadratures are linearly independent at eigenvalue \(k^2\) by continuation to infinity, and the Dirichlet ground state is simple at an eigenvalue strictly below \(k^2\). The three disjointly supported trial functions per chamber give \(3\ell\le N^D_{\le}(\Omega;k^2)\) in any open ball \(\Omega\) enclosing these chambers. This is a bound on *all eligible chambers*, whether any one candidate uses them or not.

Put

\[
 P=S\ \cup\ \overline{\bigcup_{C\ {\rm bounded,\ ineligible}} C}.
\]

Every candidate contains \(P\). Its walls outside \(S\) have zero trace of \(U\), by equality in its native exterior and continuity of the analytic continuation at such wall points. Each nonzero chamber is consequently entirely fluid or entirely material. A fluid bounded chamber is eligible: the native solution has finite energy on it, tends to zero at every frontier point (including on a wall point in \(S\)), and its positive and negative phase truncations above a positive level have compact support there. They converge in \(H^1\) to the corresponding signed parts. The unbounded chamber is fluid for all candidates.

Each ineligible chamber has closure meeting \(S\). Otherwise the continuation is analytic on a neighborhood of its compact closure and vanishes on its entire frontier. The same signed truncations prove eligibility. When \(S\) has finitely many components, \(P\) has at most \(m\) connected components. In detail, assign each ineligible chamber to an \(S_i\) meeting its closure. The union of that \(S_i\) and all the assigned chamber closures is connected. The closures of the \(m\) resulting connected sets cover \(P\), even when infinitely many ineligible chambers accumulate. Write \(P_1,\ldots,P_q\) for the resulting actual connected components of \(P\), so \(q\le m\).

Every physical solid is of the form

\[
             P\ \cup\ \bigcup_{j\in A}\overline C_j,\qquad
                    A\subseteq\{1,\ldots,\ell\}.                  \tag{1}
\]

Indeed \(S\) belongs to the solid and the nonzero points are dense in every material open set outside \(S\), by analyticity. Regular closedness finishes the identification. Conversely each set in (1) that is an admissible solid with connected exterior is a match. To see the trace at \(S\), take the measured unbounded chamber field extended by zero; it is locally \(H^1\) using any one physical realization, its zero boundary values, and signed truncations after a spatial cutoff. Add the zero extensions of the eligible fields with \(j\notin A\). The result is locally \(H^1\), zero inside the proposed solid, and agrees almost everywhere with the analytic \(U\) on its exterior, since this exterior avoids \(S\). It has zero trace on the smooth wall and the measured incidence and outgoing part at infinity. [Related selection and trace proof for a single localized filling](exact-partial-fillings-from-a-singular-continuation.md)

Formula (1) therefore gives at most \(2^\ell\) explicit shapes to check even when the period rank or the number of components of \(P\) is infinite. From now on suppose \(P\) has a finite number \(q\) of components; this holds in particular if \(m<\infty\). Make a graph on the \(\ell\) eligible chambers. Join \(i,j\) when their closures meet, or when both closures meet the same \(P_s\). Denote the number of nonempty vertex subsets inducing a connected graph by \(c\), counting singleton vertices. Then

\[
 \boxed{\quad \#\{\text{distinct whole material components over all candidates}\}
          \ \le\ q+c\ \le\ q+2^\ell-1 .\quad}
\]

For any selection (1), compute its components by the intersection graph of the selected compact connected blocks and all \(P_s\). A material component containing no eligible block is a single \(P_s\). Otherwise let \(J\) consist of its eligible blocks. These induce a connected subgraph in the displayed graph. The material component is exactly their union of closures together with every \(P_s\) touching this union. No further \(P_s\) can join it, since distinct components of \(P\) are disjoint. Thus the same \(J\) describes at most one spatial whole component, even across different selections. For finite \(m\) the last expression is at most \(m+2^\ell-1\). This proves the bound and includes components touching the singular set, those arising entirely at regular walls, and those shielded by other first contacts. In the general multi-sheeted case spatially overlapping chambers can carry different fields, so this graph count requires the stated univalence.
