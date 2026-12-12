# Which convex hulls can occur on the one-wave list?

Fix a traveling incident wave and an attainable full complex far field in dimension \(n\ge2\). Use the \(C^{1,\mathrm{Dini}}\) obstacle class with connected exterior from the [finite-list theorem](../finite-list/finite_list.tex#L81). The individual solids may be nonconvex and disconnected.

Let \(C\) be the least compact convex carrier of the scattered germ and \(V\) the resulting total field on \(\mathbb R^n\setminus C\). For each candidate \(D\), put \(P_D=\operatorname{conv}D\). The field \(U_D\) gives a continuation outside \(P_D\), hence \(C\subseteq P_D\) and \(V=U_D\) outside \(P_D\). The existence and nonemptiness of the least carrier are proved in the [convex support section](../finite-list/finite_list.tex#L6131). A cell below is a connected component of \(\{x\notin C:V(x)\ne0\}\). There is one unbounded cell, since \(|V|\) is bounded below outside a sufficiently large ball. All bounded cells lie in that ball.

## Recovering candidate hulls from cells of one field

If a cell \(A\) meets the exterior of \(P_D\), then \(A\subset E_D\) and \(V=U_D\) throughout \(A\). Indeed, follow any path in \(A\) from an exterior point of \(P_D\). On the prefix in the fluid, the two germs agree by continuation. A first hit on \(D\) would give a zero of \(V\) on the path. The same proof works if there is any fluid ball on which the two germs agree and which meets \(A\).

Consequently every cell meeting \(\operatorname{int}D\) lies in \(P_D\). For every candidate one has both identities
\[
 P_D=\overline{\operatorname{conv}}\left(C\cup
    \bigcup_{A\cap\operatorname{int}D\ne\varnothing}\overline A\right)
 =\overline{\operatorname{conv}}\left(C\cup
    \bigcup_{\overline A\subseteq P_D}\overline A\right).
\]
For the reverse inclusion in the first identity, every point of \(D\setminus C\) is a limit of points of its interior outside \(C\) where \(V\ne0\), by regular closedness and analyticity. The extra cells in the second identity are already contained in \(P_D\). Neither identity requires \(C\subseteq D\).

One can enlarge the common lower bound on these hulls. Mark any collection of bounded cells on which equality with the native field throughout the cell, in physical fluid throughout the cell, is impossible for every candidate. For example, one can mark a bounded cell on which \(|V|\) is unbounded. Each native total is continuous and locally bounded up to the wall. The same test works for unbounded \(|\nabla V|\) under the boundary gradient estimate of the admissible class. Put
\[
 C_0=\overline{\operatorname{conv}}\left(C\cup
                \bigcup_{A\ {\rm marked}}\overline A\right).
\]
The first-hit argument gives \(C_0\subseteq P_D\) for every \(D\). One can always take \(C_0=C\). In the first hull identity one may replace \(C\) by \(C_0\) and use just the unmarked cells meeting the material interior. Call the unmarked bounded cells not contained in \(C_0\) the remaining cells.

## Directional bounds for the entire list

Write \(h_K(e)=\sup_{x\in K}e\cdot x\). Fix a direction \(e\). If \(h_D(e)>h_{C_0}(e)\), choose a support point \(p\in D\) in that direction. In a small ball about \(p\) disjoint from \(C\), interior nonzeros of \(V\) approach \(p\). The nonzero set of an analytic function pair has locally finitely many components in a small ball (local semianalytic finiteness). Thus one remaining cell \(A\) meets the material interior and has \(p\in\overline A\). In particular \(h_A(e)=h_D(e)\).

Every maximizer on \(\overline A\) is a wall point of this same \(D\). Indeed, if a maximizer \(q\) lay in fluid, a small fluid ball about \(q\) would miss \(C\) and meet the strict supporting half-space. It would give \(V=U_D\) on that ball and hence throughout \(A\) in native fluid, contrary to \(A\cap\operatorname{int}D\ne\varnothing\). All candidates using this same cell in direction \(e\) therefore contain a common whole material component. Choose one maximizer \(q\) of the cell. Their walls all have outward normal \(e\) there and their local common fluid is exposed to the same upper half-space. The [same-normal contact argument](../finite-list/finite_list.tex#L2432) and [propagation lemma](../finite-list/finite_list.tex#L374) identify the component even when both measured gradients vanish at \(q\).

The candidates at height exactly \(h_{C_0}(e)\) likewise have a common whole component whenever that group is nonempty. If the height equals \(h_C(e)\), the exterior half-space has a nonextendible point on its boundary plane, which every such candidate owns, by the [terminal support-plane argument](../finite-list/finite_list.tex#L6176). If \(h_{C_0}(e)>h_C(e)\), that height is attained by a marked cell. To see this, restrict attention to the common enclosing ball and to the closed slab above the midpoint of the two heights. This region is compact and misses \(C\). Finitely many local analytic charts with finitely many local nonzero components show that only finitely many cells can meet it. Take any maximizer of one of the marked cells that attains the top height. The fluid-ball argument would make the entire cell native, which its mark forbids. Thus every candidate at this height has a wall there, with the same normal.

Let \(\tau\) be the smallest number of distinct whole material components needed to include some component of every candidate. For every direction \(e\),
\[
 \tau\le 1+\#\{A\ \text{remaining}: h_A(e)>h_{C_0}(e)\}.
\]
For a connected sublist \(\tau\) equals its length when computed for that sublist. If there are \(m\) remaining cells, there are at most \(m+1\) connected candidates. The same estimates apply to any subfamily with pairwise disjoint component lists.

There is a finite version even when cells accumulate at \(C\). For some \(\delta>0\) the same inequality, simultaneously in every direction, holds with \(h_A(e)>h_{C_0}(e)+\delta\). At a fixed direction its zero-gap candidates have a common component. Finiteness of the candidate family and continuity of the finitely many heights give a neighborhood and a positive gap for every candidate outside that group. If the group is empty, all candidates have positive gap there. A finite cover of the sphere gives a common \(\delta\). Only finitely many bounded cells approach within the counting range for any direction at that margin, by the same local finiteness argument on the compact region at distance at least \(\delta\) from \(C_0\). The proof gives existence of a sufficient margin and supplies no numerical value for it from the datum.

## A single remaining cell and equal hulls

If there is one remaining cell \(A\) and \(C_0\not\subseteq\operatorname{conv}\overline A\), strict separation gives a direction \(e\) with \(h_A(e)<h_{C_0}(e)\). Every candidate has height \(h_{C_0}(e)\). The preceding proof forces **one common whole component in every candidate**, including disconnected ones. More generally it suffices that all remaining cells have height at most \(h_{C_0}(e)\) in the same direction. If a verified candidate \(D\) is connected, every candidate then contains \(D\) as a whole component. The full list consists of the admissible unions of \(D\) with detached solids in \(E_D\) on whose boundaries \(U_D=0\). Restriction of the physical field proves sufficiency. For necessity the field of any such superset agrees with \(U_D\) throughout its connected exterior. In particular the connected realization is unique. The existence of a detached zero wall is a further question.

There is a second test if several combinatorially possible hulls remain. The support functions of two distinct connected candidates agree on a set of spherical measure zero. Indeed support functions are Lipschitz. At almost every direction of equality both tangential derivatives exist and agree, by differentiability and the density theorem. Each body's supporting point there is unique and equals \(h(e)e+\nabla_S h(e)\), by differentiation of the support function. This point belongs to each original compact solid, so the same-normal argument gives a common component. Thus two candidate hulls whose support functions agree on a set of positive measure can coexist only for arrays sharing a whole component. For a finite cell dictionary, form the convex hulls of \(C_0\) and all subsets of remaining cell closures, identifying duplicate hulls. Join two hulls whenever their supports agree on a positive-measure set. The maximum independent-set size bounds the connected list, since each hull can itself represent at most one connected candidate. This combines information from different directions.

Finally, candidates with the identical hull \(P\) share every component of a representative which meets the closure of the exposed points of \(P\). An exposed point is itself a point of every candidate maximizing the same linear functional, with common outward normal. For a point in their closure approximate by exposed points and use the finite, separated material components of the representative. The union of the resulting common components already has convex hull \(P\), since in almost every direction the support point of \(P\) is exposed, and support functions are continuous. Components hidden behind this set may still differ.

## Where two candidates must differ in every direction

Let \(D_1,D_2\) be two candidates with no shared whole material component. Their solids may intersect. Let \(I_i\) be the remaining cells meeting \(\operatorname{int}D_i\), and write
\[
 Q=\overline{\operatorname{conv}}\left(C_0\cup\bigcup_{A\in I_1\cap I_2}\bar A\right),
 \qquad P=\operatorname{conv}(D_1\cup D_2).
\]
There exists \(\epsilon>0\) with \(Q+\epsilon\overline B_1\subset P\). Moreover \(P\) is exactly the convex hull of closures of **finitely many cells**, each meeting one candidate's material interior and lying wholly in a bounded native chamber of the other, with \(V\) equal to the other's field there.

Indeed, at any direction with \(h_P=h_Q\) both candidates have this same height. If the height is \(h_{C_0}\), terminal ownership forces a common component. At larger height local finiteness gives a maximizing shared cell meeting both interiors. Every maximizer of its closure gives a common component by the fluid-ball argument. Both possibilities are excluded. The positive continuous difference \(h_P-h_Q\) thus has a positive minimum \(\epsilon\), which gives the inclusion by the supporting half-spaces.

For any \(e\), choose \(D_i\) attaining \(h_P(e)\), a support point \(p\in D_i\), and a cell \(A\in I_i\) as above with \(p\in\bar A\). The other candidate \(D_j\) misses \(p\), since otherwise the common supporting half-space and normal would identify a component. A fluid ball there meets the strict supporting half-space of \(P\), so \(A\) is fluid and native throughout for \(D_j\). It lies in a bounded native chamber of \(D_j\), since the common unbounded native chamber avoids \(D_i\). Only finitely many bounded cells can supply any such maximum, since each reaches distance at least \(\epsilon\) from \(C_0\). All chosen cells are contained in \(P\), and together their closures reach its support height in every direction. This proves the convex hull identity.

In particular, with a single remaining cell \(A\), two distinct connected candidates would require \(\operatorname{conv}\bar A\) to contain a positive-radius neighborhood of \(C_0\). Even tangency of their supporting planes rules out that ambiguity. The enclosing cells in the two-candidate statement depend on the candidates, while the complete collection of remaining cells and \(C_0\) are defined on the measured branch.

The earlier [convex generator construction](../Schiffer_Ansh/scratchpad/convex-fiber-from-data.md) tests physical exteriors when the carrier lies in the material. The hull identities here apply to every admissible realization. An obstruction to using them alone for unconditional uniqueness is a remaining cell whose convex hull strictly surrounds the entire common lower bound. In that configuration the directional test need not force a common component.
