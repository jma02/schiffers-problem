# At most \(r-1\) connected candidates can cut a nested shell in any dimension

Fix the full complex far field of a prescribed traveling plane wave at \(k>0\) in \(\mathbb R^n\), \(n\ge2\). Let \(K\Subset D^\circ\) be connected matching compact \(C^2\) sound-soft solids with connected exteriors and connected shell \(C=D^\circ\setminus K\). Write \(U\) for the total field outside \(K\), \(r\) for the number of components of \(C\cap\{U\ne0\}\), and \(N\) for the number of Dirichlet eigenvalues of \(C\) strictly below \(k^2\), including multiplicity. The number \(L\) of connected matching candidates \(S\) with connected exterior such that \(S\not\subset K\) and \(D\not\subset S\) satisfies
\[
                       L\le r-1\le \left\lfloor (N-1)/3\right\rfloor .
\]
The candidates may cross both endpoint walls and may be nonconvex. In particular \(4\le N\le6\) permits at most one such candidate. The earlier count gave \(2(r-1)\) by assigning one candidate to each oriented tree edge. We prove that candidates can always be assigned **distinct unoriented edges**, even when two candidates claim the same edge. In the plane the stronger individual conclusion holds that each edge has at most one claimant. [Shell-tree construction and the estimate \(3r-2\le N\)](finite-list-across-a-nested-shell.md)

## Propagating both candidate walls in the exterior of the inner solid

Take a spanning tree on the \(r\) shell chambers with one regular interface patch per edge. For each cut candidate \(S\), the unbounded joint exterior \(G_S\) of \(K\) and \(S\) contains some chambers and misses others. On a tree edge between the two assignments, its marked patch lies in \(\partial S\), and the chamber in \(G_S\) gives the exterior side. Two connected candidates using the same orientation coincide by the same-side contact theorem. Suppose that distinct \(S_+\) and \(S_-\) use opposite orientations. Denote the marked patch by \(V\). Each native exterior total equals \(U\) on its own side of \(V\).

Put \(M=S^n\setminus K\). Let \(\Sigma\) be the connected component through \(V\) of \(\partial S_+\cap M\). Then
\[
                  \Sigma\subset\partial S_- .
\]
Indeed the points where the two wall germs coincide with opposite exterior sides, and where each exterior total locally equals \(U\) on its own side, form an open subset of \(\Sigma\) containing \(V\). To see that it is closed in \(\Sigma\), take a limit point. Both walls pass through it with the same tangent plane and opposite normals by continuity. Choose a graph cylinder avoiding \(K\). The exterior half-cylinder for each individual graph is connected and contains an open piece of the preceding agreement with \(U\). Unique continuation therefore identifies each native exterior total with \(U\) throughout its own half-cylinder. In particular the same Helmholtz solution, defined on the full cylinder, vanishes on both graphs. The Dirichlet contact lemma for tangent graphs identifies their germs. Here one may use the same graphical side for both graphs since \(U\) itself solves the equation across them. The limit point has the asserted field agreements and orientations. Connectedness of \(\Sigma\) proves the inclusion. [Moving-center Dirichlet contact lemma](../Schiffer_Ansh/scratchpad/contact-audit.md)

The manifold \(\Sigma\) is a two-sided properly embedded hypersurface without boundary in \(M\). In detail, \(\partial S_+\cap M\) is a closed embedded hypersurface of \(M\), and each of its components is both open and closed relative to it. Limits on \(\partial K\) lie outside \(M\). The point at infinity has a neighborhood disjoint from both bounded candidates.

## Assigning distinct edges even when an edge has two claimants

Take any finite family of \(L\) distinct cut candidates. For each shell chamber \(A\), put \(\chi_S(A)=1\) if \(A\subset G_S\) and \(0\) otherwise. A candidate claims a tree edge precisely when its values at the endpoints differ. Form a multigraph with one vertex per candidate and one auxiliary vertex \(*\). For each shell-tree edge with a single claimant, join that claimant to \(*\). For an edge with two claimants, join them to one another. These exhaust the used edges by same-side contact. We show that the multigraph is connected.

Suppose it has a component \(\mathcal A\) missing \(*\). For every shell-tree edge claimed by a member of \(\mathcal A\), its opposite claimant also belongs to \(\mathcal A\). Therefore the integer \(\sum_{S\in\mathcal A}\chi_S(A)\) is equal at the endpoints of every tree edge, and so is constant on the shell chambers. Regard \(G_S\) as an open subset of \(M\) by adjoining infinity. The function \(h=\sum_{S\in\mathcal A}\mathbf1_{G_S}\) equals that constant almost everywhere in \(C\), since the nontrivial analytic field \(U\) has a zero set of Lebesgue measure zero.

The frontier \(\partial_M G_S\) is a union of whole connected components of \(\partial S\cap M\). Indeed a frontier point belongs to \(\partial S\), and in a graph cylinder avoiding \(K\), its connected exterior side lies in \(G_S\) while its material side misses \(G_S\). Thus the frontier is both relatively open and relatively closed in \(\partial S\cap M\). Call its components exposed. **Every exposed component meets \(C\).** A component missing \(C\) stays outside \(D^\circ\), a positive distance from \(K\). It is then closed in \(\partial S\) and open there as a component of the open submanifold \(\partial S\cap M\). The wall \(\partial S\) is connected because both the smooth solid and its exterior are connected. Such a component would therefore equal the whole wall, contradicting the marked patch that \(S\) claims in \(C\).

Fix an exposed component \(\Sigma\) of a member \(S\in\mathcal A\) and a nonempty open wall patch in \(\Sigma\cap C\). Each point of the patch belongs to some \(\partial_M G_T\) for \(T\in\mathcal A\setminus\{S\}\). Otherwise the other finitely many indicators would all be constant in a small ball about that point, while \(\mathbf1_{G_S}\) changes by one across the wall there. This contradicts the almost-everywhere constancy of \(h\) in \(C\). These other frontiers are closed in \(M\). A finite closed cover of a wall patch has a member containing a nonempty relatively open subpatch. On such a subpatch both candidates are exposed, so their native fields agree with \(U\) on their respective exterior sides. Same-side contact would identify \(S=T\). The opposite-side continuation proved above consequently identifies their entire components in \(M\), with the exterior sides interchanged. The partner is unique, since any two partners on the opposite side would coincide by same-side contact. This pairs every exposed component of the family \(\mathcal A\).

Now \(H=\bigcap_{S\in\mathcal A}G_S\) is open in \(M\) and contains a neighborhood of infinity. A point of \(\partial_M H\) must lie on some \(\partial_M G_S\), since the family is finite. At that point the opposite partner has the same wall germ and the two joint exteriors occupy opposite open half-cylinders. Their intersection misses a whole neighborhood of the point, contradicting membership in \(\overline H\). Thus \(H\) is also closed in the connected \(M\), so \(H=M\). Yet any \(S\in\mathcal A\) misses a whole nonempty shell chamber. This excludes the proposed graph component.

A spanning tree of the resulting connected multigraph, rooted at \(*\), assigns to each candidate the shell-tree edge corresponding to its edge toward its parent. These \(L\) edges are distinct among the \(r-1\) available. The bound applies to every finite subfamily and hence to all cut candidates. The same proof gives linear independence over \(\mathbb R\) of the candidate columns of chamber differences on the shell tree. In a linear relation a singly claimed edge forces its claimant's coefficient to zero, and each opposite pair has equal coefficients. Every candidate connects to \(*\).

## The two access paths give an odd intersection

Choose nearby points on opposite sides of \(V\), one in \(G_{S_+}\) and the other in \(G_{S_-}\). Each is connected to the same far basepoint by a path in its respective joint exterior. Both paths avoid \(\Sigma\), since it belongs to both candidate walls. Connect their near endpoints by a short transverse segment crossing \(V\) once within the marked chart. The resulting loop in \(M\) has mod-two intersection number one with \(\Sigma\).

Parity of intersection with a closed properly embedded hypersurface defines a class in \(H^1(M;\mathbb F_2)\). For example, a transverse two-chain bounding the loop would intersect the hypersurface in a compact mod-two one-chain whose boundary consists of the intersection points of the loop. That boundary has even cardinality. Thus opposite assignments force a nonzero class of the loop in \(H_1(M;\mathbb F_2)\).

Alexander duality identifies this group with \(\widetilde H^{\,n-2}(K;\mathbb F_2)\). In dimension two it vanishes by connectedness of \(K\). Consequently at most one candidate uses each unoriented tree edge under the stated hypotheses, proving the count. Compactifying the exterior is important in the plane. The uncompactified exterior of a disk has a loop around the disk, while its compactification by the far point has trivial first homology. [Hatcher, *Algebraic Topology*, §3.3, Alexander duality](https://pi.math.cornell.edu/~Hatcher/AT/ATch3.pdf)

Even when \(H_1(M;\mathbb F_2)\) is nonzero, an edge with opposite assignments requires \(\partial S_+\cap M\) and \(\partial S_-\cap M\) each to have at least two components. For either candidate a closed transverse loop has even total intersection with its entire wall, since the wall bounds the solid. The single intersection with \(\Sigma\) forces another wall component in \(M\) to be crossed. One may perturb the access paths away from \(V\) for transversality, keeping them disjoint from the closed \(\Sigma\). The common patch forms a whole component for each candidate by repeating the propagation with their roles interchanged. In particular the \(r-1\) bound holds within any subfamily in which every candidate has connected wall outside \(K\).

This argument counts candidates accompanying a strictly nested matching pair. When the list consists of the two endpoints, every tree edge can be unused, including when \(k^2\) is the first double shell eigenvalue.

## A bound for each individual candidate without a nested pair

In any dimension, fix just one matching candidate \(K\) with connected exterior, allowing any finite number of its material components. Let \(b(K)\) be the number of bounded components of \(\{U_K\ne0\}\) in \(E_K\). Then
\[
       \#\{S\text{ connected matching solid}: S\not\subset K\}\ \le\ b(K).
\]
The rooted-tree argument already proves this for connected \(K\). It extends to disconnected \(K\) because chamber adjacency uses connectedness of \(E_K\), and \(S\not\subset K\) still gives an open material ball outside \(K\). The root at infinity and a chamber meeting this ball have opposite assignments. Propagation on their first separating edge uses connectedness of the rival wall. [Earlier individual bound and pair sum](all-frequency-list-of-enclosing-obstacles.md) · [Full-exterior chamber adjacency](finite-list-chamber-regularity-review.md)

For \(L\) distinct connected candidates \(K_i\), let \(I\) be the number of unordered pairs incomparable under inclusion. Summing the preceding inequality gives
\[
                    \sum_{i=1}^L b(K_i)\ \ge\ \binom L2+I .
\]
Every strictly nested pair contributes one ordered noncontainment and every incomparable pair contributes two. In particular an antichain of \(L\) candidates requires at least \(L-1\) bounded native chambers for *every* candidate. For a list sorted by increasing volume one has \(b(K_i)\ge L-i\) in that specified order, since a later distinct regular closed solid cannot be contained in an earlier one of smaller or equal volume. Equal volume makes the entire list an antichain. The individual enclosure-fluid counts or measured boundary-form bounds may replace each \(b(K_i)\) by its certified upper bound. [Candidate-specific spectral estimates and earlier decision-tree ordering](finite-list-two-counts.md)

## Which part of the inner wall can support an edge with opposite assignments?

Let \(Z_K=\{p\in\partial K:\partial_\nu U_K(p)=0\}\), where \(\nu\) points into the exterior. If two distinct candidates use opposite orientations on the same edge, their shared wall component \(\Sigma\) has a compact limit set \(F=\overline\Sigma^{\,S^n}\cap K\) satisfying
\[
 F\subset Z_K\cap\partial S_+\cap\partial S_- ,\qquad
 \widetilde H^{n-2}(K;\mathbb F_2)\longrightarrow
 \widetilde{\check H}^{n-2}(F;\mathbb F_2)
 \quad\text{is nonzero}.
\]
Indeed \(U_K=0\) on \(\Sigma\). At any \(p\in\partial K\) with nonzero complex normal derivative, a real phase of \(U_K\) has strictly positive normal derivative throughout a small exterior collar after rotating its phase. Integrating outward from its zero trace shows that the collar contains no exterior zeros. Thus \(F\subset Z_K\), and closedness of both candidate walls gives the other inclusions.

The only limit points of \(\Sigma\) outside \(\Sigma\) belong to \(F\). Consequently \(\Sigma\) is still a closed properly embedded hypersurface in \(S^n\setminus F\), where the same access loop crosses it once. The inclusion \(S^n\setminus K\hookrightarrow S^n\setminus F\) sends that loop to a nonzero first homology class. Natural Alexander duality identifies this map with the displayed restriction from \(K\) to \(F\). Čech cohomology allows an arbitrary compact \(F\), and it agrees with singular cohomology on the smooth solid \(K\). [Hatcher, *Algebraic Topology*, §3.3, Corollary 3.45 and its compact-set extension](https://pi.math.cornell.edu/~Hatcher/AT/ATch3.pdf#page=71)

Since restriction factors through \(Z_K\), a zero restriction from \(K\) to \(Z_K\) excludes opposite assignments on **every** shell edge. For a three-dimensional handlebody of any genus this applies, for example, if the boundary normal derivative has only finitely many zeros, or if \(Z_K\) lies in a contractible subset of \(K\). If \(Z_K\) is a finite union forming a graph, the exact test is that all its cycles represent zero in \(H_1(K;\mathbb F_2)\). In dimensions \(n\ge4\) every solid formed from a ball by attaching only one-handles already satisfies \(\widetilde H^{n-2}(K;\mathbb F_2)=0\), since it retracts to a graph.
