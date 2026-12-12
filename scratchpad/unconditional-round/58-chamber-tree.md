# What equality in the fixed-reference connected-list bound forces

Fix any verified obstacle \(K\) and its physical field for the prescribed plane wave. The extended manuscript already proves that at most \(b(K)\) connected matching obstacles extend outside \(K\). It proves this for each reference separately, even a disconnected one. Here we characterize exactly how those rivals must divide the chambers if their number reaches the bound. The conclusion uses the field only in the physical exterior of \(K\). [Reference-marks theorem and directed cut inequality](../../finite-list/finite_list.tex#L7341)

Write \(G\) for the finite graph of the nonzero chambers in \(E_K\). Its root \(o\) is the unbounded chamber. Distinct chambers are neighbors when they lie on opposite sides of a regular open interface of joint zeros. For a connected rival \(D\not\subset K\), write \(I_D\) for the chambers lying in the **unbounded joint exterior** of \(K,D\), and \(O_D\) for the other vertices. In particular, \(O_D\) can include chambers in a trapped fluid pocket. The set \(I_D\) contains \(o\) and is connected. Indeed, a path in the open unbounded joint exterior can be perturbed there to join chamber points using only crossings of regular interfaces, by the same transverse-path argument that constructs \(G\). Each chamber it visits lies wholly in that exterior.

## The cost of two entrances

Let \(m\) count the connected rivals extending outside \(K\). For any one of them let \(s_D\) count the **distinct omitted chambers adjacent to \(I_D\)**. Then
\[
                    m\le b(K)-(s_D-1).
\]
To see this, span \(I_D\) by a tree, attach each of its \(s_D\) outside neighbors by one edge, and extend the resulting tree to a spanning tree of \(G\). Root it at \(o\). At least \(s_D\) distinct edges lead from \(I_D\) to \(O_D\). Every other rival needs at least one outgoing edge in this same tree. Two distinct connected rivals cannot use the same directed edge, by the directed cut inequality in the manuscript. The tree has \(b(K)\) edges.

## If the bound is attained

Suppose \(m=b(K)\). Each rival then has just one outside neighbor \(v\) of \(I_D\). It follows that \(I_D\) is exactly the connected component of \(o\) in \(G-\{v\}\). Indeed any path escaping \(I_D\) first leaves at \(v\), whereas all of \(I_D\) is reached without visiting \(v\). In any fixed rooted spanning tree the parent of \(v\) is in \(I_D\), since the path to that parent avoids \(v\). Two rivals assigned the same \(v\) would use that same directed edge, which is impossible. Thus **each bounded chamber labels exactly one connected rival**, and its label determines its entire unbounded joint exterior with \(K\). This last assertion follows because the exterior is regular open and the union of its nonzero chambers is dense in it.

There is a further geometric restriction. The omitted sets for two rivals are nested or disjoint. For the rival labeled by \(v\), its omitted set consists of the vertices \(x\) such that every path from \(o\) to \(x\) goes through \(v\), including \(v\) itself. If the sets for \(v,w\) share \(x\), choose a simple path to \(x\) and suppose \(v\) comes before \(w\) on it. Every path to \(w\) must visit \(v\), since otherwise appending the suffix from \(w\) to \(x\) would avoid \(v\). Every vertex in the omitted set of \(w\) is therefore also in the omitted set of \(v\).

Equivalently, take the filled unions \(J_D=\mathbb R^n\setminus G_{K,D}\), where \(G_{K,D}\) is the unbounded joint exterior. For each pair either one filled union contains the other, or their interiors have no common point outside \(K\). For nested omitted sets this follows from the reverse inclusion of the joint exteriors. For disjoint omitted sets an open intersection of the extra material in \(E_K\) would contain a nonzero point of \(U_K\) and hence a chamber omitted by both. Thus two nonnested filled unions with overlapping **interiors outside the reference** force a strict loss of at least one from the connected-rival bound.

## Distance to uniqueness

Every finite connected rooted graph realizes the equality configuration *at the level of these cut tests*. For each nonroot vertex \(v\), take the root component of \(G-\{v\}\) as a formal included set. In every rooted spanning tree, its only outgoing edge is the edge entering \(v\). No other vertex uses that edge. An exhaustive check over the 771 connected labeled graphs on two through five vertices, with root fixed at vertex zero, confirmed both the nesting-or-disjointness property and this single-edge property on all 8,135 spanning trees. Thus a stronger upper bound for all obstacles requires information beyond this graph and its disjoint directed cuts. In particular, with one bounded chamber the model still allows one rival. Whether even one of the formal omitted sets can be realized by a distinct smooth obstacle with the prescribed plane wave is the missing physical step.
