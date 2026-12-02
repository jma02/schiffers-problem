# Two accessible rival contacts on the same translated polygon

At a native radius \(kR\le2.27\), an unequal planar rival would have two distinct supporting wall points accessible from infinity outside the native disk, with different normals from the fixed list of faces of the [two-mode polygon](204-face-cones.md). The supporting line at each of these points has distance greater than \(2.28/k\) from the native center, and the points can be chosen more than \(1/(64k)\) apart. Both points must satisfy the pressure, tangent and curvature conditions of the **same measured wave**. Their geometry is linked: the two faces support one translated and dilated copy of the polygon, and their normals belong to a set of at most three whose positive weighted sum is zero. This localizes a joint contact test even when different points and different curvatures are allowed.

## Why the contacts occur together

Take \(k=1\), a centered native enclosure and an unequal rival \(K\). Let \(P=\{x:v_i\cdot x\le b_i\}\) be the closed polygon used at radius 2.195, with at most two Dirichlet eigenvalues through one. Write \(A=2.28,\ d=1/64\), and let \(h_K(v)=\max_{x\in K}v\cdot x\). The calculation below supplies a common convex guard \(Q\) for all rivals and proves
\[
 \text{for every }x\in Q,\quad
       \overline B_A(0)\cup\overline B_d(x)
                       \subset P+t\quad\text{for some }t\in\mathbb R^2.       \tag{1}
\]
A translation may depend on the point. An unequal rival and the native disk cannot both fit in a *single* translate of \(P\). Otherwise a bounded discrepancy in its interior would supply three Dirichlet trial modes through one. The connected exterior of this convex polygon belongs to the common exterior of the candidates. [Discrepancy and domain comparison](197-radius.md)

Set \(H_i=\max(A|v_i|,h_K(v_i))\). Minimize over translations \(t\) the scale
\[
 s(t)=\max_i (H_i-v_i\cdot t)/b_i .
\]
The normals positively span the plane, so this continuous function tends to infinity as \(|t|\to\infty\). Its minimum \(s_*\) exceeds one by the preceding discrepancy argument. At a minimizing \(t_*\), zero is in the convex hull of the active slopes \(-v_i/b_i\). Otherwise strict separation gives a direction along which every active affine function decreases, and all the inactive ones remain below the old maximum for a small displacement. In the plane at most three of these slopes suffice: a convex polygon triangulates, including the case where zero lies on an edge. Thus there are two or three active indices \(I\) and positive \(\alpha_i\) such that
\[
 \sum_{i\in I}\alpha_i v_i=0,\qquad
 \sum_{i\in I}\alpha_i b_i=1,\qquad
 \sum_{i\in I}\alpha_i H_i=s_*>1 .
\]

For each \(i\in I\) with \(H_i>A|v_i|\), select a maximizing point \(x_i\in K\). Their diameter must exceed \(d\). Indeed, if those points all lay in a ball of radius \(d\) about one of them, (1) would give a common translation enclosing that ball and the enlarged native disk. This translate would realize \(H_i\le b_i+v_i\cdot t\) for every index in \(I\), contradicting the displayed sum. If no strict index exists, any translation in (1) already gives the same contradiction. In particular at least two distinct strict indices give the separated points claimed above. Their lines strictly separate the enlarged disk from the exterior supporting half-planes. The rival is inside \(t_*+s_*P\), with the chosen points on its respective faces. At each point its outward side is accessible from infinity, so the native total field satisfies the usual support equations \(U=U_\tau=0,\ U_{\tau\tau}=s_i U_{v_i}\) for some \(s_i\ge0\). No equality between the curvatures is used. [Contact proof](172-walls.md)

## An exact placement check

Start with all the coarse supports already proved through \(a=2.27\), called \(\mathrm{OUTER}\) in the [face-cone verifier](204-face-cones.py). Intersect them with \(x+|y|\le37/4\). The direct interval support test for \(x+y\le37/4\) closes at depth seven on 2,503 polar boxes including the earlier refinement levels. Reflection in the incidence axis gives the lower support. The resulting convex guard has twelve vertices.

At a vertex \(q\), a sufficient linear system for the translation is
\[
       -v_i\cdot t\le b_i-\max(A|v_i|,\ v_i\cdot q+d|v_i|),\quad\text{all }i .
\]
We replace the norms by rational upper bounds. The exact half-plane intersections certify a strictly feasible rational translation at every vertex. For an arbitrary \(x\in Q\), take a convex combination of the vertices giving \(x\) and the same combination of their translations. Each translate contains the required fixed disk, and convexity gives the translated ball around \(x\) as well. This proves (1). The [verifier](215-balanced-contacts.py) also replays the spectral count on \(P\).

The unresolved last-pair problem here is to rule out the simultaneous contact equations with one physical wave at the locations allowed by these balanced face sets. Satisfying the two sets of equations individually is insufficient for constructing a rival. This necessary condition at 2.27 does not establish uniqueness to that radius.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/215-balanced-contacts.py
~~~
