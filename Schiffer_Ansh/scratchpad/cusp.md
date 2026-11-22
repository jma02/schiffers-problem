# Dirichlet wall contact in every dimension

Fix one incident plane wave, \(k>0\), and two sound-soft \(C^2\) obstacles in \(\mathbb R^N\), \(N\ge2\). Write \(E_i\) for the individual exteriors and \(G\) for the unbounded component of \(E_1\cap E_2\). Equal far fields identify the total fields on \(G\) by Rellich's lemma and unique continuation.

**Contact theorem.** At a common boundary point suppose the exterior normals agree, and in a local graph box the region above both walls lies in \(G\). Then the walls agree on a neighborhood of the point. Every connected boundary component on which such contact occurs is an entire common boundary component. In particular a nested pair with connected boundaries that touch must coincide. The conclusion holds at any \(k>0\).

## Experiment 1. Examine the field at the distance between the walls

Take the contact as zero, the common tangent plane as \(x_N=0\), and local coordinates with the exteriors above \(x_N=f_i(x')\). Then \(f_i(0)=0,\ \nabla f_i(0)=0\). Suppose, after choosing a subsequence and exchanging labels if necessary, there are \(y_j\to0\) with \(h_j=f_2(y_j)-f_1(y_j)>0\). Set \(p_j=(y_j,f_1(y_j))\). The heights \(h_j\) tend to zero.

Use the nontrivial real field \(v=\Re u_1\). If it vanished in an exterior open set it would vanish throughout the connected exterior. Its values on the incident ray at distances \(2\pi n/k\) tend to \(1\). The real function \(U(x,s)=e^{ks}v(x)\), \(s\in\mathbb R\), is harmonic in \(E_1\times\mathbb R\). It has zero Dirichlet data on the physical wall \(\partial D_1\times\mathbb R\). Extend \(U\) by zero across that wall locally.

One quantitative unique-continuation input is used. For the fixed nonzero harmonic function \(U\), there are \(C\ge1\) and \(r_0>0\) such that
\[
\int_{B_{2r}(P)} |U|^2\le C\int_{B_r(P)} |U|^2
\]
for all \(0<r<r_0\) and all \(P\) on the lifted boundary in a sufficiently small patch about \((0,0)\). These are \((N+1)\)-dimensional balls. The theorem is local, assumes homogeneous Dirichlet data on a boundary patch, and has uniform centers there. A \(C^2\) graph is locally \(C^{1,\mathrm{Dini}}\). [Kenig and Zhao, *Expansion of harmonic functions near the boundary of Dini domains*, Remark 2.5, equation (2.8)](https://ems.press/content/serial-article-files/39111?nt=1)

Put \(P_j=(p_j,0)\), scale all lengths by \(h_j\), and define \(V_j(X)=b_jU(P_j+h_jX)\) with \(b_j>0\) chosen so \(\int_{B_1}|V_j|^2=1\). The mass is positive by continuation. For each fixed \(R\ge1\), once \(2Rh_j<r_0\), iteration of the doubling inequality gives
\[
\int_{B_R}|V_j|^2 \le C^{\lceil\log_2 R\rceil}.
\tag{1}
\]
The normalized functions are harmonic on their physical side and have homogeneous trace. Testing with a cutoff squared times \(V_j\) gives the Caccioppoli estimate on the smaller ball, \(\int_{B_R}|\nabla V_j|^2\le C_0 R^{-2}\int_{B_{2R}}|V_j|^2\), also for their zero extensions. Thus a diagonal subsequence converges strongly in \(L^2_{\rm loc}\) and weakly in \(H^1_{\rm loc}\) to a function \(V\) of unit \(L^2(B_1)\) norm.

In the scaled coordinates the height functions of the two lifted graphs are
\[
t_{i,j}(z')=\frac{f_i(y_j+h_j z')-f_1(y_j)}{h_j}.
\]
They are independent of the auxiliary coordinate. On every fixed bounded set they converge uniformly to \(0\) and \(1\), respectively. This follows from \(t_{1,j}(0)=0,\ t_{2,j}(0)=1\) and \(\nabla f_i\to0\) on shrinking neighborhoods of the contact. In particular the upper wall lies strictly above the lower one on each of these rescaled compact patches for all large \(j\). On that upper wall \(v=0\) by trace continuity from the region above both graphs, where the fields agree.

The limit \(V\) vanishes on \(\{X_N<0\}\) and is harmonic on \(\{X_N>0\}\). Its trace on the plane is zero by its full-space \(H^1_{\rm loc}\) regularity. On compact subsets of the positive half-space the \(V_j\) and all their derivatives converge locally uniformly after subselection by interior harmonic estimates. Evaluating on the moving upper wall therefore gives \(V=0\) on all of \(\{X_N=1\}\).

The odd reflection \(H\) of the upper half-space restriction of \(V\) is harmonic on all of \(\mathbb R^{N+1}\) by the Dirichlet reflection principle. Its squared \(L^2\) mass on \(B_R\) is at most twice the right side of (1), so it has polynomial growth in \(L^2\). It is a harmonic polynomial: full-ball interior derivative estimates at any fixed point force every derivative of sufficiently large order to vanish as \(R\to\infty\). Since \(H\) also vanishes on \(X_N=1\), it is odd across that second plane. Indeed \(H(X',X_N)+H(X',2-X_N)\), with \(X'\) denoting all other coordinates here, has zero Cauchy data on the plane and vanishes by analytic uniqueness. Composing the reflections makes \(H\) periodic of period \(2\) in \(X_N\). A polynomial with this period is independent of \(X_N\), and its zero value on \(X_N=0\) makes it identically zero. This contradicts the unit norm of \(V\).

**What worked.** Rescaling by the actual separation produces two parallel limiting planes even when the height vanishes faster than every power of the tangential distance. Boundary doubling, applied only to the fixed obstacle's physical field, rules out a limiting solution with exponential tangential growth. The other field is used only for its zero trace.

**What failed.** A gradient expansion centered at the original contact can degenerate along tangential directions in \(N\ge3\). Two parallel Dirichlet planes alone do admit nonzero harmonic fields, such as \(e^{\pi X_1}\sin(\pi X_N)\). A proof without the growth bound would admit this example.

## Experiment 2. Propagate along an exposed common component

On the connected component \(\Gamma\subset\partial D_1\) of a same-sided exposed contact, let \(S\) consist of points where the boundaries agree locally with the same interior side and the local exterior lies in \(G\). Experiment 1 supplies an open subset of \(S\). The set \(S\) is relatively open. If points of \(S\) approach \(p\in\Gamma\), closedness of \(\partial D_2\) and continuity of both normals give same-sided tangency at \(p\). In a small common graph box at \(p\), the epigraph of the larger height is connected and meets \(G\) through the points already in \(S\). It is wholly in \(G\). Experiment 1 applies at \(p\), making \(S\) relatively closed. Thus \(S=\Gamma\). Compactness and the local agreements make \(\Gamma\) a whole connected component of \(\partial D_2\) as well. For a nested pair, the outside of the larger obstacle is connected, so tangential boundary contacts there are exposed with agreeing normals. When the boundaries are connected, the common compact separating surface with the same bounded side identifies both obstacles.

**What worked.** One exposed patch, and even one exposed same-sided tangency, determines a whole boundary component in arbitrary dimension. **Where it stops.** The argument provides no initial contact for strictly nested boundaries. Identifying a component in a disconnected obstacle can leave other components undetermined.

## Experiment 3. Which dihedral angles can a crossing have?

At an exposed *transverse* crossing of two \(C^2\) Dirichlet walls, the angle between their tangent hyperplanes is a rational multiple of \(\pi\). For a fixed obstacle field in a compact smooth chart, the reduced denominators of all such crossings with any rivals are bounded in terms of its boundary doubling constant. Consequently along a connected set of exposed transverse crossings the unoriented dihedral angle is constant.

At each crossing use the same lifted blowup, now centered at that point with scales tending to zero. The lower wall converges to its tangent plane. The portion of the other wall in the first exterior bordering the common exterior sector converges to a relatively open half of the second tangent plane. As before the limit extends to a nonzero harmonic polynomial \(H\) with squared mass bounded by \(2C^{\lceil\log_2R\rceil}\) on \(B_R\). It vanishes on both planes, the second by analytic continuation on that plane from its relatively open half. The polynomial degree is uniformly bounded by (1), since a nonzero polynomial of degree \(m\) in \(N+1\) variables has squared mass asymptotic to a positive multiple of \(R^{2m+N+1}\).

Reflections in both planes change the sign of \(H\). Their product rotates the normal two-plane through twice their meeting angle. An irrational angle divided by \(\pi\) gives infinitely many distinct reflected copies of the first hyperplane on which \(H\) vanishes. A nonzero polynomial can vanish identically on at most its degree many distinct hyperplanes, by divisibility by their linear factors. If the reduced angle is \(p\pi/q\), the reflections of the two original planes generate \(q\) distinct zero hyperplanes (their normal two-plane lines are at angles \(jp\pi/q\) modulo \(\pi\)). Thus \(q\le\deg H\). Continuity and rationality imply constancy along any connected family of exposed transverse points.

**What worked.** The denominator bound uses the doubling constant of the fixed obstacle field, so it applies across multiple rivals. A smooth transverse intersection whose angle varies along an exposed connected arc distinguishes the two obstacles. **Where it stops.** Rational dihedral angles admit local models: the planar harmonic polynomial \(\Im(x_1+ix_N)^q\) is zero on the corresponding planes. Smooth convex bodies can intersect at constant angle.
