# Three real fluxes for a double resonance, and an arbitrary-multiplicity extension

Let \(K\Subset D^\circ\) be two nested sound-soft solids with connected exteriors and connected shell \(\Omega=D^\circ\setminus K\) in \(\mathbb R^n,\ n\ge2\). Assume \(C^2\) boundaries. At the prescribed \(k>0\) let \(E\) be the real Dirichlet eigenspace at \(k^2\) of the shell and let \(m=\dim E\). All tests below use only this fixed shell. No incident direction enters them.

**For an exact doublet in the plane it suffices that the three real symmetric forms below are independent** on \(E\):
\[
   b(\partial_1 f,g),\qquad b(\partial_2 f,g),\qquad
   b(\partial_1^3 f,g),\quad
   b(u,v)=\int_\Sigma(u\partial_\nu v-v\partial_\nu u)\,dS .
   \tag{1}
\]
Here \(\Sigma\) is any interior separating surface enclosing \(K\) with normal pointing out. In \(n\ge3\) one can use just \(\partial_1,\partial_2,\partial_3\). On an open dense subset of **each** exact doublet stratum the indicated tests pass. The topology is \(C^2\) on both embeddings, or smooth for smooth pairs. The triple of first derivatives recovers the three-dimensional [force obstruction](../scratchpad/nested-translation-and-torque-pencil.md). The cubic derivative makes a three-form test possible already in the plane. Its nonvanishing is simpler than the [five-row resultant](native-shell-spectral-test.md).

## The common-phase constraint on an unchanged shell

For any finite family of real constant-coefficient operators \(P\) containing only odd derivative orders form \(T_P(f,g)=b(P f,g)\). The forms are real symmetric by transfer of derivatives across the flux. If a single traveling incident plane gives equal complex data, the total field \(U=I+w\) for \(K\) belongs in the shell to \(E_\mathbb C\), by Rellich and continuation. The two real components are independent since otherwise a constant real phase relation would hold throughout the exterior, impossible along the incident ray. Thus \(m\ge2\). For \(I=e^{ikd\cdot x}\),
\[
                 T_P(U,U)=2 P(ikd)\,b(I,w).
\]
Indeed the two outgoing fields \(Pw,w\) have zero bilinear flux at infinity and \(P I=P(ikd)I\). The number \(P(ikd)\) is purely imaginary for **every** such real \(P\). Rotate \(U\) by one constant phase to make all these diagonal values real at once, including when \(b(I,w)=0\). Its new real and imaginary parts \(u,v\) are independent and satisfy
\[
                      T_P(u,v)=0\qquad\text{for every }P.          \tag{2}
\]
Consequently a sufficient test for all-direction separation is that the common annihilator in \(\operatorname{Sym}^2 E\) contain no rank-two indefinite tensor. Indeed the nonzero tensors \(u\odot v\) for independent \(u,v\) are exactly those tensors, by factoring a difference of two squares. Full span of the forms suffices. For \(m=2\) this proves (1).

There is a stronger finite check when the annihilator is nontrivial. In a real basis form the \(m\)-column matrix with rows \((T_P x)^T\), with \(x\) an unknown real unit vector. If it has rank \(m\) for every \(x\), separation follows immediately. It suffices that every nullspace be contained in the span of the corresponding \(x\). Tests for these conditions are real polynomial tests of finite dimension. All statements so far apply at every multiplicity and in every dimension.

## Every regular planar or odd-dimensional multiplicity stratum

Say a fixed-frequency multiplicity-\(m\) point is regular if, in some (equivalently any) real basis \(f=(f_i)\), the functions \(q_i q_j\), \(i\le j\), on the union of the walls are independent, where \(q=\partial_\nu f\) for the shell-outward normal. This means the derivative of the local symmetric cluster matrix is onto. For \(m=2\) it always holds by Cauchy uniqueness and the conormal ratio argument. At higher multiplicity this is an explicit assumption. On the regular locus the constraint has codimension \(m(m+1)/2\) by the same cluster argument as for doublets.

Assume \(m\ge2\), since the independent phases already exclude smaller eigenspaces. In the plane and in every odd dimension \(n\ge3\), take \(2m-1\) real forms, from the real and imaginary coefficient parts of
\[
                  (\partial_1+i\partial_2)^p,\qquad
                  p=1,3,\ldots,2m-1
\]
omitting the last imaginary part. **On a relatively open dense subset of the regular exact multiplicity-\(m\) locus these forms have no nonzero common real tensor of rank at most two in their annihilator.** Hence every one of these pairs is distinguished by any prescribed plane. In even dimensions \(n\ge4\) the doublet assertion above still applies without any additional condition.

First, on a space of unconstrained real symmetric matrices the asserted avoidance is open dense. On the unit sphere in \(\operatorname{Sym}^2\mathbb R^m\), the real tensors of rank at most two have dimension at most \(2m-2\), by choosing a supporting two-plane and a unit symmetric two-by-two matrix there. For each such tensor orthogonality cuts one independent scalar per matrix. With \(2m-1\) matrices, projection of this compactly parametrized incidence has empty interior by the dimension bound (use bounded matrix boxes and smooth charts of the plane bundle). It is closed by compactness of the tensor set. For \(m=2\) this says exactly that the matrices span. In the plane \(\Re(\partial_1+i\partial_2)^3=4\partial_1^3+3k^2\partial_1\) on Helmholtz solutions, so the span agrees with (1).

It remains to verify dense submersion of the matrix evaluations when the domain and the real basis vary, extending the [two-mode proof](odd-flux-submersion.md). Here are all the changes.

1. Use \(m(m+1)/2\) correcting directions for the cluster matrix. At each test point of a wall the corrections can be supported away from a sufficiently small neighborhood of the point. Indeed the quadratic products remain independent after removal of one point by continuity, and finitely many evaluation points witness that independence. Corrections may lie on **either** wall. Their contributions to the trace and its derivatives are finite rank with smooth range. The Eulerian boundary data, the freedom of the frame, Fredholm solvability of the \(m\) companions and adjustment by a common symmetric matrix work without alteration. In particular, a persistent rank defect would furnish \(m\)-vectors \(V\) with zero trace, \(q\cdot r=0,\ r=\partial_\nu V\) on the respective walls, and the kernel
   \[
              [r(y)\cdot q(z)+q(y)\cdot r(z)]\,N(y,z)               \tag{3}
   \]
   smooth across the diagonal. Here \(N\) is the thin-collar DtN kernel. Only smooth shapes need to be used for the variation argument, since regularity of the constraint allows smoothing followed by finite corrections.

2. In the plane the smooth amplitude in square brackets must vanish to **every** order in \(z\) at \(z=y\). Its value and first derivative vanish by \(q\cdot r=0\). If its first surviving order were \(l\ge2\), subtract the smooth product with the \(1/(z-y)^2\) principal term. The nonzero logarithm then gives a nonzero multiple of \((z-y)^l\log|z-y|+O(|z-y|^l)\), incompatible with smoothness. In odd dimensions the leading kernel is a nonzero multiple of \(|z-y|^{-n}(1+o(1))\) in orthonormal wall coordinates by the [principal collar singularity](../scratchpad/shape-hessian-audit.md). If the first surviving homogeneous Taylor polynomial has degree \(l\), choose a line where it is nonzero. The product is unbounded if \(l<n\). Otherwise the two one-sided coefficients after division by \(t^{l-n}\) have opposite nonzero signs since \(n\) is odd. This is again impossible for a smooth function. For a doublet in any \(n\ge3\) only the quadratic coefficient is needed. On a patch where \(q\ne0\), write \(r=cJq\) as in the two-mode proof. At a point where \(dc\ne0\) and the projective derivative of \(q\) is nonzero one can choose a common tangent direction where both derivatives are nonzero. The quadratic amplitude then gives an unbounded product. Thus \(c\) is locally constant by density of the nonzero projective derivative set.

3. In the all-orders case differentiate the diagonal identities along the wall. Induction gives
   \[
      (\partial^\alpha r)\cdot(\partial^\beta q)
       +(\partial^\alpha q)\cdot(\partial^\beta r)=0
   \]
   for all tangential multiindices on a chart. On a smaller patch the jets of \(q\) span \(\mathbb R^m\). Indeed at a point of maximal jet rank choose finitely many jet columns attaining it. Locally they retain rank and span all jets. Derivatives of these columns belong to their span, so their span is a constant subspace by the linear ODE along each chart path. A proper subspace would contradict Cauchy uniqueness. Now the assignment \(\partial^\alpha q\mapsto\partial^\alpha r\) defines a skew matrix \(L\) pointwise. A relation among the first jets in this assignment is also a relation among their images, by pairing against every \(\partial^\beta q\) using the displayed identity. The matrix is smooth by the finite choice of a basis of jets. Differentiation gives \((\partial_j L)\partial^\alpha q=0\) for every \(\alpha\), so \(L\) is constant. Cauchy uniqueness gives \(V=Lf\) throughout the shell. Apply this on each wall to obtain \(Tf=M f\) in the notation of the two-mode proof.

4. For the highest nonzero order \(p\), the principal boundary symbol now forces
   \[
      [c_p(\nu_1+i\nu_2+i\tau_1-\tau_2)^p
        +\overline{c_p}(\nu_1-i\nu_2+i\tau_1+\tau_2)^p]q=0
   \]
   for every unit tangent \(\tau\). Write \(\nu_1+i\nu_2=\rho e^{i\theta}\). For \(\rho>0\) choose the two tangents with first coordinates \(\pm(-\sin\theta,\cos\theta)\) and all others zero. The two real factors \((\rho-1)^p,(\rho+1)^p\) exchange places and have distinct absolute values. Thus \(c_p q=0\). If \(\rho=0\), vary the angle of a tangent in that plane and separate the two Fourier coefficients. The conormal vectors span \(\mathbb R^m\), contradicting the nonzero top coefficient. For the three Cartesian first derivatives in \(n\ge3\), the symbol says that the vector whose components are the three real coefficient matrices applied to \(q\) (extended by zero in the remaining spatial directions) contracts to zero with \(\nu+i\tau\) for all \(\tau\). Its real normal and tangent contractions vanish separately, giving the same contradiction. This last argument is for doublets, where Step 2 needed no all-orders assertion in even dimensions.

These changes prove the required dense submersion. As before, restriction to finitely many parameters about a submersion point and basis invariance transfer the unconstrained matrix test to the stated open dense set of pairs.

## Doublets with either wall held fixed

For smooth doublets the indicated three-form independence is open dense even if we **hold either entire obstacle fixed and deform only one prescribed nonempty patch of the other wall**, subject to exact double resonance. This works in every dimension. The controls for (1) of the submersion proof are supported entirely on that moving patch. We give the argument because simply dropping the other wall variation from that proof would lose its identity (5).

Suppose rank defect persists for the framed triple with only the allowed motions. As before, work where the rank is locally maximal and select a smooth annihilator. The conormal argument now produces only one companion, \(H\) if the outer wall moves and \(R\) if the inner moves. The varying patch still suffices to prove that this companion is a constant linear combination of the two modes throughout the shell. On the **fixed** wall its trace is \(Tf\). Thus on that wall
\[
                            Tf=0,\qquad Tg=-T'f ,
\]
where \(g\) denotes any Eulerian basis variation, and \(T\) is the real symmetric matrix of operators given by the annihilator. In particular \(Tg\) on the fixed wall has finite-dimensional range in the allowed velocities. On this wall \(g=0\).

On every open subpatch of the fixed wall the conormal \(w=\partial_\nu g\) has the following property. For each fixed nonzero \(a\in\mathbb R^2\), the functions \(a^T w\) have infinite-dimensional range. Indeed their zero Cauchy-data kernel propagates throughout the shell by uniqueness. On the moving wall the corresponding values are \(-h a^T q\), which have infinite-dimensional range even with the three integral constraints, since \(a^Tq\) does not vanish identically on any open patch.

In dimensions at least three write \(T=\sum_{j=1}^3 A_j\partial_j\). Its trace on \(g\) is \((\sum \nu_j A_j)w\). If this matrix is invertible anywhere, both components of \(w\) have finite-dimensional range on a patch. Otherwise every real combination of the \(A_j\) is singular since the normals of a closed smooth wall cover the unit sphere. A linear space of singular real symmetric two-by-two matrices has dimension at most one. Indeed a nonzero element is a signed rank-one product and two independent such products have an invertible sum. Thus all matrices are multiples of one rank-one matrix, which forces a fixed nonzero scalar projection of \(w\) to have finite-dimensional range on a patch. Both cases contradict the preceding paragraph.

In the plane write \(T=A\partial_1+B\partial_2+C\partial_1^3\). If \(C=0\), use the same two-by-two matrix argument. Otherwise on the fixed wall, with \(\tau\) the unit tangent and \(s\) arclength,
\[
           (Tg)|_{\rm fixed}= C Lw +(\nu_1 A+\nu_2 B)w,
\]
where \(L\) is a scalar differential operator with leading coefficient \(\nu_1(3\tau_1^2-\nu_1^2)\) multiplying \(\partial_s^2\). Indeed the trace of \(g\) vanishes, the mixed derivative with one normal and two tangents has top term \(\partial_s^2w\), and three normals give \(-\partial_s^2w\) by the equation. Purely tangential terms and terms with two normals and one tangent have order at most one in \(w\). Use an arc on which this leading coefficient is nonzero.

If \(C\) is invertible, this ordinary differential system gives finite-dimensional range for \(w\) on a smaller arc, since the right side has finite-dimensional range and the homogeneous solution space has dimension four. If \(C\) has rank one, rotate the basis to make \(C=\operatorname{diag}(c,0)\) with \(c\ne0\), and put \(Q=\nu_1 A+\nu_2 B\) in that basis. Wherever \(Q_{22}\ne0\) the second row solves for \(w_2\) in terms of \(w_1\) modulo finite-dimensional range. The first row is then a scalar second-order equation for \(w_1\) with finite-dimensional forcing. If \(Q_{22}=0\) throughout the arc but \(Q_{12}\ne0\) somewhere, the second row gives finite-dimensional range for \(w_1\) directly on a smaller arc. If both vanish throughout, the first row alone is the same scalar equation. Every possibility contradicts the scalar conormal property. This proves dense submersion with just the allowed local deformations, and hence the stated independence.

**Limit.** A physical coincidence would force a common projective pair \(u,v\) annihilating all real odd forms, an overdetermined condition on any tested shell. There is no proof here that every fixed shell fails (2). For example a concentric circular doublet has all odd forms zero by the half-turn. Regularity of every higher-multiplicity shell is also not claimed.
