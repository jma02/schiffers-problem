# A cyclicity obstruction for one physical traveling wave

Use the incoming normalization \(S_D=I+C_D\) for the lossless sound-soft scattering matrix. The operator \(C_D\) has a smooth angular kernel and is compact and normal on \(L^2(\mathbb S^{n-1})\). Two actual obstacles with a coincident column at the direction \(d\) have a common finite-dimensional distributional incoming space \(V=\ker_{\mathcal D'}(S_D-S_K)\) containing the Dirac mass \(p=\delta_d\). Indeed its field restrictions to one Dirichlet discrepancy form an injective map into the complex eigenspace at \(k^2\) there. Vanishing on an open set would force the entire incoming Helmholtz wave to be outgoing and then zero. Write \(Jg(\omega)=\overline{g(-\omega)}\). Time reversal supplies \(JS_Dp\) and closes after one more application. [Physical kernel injection and exact two-mode reciprocal control](reversed-column.md)

## 1. A bounded orbit produces an entire transparent incident wave

Suppose the linear span of \(p,S_Dp,S_D^2p,\ldots\) is finite dimensional, as would follow from \(S_D V\subseteq V\) at a collision. Set \(C=C_D\). The span \(W\) of \(C^jp,\ j\ge1\), is a finite-dimensional smooth subspace invariant under \(C\). It is orthogonal to the \(L^2\) kernel of \(C\): for \(v\) in that kernel, normality gives \(C^*v=0\), and \((Cp,v)=\langle p,C^*v\rangle=0\); the smooth kernel validates the distributional pairing even for \(v\in L^2\). The same holds for powers. Thus \(C|_W\) is injective and hence surjective. Choose \(g\in W\) with \(Cg=Cp\). It follows that
\[
                    H(x)=e^{ikd\cdot x}-H_g(x)
\]
is an entire incident wave with **zero scattering** at \(D\). The globally smooth \(g\) has a Herglotz wave tending to zero in all real directions at infinity by stationary phase. The two real phases of \(H\) are independent on every open set, as otherwise a real phase of the incident plane would decay at infinity. Hence each connected soft component of \(D\) has a Dirichlet eigenvalue of multiplicity at least two at \(k^2\). At a collision where \(S_DV\subseteq V\), both \(g,p\in V\) as well, so \(H\) vanishes on the walls of *every* component of \(K\) too. If either shape has a nonresonant or simple-resonance component, the invariant-kernel collision is impossible. Commuting scattering matrices or a normal scattering-matrix difference are sufficient for this extra invariance. [Operator implications](reversed-column.md)

**What worked.** The finite orbit of a distributional incidence can be expressed using a smooth compensating density. A physical transparent wave forces a double interior resonance on each component. **Limit.** Reciprocity alone preserves \(V\) under an antilinear involution. It does not give the required linear invariance.

## 2. A complex wall test for infinite cyclic order

Suppose the complex analytic continuation of one open real wall patch includes a sequence \(z_j=x_j-it_j d\) with \(x_j\in\mathbb R^n,\ t_j\to+\infty\). More precisely assume any entire holomorphic function vanishing on the patch vanishes also at those points. This excludes the finite cyclic orbit of §1 at every \(k>0\). At these complex points \(|e^{ikd\cdot z_j}|=e^{kt_j}\), whereas
\[
 |H_g(z_j)|\le \|g\|_\infty\int_{\mathbb S^{n-1}}
                   e^{kt_j\omega\cdot d}\,d\omega
        \le C_{n,k}\|g\|_\infty e^{kt_j}(1+t_j)^{-(n-1)/2}.
\]
The last bound follows by polar integration at the unique maximum \(d\), where \(1-\omega\cdot d\) has a nondegenerate quadratic zero. It is uniform even if \(x_j\) is unbounded. This contradicts \(H(z_j)=0\).

For a concrete all-direction class let the wall patch be an open regular piece of a complex-irreducible polynomial hypersurface \(P=0\), with \(P\) real and its top homogeneous part \(P_m\) nonvanishing on the real unit sphere. The entire identity extends from the regular real patch through a complex neighborhood by real-to-complex uniqueness in analytic graph coordinates, then along the connected smooth locus of the irreducible hypersurface, and by continuity to its closure. Fix \(e\perp d\) of unit length. The real polynomial \(q(\lambda)=P_m(e+\lambda d)\) has degree \(m\), because \(P_m(d)\ne0\), and has no real roots. It therefore has a root \(\lambda_0\) with strictly negative imaginary part. As \(s\to+\infty\), the polynomials \(s^{-m}P(se+s\lambda d)\) converge coefficientwise to \(q\). Choose roots \(\lambda_s\to\lambda_0\); then \(z_s=se+s\lambda_s d\) is the required sequence. Compact regular ellipsoids are examples, as are regular compact components of irreducible polynomials with positive elliptic leading forms and no Euclidean symmetries.

**What worked.** For these shapes the original physical column has an infinite-dimensional cyclic orbit at every frequency, including interior multiple eigenfrequencies. They therefore admit no distinct sound-soft equal-column rival with invariant \(V\). **Limit.** The criterion concerns the two-body scattering matrices. It supplies no unconditional third real eigendirection at a shell resonance for an arbitrary single prescribed incidence.
