# A first-order obstruction to invisibility of a homogeneous penetrable cell

Let \(D\subset\mathbb R^n\), \(n\ge2\), be bounded with \(C^2\) boundary. Fix positive real \(k,p\), unit incidence \(d\), and \(I=e^{ikd\cdot x}\). Suppose \(U\) solves \(LU=(\Delta+p^2)U=0\) in \(D\), with traces \(U=I\) and \(\partial_\nu U=\partial_\nu I\) on the entire boundary. Then \(p=k\). The argument applies to each component. For a physical transmission cell, the equalities follow from invisibility when the homogeneous background is connected and both the field and ordinary normal derivative transmit continuously.

## Experiment 1. A rotation with a resonant source

Choose unit \(e\perp d\) and a real skew matrix \(A\) with \(A^Td=e\), for instance \(A=d\otimes e-e\otimes d\). Put \(X=Ax\), \(v=\partial_eU\) and \(W=X\cdot\nabla U-ik(e\cdot x)U\). Elliptic Dirichlet regularity for the given smooth trace yields \(U\in H^2(D)\), regardless of whether \(p^2\) is an interior eigenvalue. The two given traces imply \(\nabla U=ikdI\) on the boundary by tangential differentiation. Consequently \(v,W\in H^1_0(D)\). Rotations and translations commute with \(L\), while multiplication by \(e\cdot x\) has commutator \(2\partial_e\). Hence
\[
                  Lv=0,\qquad LW=-2ikv.
\]
Weak Green symmetry gives \(0=-2ik\int_D|v|^2\). The zero extension of \(U-I\in H^1_0(D)\) has compact support and zero distributional directional derivative along \(e\). Slicing by parallel lines gives \(U=I\) in \(D\). Substituting forces \(p=k\).

**What worked.** The rotation and translation require a single derivative of the solution. Self-adjoint Dirichlet testing eliminates the resonant source at every real positive frequency.

**What failed for obstacles.** A common exterior field of two impenetrable obstacles includes its scattered part, and a Dirichlet or Neumann wall generally supplies only one trace. Different density across a penetrable interface also changes the normal matching.

## Experiment 2. Audit of the second-order calculation

On a smooth cell, let \(V_j=(\partial_j-ikd_j)U\) and \(q_j=\partial_\nu V_j=(k^2-p^2)I\nu_j\). This uses that the Hessian of \(U-I\) vanishes whenever an input is tangent and its trace is \((k^2-p^2)I\). With \(V_j=0\) and \(LV_j=0\), Green testing against the derivative of \(V_j\) along any Killing field \(X\) gives \(\int_{\partial D}(X\cdot\nu)\nu_i\nu_j=0\) for all \(i,j\) if \(p\ne k\). For \(X=(d\cdot x)e-(e\cdot x)d\) and constant \(Y=e\cdot\nabla\), the composition \(X\cdot\nabla(YV_j)=\nabla^2V_j(X,e)\) commutes with \(L\). There is no derivative of \(X\) in this order. Reversing the order adds a real coefficient times \(q_j\) on the boundary, whose product with \(\bar q_j\) has zero imaginary part.

For tangent \(T\), \(\nabla^2V_j(T,\nu)=Tq_j\), since \(T\nu\perp\nu\). The tangential Hessian is the second fundamental form times \(\pm q_j\), and \(\partial_{\nu\nu}V_j\) is real curvature times \(q_j\) by the PDE and zero trace. Thus only the mixed Hessian contributes to the imaginary Green integral, using \(\sum_j\Im(\bar q_j\nabla_\Gamma q_j)=k(k^2-p^2)^2d_T\). Dividing out this constant gives
\[
0=\int_{\partial D}[(X\cdot\nu)(d\cdot e)+(e\cdot\nu)(d\cdot X)
       -2(d\cdot\nu)(e\cdot\nu)(X\cdot\nu)].
\]
The first integral vanishes by \(d\perp e\), and the cubic integral by the first Green test. The remaining term is \(-\int(x\cdot e)(e\cdot\nu)=-|D|\).

**What worked.** The signs, commutator, and curvature cancellation check for smooth cells. **Regularity limit.** Classical second-order boundary testing would need extra trace arguments for bare \(C^2\). Experiment 1 gives the stated \(C^2\) result independently.

## Experiment 3. A scalar volume potential also handles a density jump

Let the physical cell now have two constant positive isotropic parameters, with real interior wavenumber \(p\) and transmission \(\partial_\nu U=a^{-1}\partial_\nu I,\ U=I\) on the whole interface. For \(|z|=p\) use the regular interior solution \(e^{-iz\cdot x}\) in Green's formula for \(U\). The divergence theorem applied after substituting the two plane-wave boundary data gives
\[
\big[k^2/a-p^2+(1-1/a)k d\cdot z\big]\,
       \widehat{\mathbf1_D}(z-kd)=0.
\]
The affine coefficient is not identically zero on the sphere unless \(a=1,p=k\). Thus continuity gives \(\widehat{\mathbf1_D}(z-kd)=0\) over the whole sphere in every nontrivial case. If \(p=k\), evaluation at \(z=kd\) contradicts \(|D|>0\). If \(p\ne k\), let \(w\) be the outgoing volume potential solving
\[
                 (\Delta+p^2)w=(k^2-p^2)\mathbf1_D I .
\]
Its far pattern vanishes by the Fourier condition. Rellich and unique continuation give \(w=0\) on the connected complement of \(\bar D\). The potential is globally \(H^2_{\rm loc}\), so its value and its ordinary normal derivative have zero trace from within \(D\). The auxiliary interior solution \(I+w\) now satisfies the ordinary transmission in Experiment 1 at distinct wavenumbers, which is impossible.

**What worked.** Testing the physical state against all regular interior spherical directions in Green's formula still uses just one incident-wave measurement. Converting to an auxiliary ordinary transmission problem extends the commutator conclusion to any pair of nontrivial positive isotropic constant material coefficients. The Fourier necessary condition and its converse for ordinary transmission are also given by Hovsepyan and Vogelius. [Lemma 2.2 and Remark 2.3, Scattering of plane waves and a modified Pompeiu criterion](https://arxiv.org/abs/2610.30329)

**Limit.** Connected background is used to have both auxiliary traces zero on the entire boundary. A scattering inclusion with nonconstant interior parameters does not satisfy the constant-frequency test equation.
