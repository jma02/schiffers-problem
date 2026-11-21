# Independent audit of the constant-contrast penetrable-cell obstruction

This concerns a scalar *penetrable* cell, separately from the sound-soft or sound-hard impenetrable obstacles of Problem 1. Let \(\Omega\subset\mathbb R^n\), \(n\ge2\), be a nonempty bounded Lipschitz domain. Assume its total field equals one plane wave \(I=e^{ikd\cdot x}\) in the complement and satisfies the constant scalar equation \((\Delta+p^2)U=0\) inside. Across each boundary component take continuity of the field and of the usual, unweighted normal derivative. Suppose \(k>0\), \(p^2\in\mathbb R\) and \(p^2\ne k^2\). Such a non-scattering plane wave is impossible.

## 1. A first-order proof at the level of weak traces

The matched field is a global distributional solution of \(\Delta U=-[k^2+(p^2-k^2)1_\Omega]U\), by cancellation of the two transmission traces. For the usual locally \(H^1\) transmission solution the right side is locally \(L^2\), so \(U\in H^2_{\rm loc}\) by interior regularity on the whole space; no boundary Schauder bootstrap is needed. Gauge by the same entire traveling phase and put \(h=\bar I U\). Thus \(h-1\in H^2(\mathbb R^n)\) with compact support in \(\bar\Omega\). Each \(g_i=\partial_i h\) belongs to \(H^1_0(\Omega)\), since its zero extension lies in \(H^1(\mathbb R^n)\) and the Lipschitz boundary has the usual trace characterization. Equivalently the field and all first derivatives agree with their exterior traces. In \(\Omega\),
\[
      A g_i=\lambda g_i,\qquad
      A=-\Delta-2ikd\cdot\nabla, \quad \lambda=p^2-k^2.
\]
The Dirichlet realization of \(A\) is selfadjoint: multiplication by \(I\) conjugates it to the Dirichlet Laplacian minus \(k^2\). Being in its form domain with distributional right side in \(L^2\) puts \(g_i\) in the operator domain. So is \(x_jg_i\), since it has zero trace and \([A,x_j]g_i=-2\partial_j g_i-2ikd_jg_i\) lies in \(L^2\). Use the usual sesquilinear inner product linear in its first argument. Pair the commutator with \(g_l\) and use the common real eigenvalue on both sides, obtaining
\[
   \int_\Omega (\partial_j\partial_i h)\overline{\partial_l h}
    =-ikd_j G_{il},\qquad G_{il}=\int_\Omega(\partial_i h)\overline{\partial_l h}.
\]
Commutation of the *weak* Hessian gives \(d_jG_{il}=d_iG_{jl}\). Rotate coordinates so \(d=e_1\); take \(j=1\) and \(i=l>1\). Then \(G_{ii}=\|\partial_i h\|_2^2=0\). The global \(H^1\) function \(h-1\) therefore has zero weak transverse derivative, including across the wall, while being compactly supported. Translating in a transverse direction leaves it fixed in \(L^2\), which forces it to vanish; equivalently its Fourier transform is supported on a measure-zero hyperplane. Consequently \(U=I\) also inside and \((p^2-k^2)I=0\), a contradiction. If \(p^2\) were a nonreal constant, all \(g_i\) would vanish directly since a selfadjoint operator has no nonreal eigenvalue. In dimension one there is no transverse derivative, and this argument deliberately stops.

**What worked.** Matching both first-order traces makes all Cartesian derivatives of one scalar gauge field Dirichlet eigenfunctions, with no boundary differentiation. The complex conjugate in \(G_{ii}\) supplies the positive norm; a complex bilinear identity would not establish the conclusion. If zero far field implies equality only on an unbounded exterior component, require the actual cell boundary in the theorem to have matched data everywhere, as for a single cell with connected exterior. Multiple distinct disjoint cells whose entire boundaries face that same exterior can be considered individually.

## 2. Direct check of the proposed second-order Killing commutator

For a smooth cell put \(V_j=(\partial_j-ikd_j)U\), \(\delta=k^2-p^2\), and \(q_j=\partial_\nu V_j=\delta I\nu_j\). To see the last formula, \(U-I\) has zero first-order jet on the boundary. Its Hessian annihilates every tangential vector, so it is its Laplacian times \(\nu\otimes\nu\) there, and that Laplacian equals \(\delta I\). Every \(V_j\) is a homogeneous interior Dirichlet eigenfunction. Every real Euclidean Killing field \(X\) commutes with the Laplacian, hence Green with \(\bar V_i,XV_j\) gives \(\int (X\cdot\nu)\bar q_iq_j=0\). This yields \(\int(X\cdot\nu)\nu_i\nu_j=0\) because \(|I|=1\).

Take a unit \(e\perp d\), \(X=(d\cdot x)e-(e\cdot x)d\), \(Y=e\cdot\nabla\). Both factors of \(XY\) commute with \(\Delta\), and \(XY V_j=D^2V_j(X,e)\) since \(Y\) is constant. Green with \(\bar V_j,XYV_j\) gives \(\int\bar q_jD^2V_j(X,e)=0\). On the wall all tangential–tangential Hessian components and the normal–normal component are real geometric multiples of \(q_j\), by zero Dirichlet trace and the equation. The mixed component in tangential direction \(T\) equals \(Tq_j\). Since \(\sum_j\operatorname{Im}(\bar q_j\nabla_\Gamma q_j)=k\delta^2d_T\), summing imaginary parts leaves the integral of
\[
     (X\cdot\nu)(e\cdot d)+(e\cdot\nu)(X\cdot d)
     -2(X\cdot\nu)(e\cdot\nu)(d\cdot\nu).
\]
The first term is zero. The cubic integral is zero by the first Killing test. The remaining integral is \(-\int_{\partial\Omega}(e\cdot x)(e\cdot\nu)=-|\Omega|\), a contradiction. Thus the stated classical smooth-wall proof, including the signs and conjugates, passes. The first-order proof independently covers the Lipschitz weak formulation above.

**Transfer check.** On two nested sound-soft walls the shared Helmholtz field vanishes in value; its normal derivative is free. On two hard walls the normal derivative vanishes but the trace and its tangential derivatives are free. In neither case do all the Cartesian derivatives of a single plane-gauged field acquire homogeneous Dirichlet boundary conditions. Only the ordinary interior eigenfunction momentum identity survives on a Dirichlet shell. The cubic Killing and Hessian constraints above do not follow from either impenetrable condition.
