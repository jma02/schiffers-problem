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

## 3. Shifted Fourier spheres and arbitrary constant isotropic density

For any nonempty bounded Lipschitz \(\Omega\subset\mathbb R^n\), \(n\ge2\), with connected exterior, its indicator Fourier transform cannot vanish on a full sphere of positive radius \(p\) centered at any nonzero vector \(\eta\). In detail, if \(\int_\Omega e^{i(\eta-p\omega)\cdot x}\,dx=0\) for every unit \(\omega\), take the outgoing volume potential \(w\) with \((\Delta+p^2)w=1_\Omega I_\eta\), \(I_\eta=e^{i\eta\cdot x}\). Its far amplitude is, up to a nonzero normalization, precisely this transform. Rellich and connectedness of the exterior give \(w=0\) there, and its locally \(H^2\) regularity holds through the interface. If \(p=|\eta|\), the evaluated transform at \(\omega=\eta/p\) is the positive volume of \(\Omega\), already a contradiction. Otherwise the artificial field \(U=I_\eta-(p^2-|\eta|^2)w\) equals \(I_\eta\) outside, has matching first traces, and obeys \((\Delta+p^2)U=0\) inside, contradicting Section 1. Hovsepyan and Vogelius proved this shifted-circle assertion for bounded strictly convex planar domains in [their October 2026 paper](https://arxiv.org/abs/2610.30329). Nonzero center and positive radius are essential; the familiar centered-at-zero Fourier/Pompeiu condition does not fall under this argument.

For scalar constant density parameter \(a>0\) and mass parameter \(q>0\), the transmission operator is \(\nabla\cdot(a\nabla U)+k^2qU=0\) inside and the unit background outside; the physical flux is continuous. Put \(p=k\sqrt{q/a}\). At a hypothetical transparent wave Green with \(\phi=e^{-ip\omega\cdot x}\) gives
\[
 \big[p^2-k^2/a+(a^{-1}-1)kp\,d\cdot\omega\big]
          \int_\Omega e^{i(kd-p\omega)\cdot x}\,dx=0 .
\]
This follows by inserting the boundary data \(U=I,\ \partial_\nu U=a^{-1}\partial_\nu I\) into the boundary Green formula, then using the divergence theorem on the explicit plane waves. It is also the Fourier-plane test in [Hovsepyan and Vogelius, Eq. (4.9)](https://sites.math.rutgers.edu/~vogelius/papers/57pp.pdf). The affine prefactor on the sphere is not identically zero unless \(a=q=1\), so by continuity the transform vanishes on the entire shifted sphere. The preceding result excludes transparency for **all** other positive isotropic constant parameter pairs at every \(k>0\).

## 4. Exact anisotropic classification

More generally let \(A=A^{\mathsf T}\) be a constant real positive-definite matrix and \(q>0\) the constant scalar mass parameter. The unit exterior is unchanged. With continuity of the value and the usual conormal flux, the cell scatters a prescribed traveling wave \(I=e^{ikd\cdot x}\) unless
\[
                         q=1\quad\text{and}\quad Ad=d.\tag{1}
\]
Conversely these two equalities make the very same incident plane wave a solution throughout space and hence guarantee exact transparency.

For necessity test the interior equation with \(\phi=e^{-i\xi\cdot x}\), \(\xi^\mathsf{T}A\xi=k^2q\). Transmitted Cauchy data \(U=I,\ \nu\cdot A\nabla U=\partial_\nu I\) give
\[
     0=\int_{\partial\Omega}(\phi\,\partial_\nu I-I\,\nu\cdot A\nabla\phi)
      =\big[k^2(q-1)+k d\cdot(\mathrm{Id}-A)\xi\big]
        \int_\Omega e^{i(kd-\xi)\cdot x}\,dx .
\]
If the factor vanishes identically on the centered nondegenerate ellipsoid, evaluating opposite points and using its full linear span gives (1). Otherwise its nonzero locus is dense and the second factor vanishes everywhere on the ellipsoid. Set \(x=A^{1/2}y\) and \(\omega=A^{1/2}\xi/(k\sqrt q)\). The last factor divided by \(\det A^{1/2}\) is the previously excluded spherical transform of the indicator of \(A^{-1/2}\Omega\), with radius \(k\sqrt q>0\) and nonzero center \(k A^{1/2}d\). A linear diffeomorphism preserves bounded Lipschitz boundary and connected exterior. This contradiction proves the classification. In (1), \(d\cdot Ad=1=q\) ensures the interior equation and \(Ad=d\) ensures conormal matching.

**What worked.** The initial transmission test reduces the physical density to a nonvanishing scalar prefactor before the selfadjoint commutator is used on an auxiliary unit-density field. Merely applying the gauge to the original conormal transmission data would lose the zero derivative trace.

**One restricted chamber consequence.** On the complete boundary of a bounded Lipschitz Dirichlet chamber with connected exterior, the normal derivative of a homogeneous interior eigenfunction at \(p^2>0\) cannot equal \(e^{i\eta\cdot x}\,b\cdot\nu(x)\) with \(\eta\in\mathbb R^n\setminus\{0\}\) and a fixed nonzero \(b\in\mathbb C^n\). Green's formula with \(e^{-ip\omega\cdot x}\) would annihilate this boundary integral for every \(\omega\). By the divergence theorem it equals \(i b\cdot(\eta-p\omega)\int_\Omega e^{i(\eta-p\omega)\cdot x}\,dx\). The affine prefactor is nonzero on a dense subset of the sphere, contradicting Section 3. Ordinary sound-soft walls come with no such prescribed derivative profile. If the cell has inaccessible cavities, zero measured far field initially controls only the unbounded complementary component; the shifted-sphere volume argument above should then not be invoked without further information.
