# A momentum test and prescribed higher multiplicities for a fixed pair

Let \(K\Subset D^\circ\) be smooth sound-soft solids in \(\mathbb R^n\), with connected exteriors and connected shell \(C=D^\circ\setminus K\). At a Dirichlet eigenvalue \(k^2\) of the shell choose a real orthonormal eigenbasis \(\phi_j\), \(1\le j\le m\). The following test for the original fixed pair works at arbitrary multiplicity. It requires only the inner-wall conormals and their Fourier transforms on the frequency sphere.

Write \(b_j=\partial_{\nu_K}\phi_j\) with normal out of the material. Let \(h_j(\omega)\) be the physical far field of the outgoing negative single layer with density \(b_j\) on \(\partial K\), using \(u^s=r^{-(n-1)/2}e^{ikr}F(\omega)+O(r^{-(n+1)/2})\). In particular \(h_j\) is a known normalized multiple of \(\int e^{-ik\omega\cdot y}b_j(y)\,dS_y\). For \(h\) the row of these patterns and for a real vector \(a\), form the Hermitian matrices
\[
 G=\int h^*h,\qquad R(a)=\int(a\cdot\omega)h^*h,\qquad
 M(a)_{ij}=\int_{\partial K}(a\cdot\nu_K)b_i b_j,\qquad
 T(a)=R(a)-\frac{M(a)}{2k^2}.
\]
The first two integrals use ordinary area on \(S^{n-1}\). At a match there is \(z\in\mathbb C^m\) with \(z^*Gz>0\) for which every real \(a\) satisfies
\[
                       z^*T(a)z=(a\cdot d)z^*Gz .
\]
Indeed the inner physical total in \(C\) has coefficients \(z\) and conormal \(\sum b_jz_j\). Its exterior representation gives \(F=hz\). The far field is nonzero, since a zero scattered field would force a plane wave to vanish on the obstacle. The translation force identity for this wave is \(\int_{\partial K}\nu_K|\partial_{\nu_K}U|^2=2k^2\int(\omega-d)|F|^2\), giving the displayed relations. [Physical momentum identity and signs](../Schiffer_Ansh/scratchpad/plane-wave-wall-momentum-tensors.md)

When \(G>0\), put \(A_i=G^{-1/2}T(e_i)G^{-1/2}\) for a Euclidean coordinate basis \(e_i\). The physical direction must be a unit vector in the joint numerical range \(\{(x^*A_i x)_i:\|x\|=1\}\). Thus a range strictly inside the unit ball excludes every incidence. A single finite matrix certificate is
\[
                             \sum_{i=1}^n A_i^2 < I .
\]
It suffices even to have \(\sum A_i^2\le I\) when the matrices have no common eigenvector with a vector of eigenvalues of length one. This follows by summing \(|x^*A_i x|^2\le x^*A_i^2x\), with equality precisely when \(A_i x\) is a multiple of \(x\). At any \(G\), a specified direction \(d\) is excluded if \(G-T(d)\) is positive semidefinite with kernel contained in \(\ker G\). These are necessary plane-wave conditions. Failure of a certificate leaves the original match to be tested. [Additional pressure tests for multiplicity two](transverse-translation-at-a-shell-doublet.md)

## Two independently prescribed shell multiplets

In dimension three choose any \(1\le l<L\). There are strictly nested, strictly convex real-analytic solids \(K,D\), each with trivial Euclidean symmetry, whose shell has two isolated clusters of sizes \(2l+1\) and \(2L+1\). In each cluster one can prescribe separately the entire list of ordered eigenvalues sufficiently near its reference value, including arbitrary exact multiplicities. For the same resulting pair every single plane-wave direction distinguishes the two obstacles at every frequency from zero through both clusters. In particular one pair can have two arbitrarily large exact multiplicities of either parity, chosen in advance, while all incidences distinguish its endpoints at both resonances. The construction gives an open frequency interval about each resonance and uses the fixed-pair matrix certificate there.

Start with spheres of radii \(a<R=a+t\), with \(t>0\) small. For spherical harmonics of degree \(j\), the radial equation, after putting \(w_j=rf_j\), is the one-dimensional Dirichlet problem \(-w''+j(j+1)r^{-2}w=k^2 w\). Its first radial eigenvalue \(\lambda_j\) strictly increases in \(j\). Choose \(t\) so small that the lowest second radial eigenvalue exceeds \(\lambda_{L+1}\), by comparison of the interval Dirichlet energies \((2\pi/t)^2\), \((\pi/t)^2\) and the bounded angular potential for these fixed orders. The first \(L+1\) clusters then have angular degrees \(j=0,\ldots,L\) with multiplicities \(2j+1\). Also choose \(t\) with the spherical Bessel function \(j_j(a\sqrt{\lambda_j})\ne0\) at these finitely many respective levels. This is possible in every sufficiently small thickness interval because each \(\lambda_j\) is strictly decreasing and continuous with increasing \(t\), and the nonzero Bessel functions have discrete positive zeros.

In a degree-\(j\) cluster the inner conormals are nonzero common constants times the spherical harmonics \(Y_{js}\), by radial Cauchy uniqueness. The far-field transform of each is again a constant times \(Y_{js}\), with coefficient proportional to \(j_j(a\sqrt{\lambda_j})\), by the plane-wave spherical harmonic expansion. Thus \(G>0\). Both \(R(a')\) and \(M(a')\) vanish for every translation \(a'\), since products of two degree-\(j\) harmonics are even while \(\omega\) and the normal are odd. Hence the matrix certificate has a strict gap at every cluster. [Plane-wave expansion](https://dlmf.nist.gov/10.60)

For small smooth perturbations take analytic orthonormal frames of the isolated cluster projections after pulling the shell back to the reference annulus. The conormal traces of these finitely many basis vectors vary continuously, by the Dirichlet resolvent and boundary elliptic estimates after pullback. Form the same matrices on the whole cluster frame, allowing \(k\) in a fixed neighborhood of its reference wavenumber in the layer integrals. Positive definiteness of \(G\) and the strict matrix inequality persist throughout a smaller neighborhood and for small deformations. The individual frame vectors need not all solve the equation at the frequency being tested. Any actual matching shell mode must belong to their span, and the force identity still applies to its own coefficients. This gives a uniform exclusion at every possible splitting of every cluster through degree \(L\). Frequencies between the clusters have no shell eigenmode, and the ground energy stays bounded away from zero. [Spectral projection and Hadamard formula](local-deformations-at-an-actual-shell-doublet.md)

## Controlling both reduced real symmetric matrices

For one spherical harmonic degree \(j\), the derivative of its reduced matrix under normal velocities \(v_a,v_R\) of the two *material* walls has entries
\[
 \int_{S^2} [\,a^2 f'_j(a)^2 v_a-R^2 f'_j(R)^2 v_R\,]Y_{js}Y_{ju}\,d\omega ,
\]
with fixed radial normalizations. The real products \(Y_{js}Y_{ju}\) for \(s\le u\) are a basis of \(V_j=\mathcal H_0\oplus\mathcal H_2\oplus\cdots\oplus\mathcal H_{2j}\), where \(\mathcal H_i\) denotes the real degree-\(i\) harmonic space on \(S^2\). Here is a proof. Their span is rotation invariant and contains the squared modulus of \((x+iy)^j\), hence the zonal polynomial \((1-z^2)^j\) on the unit sphere. For every \(0\le b\le j\) this polynomial has a nonzero projection onto \(P_{2b}(z)\). At exponent \(b\) this follows by comparing the nonzero top coefficients. For exponent \(s>b\) write \(I_{s,b}=\int_{-1}^1(1-z^2)^sP_{2b}(z)\,dz\). Integration by parts using the Legendre equation gives
\[
 [\,2s(2s+1)-2b(2b+1)\,]I_{s,b}=4s^2 I_{s-1,b}.
\]
Rotational invariance in this finite-dimensional space permits spectral projection to each degree, since the spherical Laplacian is a sum of squares of rotation generators. The rotations of a nonzero zonal harmonic span its entire degree by the spherical harmonic addition theorem. Finally \(\dim V_j=(j+1)(2j+1)\), the number of the stated products. Thus the map \(p\mapsto(\int pY_{js}Y_{ju})_{su}\) is an isomorphism from \(V_j\) to real symmetric matrices. [Spherical harmonic addition theorem](https://dlmf.nist.gov/14.30.E9)

Use outer velocities from \(V_L\) and inner velocities from \(V_l\). For each shared degree \(0,2,\ldots,2l\), independent control of its coefficients in both reduced matrices follows if the radial ratios \(a^2 f'_j(a)^2/(R^2 f'_j(R)^2)\) differ at \(j=l,L\). For the higher even degrees only the larger cluster needs controls. To verify the ratios, normalize \(w_l,w_L\) positive between the endpoints and put \(W=w_L'w_l-w_l'w_L\). Then
\[
 W'=\big[(L(L+1)-l(l+1))/r^2-(\lambda_L-\lambda_l)\big]w_l w_L .
\]
The bracket is strictly decreasing and changes sign once since both endpoint Wronskians vanish. Therefore \(W>0\) in the open interval, and \(w_L/w_l\) strictly increases. Its endpoint limits are the respective positive ratios of endpoint derivatives. They are strictly ordered. Since \(w'_j=rf'_j\) at the two endpoints, this proves the required nondegeneracy. Consequently the entire joint derivative from \(V_l\oplus V_L\) to the two spaces of real symmetric matrices is invertible, including their scalar parts.

For precision parameterize both convex surfaces by support functions on the normal sphere. A small \(C^2\) change of the constant keeps the matrix \(\nabla^2_{S^2}h+hI\) positive and produces a strictly convex wall with point \(h\omega+\nabla_{S^2}h\). At a sphere the derivative of the support function is its normal speed. On each wall first add \(\epsilon\sum_{s=1}^3P_{J_s}(\omega\cdot e_s)\) with three distinct odd \(J_s>2L+1\) and three linearly independent fixed unit vectors \(e_s\). Use the finite-dimensional analytic inner and outer even controls just proved invertible to prescribe arbitrary nearby reduced symmetric matrices, by the inverse function theorem with \(\epsilon\) as parameter. One may prescribe diagonal matrices and repeat any eigenvalues with any partition of either cluster dimension. Nonzero \(\epsilon\) breaks all Euclidean symmetries of each wall: Euclidean translations affect only first harmonics, while a preserving orthogonal part must preserve the separate degree-\(J_s\) projections. The odd zonal function in that degree has its unique maximum at \(e_s\), by \(|P_{J_s}(t)|<1\) for \(-1<t<1\). Thus the orthogonal part fixes three independent vectors, and boundedness then excludes nonzero translations. The surfaces remain analytic, strictly convex and separated for all the small parameters used here.

## A single such pair also works at every other frequency

Fix the desired multiplicity partitions in the two clusters. In the construction take a one-parameter analytic path, with \(\epsilon=t\) and desired reduced matrices \(\lambda_j I+t B_j\), \(j=l,L\). Each \(B_j\) is diagonal with the desired multiplicities among its own eigenvalues. Every sufficiently small nonzero \(t\) then realizes both partitions. There is a choice of \(t\ne0\) for which this same asymmetric pair is distinguished by **every** single incident plane wave at **every** positive frequency. In fact the assertion holds outside a countable set of \(t\) even when \(z\cdot z=1\) is allowed to be a complex incident direction. This last selection specifies shapes existentially. The low-frequency and resonance-band certificate above holds for all sufficiently small \(t\).

The pulled-back shell Dirichlet operators, with the square root of the mass density conjugated into the fixed \(L^2\) space, form a real-analytic self-adjoint family with common domain \(H^2\cap H^1_0\) and compact resolvent. Their eigenvalues admit countably many analytic branches \(\mu_s(t)\) exhausting all eigenvalues with multiplicity along the entire small interval about zero, including at crossings. Equivalently continue local Rellich branches through all interior points; escape to infinite energy at a finite interior parameter is prevented by the relative form derivative bound \(|\mu_s'|\le C\mu_s\) on each compact subinterval. [Kriegl and Michor, Theorem (A)](https://www.mat.univie.ac.at/~michor/perturb.pdf) · [Prior frequency-branch argument](../Schiffer_Ansh/scratchpad/soft-nested-all-frequency-pair.md)

For each \(s\), multiply both bodies by \(\sqrt{\mu_s(t)}\) and test at wavenumber one. Strict nesting and positive curvature give strict convex-hull inclusion all along this analytic path. The complex-incidence projection theorem therefore makes the set of parameters admitting any matching complex direction on this branch a locally real analytic subset of the interval. At \(t=0\), concentric balls match at no complex incidence at any frequency: even at a shell resonance its eigenspace has only finitely many spherical harmonic degrees, so the outer conormal single layers representing a matched interior incident field have only those degrees on the entire outer ball. The Taylor expansion at the center of \(\exp(ikz\cdot x)\) has nonzero degree-\(h\) harmonic part in its homogeneous term of every order \(h\). In three variables \((z\cdot x)^h\) cannot be divisible by the irreducible quadratic \(x\cdot x\), as vanishing of the highest harmonic part would require. Thus every branch exceptional set omits zero, hence is discrete. Their countable union contains every possible match since the actual total of a matching nonzero incident exponential restricts to a nonzero shell mode. The same argument works even if the protected clusters remain completely unsplit. [Complex-incidence projection on nested convex-hull families](complex-incidence-shape-projection.md) · [Interior layer representation](finite-list-interior-layer-test.md)

For real incidence the all-frequency good parameters even contain an open dense subset of the small interval. At each \(t,d\) the upstream point of \(K_t\) has outward normal \(-d\). Its outward normal ray hits the boundary of the larger strictly convex \(D_t\) at a unique positive distance, at a point \(q(t,d)\) depending continuously on \(t,d\); the starting point is interior to \(D_t\), so the exit is transverse. At fixed \(t\) this distance stays in a compact subinterval of \((0,\infty)\) for all directions. The reflected-ray expansion at normal incidence has leading scattered modulus \(\det(I+2s\,\mathrm{II})^{-1/2}<1\) at that distance \(s\), uniformly in \(d\) for the fixed positively curved body. Hence for each \(t\), all sufficiently large real \(k\) satisfy \(\inf_d|U_{K_t}(k,d,q(t,d))|\ge c_t>0\). The closed parameter sets defined by this last inequality with \(c_t\) replaced by \(1/p\) and with all \(k\ge p\) cover the interval for integer \(p\). Closedness uses continuity at each fixed \(k,d\), including movement of the evaluation point a positive distance outside \(K_t\). Every open subinterval therefore has a smaller open subinterval with one common high-frequency threshold by Baire. Inside a compact subinterval of the latter there are only finitely many exceptional \(t\) at \(k\le p\): only finitely many branches can enter those energies there by the relative derivative bound referenced above, and their discrete exceptional sets are locally closed analytic zero sets. Removing these finitely many points leaves open subintervals of parameters safe at every real \(k,d\). This uses only fixed-body high-frequency asymptotics and does not assume a uniform asymptotic theorem for a varying geometry. [Three-dimensional reflected-ray expansion](../Schiffer_Ansh/scratchpad/reflected-ray-audit.md) · [Uniformity over direction for each fixed body](homothetic-single-wave-all-frequencies.md)

The two prescribed matrices concern a specific pair. In particular their eigenvalue multiplicities impose no upper bound on the multiplicity of a still possible collision for a different pair.

## An exact localized translation test for one proposed nested pair

Assume \(K\Subset D^\circ\), with \(C^2\) walls, connected exteriors, connected outer interior, and connected shell \(C=D^\circ\setminus K\). Let \(I=e^{ikd\cdot x}\). For a nonzero complex Dirichlet eigenfunction \(V\) of \(C\) at \(k^2\), write \(q=\partial_{\nu_K}V,\ p=\partial_{\nu_D}V\), with normals out of the respective solids. Use the outgoing single layer for \(-(\Delta+k^2)\). Green representation gives \(V=P+w\) in the shell with \(P=S_{\partial D}p\) regular throughout \(D^\circ\) and \(w=-S_{\partial K}q\) outgoing. Define \(H=P-I\). The pair matches for this wave precisely when some such \(V\) has \(H=0\). Indeed at a match \(V=U_K|_C\) and the zero extension of \(U_D\) inside \(D\) is \(I-S_{\partial D}p\). Conversely \(P=I\) gives this exterior field the traces \((0,p)\) on the outer wall. Gluing it to \(V\) produces the physical solution for \(K\).

Choose any one connected wall component \(\Gamma\) of \(K\) and a smooth \(G\) with \(K\subset G\Subset D^\circ\). For restrictions of smooth ambient cutoffs \(\chi\), put \(w_\chi=-S_\Gamma(\chi q)\), \(Z_\chi=H+w_\chi\) near \(\Sigma=\partial G\), and \(T_af(x)=f(x+a)\). With \(b(f,g)=\int_\Sigma(f\partial_\nu g-g\partial_\nu f)\), the bilinear Green form, one has
\[
 b(Z_\chi,T_a Z_\chi)=\int_\Gamma\chi(y)q(y)\,[H(y-a)-H(y+a)]\,dS_y
\]
for small real translations. The two regular fields pair to zero inside \(G\), and the two outgoing fields pair to zero outside. The sign of each cross term follows from \((\Delta+k^2)w_\chi=\chi q\,dS|_\Gamma\).

**First and third derivatives at \(a=0\) suffice.** If they all vanish for every \(\chi\), then \(q\nabla H=qD^3H=0\) on \(\Gamma\). Boundary Cauchy uniqueness makes \(\{q\ne0\}\) dense there. The Hessian of \(H\) is consequently constant on the connected wall and annihilates all its tangent spaces. These spaces together span \(\mathbb R^n\), since a compact boundaryless hypersurface cannot lie in an affine hyperplane. Thus \(\Delta H=0\) there. The Helmholtz equation gives \(H=0\) on the wall and \(\nabla H=0\) supplies the other Cauchy trace. Unique continuation gives \(P=I\) throughout \(D^\circ\). Conversely this identity makes every displayed flux zero.

For shell multiplicity \(m\) the derivative tests are polynomials in the complex coefficients of \(V\) with only linear and homogeneous quadratic terms. At most \(m+m(m+1)/2\) tests selected from the family span them all. This count concerns the prescribed form of the flux tests. The direct condition \(P=I\) is already affine linear, and at most \(m+1\) suitably selected point evaluations in any open subset of \(D^\circ\) test it on this finite-dimensional space. Neither count limits the number of possible geometries before the pair is specified.

## A resonant shell passing its own optical theorem and both translation forces

For every prescribed \(k>0,d\in S^2\) there are two strictly nested, strictly convex, real analytic sound-soft solids \(K\Subset O^\circ\) and a complex Dirichlet eigenfunction \(U\) of their connected shell at \(k^2\) with independent real and imaginary parts. Write \(q=\partial_{\nu_K}U\), where \(\nu_K\) points out of the material, and take the actual Fourier transform of this conormal in the three-dimensional scattering convention
\[
 F(\omega)=-\frac1{4\pi}\int_{\partial K} e^{-ik\omega\cdot y}q(y)\,dS_y,\qquad M=\int_{S^2}|F|^2\,d\omega .
\]
This is the far pattern of the outgoing negative single layer with density \(q\). Green's identity on the shell gives exactly the same pattern from the outer conormal with its solid normal. Then \(M>0\), \(F(d)F(-d)\ne0\), and the following identities hold simultaneously:
\[
 M=\frac{4\pi}{k}\Im F(d),\qquad
 \int_{\partial K}\nu_K |q|^2=2k^2\int_{S^2}(\omega-d)|F|^2,\qquad
 \int_{\partial K}\nu_K q^2=-8\pi ik\,d F(-d).
\]
In particular the net wall pressure in direction \(-d\) is strictly positive. These wall integrals agree on both walls by the shell translation identity. Every nonzero real quadrature of \(U\) also obeys the directional cut identity and strict one-wall inequality in the finite-list manuscript, for every direction. This follows directly by applying the Green formula there to these two smooth Dirichlet walls and to that real eigenfunction.

Yet the axial quadratic angular moment computed in the same shell is zero, whereas the value required by this very \(F\) is strictly negative. Thus the shell field fails a necessary physical condition. Its azimuthal dependence also distinguishes it directly from the axial plane-wave solution for the spherical inner obstacle.

### Restoring a three-sector resonance

For the construction take \(d=-e_z\), let \(\kappa\) be the first positive zero of the spherical Bessel function \(j_4\), and start with the unit ball. In the sector of real fields of form \(b(\rho,z)\cos(m\varphi)\), for \(m=0,2,4\), the eigenvalue \(\kappa^2\) is simple with normalized field \(\phi_m=c_m j_4(\kappa r)P_4^m(\cos\vartheta)\cos(m\varphi)\). Here \(\rho=(x^2+y^2)^{1/2}\).

For a direct check of isolation, higher degrees have strictly greater first radial eigenvalue by comparison of the interval potentials \(l(l+1)/r^2\) for \(rj_l(kr)\). Adjacent orders cannot vanish simultaneously by the recurrence and the nonzero Wronskian. A common zero of \(j_4,j_2\) would also kill \(j_3\). A common zero of \(j_4,j_1\) would give \(x=\sqrt{35}\) by the two-step recurrence and \(j_2(x)\ne0\). But \(\kappa>2\pi\), since even the first zero of \(j_3\) is greater than \(2\pi\): its second zero is strictly greater than \(2\pi\) by interval potential comparison with degree zero, it is positive near zero, and \(j_3(2\pi)=(1-15/(2\pi)^2)/(2\pi)>0\). At any positive zero \(x=n\pi\) of \(j_0\), \(j_4(x)=(10x^2-105)\cos(x)/x^4\ne0\).

Fix \(s>0\) small enough that
\[
 2<s\kappa j_4'(\kappa s)/j_4(\kappa s)<4.
\]
Indeed \(j_4(z)=z^4(1-z^2/22+O(z^4))/9!!\). Remove the ball of radius \(a\) centered at \(p=s e_z\). Restore the three sector eigenvalues to exact equality using two real analytic axisymmetric radial perturbations of the outer unit sphere.

Here are details of the tuning. On the normal sphere write \(g_m(\cos\vartheta)\) for the azimuthal average of the square of the normalized degree-four real spherical harmonic for sector \(m\). The functions \(g_0,g_2,g_4\) are linearly independent since their respective vanishing orders as functions of \(1-\cos\vartheta\) at the north pole are \(0,2,4\). Use \(g_2-g_0,g_4-g_0\) as the two outer radial velocities. The radial part of the normalized ball eigenfunctions is common to the three sectors. The Dirichlet Hadamard formula therefore gives a nonzero common scalar times the positive definite Gram matrix of the two differences as the Jacobian of \((\lambda_2-\lambda_0,\lambda_4-\lambda_0)\) at the unperforated ball. The outer radial graph remains strictly convex and analytic for small controls.

For clarity the two controls can be retuned as the inner hole shrinks, without differentiating at the zero-radius hole. Within each sector, the simple eigenvalues and their outer-boundary normal derivatives converge uniformly on a small compact neighborhood of the outer controls to their unperforated counterparts as \(a\downarrow0\). To see sequential compactness, pull the varying outer boundaries back by diffeomorphisms identical near the hole. Zero extensions of normalized modes are bounded in \(H^1\). Min-max upper bounds come from cutting off a finite set of smooth eigenfunctions near the point with cutoff energy \(O(a)\), in each sector. The usual weak compactness and strong \(L^2\) convergence give the matching lower bounds and convergence to the simple mode, with locally fixed signs. Equivalently one can use the same argument for every convergent sequence of outer controls. Elliptic estimates on a fixed exterior boundary collar then give convergence in \(C^1\) up to that wall after pullback. The Hadamard control derivatives converge uniformly too, including the small radial-graph normal-speed factor. Thus the difference maps converge in \(C^1\) as functions of the two controls. The inverse function theorem with parameters, or the uniform contraction argument after multiplying by the inverse limiting Jacobian, gives small controls tending to zero with both differences exactly zero. The wave number \(k_a\) of the resulting cluster tends to \(\kappa\). Denote the three normalized real modes by \(v_m\). Their smooth traces on every fixed sphere \(S_b(p)\) inside the original ball converge to the traces of \(\phi_m\).

### Signed pressures at the small sphere

Put \(S_m(\xi)=\Re(\xi_x+i\xi_y)^m\) on \(S^2\), with \(S_0=1\). The first two homogeneous Taylor terms of \(\phi_m(p+y)\) are
\[
 f_m(s)\Re(y_x+i y_y)^m+
 f'_m(s)y_z\Re(y_x+i y_y)^m,\qquad
 f_m(s)=c'_m j_4(\kappa s)/s^m,\quad c'_m\ne0.
\]
This follows from \(P_4^m(t)=(-1)^m(1-t^2)^{m/2}P_4^{(m)}(t)\) and \(P_4^{(m)}(1)\ne0\). Both displayed homogeneous terms are harmonic.

On the inner sphere, the outward-from-material conormal of \(v_m\) has the exact-sector asymptotic in \(L^2(S^2)\)
\[
 q_m(p+a\xi)=a^{m-1}A_{m,a}S_m(\xi)
 +a^m B_{m,a}\xi_z S_m(\xi)+O_{L^2}(a^{m+1}),\quad
 A_{m,a}\to(2m+1)f_m(s),\quad B_{m,a}\to(2m+3)f'_m(s).
\]
The quantities \(A_{m,a},B_{m,a}\) are the actual rescaled coefficients; the convergence rate of the first coefficient is immaterial because its square has zero axial moment exactly.

For the estimate choose fixed \(b>0\) with \(k_a b<1/4\). On \(a<|x-p|<b\) separate in spherical harmonics about \(p\); no angular order \(l<m\) occurs. For each order the trace on \(S_b(p)\) is multiplied at \(S_a(p)\) by \(R_l'(a)/R_l(b)\), where
\[
 R_l(r)=j_l(k_a r)-\frac{j_l(k_a a)}{y_l(k_a a)}y_l(k_a r),\qquad
 R_l'(a)=-\frac1{k_a a^2 y_l(k_a a)} .
\]
The last equality is the spherical Bessel Wronskian. For each fixed \(l\) this transfer equals \(a^{l-1}(2l+1)[k_a^l/(2l+1)!!]/j_l(k_a b)\,(1+o(1))\). Since the unperforated limiting field is regular across \(p\), its degree-\(l\) trace at radius \(b\) is \(j_l(\kappa b)\) times the corresponding regular expansion coefficient. This gives the two stated limits from the two Taylor terms. For the remaining harmonics use
\[
 |R_l'(a)/R_l(b)|\le C(2l+1)\,a^{l-1} b^{-l}.
\]
Indeed for \(0<z<1/4\), \(j_l(z)\) is comparable to \(z^l/(2l+1)!!\) and \(-y_l(z)\) to \((2l-1)!!z^{-l-1}\), with absolute comparison constants. These bounds follow from the small-argument series (or the large-order fixed-bounded-argument estimates and the finitely many low orders). The reflected term in \(R_l(b)\) divided by \(j_l(k_ab)\) is consequently \(O((a/b)^{2l+1})\) uniformly. Bounded \(L^2\) trace on \(S_b(p)\) then controls the entire tail \(l\ge m+2\) by \(O_{L^2}(a^{m+1})\).

Write \(P_m=e_z\cdot\int_{\partial K}\nu_K q_m^2\). The force is axial by the azimuthal integral. Integrating the square using the area factor \(a^2\) gives
\[
 P_m=2(2m+1)(2m+3)\Big(\int_{S^2}\xi_z^2 S_m^2\,d\xi\Big)
       a^{2m+1} f_m(s)f'_m(s)+o(a^{2m+1}).
\]
The otherwise larger term vanishes by equatorial oddness. Our fixed \(s\) gives \(P_0>0,P_2>0,P_4<0\) for every sufficiently small \(a\), because \(f_m'/f_m=(s\kappa j_4'/j_4-m)/s\). For \(m=0\) the Fourier formula also gives uniformly
\[
 h_0(\omega)=-a e^{-ik_a \omega\cdot p}(f_0(s)+o(1)),\qquad
 \|h_0\|_2^2=O(a^2),
\]
where \(h_m\) denotes the far pattern of the mode's own negative inner single layer. In particular \(h_0(\pm e_z)\ne0\).

### Satisfying all three identities

Fix sufficiently small \(a\) and write \(k=k_a\). Set \(w=v_2+\sqrt{-P_2/P_4}\,v_4\). All three integrated mixed forces \(\int\nu_K q_i q_j\) with distinct \(i,j\in\{0,2,4\}\) vanish. Indeed the nonzero azimuthal frequencies of each cross product have absolute value at least two, and the normal has only frequencies \(0,\pm1\). Hence the real field \(w\) has exactly zero force. Its far field \(h_w\) is nonzero. The inner ball has first Dirichlet eigenvalue \(\pi^2/a^2>k^2\); if its single layer were zero outside by Rellich, continuity would give zero trace, interior uniqueness and the jump would force zero density, and boundary Cauchy uniqueness would force \(w=0\).

Let \(V=v_0+iT w\). Since the Fourier patterns have their respective cosine azimuthal modes, \(\|h_0+iT h_w\|_2^2=\|h_0\|_2^2+T^2\|h_w\|_2^2\). Also \(\int\omega|h_0+iT h_w|^2=0\): each real density has an antipodally even intensity, and the cross term between \(0\) and \(2,4\) integrates to zero against all coordinate functions. The axial values \(h(\pm e_z)\) of \(h=h_0+iTh_w\) are precisely \(h_0(\pm e_z)\), and \(h(-d)=\overline{h(d)}\) since \(q_0\) is real. Since \(P_0\asymp a\) and \(\|h_0\|_2^2=O(a^2)\), there is a positive \(T\) giving \(m=\|h\|_2^2=P_0/(2k^2)\).

Both vector forces of \(V\), the Hermitian and the bilinear one, now equal \(P_0e_z=-2k^2m d\). Put
\[
 A=\frac{4\pi i\,\overline{h(d)}}{k m},\qquad U=AV,\quad F=Ah .
\]
Then \(|A|^2m=(4\pi/k)\Im(Ah(d))\), proving the optical theorem. The Hermitian force scales by \(|A|^2\). The bilinear one scales by \(A^2\) and \(2k^2m A=8\pi ik h(-d)\), proving its exact asserted value. For an independent sign check, for the physical field let \(Z=(a\cdot\nabla-ik a\cdot d)U\). At the soft wall the bilinear Green flux \(b(U,Z)=\int(U\partial_\nu Z-Z\partial_\nu U)\) is \(-\int(a\cdot\nu)q^2\), and at infinity it equals \(-4\pi Z^\infty(-d)=8\pi ik(a\cdot d)F(-d)\). The optical theorem uses the same \(e^{ikr}F/r\) convention.

The bilinear torque about the origin is zero on the inner sphere, since \(x\times\nu_K=p\times\nu_K\) and \(p\) is axial. Its prescribed value \(-8\pi d\times\nabla_\omega F(-d)\) is also zero, since the axisymmetric smooth term has zero spherical gradient at the pole and the two other azimuthal modes have order at least two there. The Hermitian torque about the incidence axis likewise vanishes in the wall and in the angular integral by azimuthal sine/cosine orthogonality.

### A quadratic moment distinguishes the fitted shell field

The axial physical moment identity in the same convention reads
\[
 \int_{\partial K}\nu_z \,e_z\cdot\Im(\bar q\nabla_\Gamma q)\,dS
   = k^3\int_{S^2}(\omega_z^2-1)|F(\omega)|^2\,d\omega .
\]
The right side is strictly negative since \(F\) is continuous and nonzero. The left side is exactly zero: the real and imaginary parts before multiplication by \(A\) have angular orders \(0\) and \(2,4\), and both \(\nu_z\) and the tangential differential operator \(e_z\cdot\nabla_\Gamma\) preserve azimuthal order on the sphere. Multiplication by \(A\) scales the phase current by \(|A|^2\). One can also derive the required identity using the outgoing field \(Z=(\partial_z-ikd_z)U\) and its outgoing flux \(k\int|Z^\infty|^2\), then inserting the first-moment force already checked. Thus the failed second moment uses the same pattern that passes the lower moments.

Finally a rotation and a common dilation give any prescribed \(k,d\). Under \(x'=Lx\) one has \(k'=k/L,\ q'=q/L,\ F'=LF\), which preserves the three displayed identities as well as the strict sign of the second-moment defect.

The particular two solids are in fact distinguished at the tuned frequency by every plane-wave direction, irrespective of the chosen trial shell mode. For an axial incidence, rotational invariance gives an axisymmetric native total for the inner sphere. The tuned eigenvalue is simple in that real sector by the construction. A match would put both real phases there, although they are independent by exterior continuation and the incident asymptotics. For an oblique incidence a match would give an entire circle of matching directions by rotating both solids. Restrictions of the total fields for any finite set of distinct matching directions to the shell are complex-linearly independent. A relation would propagate throughout the inner sphere's exterior, making the corresponding finite sum of distinct plane waves outgoing; averaging its squared modulus on expanding balls gives the sum of the squared coefficient magnitudes, while the outgoing remainder has vanishing spatial mean square. An entire circle hence contradicts finite shell multiplicity. These arguments distinguish the pair using all of its geometry.

The two walls supply the same conormal far field throughout this construction. [Translation and torque](../Schiffer_Ansh/scratchpad/nested-translation-and-torque-pencil.md) · [Wall momentum tensors](../Schiffer_Ansh/scratchpad/plane-wave-wall-momentum-tensors.md) · [Higher angular moments](../Schiffer_Ansh/scratchpad/even-angular-flux-of-a-shell.md) · [Nested contact and pressure](../Schiffer_Ansh/scratchpad/nested-contact-and-pressure.md)
