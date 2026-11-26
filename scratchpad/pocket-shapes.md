# Pocket shapes: explicit classes that no soft obstacle can carry as a nodal pocket

Setting as in [unconditional-leads.md](unconditional-leads.md). Here \(D\) is an
admissible soft obstacle and \(E_D\) its (connected) exterior. The total field is
\(u=e^{ikx\cdot d}+u^s\). A **pocket** is a nonempty bounded open set
\(W\subset E_D\) with \(u=0\) on \(\partial W\cap E_D\). It is **disjoint** if
\(\overline W\subset E_D\) and **attached** otherwise; for an attached pocket,
\(u=0\) on \(\partial W\cap\partial D\) by the boundary condition anyway. Every
one-wave soft collision produces a pocket: by Remark 2 of the PDF, each
component of \(D^*=(\mathbb R^N\setminus G)\setminus\overline{D_2}\) is a pocket
(disjoint or attached) of \(D_2\).

## Results at a glance

| # | Statement | Status |
|---|---|---|
| A | No pocket, disjoint **or attached**, is congruent to a member of the class \(\mathcal E_N\) of "entire-type" domains (defined below) | proved, any \(N\ge2\) |
| A1 | Balls lie in \(\mathcal E_N\) | proved |
| A2 | **Prolate and oblate spheroids** lie in \(\mathcal E_3\) | proved (self-contained) |
| A3 | Every compact Euclidean **Coxeter polytope** lies in \(\mathcal E_N\). In 3D: boxes, prisms over the three crystallographic triangles, the three Coxeter tetrahedra | proved |
| A4 | \(\mathcal E\) is closed under products and under Coxeter chambers of reflection symmetries. Hence ellipses, cylinders, elliptic cylinders, half-balls, ball sectors of angle \(\pi/m\), half-spheroids and similar shapes are in \(\mathcal E\) | proved |
| A5 | Triaxial ellipsoids lie in \(\mathcal E_3\) | **proved** in [pocket-curves.md](pocket-curves.md) (E1–E3): the separation lemma follows from exact commuting Stäckel operators |
| M | In \(\mathbb R^3\), \(e^{ikx\cdot d}+\sum_{p\in P}M_p\), with \(P\) finite and each \(M_p\) a finite-order outgoing multipole at \(p\), vanishes on **no** real-analytic surface patch. This holds for any number of centres and generalises experiment 34 (one centre) | proved, using Ax's theorem (1971) |
| B | (from M) In \(\mathbb R^3\), no pocket field continues to \(\mathbb R^3\) minus finitely many points with finite-order singularities. So **spherical shells** (and their Coxeter chambers) are excluded as pockets, and so is every \(W\) whose eigenfunctions have this property | proved |

Everything holds for attached pockets too, so these results restrict the
discrepancy set of any hypothetical one-wave collision. What remains open is
listed in the last two sections.

---

## 0. Two basic lemmas

**Lemma 0 (a pocket field is a Dirichlet eigenfunction).** Let \(W\) be a pocket.
Then \(\varphi:=u|_W\in H^1_0(W)\), \(\varphi\not\equiv0\), and
\(\Delta\varphi+k^2\varphi=0\) in \(W\).

*Proof.* \(u\) is continuous on \(\overline{E_D}\) (the boundary is \(C^2\)) and in
\(H^1(W)\), and it vanishes on all of \(\partial W\). For an arbitrary bounded open
set, a function that is continuous on \(\overline W\), lies in \(H^1(W)\) and
vanishes on \(\partial W\) belongs to \(H^1_0(W)\): apply
\((\Re u-\epsilon)^+-(\Re u+\epsilon)^-\), which has compact support in \(W\), and
likewise to \(\Im u\). If \(\varphi\equiv0\), unique continuation in the connected
set \(E_D\) gives \(u\equiv0\), which contradicts \(u-e^{ikx\cdot d}\to0\) at
infinity. \(\square\)

**Lemma 1 (lead 5, sharpened).** Suppose there are a nonempty open \(V\subset E_D\)
and an entire Helmholtz solution \(\Phi\) on \(\mathbb R^N\) with \(u=\Phi\) on
\(V\). Then we have a contradiction.

*Proof.* \(E_D\) is connected, so \(u=\Phi\) on \(E_D\). Hence
\(w:=\Phi-e^{ikx\cdot d}\) is an entire solution that equals \(u^s\) near
infinity and is therefore radiating. Expand \(w\) about \(0\). For \(|x|>R\),
\(w=\sum a_{lm}h^{(1)}_l Y_{lm}\) (radiating) and \(w=\sum b_{lm}j_l Y_{lm}\)
(entire), with the radial factors in the \(N\)-dimensional normalisation.
Comparing coefficients gives \(a_{lm}h_l(kr)=b_{lm}j_l(kr)\) for all \(r>R\). Since
\(h_l\) and \(j_l\) are linearly independent, \(a=b=0\). So \(u=e^{ikx\cdot d}\) on
\(E_D\), which has modulus 1 and cannot vanish on \(\partial D\neq\emptyset\).
\(\square\)

**Definition.** \(\mathcal E_N\) is the class of bounded open \(W\subset\mathbb R^N\)
such that, for every \(k>0\), every weak Dirichlet eigenfunction
\(\varphi\in H^1_0(W)\) with \(\Delta\varphi+k^2\varphi=0\) is the restriction of an
entire Helmholtz solution on \(\mathbb R^N\). The class is invariant under rigid
motions.

**Theorem A.** If \(W\) is congruent to a member of \(\mathcal E_N\), then no
admissible soft obstacle in \(\mathbb R^N\), at any \(k\) and \(d\), has \(W\) as a
pocket, disjoint or attached. Equivalently, no component of the discrepancy set
\(D^*\) of a one-wave soft collision is congruent to a member of \(\mathcal E_N\).

*Proof.* Lemma 0, the definition, and Lemma 1 with \(V=W\). \(\square\)

No analytic continuation along paths is used. The only continuation is unique
continuation of \(u\) inside the connected set \(E_D\), with the entire function
\(\Phi\) as the candidate. This is why attached pockets are covered too: all we
need is \(W\subset E_D\) open and \(u|_W\in H^1_0(W)\).

---

## 1. Members of \(\mathcal E\)

### A1. Balls (any \(N\))

Let \(W=B(c,a)\) and \(\varphi\in H^1_0\) an eigenfunction. Then \(\varphi\) is smooth on
\(\overline W\) and zero on \(\partial W\). On each sphere \(|x-c|=r\), expand
\(\varphi=\sum f_{lm}(r)Y_{lm}\). Each \(f_{lm}\) solves the radial Bessel equation,
is bounded at \(r=0\), and so equals \(c_{lm}r^{1-N/2}J_{l+N/2-1}(kr)\); also
\(f_{lm}(a)=0\). Hence \(c_{lm}\neq0\) only for the finitely many \(l\) with
\(J_{l+N/2-1}(ka)=0\) (finitely many because \(j_{\nu,1}>\nu\)). So \(\varphi\) is a
finite sum of the entire functions \(r^{1-N/2}J_{l+N/2-1}(kr)Y_{lm}\). \(\square\)

### A2. Spheroids (\(N=3\)): a self-contained proof

**Theorem A2.** Every prolate or oblate spheroid lies in \(\mathcal E_3\).

*Prolate case.* Take the semi-axes \(b,b,a\) with \(a>b\), \(f=\sqrt{a^2-b^2}\) and
\(c=kf\). Use the coordinates
\(x_1+ix_2=f\sqrt{(\xi^2-1)(1-\eta^2)}\,e^{i\phi}\), \(x_3=f\xi\eta\), with
\(\xi\ge1\) and \(|\eta|\le1\). The spheroid is \(E=\{\xi<\xi_0\}\) with
\(\xi_0=a/f\). Multiplying \(\Delta+k^2\) by \(f^2(\xi^2-\eta^2)\) and using
\(\frac{\xi^2-\eta^2}{(\xi^2-1)(1-\eta^2)}=\frac1{\xi^2-1}+\frac1{1-\eta^2}\), the
\(m\)-th azimuthal mode \(u_m(\xi,\eta)\) of a solution satisfies
\[
B_m u_m=A_m u_m,\quad
B_m=\partial_\xi(\xi^2-1)\partial_\xi-\tfrac{m^2}{\xi^2-1}+c^2\xi^2,\quad
A_m=-\partial_\eta(1-\eta^2)\partial_\eta+\tfrac{m^2}{1-\eta^2}+c^2\eta^2 .
\]

*Step 1 (angular functions are entire).* \(A_m\) is self-adjoint on
\(L^2(-1,1)\) with compact resolvent. It has simple eigenvalues \(\lambda_{mn}\)
and a complete orthonormal set of bounded eigenfunctions \(S_{mn}\) (DLMF §30).
Write \(S=(1-\eta^2)^{|m|/2}F\). Then \(F\) solves
\[
(1-t^2)F''-2(|m|+1)tF'+(\lambda-|m|(|m|+1)-c^2t^2)F=0 ,
\]
whose only finite singular points are \(t=\pm1\), with exponents \(0\) and
\(-|m|\). Boundedness of \(S\) forces \(F\) to be the exponent-0 Frobenius solution
at both \(\pm1\), so \(F\) is analytic at \(\pm1\). It continues analytically along
every path in \(\mathbb C\setminus\{\pm1\}\), with trivial monodromy around each
singular point (since \(F\) is holomorphic in a disc there). Hence **\(F\) is
entire**. By simplicity of the spectrum and the symmetry \(\eta\to-\eta\),
\(F(-t)=\varepsilon F(t)\) with \(\varepsilon=\pm1\).

*Step 2 (separated products are entire).* The radial equation \(B_mR=\lambda R\)
is the same ODE as \(A_mS=\lambda S\). Thus \(R(\xi):=(\xi^2-1)^{|m|/2}F(\xi)\)
solves it, and up to scalars it is the unique solution bounded at \(\xi=1^+\):
the other exponent is \(-|m|/2\), or a logarithm when \(m=0\). Now
\[
R(\xi)S(\eta)e^{im\phi}=f^{-|m|}(x_1\pm ix_2)^{|m|}\,F(\xi)F(\eta),\qquad
\xi\eta=\frac{x_3}{f},\quad \xi^2+\eta^2=1+\frac{|x|^2}{f^2}.
\]
\(F(t_1)F(t_2)\) is invariant under the reflection group generated by
\((t_1,t_2)\mapsto(t_2,t_1)\) and \((t_1,t_2)\mapsto(-t_2,-t_1)\), which uses
\(\varepsilon^2=1\). By Chevalley's theorem (applied to power series), it is an
entire function \(G(t_1t_2,\,t_1^2+t_2^2)\) of the basic invariants. So the
product equals \(f^{-|m|}(x_1\pm ix_2)^{|m|}G(x_3/f,\,1+|x|^2/f^2)\). This is an
entire function on \(\mathbb R^3\) (indeed on \(\mathbb C^3\)) that solves Helmholtz
in \(E\), and hence everywhere.

*Step 3 (eigenfunctions are finite sums of products).* Let \(\varphi\) be an
eigenfunction. It is smooth on \(\overline E\) because \(\partial E\) is analytic.
For \(1<\xi<\xi_0\) put
\(g(\xi)=\int_{-1}^1\varphi_m(\xi,\eta)S_{mn}(\eta)\,d\eta\).

* Near the axis, \(\varphi_m=(1-\eta^2)^{|m|/2}\times\)(a smooth function of
  \(\rho^2,x_3\)), and the same form holds for \(S_{mn}\). So the boundary terms
  \((1-\eta^2)(\partial_\eta\varphi_m S-\varphi_mS')\) vanish at \(\eta=\pm1\), and
  \(B_mg=\int (A_m\varphi_m)S=\lambda_{mn}g\).
* \(|g|\le\sup|\varphi|\), so \(g\) is bounded at \(\xi=1\). Hence
  \(g=a_{mn}R_{mn}\).
* \(g(\xi)\to0\) as \(\xi\to\xi_0\). So \(a_{mn}\neq0\) only if \(F_{mn}(\xi_0)=0\).

Each such product lies in the eigenspace, and products for distinct \((m,n)\)
are linearly independent (Fourier in \(\phi\), orthogonality in \(\eta\)). The
eigenspace is finite-dimensional, so only finitely many \(a_{mn}\neq0\). Then
\(\varphi=\sum a_{mn}R_{mn}S_{mn}e^{im\phi}\) on every slice, hence on \(E\), and
\(\varphi\) is entire.

*Oblate case.* Use \(x_1+ix_2=f\sqrt{(\xi^2+1)(1-\eta^2)}e^{i\phi}\),
\(x_3=f\xi\eta\), and replace \(c^2\eta^2\) by \(-c^2\eta^2\) in \(A_m\). The radial
equation in \(\xi\) is the angular equation in \(\tau=i\xi\), so
\(R(\xi)=(1+\xi^2)^{|m|/2}F(i\xi)\). The focal disk \(\xi=0\) is not a singular
point of the ODE. The regularity condition is instead the double cover: the
parameters \((\xi,\eta)\) and \((-\xi,-\eta)\) give the same point, so
\(g(-\xi)=\varepsilon g(\xi)\). The radial ODE is regular on \(\mathbb R\) and even,
so each parity class is one-dimensional and \(g=aR\). The product is
\(f^{-|m|}(x_1\pm ix_2)^{|m|}G(ix_3/f,\,1-|x|^2/f^2)\), using
\(\eta^2-\xi^2=1-|x|^2/f^2\). The rest of the argument is unchanged. \(\square\)

*Numerical check* (`pocket_shapes_check.py`, output in `pocket_shapes_check.txt`;
floating point). The products \((x_1+ix_2)^mF(\xi)F(\eta)\) (prolate) and
\((x_1+ix_2)^mF(i\xi)F(\eta)\) (oblate) were evaluated at random points in
\([-4,4]^3\) and next to the focal segment, the focal circle and the axis. Here
\(F\) was evaluated by integrating its ODE along complex paths that avoid
\(\pm1\). The finite-difference Helmholtz residuals are \(10^{-8}\) to
\(3\cdot10^{-6}\) relative, which is \(O(h^2)\). At a radial zero \(\xi_0\), the
products vanish on the spheroid \(\{\xi=\xi_0\}\) to \(10^{-11}\) or better. These
are genuine spheroid eigenfunctions with explicit entire extensions.

### A3. Coxeter polytopes (any \(N\)): reflection, with no completeness theorem needed

**Theorem A3.** Let \(W\) be a compact Euclidean Coxeter polytope, meaning a
bounded convex polytope all of whose dihedral angles are \(\pi/m\) with integer
\(m\ge2\). Then \(W\in\mathcal E_N\). In \(\mathbb R^3\) these are: the boxes; the
prisms over the triangles with angles \((\pi/3,\pi/3,\pi/3)\),
\((\pi/2,\pi/4,\pi/4)\) or \((\pi/2,\pi/3,\pi/6)\); and the three Coxeter tetrahedra
(of types \(\tilde A_3,\tilde B_3,\tilde C_3\)).

*Proof.* By Coxeter's theorem, the group \(G\) generated by the reflections in
the facets is discrete, and \(W\) is a fundamental domain. Let \(\varphi_0\) be the
zero extension of \(\varphi\in H^1_0(W)\), which lies in \(H^1(\mathbb R^N)\). Put
\(\tilde\varphi=\sum_g\det(g)\,\varphi_0\circ g^{-1}\). This sum is locally finite,
so \(\tilde\varphi\in H^1_{loc}(\mathbb R^N)\).

For \(\psi\in C_c^\infty(\mathbb R^N)\), set
\(\Psi=\sum_g\det(g)\,\psi\circ g\) (locally finite). Then
\[
\int(\nabla\tilde\varphi\cdot\nabla\psi-k^2\tilde\varphi\psi)
=\int_W(\nabla\varphi\cdot\nabla\Psi-k^2\varphi\Psi).
\]
If \(r\) is the reflection in a mirror, then \(\Psi\circ r=-\Psi\), so \(\Psi\)
vanishes on every mirror and hence on \(\partial W\). Thus \(\Psi|_W\) is a
Lipschitz function vanishing on \(\partial W\), so it lies in \(H^1_0(W)\), and
the right side is \(0\). Hence \(\tilde\varphi\) is a weak, and therefore
analytic, Helmholtz solution on all of \(\mathbb R^N\). \(\square\)

### A4. Closure properties

**(a) Products.** If \(W_1\in\mathcal E_{N_1}\) and \(W_2\in\mathcal E_{N_2}\), then
\(W_1\times W_2\in\mathcal E_{N_1+N_2}\).

*Proof.* Let \((e_n,\mu_n)\) be the Dirichlet eigenpairs of \(W_2\) and
\(c_n(x)=\int\varphi(x,y)e_n(y)\,dy\). Testing the weak equation with
\(\chi\otimes e_n\) shows \(c_n\in H^1_0(W_1)\) and
\(\Delta c_n+(k^2-\mu_n)c_n=0\). By positivity of the Dirichlet Laplacian,
\(c_n=0\) whenever \(\mu_n\ge k^2\). So \(\varphi=\sum_{\mu_n<k^2}c_n\otimes e_n\) is a
finite sum of products of entire functions. \(\square\)

**(b) Coxeter chambers.** Let \(\hat W\in\mathcal E_N\), let \(G\) be a finite
reflection group preserving \(\hat W\), let \(C\) be a chamber of \(G\), and put
\(W=\hat W\cap C\). Then \(W\in\mathcal E_N\).

*Proof.* Same as A3, with \(\psi\in C_c^\infty(\hat W)\). Then \(\Psi\) vanishes
near \(\partial\hat W\) and on the mirrors, so \(\Psi|_W\in H^1_0(W)\). Hence
\(\tilde\varphi\) is a Dirichlet eigenfunction of \(\hat W\), and therefore
entire. \(\square\)

**(c) Ellipses lie in \(\mathcal E_2\)** (so elliptic cylinders lie in \(\mathcal E_3\)
by (a), since intervals lie in \(\mathcal E_1\)). Use \(x=c\cosh\xi\cos\eta\),
\(y=c\sinh\xi\sin\eta\), and expand on each confocal ellipse in the complete set
\(\{ce_n,se_n\}\) of \(L^2(0,2\pi)\).

* The parameters \((\xi,\eta)\) and \((-\xi,-\eta)\) give the same point. So the
  coefficient of \(ce_n\) (respectively \(se_n\)) is an even (respectively odd)
  solution of the modified Mathieu equation, hence a multiple of \(ce_n(i\xi)\)
  (respectively \(se_n(i\xi)\)).
* The products are entire. For example, \(ce_{2n}(t)=F(\cos2t)\) with \(F\)
  entire, and \(F(\cos2t_1)F(\cos2t_2)\) is a symmetric function of
  \(\cos2t_1,\cos2t_2\). With \(t_1=\eta\), \(t_2=i\xi\), the sum and product of
  \(\cos^2t_1,\cos^2t_2\) are \(1+(x^2+y^2)/c^2\) and \(x^2/c^2\).
* The prefactors in the other parity classes are \(\cos t_1\cos t_2=x/c\),
  \(\sin t_1\sin t_2=iy/c\), and their product.

Finiteness follows as in A2. This makes rigorous the "ellipse pockets are
impossible" remark of lead 5.

*Examples in \(\mathbb R^3\):* solid circular and elliptic cylinders (disk or
ellipse \(\times\) interval); half-balls, quarter-balls, ball octants, ball
wedges of angle \(\pi/m\) about a diameter, and these cut further by an orthogonal
plane through the centre; the corresponding chambers of spheroids
(meridian-plane wedges of angle \(\pi/m\), half-spheroids).

### A5. Triaxial ellipsoids (now proved: see pocket-curves.md)

**Claim.** Let \(E=\{\sum x_i^2/a_i^2<1\}\) with \(a_1>a_2>a_3\). Then \(E\in\mathcal E_3\),
*provided* the following holds.

**(S)** The eigenspace is spanned by joint eigenfunctions of two second-order
operators \(S_1,S_2\) that commute with \(\Delta\) and separate in ellipsoidal
coordinates. Each joint eigenfunction then satisfies, in an octant, the same
ellipsoidal wave equation \(fE''+\tfrac12f'E'+Q(\lambda)E=0\) in each coordinate
\(\lambda_j\), where \(f=\prod(\lambda+a_i^2)\).

*Given (S), the rest is proved.* Choose the joint eigenbasis to have parity
\(\epsilon_i\) in each \(x_i\) as well (the reflections commute with everything).
Then \(\varphi=\prod x_i^{\epsilon_i}\,\tilde W\), where \(\tilde W\) is an analytic
function of \(x_1^2,x_2^2,x_3^2\). Since each \(x_i^2\) is a polynomial in the
\(\lambda\)'s, \(\tilde W\) is analytic on a neighbourhood of the closed coordinate
box.

At each finite singular point the ODE has exponents \(0\) and \(\tfrac12\), so the
solutions analytic there form a one-dimensional space. Apply this in \(\lambda_3\)
(endpoints \(-a_1^2\) and \(-a_2^2\)), then in \(\lambda_2\) (endpoints \(-a_2^2\) and
\(-a_3^2\)), then in \(\lambda_1\) (endpoint \(-a_3^2\)). The result is
\(\tilde W=cF(\lambda_1)F(\lambda_2)F(\lambda_3)\), where a single \(F\) is analytic
at all three singular points, hence entire. Then
\(\prod_jF(\lambda_j)\) is a symmetric entire function of the \(\lambda_j\). The
elementary symmetric functions of the \(\lambda_j\) are the coefficients of the
cubic \(\prod(a_i^2+\lambda)-\sum_ix_i^2\prod_{l\neq i}(a_l^2+\lambda)\), which are
polynomials in \(x\). So \(\varphi\) is entire.

The \(S_i\) do preserve the Dirichlet condition on solutions. If \(v=0\) on
\(\{\lambda_1=\rho_0\}\), every tangential term vanishes there, and Helmholtz then
forces the \(\lambda_1\)-part \(D_1v=0\) too. They are also symmetric on the
eigenspace, by Green's formula with \(v=w=0\) on \(\partial E\).

*What is missing* is a checked construction of \(S_1,S_2\) in Stäckel form as
global polynomial-coefficient operators (Niven; Möglich 1927; Arscott 1964;
Miller, *Symmetry and Separation of Variables*, 1977). I did not verify it, so
A5 is **conditional**. I found no published statement of the
Khavinson–Shapiro type for Helmholtz eigenfunctions of triaxial ellipsoids. The
Laplace case with entire data is Khavinson–Shapiro (1992).

---

## 2. Point singularities: a multi-centre version of experiment 34 in \(\mathbb R^3\)

A **finite outgoing multipole** at \(p\) is
\(M_p=\sum_{l\le L}\sum_m b_{lm}h^{(1)}_l(k|x-p|)Y_{lm}\big(\tfrac{x-p}{|x-p|}\big)\).
In 3D, \(h^{(1)}_l(z)=e^{iz}\times\)(a polynomial in \(1/z\)), so
\[
M_p=e^{ikr_p}P_p(x,1/r_p),\qquad r_p=|x-p|,
\]
with \(P_p\) a polynomial in \(x\) and \(1/r_p\), and \(P_p=O(1/r_p)\).

**Theorem M.** Let \(P\subset\mathbb R^3\) be finite and \(M_p\) finite outgoing
multipoles. Then \(U=e^{ikx\cdot d}+\sum_{p\in P}M_p\) does not vanish identically
on any 2-dimensional real-analytic surface patch \(\Gamma\subset\mathbb R^3\setminus P\).
It also does not vanish on any \(C^2\) patch: \(\nabla U\not\equiv0\) on such a
patch, since otherwise gluing \(U\) to \(0\) across it gives a weak solution that
vanishes on an open set. At a point where \(\nabla U\neq0\), the patch is a level
set of \(\Re U\) or \(\Im U\), hence analytic.

**Corollary M′.** No nonempty soft obstacle in \(\mathbb R^3\) has a scattered field
that is, outside \(D\), a finite sum of finite-order outgoing multipoles at
finitely many points, for any \(k\) and \(d\). (Apply Theorem M to an analytic
patch of \(\partial D\).) Experiment 34 is the one-centre case.

### Proof of Theorem M

Drop the centres with \(M_p=0\). If none remain, \(|U|=1\). Let
\(P=\{p_1,\dots,p_n\}\) with \(n\ge1\), \(r_j=|x-p_j|\) and \(P_0:=1\). Suppose
\(U=0\) on \(\Gamma\).

*Plane case.* If \(x\cdot d\) is constant on an open part of \(\Gamma\), then \(U\)
vanishes on an open subset of a plane. By analyticity it vanishes on the whole
plane minus \(P\), which contradicts \(U\to e^{ikc}\) along the plane. So assume
\(x\cdot d\) is not locally constant on \(\Gamma\).

*Algebraic set-up.* Let \(V=\{(z,\rho)\in\mathbb C^3\times\mathbb C^n:\rho_j^2=q_j(z)\}\),
where \(q_j(z)=\sum_i(z_i-p_{j,i})^2\).

* The \(q_j\) are pairwise non-associate irreducible quadrics (rank 3), so no
  product of distinct \(q_j\) is a square. By Kummer theory,
  \([\mathbb C(z)(\rho):\mathbb C(z)]=2^n\), \(V\) is irreducible, and
  \(1,\rho_1,\dots,\rho_n\) are \(\mathbb C(z)\)-linearly independent.
* In particular, \(c_0z\cdot d+\sum c_j\rho_j-c\neq0\) in \(\mathbb C(V)\) unless all
  the coefficients vanish.

Let \(\Gamma_{\mathbb C}\) be the complexification of \(\Gamma\), and \(\Sigma\) its
image in \(V\) under \(\rho_j=\sqrt{q_j}\) (the positive branch on \(\Gamma\)). Put
\(y_0=ikz\cdot d\) and \(y_j=ik\rho_j\). The functions
\[
U=e^{y_0}+\sum_je^{y_j}P_j,\qquad U^*=e^{-y_0}+\sum_je^{-y_j}P_j^*
\]
are holomorphic near \(\Sigma\). Here \(P_j^*\) has conjugated coefficients, and
\(U^*\) is the holomorphic extension of \(\bar U\). Both vanish on \(\Gamma\), which
is totally real of maximal dimension, and hence on \(\Sigma\).

Let \(K_\Sigma\) be the field of restrictions of \(\mathbb C(V)\) to \(\Sigma\). Since
\(\Sigma\) is 2-dimensional, \(\operatorname{trdeg}K_\Sigma\in\{2,3\}\).

**Ax's theorem** (Ann. of Math. 93 (1971) 252–268, the power-series form of
Schanuel's conjecture). Let \(w_1,\dots,w_s\) be convergent power series that are
\(\mathbb Q\)-linearly independent modulo \(\mathbb C\). Then
\(\operatorname{trdeg}_{\mathbb C}\mathbb C(w,e^w)\ge s+\operatorname{rank}(\partial w/\partial t)\).

Let \(\Lambda\) be the \(\mathbb Z\)-module generated by the \(y_j\) modulo constants.
It is free of rank \(s\ge1\); let \(w_1,\dots,w_s\) be a basis. Then
\(y_j=\sum a_{ji}w_i+\gamma_j\), and \(U|_\Sigma=\tilde U(e^w)\) with
\(\tilde U(X)=\sum_je^{\gamma_j}P_j|_\Sigma X^{a_j}\in K_\Sigma[X^{\pm1}]\). Let
\(\mathrm{rk}\) be the generic rank of \((z\cdot d,\rho_1,\dots,\rho_n)\) on \(\Sigma\),
which equals the rank of \(w\).

**Step 1: \(\mathrm{rk}\le1\).**

*Case I (\(s\le n\), so some \(\mathbb Q\)-relation holds modulo constants).* Then
\(\Sigma\) lies in the zero set of a nonzero
\(q_0z\cdot d+\sum q_j\rho_j-c\), so \(\operatorname{trdeg}K_\Sigma=2\). Also
\(\tilde U\neq0\). The coefficient of \(X^{a_0}\) is \(\sum_{j\in C_0}e^{\gamma_j}P_j\),
where \(C_0=\{j:\ r_j-x\cdot d\text{ is constant on }\Gamma\}\cup\{0\}\).

* If \(j\in C_0\) with \(j\ge1\), then \(\Gamma\) lies in a paraboloid with focus
  \(p_j\) and axis \(d\). Two such paraboloids with different foci meet in a
  curve, so \(C_0\subset\{0,j\}\).
* If \(e^{\gamma_0}+e^{\gamma_j}P_j\equiv0\) on \(\Gamma\), it vanishes on the whole
  paraboloid, which contradicts \(P_j\to0\) at infinity.

So \(e^w\) is algebraically dependent over \(K_\Sigma\), and
\(\operatorname{trdeg}\mathbb C(w,e^w)\le\operatorname{trdeg}K_\Sigma(e^w)\le2+s-1\).
Ax gives \(s+\mathrm{rk}\le s+1\).

*Case II (\(s=n+1\)).* Take \(w=y\) and \(X_j=e^{y_j}\), so \(\tilde U=X_0+\sum P_jX_j\).

* If \(\operatorname{trdeg}K_\Sigma=2\), conclude as in Case I.
* If it is 3, let \(A\) be the Zariski closure of \(\Sigma\to V^\circ\times(\mathbb C^*)^{n+1}\),
  \(\sigma\mapsto(z,\rho,e^y)\). Then
  \(\dim A=\operatorname{trdeg}\mathbb C(z,\rho,e^y)|_\Sigma\), and
  \(A\subset Z(\hat U)\cap Z(\hat U^*)\), with
  \(\hat U=X_0+\sum P_jX_j\) and \(\hat U^*=X_0^{-1}+\sum P_j^*X_j^{-1}\).
* \(Z(\hat U)\cong\{\sum P_jX_j\neq0\}\subset V^\circ\times(\mathbb C^*)^n\) is
  irreducible of dimension \(n+3\). \(A\) is irreducible, being the Zariski closure of the
  image of an irreducible analytic germ. If \(\dim A=n+3\), then \(A=Z(\hat U)\), and
  \(\hat U^*\) would vanish on it. That is, the polynomial
  \[
  Q=X_1\cdots X_n-\Big(\sum_lP_lX_l\Big)\Big(\sum_jP_j^*\prod_{i\neq j}X_i\Big)
  \]
  would be zero in \(\mathbb C(V)[X]\).
* For \(n\ge2\), the monomial \(X_l^2\prod_{i\ne j,l}X_i\) (\(j\neq l\)) has
  coefficient \(-P_lP_j^*\neq0\). For \(n=1\), \(Q=X_1(1-P_1P_1^*)\), and
  \(P_1P_1^*=|P_1|^2\to0\) on real points. Either way \(Q\neq0\).
* Hence \(\dim A\le n+2=s+1\), and Ax gives \(s+\mathrm{rk}\le s+1\).

**Step 2: all centres lie on one line parallel to \(d\).** The real rank of
\(\Phi=(x\cdot d,r_1,\dots,r_n)\) on \(\Gamma\) equals the complex rank on \(\Sigma\),
so it is at most 1. Rank 0 on an open set is the plane case. On an open set of
constant rank 1, the fibres are curves inside
\(\{x\cdot d=a,\ r_j=b_j\ \forall j\}\). If two centres have different axes
\(p_j+\mathbb Rd\), this set is the intersection of two circles with distinct
centres in the plane \(x\cdot d=a\), which has at most 2 points. That is a
contradiction.

**Step 3: the axisymmetric case.** Now all \(p_j\) lie on a line \(\ell\parallel d\),
and the fibres are arcs of circles about \(\ell\). Use \(s=x\cdot d\) and
\(t=\operatorname{dist}(x,\ell)\). Near a point of \(\Gamma\) with \(t>0\), the image
\(\gamma\) of \(\Gamma\) in the \((s,t)\) half-plane is an analytic arc, and
\(\Gamma\supset\{(s,t)\in\gamma,\ \phi\in I\}\). On each full circle (which misses
\(P\subset\ell\)), \(U\) is analytic in \(\phi\) and vanishes on \(I\), so it vanishes
on the whole circle. Hence the azimuthal mean
\(U_0=e^{iks}+\sum_jM^{(0)}_j\) vanishes on \(\gamma\). Here
\(M_j^{(0)}=e^{ikr_j}P_j^{(0)}(s,1/r_j)\) are \(m=0\) multipoles, and if all of
them vanish, \(U_0=e^{iks}\neq0\).

Repeat Step 1 one dimension lower:

* \(V'=\{\rho_j^2=(s-s_j)^2+t^2\}\). Each \(q_j\) is a product of two distinct
  linear forms, so \(V'\) is still irreducible and the Kummer basis argument
  still applies.
* \(\Sigma'\) is the complexification of \(\gamma\) (dimension 1), and
  \(\operatorname{trdeg}K_{\Sigma'}\in\{1,2\}\).
* The paraboloids become parabolas \(t^2=2(c_j+s_j)s+c_j^2-s_j^2\), distinct for
  distinct foci. The same polynomial \(Q\) appears.

So the upper bound is now \(s'\), and Ax gives \(s'+\mathrm{rk}'\le s'\). Hence
\(\mathrm{rk}'=0\), so \(s\) is constant on \(\gamma\). That is the plane case: a
contradiction. \(\square\)

**Corollary B (point singularities of the pocket field).** Let \(W\) be a pocket
(disjoint or attached) of a soft \(D\subset\mathbb R^3\). Suppose
\(\varphi=u|_W\) continues analytically along every path in
\(\mathbb R^3\setminus P\), with \(P\) finite, and each \(p\in P\) is at worst a
finite-order isolated singularity, meaning that near \(p\),
\(\varphi=(\text{regular})+\sum_{l\le L}b_{lm}y_l(kr_p)Y_{lm}\). Then we have a
contradiction.

*Proof.* \(\mathbb R^3\setminus P\) is simply connected, so by the monodromy
theorem the continuation is a single-valued \(U\). The set \(E_D\setminus P\) is
connected and contains \(W\), so \(U=u\) there. Points of \(P\cap E_D\) are
removable, so drop them.

Write \(y_l=(h_l-j_l)/i\). Then
\(U-e^{ikx\cdot d}-\sum_pM_p\) is entire and radiating, hence zero. So
\(u^s=\sum M_p\) on \(E_D\), and this contradicts Corollary M′. \(\square\)

**Examples (class \(\mathcal M\)).**

* *Spherical shells* \(W=\{a<|x-c|<b\}\). The same expansion as in A1 gives
  \(\varphi=\sum(\alpha_lj_l+\beta_ly_l)(k|x-c|)Y_{lm}\), with finitely many \(l\)
  (finite multiplicity). This is a finite-order singularity at \(c\) only.
  So **no soft obstacle in \(\mathbb R^3\) has a shell pocket**, even when parts
  of \(D\) sit inside the hole.
* Coxeter chambers of shells, by the reflection argument of A4(b).
* Every member of \(\mathcal E_3\) (with \(P=\emptyset\)).

---

*Independent review:* see `pocket-shapes-review.md` (verdict: Theorem M correct; minor wording fixes listed there). Numerics cannot test Theorem M: least-squares multipole fits vanish on a spherical cap to ~1e-10 at order 6; the content is exact vanishing at finite order.

## 3. Attached pockets and collisions

* **What survives.** Theorem A and Corollary B use only \(W\subset E_D\) open
  with \(u|_W\in H^1_0(W)\) (Lemma 0 holds for attached pockets too, since \(u\)
  is \(C^{1,\alpha}\) up to the \(C^2\) boundary). So for every one-wave soft
  collision, **no component of the discrepancy set \(D^*\) is congruent to** a
  ball, a spheroid, a Coxeter polytope, a solid (elliptic) cylinder, a ball or
  spheroid chamber, or a spherical shell. The triaxial ellipsoid is included if
  (S) holds. Corollary M′ is a statement about \(D\) alone and needs no pocket.
* **What fails.** These classes are defined by the *whole* boundary of the
  pocket. A class defined only by the free wall \(\partial W\cap E_D\) is not
  covered. Example: suppose \(u\) vanishes on an open piece of a sphere
  \(S\subset E_D\). By analyticity \(u=0\) on all of \(S\). If the ball \(B\) misses
  \(D\), it is a pocket, which is excluded. But if \(D\cap B\neq\emptyset\), then by
  exterior uniqueness \(D\) and \((D\setminus\overline B)\cup B\) have the same
  far field. That is a collision against a rival containing a ball, which is
  the open ball-reference problem (certified only in special ranges, as in
  [first-pattern.md](first-pattern.md)). If \(S\not\subset E_D\), analyticity gives
  nothing beyond \(S\cap E_D\).

## 4. What remains conjectural or open

1. **Triaxial ellipsoids**: closed in [pocket-curves.md](pocket-curves.md) (E2, E3).
2. **General algebraic or quadrature-domain pockets.** For Laplace quadrature
   domains, the Schwarz potential has finitely many point singularities. For
   the Helmholtz eigenfunction of such a \(W\), I could not show that the
   continuation out of \(W\) has only isolated finite-order singularities.
   For a general analytic or algebraic \(\partial W\) in 3D, the singularities of
   Cauchy-problem continuations lie on positive-dimensional "focal" sets (Leray
   and Johnsson theory; for an ellipsoid with general data, the focal conics).
   So Corollary B, which only covers **isolated finite-order** points, does not
   reach them. Open cases:
   * singularities on curves in general. Full confocal ellipsoidal shells
     themselves are now [excluded as pockets](quadratic-wall-symmetries.md)
     without classifying continuation across their focal sets;
   * isolated singularities of **infinite** order (\(u^s\) analytic on
     \(\mathbb R^3\setminus P\) but not a finite multipole sum). Ax's theorem then
     no longer applies, because \(P_p\) is not algebraic.
3. **2D.** *(Update, experiment 49: Theorem M2 in [theorem-m2d.md](theorem-m2d.md) proves the 2D analogue modulo a Bessel Ax–Schanuel theorem from arXiv:2610.28477.)* Theorem A and its classes (disks, ellipses, Coxeter polygons,
   chambers) work in 2D. Theorem M does not: \(H^{(1)}_n\) is not
   exponential-times-algebraic, so neither the decomposition used by Ax nor the
   experiment-34 algebra is available. *(Correction, experiment 48:)* annulus
   pockets in 2D **are** excluded by a direct argument: the annulus eigenfunction
   has finitely many Fourier modes about its centre c, so it is analytic on
   \(\mathbb R^2\setminus\{c\}\) and equals \(u\) on the connected exterior of \(D\);
   the plane wave's incoming \(J_n\) modes with \(|n|\) large cannot then be
   outgoing. See [complex-nodal-curves.md](complex-nodal-curves.md).
4. **Odd \(N\ge5\).** The algebra of Theorem M goes through, but the dimension
   count only gives \(\mathrm{rk}\le N-2\). The fibre argument then needs more
   centres, or a further reduction. Not done.

## 5. What worked and what failed

**Worked.**

* *Lemma 1 as a black box.* Lemma 1 only needs **one** entire function agreeing
  with \(u\) on an open set. So any shape whose Dirichlet eigenfunctions are all
  entire is excluded, attached or not. No path-by-path continuation is needed.
* *Separated products of spheroidal functions.* These are entire by an
  elementary invariant-theory trick: \(F\) is entire because its ODE has only
  the singular points \(\pm1\) and \(F\) is regular at both, and \(F(t_1)F(t_2)\) is
  a function of the invariants \(t_1t_2\) and \(t_1^2+t_2^2\), which are
  polynomial in \(x\). The same trick gives ellipses, and triaxial ellipsoids
  given (S).
* *Coxeter polytopes.* Alternating reflection turns a pocket field directly
  into an entire solution, with no spectral completeness needed. The Coxeter
  chamber closure follows from the same computation.
* *Theorem M.* The two-equation system \(U=\bar U=0\) on a real surface is
  overdetermined. Ax's theorem bounds the transcendence degree. Exactly two
  algebraic facts are needed: the irreducibility of \(Z(U)\), and the
  non-divisibility polynomial \(Q\) (for \(n=1\), this is experiment 34's
  \(|P|^2\neq1\)). After that, a fibre argument with circles and an
  axisymmetric reduction finish the proof.

**Failed or not attempted.**

* A Fischer-decomposition proof (in the style of Khavinson–Shapiro) for
  ellipsoids. For \(\Delta+k^2\) the map \(h\mapsto(\Delta+k^2)(qh)\) does not
  preserve degree, and the resulting three-term recursion is not triangular.
* Constructing the Stäckel operators for the triaxial ellipsoid with checked
  details.
* Any control of the continuation for non-separable algebraic pockets.
* Numerics only confirm A2 (`pocket_shapes_check.py`). There are no numerics
  for Theorem M, which is an impossibility statement.

**Files.** `pocket-shapes.md` (this note), `pocket_shapes_check.py`,
`pocket_shapes_check.txt`.
