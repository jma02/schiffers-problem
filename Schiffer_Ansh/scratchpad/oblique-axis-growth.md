# Recovering an affine rotation axis from one oblique column

Work in three dimensions with one prescribed plane wave \(e^{ikd\cdot x}\), \(k>0\), and full complex far field \(F(\omega,d)\). Each admissible candidate is a bounded solid with connected exterior, invariant under all rotations about an affine line. The arguments apply to homogeneous sound-soft or sound-hard walls, even if the candidates use different types. Write \(Q=\{z\in\mathbb C^3:z\cdot z=1\}\), with complex bilinear dot product and ordinary Hermitian norm \(|z|\). A center \(c\) gives column \(F_c(\omega)=e^{ikc\cdot(\omega-d)}F(\omega,d)\).

**Two-axis theorem.** Suppose two (possibly different) generating bodies of revolution have nonparallel axes in one affine plane \(P\) parallel to the incident direction. Their intersection is \(c\); assume incidence is nonaxial for both. Then the spherical far-field coefficients of this one column centered at \(c\), in any orthonormal harmonic basis, satisfy
\[
             |(F_c)_{\ell m}|\le C^{\ell+1}/(\ell!)^{3/2}.
\tag{1}
\]
Consequently the physical scattered field extends as a single-valued real-analytic Helmholtz solution throughout \(\mathbb R^3\setminus\{c\}\). For a nonempty generating body, \(c\) is a genuine nonremovable point of this continuation and must lie in the closed body. Two different such continuation centers cannot exist for this nonzero datum. In particular, in a fixed generating meridional plane any two nonparallel candidate axes intersect at this data-determined puncture; if no punctured continuation exists the direction in that plane is unique.

**Parallel-axis theorem.** Given the direction \(a\) of a generating nonaxially illuminated axis (but no point on it), the actual transverse position of its line is uniquely recovered by (5) below. Thus parallel but distinct axes cannot give the same column. This uses no common meridional plane and does not require a second incidence.

## 1. Joint physical growth and balancing the two complex azimuths

Take origin at a point of a generating axis, with unit vector \(a\) along it. The full physical kernel \(A(\omega,\eta)\) is holomorphic on \(Q\times Q\) and, uniformly there,
\[
                |A(\omega,\eta)|\le C\exp(C(|\omega|+|\eta|)).
\tag{2}
\]
Indeed the disk or ball containing the candidate is fixed. A complex incident plane wave has boundary Dirichlet or Neumann datum in the usual trace norm bounded by a polynomial in \(1+|\eta|\) times \(\exp(C|\eta|)\), by bounding its first finitely many derivatives on that fixed compact set. The exterior boundary-value solution operator is bounded at the fixed positive frequency from that Dirichlet or Neumann datum to the scattered Cauchy traces on a fixed enclosing sphere; this follows, for example, from the outgoing-truncated variational problem and interior estimates on an annular neighborhood of the sphere. The map is linear and independent of the incident direction. The surface Green formula for the far field uses \(e^{-ik\omega\cdot y}\) and its source normal derivative on the enclosing sphere, bounded by a polynomial times \(\exp(C|\omega|)\). These formulas are jointly holomorphic, and fixed polynomial factors are absorbed into (2). There is no assumption on the topology of the solid's components beyond well-posedness of its exterior problem. Rotational invariance makes \(A(R\omega,R\eta)=A(\omega,\eta)\) for real axial rotations; holomorphic continuation gives it for complex axial rotations too. For example first continue in the two directions from the totally real product of unit spheres, then in the one rotation parameter from the real line.

Choose orthonormal transverse coordinates so that \(d=(h,0,y_0)\) with \(h=\sqrt{1-y_0^2}>0\), \(y_0=a\cdot d\) and third coordinate along \(a\). Put \(x=a\cdot\omega\), \(z=d\cdot\omega\), \(w_\pm=\omega_1\pm i\omega_2\). The sum and product are \(w_++w_-=2(z-y_0x)/h,\ w_+w_-=1-x^2\). Relabel the two transverse signs temporarily so that \(p=|w_+|\ge q=|w_-|\). A complex axial rotation can multiply these transverse variables by \(t,t^{-1}\) respectively for any \(t>0\), and does the same to the pair \(h,h\) of \(d\). Choose \(t=\sqrt{(1+q)/(1+p)}\le1\). Both rotated vector norms are bounded by
\[
 C(1+|x|+\sqrt{(1+p)(1+q)})\le C'(1+|x|+\sqrt{|z|}).
\]
For the second inequality, \(pq=|1-x^2|\le1+|x|^2\), and the quadratic root bound gives \(p+q\le C(1+|x|+|z|)\): for a root \(w\), \( |w|^2\le |w||w_++w_-|+|w_+w_-|\). The factor \(1/t\) is also bounded by \(\sqrt{(1+p)(1+q)}\). Thus (2) and complex rotation yield
\[
                \log^+|F_c(\omega)|\le C(1+|a\cdot\omega|+\sqrt{|d\cdot\omega|}).
\tag{3}
\]
The argument is unchanged for \(a\mapsto-a\), and includes the perpendicular incidence \(a\cdot d=0\).

## 2. Two different axes in one meridional plane

Center at their intersection \(c\), and let \(a,b\) be unit vectors along the axes. Both of the generating walls are invariant under reflection in \(P\): any reflected point belongs to the same transverse circle at the same axial height. The centered incident direction is fixed by that reflection. Hence the one common column is reflection-even on real directions, and by holomorphy on \(Q\). Choose coordinates \(X=a\cdot\omega,\ Y=b\cdot\omega\) for the complexified plane parallel to \(P\), legitimate because \(a,b\) are independent. The coordinate \(s\) perpendicular to \(P\) has \(s^2=1-q_2(X,Y)\), where \(q_2\) is the nondegenerate quadratic form giving the squared planar norm. The column is a single entire function \(g(X,Y)\). Off the branch conic the two local analytic roots give identical values by reflection. At the branch locus \(q_2=1\), \(dq_2\ne0\); coordinates on \(Q\) there consist of one tangential coordinate and \(s\). The even convergent Taylor series in \(s\) descends holomorphically in \(s^2\). This proves the descent everywhere on \(\mathbb C^2\).

The scalar \(d\cdot\omega\) is a fixed linear combination of \(X,Y\). Estimate (3) in the two candidate axes therefore gives
\[
 \log^+|g(X,Y)|\le C(1+|X|+\sqrt{|Y|}),\qquad
 \log^+|g(X,Y)|\le C(1+|Y|+\sqrt{|X|}).
\tag{4}
\]
Write \(g=\sum_{i,j\ge0}g_{ij}X^iY^j\). Cauchy on the two radii \(i+1,(j+1)^2\) in the first bound gives \(|g_{ij}|\le C_1^{i+j+1}/[i!(j!)^2]\), since \(n!\le(n+1)^n\). The second gives \(C_1^{i+j+1}/[(i!)^2j!]\). The geometric mean gives \(|g_{ij}|\le C_1^{i+j+1}/[(i!j!)^{3/2}]\).

For real \(\omega\), \(|X|,|Y|\le1\). At total degree \(n=i+j\) the sum of absolute coefficients is at most \(C_2^{n+1}/(n!)^{3/2}\), by \(n!/(i!j!)\le2^n\) and \(n+1\) terms. Truncate at total degree \(\ell-1\). The remainder is at most \(C_3^{\ell+1}/(\ell!)^{3/2}\) uniformly on the real sphere, by summing this factorial tail. The removed polynomial is orthogonal to degree-\(\ell\) spherical harmonics, and the \(L^1\) norm of any \(L^2\)-normalized real or complex basis harmonic is at most \(\sqrt{4\pi}\). This proves (1).

The outgoing partial-wave expansion has the same coefficients up to a phase and a fixed degree-independent factor after use of spherical Hankel functions \(h_\ell^{(1)}(kr)\). On any compact interval \(0<r_0\le r\le r_1\), the three-term Hankel recurrence and its fixed-degree starting values give \(|h_\ell^{(1)}(kr)|\le C_{r_0,r_1}^{\ell+1}\ell!\). The addition theorem bounds \(|Y_{\ell m}|\) on the real sphere by \(\sqrt{(2\ell+1)/(4\pi)}\); the dimension \(2\ell+1\) is only polynomial. Thus the expansion converges locally uniformly throughout real punctured space, and solves Helmholtz there by distributional convergence of the modes. Interior elliptic analyticity proves the claimed continuation. A removable puncture would give an entire outgoing solution, hence zero. The traveling wave alone cannot obey sound-soft boundary data on a nonempty wall, or sound-hard data at a supporting point in its propagation direction. If the puncture lay in the physical exterior, the physical solution and this continuation would agree locally around it by unique continuation through the connected exterior with one point deleted, making it removable. If one column admitted such continuations about two distinct centers, they coincide in the complement of both points by unique continuation and remove each other's singularities. Neither this step nor (1) requires a real point singularity of a prescribed order.

**What worked.** The physical kernel has a growth budget linear in the sum of the sizes of the two complex directions. A complex axial rotation shares the cost of a large azimuth between them. Bounds from two axes then improve both Taylor factorials in one entire reflected column. The result holds for reflected axis orientations and either homogeneous boundary condition.

## 3. Recover the transverse offset for a prescribed direction

Start at an arbitrary laboratory origin. Set \(\omega(w)=y_0a+\tfrac h2[(w+w^{-1})e_1+(w-w^{-1})e_2/i]\) for \(w\in\mathbb C^*\), in the same transverse frame as section 1. Thus \(\omega(1)=d\). The column is not identically zero on this latitude: the forward value is nonzero by the optical theorem and nonzero scattering of a nonempty soft or hard solid. Alternatively any nonzero real latitude with transverse radius positive suffices. Let \(L(R)=\frac1{2\pi}\int_0^{2\pi}\log|F(\omega(Re^{i\theta}),d)|e^{-i\theta}\,d\theta\). If the axis is \(c+\mathbb Ra\) and \(c_j=c\cdot e_j\), then
\[
                   \lim_{R\to\infty} \frac{L(R)}R
                        =-\frac{ikh}{4}(c_1-i c_2).
\tag{5}
\]
For proof, the centered nonzero holomorphic latitude function \(H(w)=F_c(\omega(w))\) satisfies \(\log^+|H|\le C(1+\sqrt R)\) on \(|w|=R\) by (3). The circular mean of \(\log|H|\) is finite and convex in \(\log R\), by subharmonicity on annuli. Its lower bound for \(R\ge2\) is \(-C-C\log R\), using a secant of this convex function on a fixed compact radial interval. Therefore the circular mean of \(|\log|H||\) is \(O(\sqrt R+\log R)\), even when the circle meets isolated zeros. From \(F=e^{-ikc\cdot(\omega-d)}H\), the additional log modulus equals the real part of \(-ik[h(c_1-ic_2)w/2+h(c_1+ic_2)w^{-1}/2+\text{constant}]\). Its first positive Fourier coefficient divided by \(R\) tends to the right-hand side of (5). This finds the point on the affine axis nearest the chosen origin by ordinary real and imaginary parts. No uniqueness of a symmetry plane for the data is assumed.

## 4. What reciprocity alone leaves free

Ordinary orbit equivariance and reciprocity, without the joint physical growth bound, do not select an oblique direction within a specified reflecting plane. For a reflection-even centered entire column and an oblique direction \(a\) in that plane, descent in the coordinates \(x=a\cdot\omega,\ z=d\cdot\omega\) gives \(g_a(x,z)\). With \(y=a\cdot\eta,\ y_0=a\cdot d\), the expression
\[
  \mathcal A_a(\omega,\eta)=g_a(x,\omega\cdot\eta)
              +g_a(-y,\omega\cdot\eta)-g_a(-y_0,\omega\cdot\eta)
\]
is entire on \(Q\times Q\), invariant under real and complex axial rotations and meridional reflections, satisfies \(\mathcal A_a(\omega,\eta)=\mathcal A_a(-\eta,-\omega)\), and gives exactly the chosen column at \(\eta=d\). One may do this for each possible \(a\). An actual physical operator has additional requirements, including (2), conservation of energy and its boundary-value representation. The construction does not claim physical realizability.

Even the \(3/2\) Taylor exponent does not improve by the two growth estimates (4) alone. For instance \(g(X,Y)=\sum_{n\ge0}(XY)^n/(n!)^3\) satisfies both estimates by \(\log^+|g|\le C(1+|XY|^{1/3})\) and the weighted arithmetic–geometric mean inequality. Its diagonal coefficients attain exactly the \(3/2\) product factorial. The above reciprocal kernel construction for this example has growth of the form (2) for either axis: after a linear coordinate change the product in the series becomes \(x(\alpha x+\beta\,\omega\cdot\eta)\) or its analogous \(y\) expression. Its cube root is bounded by \(C(1+|\omega|+|\eta|)\). Thus the example still obeys joint exponential type for both formal kernel extensions.

**Where it stops.** A punctured continuation with (1) does not by itself yield the previously proved squared-factorial characterization of a round sound-soft ball. The common-plane assumption used in section 2 can in fact be removed by looking at projected complex null lines, as follows.

## 5. Two arbitrary nonparallel axes must intersect

**Theorem.** Two nonparallel axes of generating bodies for this column, both nonaxial for the prescribed incidence, must intersect. The scattered field extends throughout real space except at their intersection \(c\). At this center it has the full harmonic bound (1) unless \(a,b,d\) form an orthogonal triple; in that case the following proof immediately gives the power \(4/3\) in place of \(3/2\), still sufficient for punctured continuation. All generating nonaxial axes then contain \(c\). The hypotheses include skew starting lines, independently translated candidate bodies, and different meridional planes.

Put the laboratory origin \(o\) on the first axis, which has unit direction \(a\), and let \(P\) now be the *vector* plane spanned by \(a,d\), with unit normal \(n_0\). The laboratory column is invariant under reflection in \(P\). Write a complex direction as \(\omega=u+s n_0\), \(u\in P_{\mathbb C}\), \(s^2=1-u\cdot u\). The first column is thus one entire function of \(u\), as in section 2. Write \(b\) for a unit direction of the second axis, and \(p\) for a real point on it in these laboratory coordinates. Choose real orthonormal \(e,f\) spanning \(b^\perp\). Do the following construction twice, for \(\nu=e+if\) and \(\nu=e-if\). Each is null, \(b\cdot\nu=0\), and \(a\cdot\nu\ne0\) by nonparallelism.

Set \(\tau=(p\cdot\nu)/(a\cdot\nu)\), so \((\tau a-p)\cdot\nu=0\). For the moment this is a **complex** translation. The function
\[
 G_\tau(u)=e^{ik\tau a\cdot(\omega-d)}F_o(\omega)
\]
still descends holomorphically to the entire \(u\)-plane, because the added factor depends only on \(a\cdot u\). Take \(u=T u_\nu+V v\), where \(u_\nu\) is the projection of \(\nu\) onto \(P_{\mathbb C}\), and \(v\) is any nonzero real vector in \(P\cap a^\perp\). These form a complex basis since \(a\cdot u_\nu=a\cdot\nu\ne0\); in particular \(a\cdot u=(a\cdot\nu)T\). Applying (3) at \(o\) and including the extra exponential gives
\[
                \log^+|G_\tau|\le C(1+|T|+\sqrt{|V|}).
\tag{6}
\]
Constants may depend on the pair of physical candidates.

First suppose \(s_\nu=n_0\cdot\nu\ne0\), equivalently \(b\) is not parallel to \(n_0\). For each \((T,V)\) one can choose a lift \(\omega\) with
\[
                   |\omega-T\nu|\le C(1+|V|).
\tag{7}
\]
For \(|T|\le C_0(1+|V|)\) this holds on both sheets directly from \(s^2=1-u\cdot u\). Otherwise
\[
 s^2=s_\nu^2T^2+O(1+|T V|+|V|^2)
\]
because \(u_\nu\cdot u_\nu=-s_\nu^2\). Taking \(C_0\) large makes the relative error less than \(1/2\); choose the root near \(s_\nu T\) so their difference has size at most \(C(1+|V|)\). This proves (7). Now both \(b\cdot\omega\) and \((\tau a-p)\cdot\omega\) have size \(O(1+|V|)\), by their vanishing on \(\nu\). Also \(d\cdot\omega=d\cdot u\) is linear in \(T,V\). Apply (3) about the **real** axis point \(p\) and multiply by \(e^{ik(\tau a-p)\cdot(\omega-d)}\). The chosen lift is legitimate because the left side \(G_\tau\) is sheet-independent. We get
\[
                  \log^+|G_\tau|\le C(1+|V|+\sqrt{|T|}).
\tag{8}
\]
The coefficient interpolation of (4) proves a product factorial bound of exponent \(3/2\) in \(T,V\).

If \(s_\nu=0\), the exact same square identity gives \(|s|\le C(1+|V|+\sqrt{|T V|})\). Now \(\nu=u_\nu\) and
\(|\omega-T\nu|\le C(1+|V|+\sqrt{|TV|})\). In place of (8), the second real axis estimate and the complex translation provide
\[
 \log^+|G_\tau|\le C(1+|V|+\sqrt{|T|}+\sqrt{|T V|}).
\tag{9}
\]
For each total degree \(N=i+j\ge1\) apply Cauchy to (6) at the radii \((N,N^2)\), and to (9) at \((N^2,1)\). These bound the Taylor coefficient of \(T^iV^j\) by \(C^{N+1}N^{-i-2j}\) and by \(C^{N+1}N^{-2i}\). Taking powers \(2/3,1/3\) gives \(C^{N+1}N^{-4N/3}\), uniformly across all monomials. If \(a\not\parallel n_b\), where \(n_b\) is the normal to \({\rm span}(b,d)\), one can instead start the whole proof from the second axis to obtain the power \(3/2\). The only situation where neither orientation switch avoids (9) has \(b\perp{\rm span}(a,d)\) and \(a\perp{\rm span}(b,d)\), namely the indicated orthogonal triple.

For either sign of \(\nu\) the derived Taylor bound gives
\[
 \log^+|G_{\tau_\pm}(u)|\le C(1+|u|^{3/4}),
\tag{10}
\]
by summing over total degree (the nondegenerate \(3/2\) gives exponent \(2/3\)). The coordinates \(T,V\) for the two signs may differ, but the bounds hold in the entire common \(u\)-plane and its usual norm. We have \(\tau_-=\overline{\tau_+}\). Restrict both \(G\)'s to a complex line \(u=u_*+t a\) on which they are not identically zero, choosing \(u_*\) at any nonzero column value. Their ratio, after cancellation of common zeros, is a constant times \(e^{ik(\tau_+-\tau_-)t}\). For each restricted entire function, its circular mean of \(\log|\cdot|\) centered at \(t=0\) is at least its finite log modulus there. By (10), the circular mean of the absolute value of its log modulus on \(|t|=R\) is \(O(1+R^{3/4})\). A nonconstant linear exponential has first Fourier coefficient of its log modulus a nonzero constant times \(R\), contradicting this bound for the difference. Hence \(\tau_+=\tau_-\) is real. Since \((\tau a-p)\cdot(e+if)=0\) now involves a real vector, it is perpendicular to both \(e,f\); the real point \(c=o+\tau a\) lies on both actual axes. This proves intersection, including exclusion of genuinely skew axes.

The polynomial truncation and continuation proof of section 2 now applies at this real center. In the present coordinates \(T,V\) are fixed complex-linear functions of the projected \(u\); their moduli on the real sphere are bounded by a fixed constant, absorbed in the degree-dependent exponential. Thus the exceptional \(4/3\) and the nonexceptional \(3/2\) exponents give the stated full spherical harmonic estimates.

Finally (10) bounds \(\log^+|F_c(\omega)|\) by \(C(1+|\omega|^{3/4})\) on the whole complex quadric. On the forward latitude of **any** proposed nonaxial generating direction the radius-\(R\) angular logarithmic moment is therefore \(o(R)\), by the same annular mean argument as section 3. Formula (5) in laboratory coordinates centered at \(c\) forces the transverse offset of that axis to be zero. Thus every generating nonaxial axis passes through this same point.

**What worked.** The two complex null directions orthogonal to the second axis first give two potentially complex centers. Their conjugacy, combined with sublinear angular growth for both translations of the one entire column, forces a common *real* center. The argument handles distinct reflection planes without knowing either plane in advance.

**What remains.** In the multiple-direction alternative this argument pins all axes to one real point but does not alone select one direction through it. The affine-axis reconstruction and punctured continuation statements are exact-data results with no quantitative stability claim.

## 6. Horizontal slices force all soft generators to share the axis

**One-axis rigidity theorem.** Suppose a nonempty generating body of revolution has axis \(L=c+\mathbb R a\), the direction \(d\) is nonaxial for \(a\), and its centered column has the additional bound
\[
       |(F_c)_{\ell m}|\le C^{\ell+1}/(\ell!)^{1+\delta}
       \quad\text{for some }\delta>0
\tag{11}
\]
in an \(a\)-adapted basis (a change of basis costs only a polynomial factor). Every **sound-soft** generator of this column, with initially arbitrary geometry, must be invariant under rotation about \(L\). In particular, if the initially specified body is soft, one wave identifies it against all admissible soft rivals under (11).

The physical axis gives a second, mixed degree-and-order coefficient estimate in the complex spherical harmonic basis of axial weights \(m\):
\[
       |(F_c)_{\ell m}|\le C^{\ell+1}/(\ell!\,|m|!).
\tag{12}
\]
Indeed the meridional reflection gives \(F_c=g(X,Z)\), \(X=a\cdot\omega,\ Z=d\cdot\omega\), entire by the descent of section 2. Equation (3) gives the Taylor bound \(C^{i+j+1}/[i!(j!)^2]\). The real-sphere monomial \(X^i Z^j\) has azimuthal frequencies at most \(j\) and total degree \(i+j\); its inner product against \(Y_{\ell m}\) therefore vanishes unless \(j\ge|m|\) and \(i+j\ge\ell\). In that range \(1/[i!(j!)^2]\le2^{i+j}/[(i+j)!\,|m|!]\). The absolute value of each angular inner product is at most \(\sqrt{4\pi}\). Summing the exponential-factorial tail in \(i+j\) proves (12).

Use coordinates centered at \(c\). Fix any real height \(z=a\cdot(x-c)\), and use the same transverse orthonormal frame as section 1 with \(h=|d_\perp|>0,\ d_a=d\cdot a\). For \(z\ne0\) put
\[
 R_\perp=|z|\sinh\ell,\quad r=|z|\cosh\ell,\qquad \ell\in B_z=\{\ell\in\mathbb C:\cosh\ell\ne0\};
\]
for \(z=0\) set \(R_\perp=r=e^\ell,\ B_0=\mathbb C\). On the positive physical branch \(r=|x-c|\), \(R_\perp\) is distance to \(L\). Write \(w=e^{i\varphi},\ b=(w+w^{-1})/2\). The incident wave on this slice is
\[
                     I=e^{ik(zd_a+hR_\perp b)}.
\]
Hypothesis (11) ensures the real punctured Helmholtz continuation by the argument of section 2, with \(\delta\) in place of \(1/2\). We need the following stronger *angular* continuation of \(U=I+W\) on each entire horizontal slice:

* \(U(\ell,b)\) and its coefficient-conjugate reflection \(U^\#(\ell,b)=\overline{U(\bar\ell,\bar b)}\) are holomorphic on \(B_z\times\mathbb C\). On compact base sets the positive logarithms are bounded by \(C_K(1+|b|)\).
* Uniformly for \(\ell=x+iy,\ x>X_z,\ |y|<\pi/6\), one has
\[
       |e^{-ikr}W|+|e^{ikr}W^\#|\le C |r|^{-1}\exp(C(1+|b|)).
\tag{13}
\]

Here are the details of these bounds. In \(a\)-adapted coordinates, a degree-\(\ell'\), order-\(m\) normalized harmonic evaluated on the complex direction with axial component \(z/r\) and transverse radius \(R_\perp/r\) equals its value at azimuth zero times \(w^m\), by rotation equivariance. To bound that value, restrict the harmonic to the real reference meridian; it is a trigonometric polynomial of degree at most \(\ell'\) bounded by \(\sqrt{(2\ell'+1)/(4\pi)}\). Its complex meridian parameters \(z/r\pm iR_\perp/r\) are mutual inverses and both bounded on the indicated compact sets and on the far strip. Fourier evaluation therefore bounds it by \(C^{\ell'+1}\), uniformly in \(m\). In the same far sector the recurrence for the spherical outgoing Hankel functions, starting from degrees 0 and 1, gives
\[
 |h_{\ell'}^{(1)}(kr)|\le C^{\ell'+1}\ell'! \,|r|^{-1}e^{-k\Im r}.
\]
Both base functions have the indicated exponential and \(1/r\) factors uniformly for \(|r|\) large, with \(k\) fixed. The incoming factors and compact-base bounds are obtained in the same way, with constants local to a compact base set away from \(r=0\).

Writing \(l=\ell'\) for brevity, (11) and (12) bound the coefficient of \(w^m\) in the radiation-normalized outgoing series by a fixed constant times
\[
           \sum_{l\ge|m|} C^{l+1}
                     \min\!\left\{\frac1{|m|!},\frac1{(l!)^\delta}\right\}
                   \le \frac {D^{|m|+1}}{|m|!}.
\tag{14}
\]
For proof take a fixed integer \(M>2/\delta\); the sum through \(M(|m|+1)\) follows from the first bound, and beyond that point use \((l!)^{\delta/2}\ge |m|!\) for all sufficiently large \(|m|\), by Stirling. The remainder \(\sum_l C^{l+1}/(l!)^{\delta/2}\) is finite. This also proves local normal convergence on complex \(w\)-annuli. Reflection in the generating meridional plane makes the series even in \(\varphi\), i.e. invariant under \(w\mapsto w^{-1}\). This follows first from the physical column and outgoing solution near infinity and then from the normal continuation, or directly from the matching spherical harmonic coefficients of the two orders. Consequently it descends holomorphically to \(b\in\mathbb C\), including \(b=\pm1\) by the usual even Taylor argument. Since both roots obey \(\max(|w|,|w|^{-1})\le2(1+|b|)\), summing (14) proves both claimed growth estimates, including the reflected incoming term.

We detail the application of the [soft angular trace lemma](soft-disk-angular-fibers.md), since the transverse incident speed \(h\) can be less than one. Put \(b_0=1/h\), a permissible complexified angle even when \(b_0>1\), and normalize the outgoing total by \(H=e^{-ikr}U\). At \(b_0\),
\[
       H(\ell,b_0)=\exp(ik(zd_a+R_\perp-r))+O(1/|r|)
                   \longrightarrow \exp(ikzd_a)\ne0
\]
on the far strip; \(R_\perp-r=O(e^{-x})\) or is identically zero. Let \(\mathcal C\) be an irreducible common-zero curve for the two total fields on \(B_z\times\mathbb C\), and suppose its \(\ell\) coordinate is nonconstant. For all \(p\ge2\), the inverse moments \(S_p(\ell)=\sum_{\mathcal C_\ell}(b-b_0)^{-p}\), with fiber multiplicity, are holomorphic on \(B_z\) after removing the discrete zeros of \(H(\ell,b_0)\), by the normalized angular-divisor trace lemma. Its hypotheses hold locally on this base: \(H/H(\ell,b_0)\) is entire in \(b\), equals one at \(b_0\), and has positive log bounded by \(C_K(1+|b|)\). The remaining base is connected, since the omitted additional points are closed discrete relative to \(B_z\), and the removed zeros of \(r\) are themselves discrete in the entire plane.

At a common zero, (13) and its conjugate control both signs of the incident exponential. Since \(zd_a+R_\perp-r\) is bounded on the far strip, they yield
\[
  e^{|\Im \Phi|}\le C |r|^{-1}\exp(C(1+|b|)),\qquad
                     \Phi=khR_\perp(b-b_0).
\]
Hence \(|b-b_0|\ge c x\) for sufficiently large \(x\), and \(|\Im\Phi|/|\Phi|\le C e^{-x}\). Jensen on \(|b-b_0|\le2T\), using (13), the bounded-nonzero anchor and the explicit incident wave, gives \(O(e^xT)\) fiber points in radius \(T\ge1\), just as in the disk proof. The holomorphic trace
\[
             (khR_\perp)^{-2} S_2(\ell)=\sum \Phi^{-2}
\]
on the far strip has modulus \(O(e^{-x}/x)\) by dyadic summation and lies in the positive-real cone with aperture \(O(e^{-x})\). If nonzero somewhere, its real part is strictly positive there and throughout the strip by the minimum principle. Its harmonic argument has gradient \(O(e^{-x})\) on the center line by fixed-radius interior estimates. Cauchy–Riemann bounds the derivative of its log modulus on that line by the same integrable quantity, contrary to the decay to zero. Thus the trace vanishes and the positivity of individual summands makes every far-strip fiber empty. All higher even moments extend as zero on the connected base away from the anchor zeros. The meromorphic sum \(\sum[(b-b_0)^2-t]^{-1}\) on each fiber then has vanishing Taylor series and noncancellable poles of negative integral residue at every possible finite squared denominator. All such fibers are empty, contrary to the open mapping theorem on the normalization of a nonvertical curve. Hence every common-zero curve on this horizontal slice has constant \(\ell\). Local finiteness of irreducible analytic germs gives local constancy of \(\ell\) on the whole common-zero set, including isolated points.

For any admissible soft generator its field agrees with the continuation on the connected punctured physical exterior by Rellich and unique continuation, hence its wall off \(c\) consists of real common zeros. At every wall point off \(L\) where the wall intersects the horizontal plane transversely, the intersection is locally a smooth curve; its transverse radius is locally constant by the slice result. The angular rotation vector \(a\times(x-c)\) is consequently tangent to the wall at every such point. Horizontal tangent planes already contain this horizontal vector, so transversality needs no density or analytic regularity assumption; on \(L\) the vector vanishes. The rotation flow preserves the compact smooth wall and its interior side, so the whole generating solid is \(L\)-invariant. This proves the rigidity theorem. With the original soft generator sharing \(L\), the [common-axis discrepancy proof](hard-nonaxial-common-axis.md) gives exact equality.

## 7. Arbitrary unknown affine axes, sound-soft case

**Theorem.** In three dimensions, one incident plane wave at any positive frequency identifies any sound-soft body of revolution illuminated nonaxially, among all admissible sound-soft bodies of revolution with unknown affine axes. Simple connectedness, connected boundary, and prescribed meridian regularity beyond the ordinary admissible \(C^2\) hypotheses are unnecessary.

For a competing nonaxial generator, parallel axes agree by (5), and common-axis uniqueness applies. If the two axes are nonparallel, section 5 forces their intersection \(c\) and gives (11) with \(\delta\ge1/3\). Section 6, for the first generating axis, forces the soft rival to share this very axis. Common-axis uniqueness again applies. In fact applying section 6 to both axes makes both solids rotationally invariant about both nonparallel lines through \(c\), hence radial about \(c\); connected exterior, boundedness, and ordinary solid regularity imply balls. If a rival is only known to be rotationally symmetric about an axis parallel to incidence, its column recentered there is zonal about \(d\). The [one-column zonal symmetry theorem](zonal-data.md) gives that same axial symmetry to the true body. Its own nonaxial axis and this axial one meet at the volume centroid, fixed by both rotation groups. Their Lie algebras generate \(SO(3)\), so the true body is a ball. The [single soft-ball identification theorem](soft-disk-angular-fibers.md) then handles the axial rival. An empty rival is excluded by nonzero scattering. None of the arguments combines different physically measured columns.

**What worked.** Full superfactorial decay at the puncture and the exact azimuthal factorial from axial symmetry have different roles. Together they give a *single* exponential in complex azimuth at every fixed horizontal height, uniformly to radial infinity. The angular trace then detects circles in horizontal slices of any soft wall. Considering slices parallel to the rotation plane avoids the missing global squared factorial needed by an argument on arbitrary meridians.

**Remaining cases.** The hard boundary condition does not put the wall in the common zero set of two scalar total fields. Sections 6–7 establish no corresponding general Neumann result. The argument also does not distinguish all possible rivals for every nonaxial shape without a symmetry assumption on the rival or extra decay of the measured column.

## 8. Genuinely oblique hard incidence via three rotated gradients

**Theorem.** Let the one-wave datum have two sound-hard generators with nonaxial axes. If at least one of the two axes is genuinely oblique (\(0<|b\cdot d|<1\)), the generators agree. In particular a genuinely obliquely illuminated hard body of revolution is individually identified among all hard bodies of revolution, with arbitrary unknown affine axes. The proof permits a transversely illuminated second axis \(a\cdot d=0\). If a hard rival instead has an incidence-parallel axis, zonal symmetry forces the genuinely oblique true body to be a ball as in section 7, and the [three-dimensional all-frequency hard-ball theorem](hard-sphere-all-k.md) identifies that ball among unrestricted hard rivals.

It suffices to treat two nonparallel axes, since the parallel case is already (5) and common-axis uniqueness. Sections 5 and 6 give the true common point \(c\), punctured continuation, (11) and (12) with respect to \(a\). Choose \(b\) to be the genuinely oblique hard generator, whose boundary normal is equivariant under rotation about \(b\). Use the horizontal slices perpendicular to \(a\), the same height \(z\), coordinates \(r,R_\perp,\ell,w\), and write \(v=(w+w^{-1})/2,\ B=\max(|w|,|w|^{-1})\). Thus \(v\) is an angular variable and \(b\) throughout this section is the *unit axis vector*. Denote by \(R_t\) the rotation about \(b\) through angle \(t\), fixing the origin \(c\) in these coordinates. In this proof \(R_t\) acts on the holomorphic Helmholtz continuation by ordinary complex orthogonal substitution, even though the column is illuminated in one fixed physical direction.

Define for \(\sigma=\pm1\), with \(U_+=U,\ U_-=U^\#\) (real Cartesian coefficient conjugation),
\[
 V_\sigma(t,x)=R_{-t}\nabla U_\sigma(R_t x).
\]
At every actual \(b\)-wall point \(x\ne0\), all these vectors for all real \(t\) and both signs are orthogonal under the bilinear dot product to the same real normal. This uses Dirichlet-free Neumann data on the entire rotated wall, and equality with the punctured continuation in the rival exterior. Therefore all triple determinants of these vectors vanish on every physical wall slice. The jets up to any order at zero share the same orthogonality. One convenient ambient angular divisor on the \(w\)-cover is
\[
 P(\ell,w)=\det\left(V_+(0,x),\partial_t V_+(0,x),\partial_t^2 V_+(0,x)\right),
 \qquad x=(R_\perp(w+w^{-1})/2,\ R_\perp(w-w^{-1})/(2i),\ z).
\tag{15}
\]
The axes of the listed coordinates in (15) are the adapted frame for \(a\).

Here are the needed growth checks. For \(|a\cdot\omega|\le M\) uniformly (also at complex pole directions), each harmonic has the bound
\[
 |Y_{lm}(\omega)|\le C_M^{l+1}
         \max(1,|\omega_1+i\omega_2|,|\omega_1-i\omega_2|)^{|m|}.
\tag{16}
\]
Indeed its homogeneous harmonic polynomial has axial weight \(m\). On \(Q\) it factors into the appropriate transverse null coordinate to power \(|m|\), times a polynomial in \(\lambda=a\cdot\omega\); replace products of opposite null coordinates by \(1-\lambda^2\). On \(|\lambda|=M+2\) evaluate this polynomial at zero azimuth with transverse component \(\sqrt{1-\lambda^2}\), whose modulus is at least one. Its bound \(C_M^{l+1}\) follows from the meridian polynomial estimate of section 6. The maximum principle gives that same bound throughout the disk. In particular (14) bounds the field on any such family of directions by \(C|r|^{-1}e^{-\sigma k\Im r}\exp(C_M(1+|\omega|))\) for the scattered sign \(\sigma\) on a fixed far sector. One obtains local versions on compact complex \(r\)-sets away from zero without the radiation factors.

For the gradients on the far strip, put \(\omega=x/r\); its size is \(O(1+B)\), and \(a\cdot\omega=z/r\) is bounded. For \(|t|\le c/(1+B)\), \(|a\cdot R_t\omega|\) stays bounded and \(|R_t\omega|=O(1+B)\). In a complex Cartesian polydisk of radii \(c/(1+B)\) around \(R_t x\), the radial square root issued from \(r\) changes by \(O(1)\), since its square changes by \(O(|r|)\); the new normalized directions still satisfy the same two bounds. Cauchy therefore gives
\[
 |e^{-\sigma ikr}R_{-t}\nabla W_\sigma(R_t x)|
            \le C |r|^{-1}\exp(C(1+B)).
\tag{17}
\]
An additional Cauchy circle in \(t\) gives (17) for the first two \(t\)-derivatives at zero, with polynomial factors in \(1+B\) absorbed in the exponential. The compact base estimates work identically after reducing \(c\) according to a positive lower bound on \(|r|\). Thus \(P\) has positive log \(O_K(1+B)\) on compact base sets. At any *fixed* real \(t\) and any bounded family of \(\omega\), (17) holds with \(O(1/|r|)\) right-hand side: the rotated \(\omega\) stays bounded, so the same proof works without small \(t\). The underlying global holomorphy for arbitrary real \(t\) follows directly from (11) on compact complex position sets with the chosen nonzero branch of \(r\); rotations preserve that branch.

Write \(I_\sigma(t)=\exp(\sigma ikd\cdot R_t x)\). Its gradient contribution is
\(V_\sigma^{\rm inc}(t)=\sigma ikI_\sigma(t)R_{-t}d\).
At \(t=0\) the determinant of its first three outgoing jets (orders \(0,1,2\)) equals \((ik)^3 I_+(0)^3\) times the nonzero constant \(\det(d,-A_b d,A_b^2d)\), where \(A_b x=b\times x\). Differentiating \(I_+(t)\) gives only lower triangular additions. Nonvanishing is precisely \(0<|b\cdot d|<1\). Every mixed term in \(P\) uses at least one scattered jet, uniformly \(O(e^{ikr}/|r|)\) at bounded angle, with incident jets bounded by \(C(1+|r|)^2|I_+(0)|\). Choose a fixed real angular anchor \(v_0>1/h,\ h=|d-(a\cdot d)a|\), and a far tilted strip \(-\pi/6<\Im\ell<-\pi/12\). There
\[
                 |I_+(0)e^{-ikr}| \ge e^{c e^{\Re\ell}}
\]
at \(v=v_0\) and both angular lifts, since \(h v_0-1>0\) and \(r-R_\perp=O(e^{-\Re\ell})\). Consequently \(P\) is nonzero on both lifts at the anchor, dominated by its all-incident term; its anchor log magnitude has absolute value \(O(|r|)\). In particular \(P\) is a nontrivial entire-in-azimuth divisor on the angular cylinder over \(B_z\).

Consider a transverse physical horizontal slice of the \(b\)-wall away from the axes or the puncture. If its radius is not locally constant, there is an open subarc with nonconstant radius, contained on a reduced irreducible curve \(\mathcal C\subset\{P=0\}\) with nonconstant \(\ell\). To see this, singular points of the reduced divisor are locally discrete, and a smooth curve with nonconstant radial coordinate has a regular subarc with nonzero radial derivative. On the normalization of this global component all determinants of the \(V_\sigma(t)\) vanish identically, for **each** finite triple of real times and signs, by analytic continuation from that same subarc. Consequently at every point of \(\mathcal C\) there is a nonzero complex vector \(n\) orthogonal to all \(V_\sigma(t)\). Normalize its Hermitian length to one; no analytic choice of \(n\) is necessary. The finite proper map \((\ell,w)\mapsto(\ell,v)\) takes \(\mathcal C\) to a reduced irreducible closed curve with the same nonconstant base projection. Its ambient divisor is \(\mathcal P(\ell,v)=P(\ell,w)P(\ell,1/w)\), which descends through the two angular branch values. We estimate at any lift on \(\mathcal C\).

**Every far-strip fiber escapes bounded angles.** Otherwise along a sequence \(\Re\ell\to\infty\) in the strip, \(\omega\) is uniformly bounded. Take a subsequential limit \(n_*\) of the unit complex normals. For each of three fixed real times \(t\) at which the \(R_{-t}d\) span \(\mathbb R^3\), choose the sign \(\sigma\) pointwise so that \(|I_\sigma(t)e^{-\sigma ikr}|\ge1\). Equation (17) at bounded directions and normal orthogonality show
\[
                  |n\cdot R_{-t}d|\le C/|r|\longrightarrow0.
\]
The three independent vectors cannot all be orthogonal to \(n_*\), which proves uniform escape \(\inf_{\mathcal C_\ell}|v|\to\infty\).

**The zero fibers lie in a phase cone.** With \(\zeta=k(d\cdot x-r)\), choose \(\sigma\) so \(|I_\sigma(0)e^{-\sigma ikr}|=\exp(|\Im\zeta|)\). Put \(\tau=c/[|r|(1+B)]\), real and positive, and take \(t=0,\tau,2\tau\). Since \(|x|=O(|r|(1+B))\), all three incident log moduli change by at most a fixed constant from the first. By (17) and normal orthogonality,
\[
 \max_{j=0,1,2}|n\cdot R_{-j\tau}d|
      \le C |r|^{-1}\exp(C(1+B)-|\Im\zeta|).
\]
Conversely this maximum is at least \(c_b\tau^2\) for any Hermitian-unit complex \(n\). Indeed form the rows \(d\), \((R_{-\tau}d-d)/\tau\), and \((R_{-2\tau}d-2R_{-\tau}d+d)/\tau^2\); their limits are the three independent incident jet vectors used in (15), so their inverse is uniformly bounded. It follows that
\[
                 |\Im\zeta|\le C(1+B)+\log |r|+2\log(1+B).
\tag{18}
\]
For \(\Psi=khR_\perp(v-v_0)\), (18) and the \(O(|r|)\) difference of \(\Psi\) and \(\zeta\) imply uniformly on every nonempty far-strip fiber
\[
 \frac{|\Im\Psi|}{|\Psi|}
       \le C\left(|r|^{-1}+\frac{1+\log |r|/|r|}{1+|v|}\right)=o(1).
\]
Here \(B\asymp1+|v|\) and the last step uses escape from bounded angles. Thus \(\Psi^{-2}\) belongs to a positive-real cone of aperture \(o(1)\).

The angular Jensen count for the projected curve within \(|v-v_0|\le T\) is \(O(|r|T)\) on the far strip, uniformly for \(T\ge1\). On a disk twice that size the determinant and incident-jet formulas bound its positive log by \(C |r|(1+|v|)\), and the nonzero anchor log costs only \(O(|r|)\); apply Jensen to \(\mathcal P/\mathcal P(\ell,v_0)\). On compact base sets away from anchor zeros, the previously proved type of the divisor gives \(O_K(T)\). Therefore the holomorphic trace \(\sum \Psi^{-2}\) on the tilted strip has modulus \(O(|r|^{-1})\) by dyadic summation and lies in the indicated \(o(1)\) cone. For a nonzero trace its argument would have gradient \(o(1)\) on the strip midline by the fixed-radius interior estimate; Cauchy–Riemann would give \(\log|\sum\Psi^{-2}|\ge-o(\Re\ell)-O(1)\), incompatible with that exponential decay. All the far fibers are empty, by the strict positive sign of the real parts of possible terms. The higher angular traces and their meromorphic generating function then exclude the nonconstant-radius component on the connected base, identically as in section 6. This rules out every transverse physical slice arc of varying radius. At a point with horizontal tangent plane the rotation vector of \(a\) is already tangent; continuity from regular slice patches or the nonconstant-arc argument therefore proves that the entire \(b\)-wall is rotationally invariant about \(a\). Common-axis uniqueness identifies the shapes.

**What worked.** A single complex normal to all rotated Neumann gradients persists on a complexified wall arc. Three genuine oblique rotated incident directions test every complex normal, both at bounded directions and in a shrinking angular neighborhood of zero rotation. This replaces scalar Dirichlet zeros in the fixed-height trace.

**Where it stops.** When both candidate axes are perpendicular to the incident direction, the incident orbit of either one spans only a plane, and the normal along its axis is invisible to the three-vector argument.

## 9. Independent checks of the perpendicular and mixed-type completions

The [complementary meridian argument](unknown-axis-hard-rigidity.md) resolves the perpendicular exception in section 8. I checked two points where the complex curve can escape an ordinary local graph.

* In a bounded-direction sequence of a hard meridian with \(b\cdot d=0\), use the fixed complex incidence dot product \(\tau=1-i\epsilon\), the height \(z=r\beta\), and the sector \(|\arg r|<\pi/3\). The incident axial derivative vanishes. Its outgoing radial derivative dominates the radiating correction, giving \(dz/dr=O(e^{-c|r|})\) forwards on a ray. The slope bootstrap preserves the bound on \(\beta\), and \(z\) tends exponentially to a finite height \(Y\). At fixed \(z=Y\), the normalized incoming axial derivative has a convergent series in \(1/r\), because its incident component vanishes and the layer kernels have a convergent normalized expansion at every bounded direction. It vanishes to all orders by evaluating on the ray, hence identically. The normalized incoming radial derivative stays away from zero by the choice of forward amplitude. Its incident term is independent of \(z\) at this fixed \(\tau\). Differentiating the incoming quotient in \(z\) therefore gives \(O(1/|r|)\) by \(\partial_z\beta=1/r\). The difference between \(z(r)\) and the constant solution \(Y\) cannot decrease exponentially unless it vanishes identically, by integrating this logarithmic derivative. Only a plane meridian arises this way.
* When transporting a large-angle point by its phase, the meridian slope is holomorphic wherever the chosen radial denominator is nonzero. The continuation estimates keep the lifted coordinates in a compact chart on every finite subinterval, including its right endpoint, and bound that denominator away from zero there. Local ODE existence at the endpoint extends the curve. The separate fiber-trace argument requires no proper projection. In a compact radial chart the normalized Jensen bound and the integrated negative-log bound on a rescaled angular disk give \(O_K(D^3)\) mass for the divisor current. An angular cutoff at radius \(D\) in the sixth-power inverse trace has error \(O_K(D^{-3})\). Thus the trace is holomorphic with its genuine positive slice multiplicities, including when individual zeros escape to infinity.

The remaining exceptional possibility is an incidence-parallel rival with unknown homogeneous type. Zonal symmetry first forces the known nonaxial body to be a ball. The three-dimensional [soft angular](soft-disk-angular-fibers.md) and [hard meridian](hard-sphere-all-k.md) arguments leading up to the centered-radius conclusion test the candidate wall's condition. Their field hypotheses hold for both classical ball fields. In particular the value and derivative spherical Bessel-to-Hankel ratios both have the double-factorial decay needed for the punctured expansion. The strict optical theorem gives a nonreal physical forward amplitude in the normalization of the hard argument. The [hard proof's exceptional meridian exclusions](hard-sphere-algebraic.md) use the same far behavior. Hence an opposite-type axial candidate must also be a concentric spherical wall. A distinct second radius with a Dirichlet condition at one end and Neumann at the other gives zero endpoint terms in every high-degree radial energy identity; positivity forces that wave's radial factor to vanish, contrary to the regular incident partial wave and the outgoing Hankel Wronskian. Equal radii give vanishing Cauchy data on the sphere and the same contradiction. This verifies the boundary-type step separately from the same-type hard-ball theorem.

**Outcome.** The two transverse axes case and the unknown homogeneous type of an incidence-parallel rival close under the complementary proof. Section 8's three-gradient rank condition remains restricted to genuine oblique angles.
