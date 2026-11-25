# One compulsory soft room, positive source sweeping and a strict core test

Fix one plane wave \(I=e^{ikd\cdot x}\). In the single-room case write \(G=\operatorname{int}H\), with the notation of [the room calculation](recovered-room-product-audit.md). Every physical generator is contained in \(\overline G\). If \(G\) itself is an admissible smooth solid, the measured field on its exterior gives the filled choice. The question is whether there is another physical choice inside \(G\).

## 1. Strict source positivity survives a change of support

In dimension three take any fixed bounded connected \(C^\infty\) soft obstacle \(D\) with connected exterior, and any larger bounded smooth \(V\) containing \(\overline D\) strictly. Both can have trivial Euclidean symmetry group. Let \(q_k=\partial_{\nu_D} U_D\), where the normal points into the physical exterior. For sufficiently small \(k>0\) this density is uniformly close to the strictly positive electrostatic density \(q_0\). One direct proof solves the nonresonant single-layer equation \(S_kq_k=I|_{\partial D}\). In dimension three \(S_0\) is elliptic and invertible on the smooth wall, \(S_k-S_0\) tends to zero in its Hölder operator topology, and the incident trace tends smoothly to 1. The limiting harmonic function \(1-S_0q_0\) is positive on the exterior with zero boundary values, so its conormal has a positive minimum by Hopf and compactness. [Colton and Kress, low-frequency boundary-value problems](https://epubs.siam.org/doi/abs/10.1137/1.9781611973167.ch5)

Choose \(k^2<\lambda_1(V)\). The interior Helmholtz Poisson kernel \(P_k^V(y,x)\) is strictly positive for \(y\) in the interior and \(x\) on the boundary, by the maximum principle below the first eigenvalue and the boundary point lemma. For \(x\in\partial V\) define
\[
 \widetilde q_k(x)=\int_{\partial D}P_k^V(y,x)q_k(y)\,dS_y .
\]
The Poisson formula for every regular plane wave gives identical Fourier restrictions of \(q_k\,dS\) and \(\widetilde q_k\,dS\) to \(kS^2\). Both give the actual measured traveling-plane-wave pattern, including the optical theorem. Both densities lie strictly in any prescribed narrow cone about the positive real axis for sufficiently small \(k\). This remains true after multiplying each density by \(e^{-ikd\cdot x}\), by boundedness of the two walls.

The radiating patterns of the two *real* quadrature densities are linearly independent over \(\mathbb R\). A real linear combination giving zero pattern would be nonradiating on \(\partial D\). The single layer would vanish outside and then inside by nonresonance of \(D\), forcing its jump to vanish. A constant-phase physical conormal on that entire Dirichlet boundary would give zero Cauchy data for one nontrivial real incident quadrature, which is impossible. Sweeping preserves both real patterns because \(P_k^V\) is real. This proves strict positivity of the real-quadrature radiation Gram for each of these nested supports, with all its entries identical.

**What worked.** Smooth nonsymmetric supports, strict phase concentration and a full-rank real source Gram coexist for the same genuine measurement. **What failed.** Those properties cannot decide whether the field has zero total trace on a trial support. The larger swept source only reproduces the scattered far field.

## 2. Measured defect on an inward test surface

Let \(L\) be a bounded connected smooth trial core with \(k^2<\lambda_1(L)\). Suppose a continuation \(u\) of the measured exterior germ has been determined on a neighborhood of \(\partial L\), with its exterior side matched to a possible candidate by continuation in that candidate's free exterior. Denote its two real parts by \(u_1,u_2\), its traces by \(f_i\), and its derivatives in the outward normal of \(L\) by \(g_i\). Write \(h_i\) for the regular interior solution with trace \(f_i\), and \(\Lambda_L f_i=\partial_\nu h_i\). Define a real matrix
\[
 M_{ij}(L)=\int_{\partial L} f_i(g_j-\Lambda_Lf_j).
\]
If a candidate has no solids in \(L\), and the physical field has these Cauchy data, then \(M=0\). If the candidate has any solid interior in \(L\), is free along the test surface, and the Cauchy data match its field there, \(M\) is symmetric positive definite. Indeed let \(v_i\) be the corresponding physical quadrature extended by zero through the solid in \(L\). Green's formula and orthogonality of the regular lift give
\[
 M_{ij}=\int_L\bigl(\nabla(v_i-h_i)\cdot\nabla(v_j-h_j)
                       -k^2(v_i-h_i)(v_j-h_j)\bigr).
\]
The form is coercive on \(H^1_0(L)\). Equality for one real linear combination would make that regular lift vanish in an open solid, hence throughout \(L\), and make the same quadrature of the physical field vanish near the test surface. Continuing in the connected physical exterior contradicts the incident wave at infinity. The same identity holds for a candidate contained in \(\overline L\) and touching \(\partial L\), provided its exterior Cauchy data agree with the continued field on the outside of \(\partial L\). To justify this endpoint, use a slightly larger \(L'\) in the free continued collar, apply the identity there, and subtract the Green identity on \(L'\setminus\overline L\). The zero-filled \(v_i|_L\) has the same \(H^{1/2}\) trace by restriction of the global \(H^1_{\rm loc}\) field, and the subtracted identity gives the asserted energy without taking any inner normal trace at a contact.

For an intrinsic regular connected filled choice \(G\) with connected wall, take \(L\Subset G\) so that \(G\setminus\overline L\) is connected and the measured germ continues across the true wall and throughout the collar to a neighborhood of \(\partial L\). Suppose its complex zero set in the open collar contains no relatively open smooth hypersurface patch. Every proper rival is then contained in \(\overline L\). A proper rival leaves some outer wall point free by connectedness of its exterior. An accessible piece of the collar exists beside such a point. If the physical rival blocks any path in the collar, a first contact in the open collar has a smooth free side in a small ball, on which both fields coincide by uniqueness of continuation. The wall patch there has zero continued field, a contradiction. The collar is therefore entirely free for the rival. Consequently any nonpositive eigenvalue of the symmetric part of \(M(L)\), or a nonzero skew part, certifies uniqueness of the filled choice. For disjoint subresonant cores each matrix must be zero or symmetric positive definite, with the alternatives corresponding to an empty or occupied core. A single matrix outside these two possibilities rules out such a proper rival. More generally this provides an exclusion test for every individual proposed enclosure whose outer collar is physically accessible.

**What worked.** The interior zero-total-trace condition yields a *strict* quadratic constraint on the inward Cauchy data, with no symmetry requirement on either wall. **Limit.** The continuation and the collar condition must be checked to promote an exclusion inside \(L\) to uniqueness for the entire filled room. A positive matrix alone does not prove that an interior rival is realizable.

## 3. Monotonicity and polar singularities

Let \(L_2\Subset L_1\) have smooth boundaries and \(k^2<\lambda_1(L_1)\), and suppose \(u\) is a genuine single-valued Helmholtz continuation on their intervening region. Glue each \(u_i\) on that region to the regular Dirichlet lift inside \(L_2\), obtaining \(p_i\) on \(L_1\). Green's formula on the intervening region gives
\[
 M(L_1)-M(L_2)=
  \left[\int_{L_1}\nabla(p_i-h^{(1)}_i)\cdot\nabla(p_j-h^{(1)}_j)
                    -k^2(p_i-h^{(1)}_i)(p_j-h^{(1)}_j)\right]_{ij}
 \succeq0 .
\]
In particular the skew part is conserved and the symmetric defect decreases toward the interior. The formula applies to real scalar projections separately.

Suppose \(L_m\downarrow S\) are smooth neighborhoods of a compact set of zero \(H^1\) capacity and one nontrivial real phase fails to have a removable continuation there. Its scalar defect tends to \(-\infty\). Otherwise the corresponding glued functions \(p_m\) have uniformly bounded \(H^1(L_1)\) norm by the identity and coercivity. A weak limit equals the given phase off \(S\). Since \(S\) has zero capacity, the weak equation extends across it, contradicting the assumed failure of removability. Conversely a phase regular through \(S\) has zero scalar defect in every member. Thus a finite inner test surface already detects the obstruction. No pointwise singular expansion or assumed order is needed.

**What worked.** The negative defect detects a nonremovable continued source through finite surfaces. **Limit.** A physical rival crossing the chosen test surface is outside that enclosure test.

## 4. Exact test beyond the bare third-eigenvalue threshold

Use a three-dimensional soft ball of radius \(a=5\), \(k=1\), and the core \(B_r\), \(r=3<\pi\). Here \(k^2>\lambda_3(B_a)\). In Legendre degree \(\ell\), the radial total coefficient is
\[
 (2\ell+1)i^{\ell+1}
   \frac{j_\ell(r)y_\ell(a)-j_\ell(a)y_\ell(r)}
        {j_\ell(a)+iy_\ell(a)} .
\]
The regular interior DtN multiplier is \(j'_\ell(r)/j_\ell(r)\). From the Wronskian, the contribution to \(\operatorname{tr}M/(4\pi)\) is
\[
 -(2\ell+1)\frac{j_\ell(a)\,[y_\ell(a)-j_\ell(a)y_\ell(r)/j_\ell(r)]}
                     {j_\ell(a)^2+y_\ell(a)^2}.
\]
For \(\ell\ge5\), \(j_\ell(t)>0\) on \(0<t\le5\). Indeed a first radial zero there would contradict the centrifugal Rayleigh bound \(\ell(\ell+1)/5^2>1\). Since \((y_\ell/j_\ell)'=1/(t^2j_\ell^2)\), every such term is nonpositive. For the first five terms exact rational intervals enclosing the alternating sine and cosine expansions and their upward Bessel recurrences give the sum between \(-90\) and \(-88\). This proves a negative defect at \(r=3\), hence excludes every equal-data candidate contained in \(\overline B_3\) using only the continued Cauchy data on that one sphere. [Exact finite calculation](core-defect-ball-certificate.py)

Separate floating-point Legendre sums through degrees 32, 48 and 60 give the following eigenvalues. At each listed radius the three truncations agree to the shown precision. [Numerical calculation](core-defect-ball-check.js)

| Core radius | Smaller eigenvalue | Larger eigenvalue |
| --- | ---: | ---: |
| 3.1 | \(-3147.19\) | \(-2801.83\) |
| 3.0 | \(-4565.10\) | \(-4418.94\) |
| 2.5 | \(-47275.32\) | \(-47085.46\) |
| 2.0 | \(-1448956.94\) | \(-1446438.97\) |

**What worked.** The negative sign at radius 3 is proved with a finite rational computation and an analytically signed infinite tail. **Limit.** This calculation uses a ball for calibration. The general core criterion is stated in section 2.

## 5. Pointwise cone and contraction of the measured boundary phase

Assume \(K\Subset L\) is a nonempty possible physical core, that \(L\setminus\overline K\) is connected, and that both walls are smooth. The latter connectedness holds whenever \(\partial L\) is connected and \(K\) has connected physical exterior, by following original free paths to the outer collar. Write \(T=\Lambda_{L\setminus K}-\Lambda_L\), with homogeneous Dirichlet conditions on the inner wall in the first map and both outputs taken on the outer wall. With \(h\) the regular interior lift of the complex trace \(f\), the measured discrepancy is \(\delta=g-\Lambda_L f=Tf\). The function \(h-u_K\) on the punctured domain has boundary values zero on \(\partial L\) and \(h\) on \(\partial K\). Therefore its negative outer conormal, equal to \(\delta\), satisfies
\[
 \delta(x)=\int_{\partial K} A(x,y)h(y)\,dS_y,\quad A(x,y)>0
 \quad (x\in\partial L).
\]
Here \(A\) is minus the outward normal derivative of the inner-wall Poisson kernel at the outer wall. Strict positivity follows twice from the positive Dirichlet Green kernel below the first eigenvalue and Hopf's lemma. In particular if any real projection of \(h\) is positive throughout a known candidate support region, the same projection of \(\delta\) must be positive at every point of \(\partial L\). A shape contained there is excluded by any violation. If a projection of \(\delta\) takes both signs then that projection of \(h\) takes both signs on the actual inner wall.

The regular interior Poisson kernel \(P_L(y,z)\) is also positive. Its composition with \(A\) gives the nonsingular outer-wall kernel
\[
 T(x,z)=\int_{\partial K}A(x,y)P_L(y,z)\,dS_y>0 .
\]
Green reciprocity makes this real kernel symmetric. The variational identity in section 2 holds for arbitrary real boundary data and makes the integral operator positive definite. If its quadratic form vanishes, the regular lift vanishes through an open solid, so the datum is zero. These assertions are independent of the measured trace.

Suppose \(a=\Re(e^{-i\gamma}f)>0\) on the outer wall, set \(b=\Im(e^{-i\gamma}f)\), and decompose the measured \(e^{-i\gamma}\delta=\alpha+i\beta\). Then \(\alpha=Ta>0\). Put \(t=b/a,\ s=\beta/\alpha\), \(d\pi=a\alpha\,dS\). The kernel
\[
 P(x,dz)=\frac{T(x,z)a(z)}{\alpha(x)}\,dS_z
\]
has mass one and \(s=Pt\). The measure \(\pi(dx)P(x,dz)\) is symmetric, hence \(\pi\) is stationary. Its quadratic form on \(L^2(\pi)\) is the positive form of \(T\) on \(a\) times each test function. An actual nonempty core thus satisfies
\[
 \int s\,d\pi=\int t\,d\pi,\qquad
 \int\Phi(s)\,d\pi<\int\Phi(t)\,d\pi
\]
for every strictly convex \(\Phi\) and nonconstant \(t\). The inequalities follow from strict Jensen and stationarity. All quantities in the inequalities are known from the one complex Cauchy pair. Normalizing \(\pi\) to probability gives the further strict tests
\[
 \operatorname{Var}_\pi(s)<\operatorname{Cov}_\pi(t,s)
                         <\operatorname{Var}_\pi(t).
\]
Indeed \(P\) is self-adjoint, positive, injective and contractive. The strictly positive kernel makes constants its only fixed functions, by the equality condition in Jensen (or by the Dirichlet form of \(I-P\)). The spectral theorem now gives the strict inequalities on the nonconstant part. If \(t\) were constant, an actual core with this Cauchy pair would have a constant-phase physical field inside by subresonant uniqueness and outside by continuation, contradicting the traveling plane wave.

The variance test is strictly stronger than positivity of the two-by-two Gram together with the pointwise phase range restriction. For a three-dimensional ball take analytic model data on its unit boundary \(f=1+i x_1\), \(\delta=1+0.9i\tanh(Mx_1)\), and \(g=\Lambda_L f+\delta\) at a subresonant frequency. The strict range of \(s\) lies inside \((-1,1)\), the computed Gram is diagonal positive and the means are equal by symmetry. As \(M\to\infty\), \(\operatorname{Var}_\pi(s)\to0.81\), while \(\operatorname{Var}_\pi(t)=1/3\), contradicting the contraction. These analytic Cauchy data admit a local Helmholtz germ by Cauchy–Kowalevski. Their incompatibility with a nonempty inner obstacle is exactly what is being tested.

**What worked.** The conormal of the *total-trace correction* has a positive integral kernel, yielding tests stronger than the far-field source Gram. A negative answer at one trial core excludes all contained physical supports whose boundary Cauchy data agree there. Applying this with the collar in section 2 gives a one-room uniqueness test without symmetry. **Limit.** The contraction formula requires the real part \(a\) after rotation to be positive along that test boundary, and strict kernel positivity uses separation of the inner and test walls. The spectral test in section 2 allows contact.

For a proper rival rigorously confined only to \(\overline L\), run this kernel test on a slightly larger smooth subresonant core within the certified continued collar. This makes the separation assumption automatic. A strict numerical-direction violation with a margin at \(L\), including a strictly reversed variance inequality with \(a,\alpha\) bounded below, persists under small smooth outward perturbations. This follows from continuity of the continued Cauchy traces and invertibility of the interior Dirichlet problem under smooth pullback. Borderline equality at the unexpanded test surface alone needs the separate contact argument in section 2 or a new test on an expanded surface.

## 6. Nested trial enclosures without a phase half-plane assumption

Take a known smooth \(C\Subset L\) with connected exterior in \(L\), and test whether a candidate \(K\Subset C\) is possible. Both outer-wall increment operators \(T_K,T_C\) are as in section 5. In addition to their positive quadratic forms they satisfy the pointwise kernel bounds
\[
                 0<T_K(x,z)<T_C(x,z),\qquad x,z\in\partial L .
\]
For nonnegative outer data the difference \(u_K-u_C\) in \(L\setminus\overline C\) has zero outer data and positive inner data \(u_K|_{\partial C}\). Its negative outer conormal is therefore positive. For a fixed kernel column \(z\), the same argument takes the positive punctured Poisson kernel \(P_{L\setminus K}(\cdot,z)\) on \(\partial C\) as that inner datum. The outer singularities cancel in the difference. In particular this strict ordering concerns every pair of wall points.

For any phase \(\gamma\), put \(a_\gamma(z)=\Re(e^{-i\gamma}f(z))\). For every \(x\) the known \(\delta\) must satisfy
\[
 \int_{\partial L}T_C(x,z)\min\{a_\gamma(z),0\}\,dS_z
 \le \Re(e^{-i\gamma}\delta(x)) \le
 \int_{\partial L}T_C(x,z)\max\{a_\gamma(z),0\}\,dS_z .
\]
Both inequalities are strict whenever \(a_\gamma\) is nonzero somewhere. Violating either excludes every candidate enclosed strictly in \(C\). These directional tests use arbitrary complex outer data. An easier, weaker test is
\[
             |2\delta(x)-T_C f(x)|\ \le\ T_C|f|(x).
\]
The angular inequalities only require solving the regular problems for the two given real boundary traces on \(L\) and on \(L\setminus\overline C\). The Fourier column is always the one originally measured.

**What worked.** Keeping the spatially varying positive kernel upper bound gives exclusions even when the measured boundary phase wraps the entire circle. **Limit.** A containing trial \(C\) and a subresonant outer test domain with matched continued data are required.

All the comparisons also admit a known smooth inner solid \(C_0\Subset K\) as background. Use zero Dirichlet data on \(\partial C_0\) in every regular lift, and require only \(k^2<\lambda_1(L\setminus\overline C_0)\). The measured matrices and kernels then operate on \(\partial L\) alone. Their derivations integrate over \(L\setminus\overline C_0\), and zero values on the fixed inner wall remove all its pairings. A thin annulus around a large pre-certified inner solid may satisfy this condition at frequencies already above the first several eigenvalues of \(L\). This tests candidate solids between prescribed inner and outer inclusions.
