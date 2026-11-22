# An enclosing Dirichlet wall is invisible exactly when its distorted first Born response vanishes

Let \(K\Subset D\) be admissible sound-soft solids and \(\Gamma=\partial D\), at one positive real frequency and one traveling plane incident direction \(d\). For example the walls may be \(C^2\), with any finite component counts. Write \(G_K^+\) for the outgoing Dirichlet Green function of the known inner background, \(U_K\) for its total field and \(g=U_K|_\Gamma\). For a real smooth surface weight \(q>0\) set \(S\rho(x)=\int_\Gamma G_K^+(x,y)\rho(y)\,dS_y\), \(M\rho=S\rho|_\Gamma\), and let \(B\rho\) be its outgoing far field. The following zero tests agree, including at every Dirichlet eigenvalue of the buried shell:

* The two ordinary sound-soft obstacle columns agree.
* The first distorted Born outgoing wave \(W_1=-S(qg)\) has zero far field.
* Adding a positive surface delta interaction \(tq\) on \(\Gamma\) in the exterior of \(K\) leaves the original column unchanged for one, equivalently every, \(t>0\).
* \(g=0\) on the entire enclosing wall.

Thus no cancellation of a nonzero distorted first Born column can make a nested hard-barrier endpoint exactly invisible. Here “hard barrier” means an infinitely repulsive *Dirichlet* barrier, while both original scatterers are sound-soft. The first Born response uses the exact inner background, including all scattering by \(K\); it is not the free-space first Born approximation to either obstacle.

## 1. Proof and exact one-incidence Ewald identities

By Rellich and exterior Dirichlet uniqueness the endpoint difference equals the far field of the outgoing solution outside \(D\) with trace \(-g\), hence vanishes if and only if \(g=0\). If \(B\rho=0\), its outgoing layer vanishes outside \(D\), and in \(D\setminus\bar K\) it is a Dirichlet shell eigenfunction with trace zero on both walls. The layer derivative jump makes \(\rho\) its exterior-wall conormal up to one common sign. Conversely zero extension across the outer wall of any such shell eigenfunction equals its outgoing layer potential by uniqueness on \(E_K\). Thus \(\ker B\) is exactly the finite-dimensional space of the outer-shell conormals at energy \(k^2\). Green's identity with \(U_K\) gives \(\int_\Gamma g\overline\rho=0\) for all such conormals. In particular \(B(qg)=0\) forces \(\int q|g|^2=0\). The same argument covers disconnected shell rooms by summing their Green identities.

The finite barrier field satisfies \(U_t=U_K-S\rho_t\), \(\rho_t=tq U_t|_\Gamma\), or \((I+tq M)\rho_t=tqg\). The single layer is compact from the surface \(L^2\) to itself, and the homogeneous equation is injective by the real transmission energy identity, exterior radiation uniqueness and zero Cauchy continuation through the surface; Fredholm gives its inverse. If \(B\rho_t=0\), then \(M\rho_t=0\), so \(\rho_t=tqg\) and the preceding conormal argument applies. If \(g=0\), the native field solves every one of the finite transmission problems.

In three dimensions normalize \(U=I+e^{ikr}F(\omega,d)/r+O(r^{-2})\). Write \(f_K=F_K(\cdot,d)\) and for an outgoing difference amplitude \(b\) put
\[
 {\cal P}_K(b)=-4\pi b(d)+2ik\int_{S^2}b(\omega)\overline{f_K(\omega)}\,dS_\omega .
\]
For \(b=B\rho\), integrating \((-\Delta-k^2)S\rho=\rho\,\delta_\Gamma\) against \(\bar U_K\) gives \({\cal P}_K(b)=-\int_\Gamma\rho\bar g\): the plane contribution to the outer Wronskian is \(-4\pi b(d)\) and the scattered contribution is \(2ik\int b\bar f_K\). Equivalently the incoming plane term follows by integrating the usual far-field Green representation on a fixed enclosing sphere, with test plane \(e^{-ikd\cdot x}\). The outgoing self-flux identity is \(\Im\int_\Gamma\bar\rho M\rho=k\|B\rho\|_2^2\). Consequently for \(b_1=-B(qg)\) and \(b_2=B(qM(qg))\), respectively the first and second coefficients of \(F_t-F_K\),
\[
 {\cal P}_K(b_1)=\int_\Gamma q|g|^2,\qquad
 -\Im{\cal P}_K(b_2)=k\|b_1\|_2^2 .
\]
The imaginary part of the second term has a strict sign whenever the endpoint full columns differ. Its real part need not have a fixed sign (section 4). For curves or higher-dimensional walls the conormal proof and zero equivalence apply without these particular three-dimensional far-field normalization constants.

For \(h=q^{1/2}g\), \(A=q^{1/2}Mq^{1/2}\), one has \({\cal P}_K(F_t-F_K)=t\langle(I+tA)^{-1}h,h\rangle\), with the Hermitian product linear in its first entry. If \(\eta=t\|A\|<1\) then truncating the Neumann series after \(m\) terms in this scalar has error at most \(t\eta^m\|h\|^2/(1-\eta)\). In addition
\[
  \Re {\cal P}_K(F_t-F_K)\ \ge\
   t\,\frac{1-\eta}{(1+\eta)^2}\|h\|^2 .
\]
Indeed insert \(h=(I+tA)v\) in \(\Re\langle v,h\rangle\). This quantitative small-coupling result does not extrapolate the Neumann series to infinite coupling. The zero equivalence at the hard endpoint instead followed from the exact physical traces.

The choice of a surface interaction is material to this conclusion. A positive *volume* contrast on the entire shell instead has first signed Born term \(\int_{D\setminus\bar K}q|U_K|^2>0\) by unique continuation for every nonempty open shell. Even if \(g=0\), the physical shell field need not vanish in its interior. Hence that volume statistic does not have the surface statistic's exact hard-endpoint zero equivalence.

Indeed each *individual* homogeneous boundary Born coefficient has the same zero test. For \(A=q^{1/2}Mq^{1/2}\) the outgoing flux implies \(\ker\Im A=\ker(Bq^{1/2})=\ker A\); if \(Av=0\), its imaginary quadratic form vanishes, and the converse follows from vanishing of the exterior radiating layer. Since \(\Im A\ge0\), this kernel equals \(\ker A^*\) as well. Its orthogonal complement reduces \(A\), which is injective there. The physical input \(h=q^{1/2}g\) belongs to this complement by the conormal compatibility. Hence \(Bq^{1/2}A^{j-1}h\ne0\) for every \(j\ge1\) when \(g\ne0\). This statement is about the full coefficient columns and does not put a fixed sign on their real forward values.

## 2. What can actually be certified with one measured plane wave

The surface trace \(g\), flux \(b_1\), and two auxiliary shell resolvents are computable from known candidate models for \(K,D\). Knowledge of the genuine column of \(K\) determines \(U_K\) in its exterior by Rellich and analytic continuation if \(K\) is already known to generate it. For one unassigned measured column, the distorted Born amplitude for arbitrarily posited nested obstacles is a *model prediction*. It is not itself another observed plane-wave response.

There are two different finite stopping tests.

1. **Known pair, with a quantitative end-column certificate.** Let \(T_D:L^2(\Gamma)\to L^2(S^2)\) send Dirichlet boundary values of a radiating exterior solution of \(D\) to its far field, with the standard \(L^2\) Poisson solution. It is bounded and injective by exterior regularity, Rellich and recovery of the distributional boundary trace. The endpoint difference is \(\Delta f=F_D-F_K=-T_Dg\). For any nonzero finite receiver combination \(\psi\), set \(r=\|qg-T_D^*\psi\|_{L^2(\Gamma)}\). Then
\[
   \|\Delta f\|_2\ge
   \frac{\int_\Gamma q|g|^2-\|g\|_2 r}{\|\psi\|_2}.
\]
This follows by pairing \(T_Dg\) with \(\psi\). The range of \(T_D^*\) is dense, as is its range on the union of nested complete finite receiver spaces (spherical harmonics, a complete prolate basis, or spans of translated fixed-width Gaussians from any open waist set). Thus if \(g\ne0\), at some finite order the right-hand side is strictly positive, including at arbitrary shell resonance. To implement a bound, use certified upper and lower errors in the displayed boundary norms, or use \(|\langle\tilde g,\tilde h\rangle|-\epsilon_g\|\tilde h\|-(\|\tilde g\|+\epsilon_g)\epsilon_h\) when \(\tilde g,\tilde h\) approximate \(g,T_D^*\psi\). The adjoint solves, if used, are computational tests of a known model. One certified nonzero value of \(g\) at a point already proves qualitative discrimination by continuity.
2. **Unknown obstacle, one measured illumination and one calibrated reference.** Let \(f=F_{\rm unknown}(\cdot,d)-f_K\), both scatterers lossless. The relative optical theorem gives the exact one-real-functional identity
\[
     \|f\|_2^2=-\Im {\cal P}_K(f)/k
       =(4\pi/k)\Im f(d)-2\Re\int f\,\bar f_K .
\]
This follows also by subtracting the ordinary optical theorems at the two obstacles. Approximate the reference \(f_K\) by \(h_N\) with certified \(r_N=\|f_K-h_N\|_2\), using finite Gaussian combinations, finite spherical harmonics or complete prolate modes. Read the forward value and the coherent receiver pairing with \(h_N\) and write \(m_N=(4\pi/k)\Im f(d)-2\Re\int f\,\bar h_N\). Then
\[
       \big|\|f\|_2^2-m_N\big|\le2r_N\|f\|_2,\qquad
       \left|\sqrt{m_N+r_N^2}-r_N\right|
       \le\|f\|_2\le \sqrt{m_N+r_N^2}+r_N .
\]
A positive lower bound certifies a different actual full column. If \(f\ne0\), \(m_N>0\) as soon as \(r_N<\|f\|_2/2\), so this test stops at finite order for each distinguishable unknown. A fixed accuracy target \(\epsilon\) admits a common order with \(r_N<\epsilon/2\) for every unknown at distance at least \(\epsilon\). If the full columns coincide, every \(m_N\) vanishes. A certified bound \(\hat r_N\ge r_N\) may replace \(r_N\) in these inequalities. Density of fixed-width Gaussian translates follows from injectivity of the Fourier transform of the weighted sphere measure and analytic continuation from any open waist set. This procedure needs no inner boundary trace or second physical illumination. The forward point receiver is important; finite smooth Gaussian receivers alone can be exactly blind to strictly nested physical pairs. [Finite smooth receiver counterexamples](soft-finite-gaussian-exact-blindness.md)

## 3. Uniformity on finite-dimensional candidate families

On a compact real-analytic parameter family of strictly nested pairs with positive separation and fixed diffeomorphic charts, the endpoint \(\|\Delta f\|_2\) is bounded above and below by positive family-dependent constants times \(\|q^{1/2}g\|_{L^2(\Gamma)}\), including at column collisions and real shell eigenfrequencies. Here frequencies stay in a compact positive interval, \(q\) is uniformly bounded above and away from zero, the charts are analytic in the parameters with enough regularity for the solution and trace maps, and \(T_D\) varies continuously in the pulled-back \(L^2\)-operator norm. Uniformity also holds for a fixed nested pair and variable incident direction. The upper bound is continuity of \(T_D\). For the lower bound resolve the scalar real-analytic function \(\|g\|_{L^2}^2\) (use fixed-chart norms); after pulling back and dividing out the common monomial, all limiting normalized trace directions lie on finitely many compact sheets of unit vectors. The continuous map \(T_D\) remains injective at every limiting parameter. Its norm on those sheet vectors has positive minimum. This proves the assertion and shows why the sign of the computed first Born statistic measures the *square* of the actual endpoint column distance on such families. No uniform constant is asserted on the whole unrestricted shape class. [Compact analytic normalization](gaussian-compact-analytic-families-and-sharp-count.md)

## 4. Opposite signs for the real second Born term

In dimension three the sign of \(\Re\int\bar\rho M\rho\), even for the physical density \(\rho=qU_K\) with \(q>0\), can be either sign. Start with free background and incident \(e^{ikx_3}\). Use two parallel planar patches at heights \(z=0,L\), carrying the same smooth positive transverse density \(\varphi(x'/T)\), where \(0\le\varphi\in C^\infty_c(\mathbb R^2)\) is nonzero and \(T\) is large. These are patches of the boundary of one rounded slab with flat faces wider than the compact supports. First put the density zero off the patches. The outgoing transverse-Fourier kernel between the planes has symbol
\[
  \frac{i\exp(i|z-z'|\sqrt{k^2-|\xi|^2})}{2\sqrt{k^2-|\xi|^2}},
       \qquad \Im\sqrt{k^2-|\xi|^2}\ge0 .
\]
It follows by solving the one-dimensional outgoing Green equation after transverse Fourier transformation. Normalize the form by \(T^2\|\varphi\|_2^2\). Its multiplier tends to the value at \(\xi=0\) because the normalized squared Fourier weight concentrates there. The grazing circle causes no residual: the \(1/\sqrt{||\xi|-k|}\) singularity is integrable locally and Schwartz decay of \(\hat\varphi(T\xi)\) is uniform on every neighborhood of that circle separated from zero. Each self-face contribution is purely imaginary at zero. The two cross terms sum to \(i e^{ikL}\cos(kL)/k\). Therefore the normalized real part tends to \(-\sin(2kL)/(2k)\). For example choose \(kL=\pi/4\) and \(3\pi/4\) to get opposite strict signs at finite sufficiently large \(T\).

There is also an explicit finite-width check. Scale \(k=1\) and first use the Gaussian profile \(\varphi(x')=\exp(-|x'|^2/2)\), with \(T=3\). Its normalized radial Fourier weight is \(2T^2r e^{-T^2r^2}\,dr\). Below \(r=1\), the real multiplier is \(-\cos L\sin(L\sqrt{1-r^2})/\sqrt{1-r^2}\). The monotonicity of \(\sin x/x\) on \([0,\pi]\) bounds it above by \(-1/2\) at \(L=\pi/4\) and below by \(1/2\) at \(L=3\pi/4\). Above \(r=1\) the real multiplier is positive and at most \((1+|\cos L|)/\sqrt{r^2-1}\). Its total contribution is at most \((1+|\cos L|)\sqrt\pi T e^{-T^2}<0.0012\). Consequently the normalized real form is below \(-0.498\) in the first experiment and above \(0.499\) in the second. Smooth compact truncations of the Gaussian converge in Schwartz norms and keep both strict signs by local integrability of the multiplier.

After selecting each finite slab, add a tiny constant to the surface weight so it is strictly positive everywhere. The surface form varies continuously. Finally insert a sufficiently small, nonempty soft ball strictly inside the slab as \(K\). On the fixed surface the native field converges to its incident plane and the background Green trace converges to the free one as the inner sphere shrinks. The difference of the two Green kernels is smooth there and tends uniformly to zero because the ball is at positive separation (equivalently use its small-radius layer expansion with uniformly smooth pole data). The two signs persist for genuine strictly nested sound-soft pairs at the same prescribed \(k,d\). Thus the second Born *imaginary* Ewald sign has no universal partner in its real dispersive term.

**What worked.** The orthogonality of the physical trace to every resonant conormal makes the first distorted Born term an exact zero test for a nested Dirichlet wall. Its signed forward-plus-background pairing is the positive trace mass. A separate relative optical identity turns receiver truncation error for a calibrated reference into a certified bound for the actual unknown column.

**Limit.** The equivalence does not rule out \(U_K=0\) on a putative enclosing wall; that is precisely the nonlinear uniqueness issue. Fixed model tests or additional computational receiver modes help certify a particular difference. Neither a uniform finite truncation nor a positive real second Born sign follows for arbitrary nested geometries at all wavelengths.
