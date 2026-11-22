# An angular momentum bound from the two physical Dirichlet phases

Suppose a smaller sound-soft solid at one real \(k>0\) and one traveling incidence has a physical complex total field \(U=u+iv\). On a bounded open chamber \(C\) in its connected exterior suppose \(u,v\in H^1_0(C)\) are independent Dirichlet eigenfunctions at \(\lambda=k^2\), for example on a strict nested discrepancy shell where the larger generator gives the same far field. The trial forms below require only finite energy and boundedness in the chamber for the powers used. Set \(Q_\lambda(z,w)=\int_C(\nabla z\cdot\nabla w-\lambda zw)\) for real functions.

## Experiment 1. A polynomial combination of physical phases cannot be another eigenstate

**Lemma.** Let \(P,Q\) be real spatial polynomials. If \(P u+Qv\) solves Helmholtz at the same \(k\) on any nonempty open physical patch, both polynomials are constant.

Put \(H=P-iQ\) and suppose \(m=\deg H>0\). Analytic continuation in the connected physical exterior gives \({\rm Re}(2\nabla H\cdot\nabla U+(\Delta H)U)=0\) there. Write \(U=e^{ikd\cdot x}+w\), \(w=r^{-\alpha}e^{ikr}(F(\omega)+O(r^{-1}))\), \(\alpha=(n-1)/2\). The differentiated outgoing expansion gives \(\nabla w=ik\omega r^{-\alpha}e^{ikr}F+O(r^{-\alpha-1})\). On a fixed generic ray with \(d\cdot\omega\notin\{0,1,-1\}\), the highest outgoing coefficient of the commutator is \(2ikm H_m(\omega)F(\omega)\), multiplying \(r^{m-1-\alpha}e^{ikr}\). Here \(H_m\) is its top homogeneous part, using Euler's identity. This coefficient cannot cancel an incident term or its conjugate: after multiplying the real-part identity by \(e^{-ikr}\), integrate with the scaled smooth compact cutoff \(R^{-1}r^{-(m-1-\alpha)}\psi(r/R)\), \(1<r/R<2,\ \int\psi=1\). Each incident polynomial amplitude has frequency distinct from zero after demodulation and is killed to arbitrary inverse power of \(R\) by integration by parts. The conjugate outgoing leading term also oscillates, and both outgoing remainders are \(O(R^{-1})\) in the average. Thus \(H_m(\omega)F(\omega)=0\). The far pattern is analytic, nonzero on an open set since a nonempty soft solid cannot annihilate a traveling plane. Homogeneity forces \(H_m=0\), a contradiction. The constant real phases are independent by their incident asymptotics.

The affine case also follows directly from the measured translation derivatives. An eigenfunction \((a\cdot x)u+(b\cdot x)v\) would require \(a\cdot\nabla u+b\cdot\nabla v=0\). The incident wave first gives \(a\cdot d=b\cdot d=0\). The outgoing field \((a-ib)\cdot\nabla U\) would then have identically vanishing real part, hence vanish by radiation. Its amplitude \(ik(a-ib)\cdot\omega\,F\) forces \(a=b=0\).

**What worked.** At a fixed real frequency a real polynomial multiplier cannot mix the outgoing radial oscillation with the incident directional oscillation on a whole open set of rays. This is an extra input beyond the existence of an abstract Dirichlet doublet.

## Experiment 2. Every large angular momentum block costs two strictly lower modes

Define the real phase mass matrix \(G=\int_C (u,v)^t(u,v)\), which is positive definite, and the current \(J=u\nabla v-v\nabla u\). Define the skew matrix

\[
 M_{ij}=\int_C[(x_i-c_i)J_j-(x_j-c_j)J_i]\,dx .
\]

The center \(c\) is arbitrary because \(\int_C J=0\): apply the two weak eigenfunction equations with \((x_i-c_i)v\) and \((x_i-c_i)u\), respectively, and subtract. For real smooth scalar multipliers \(a,b\), integration by parts in the same equations gives

\[
 Q_\lambda(au+bv)=\int_C|u\nabla a+v\nabla b|^2
                      +\int_C J\cdot(b\nabla a-a\nabla b).
\]

In particular setting \(a=p\cdot(x-c)\), \(b=q\cdot(x-c)\) gives the quadratic form

\[
 G_{11}|p|^2+2G_{12}p\cdot q+G_{22}|q|^2-p^t M q .
\]

An orientation-preserving linear change of phases taking \(G\) to the identity takes \(M\) to \(M/\sqrt{\det G}\), since \(J\) is alternating in the two phases. The normalized block matrix is therefore \(\begin{pmatrix}I&-S/2\\-S^t/2&I\end{pmatrix}\) with \(S=M/\sqrt{\det G}\). Its eigenvalues are \(1\pm\sigma_j(S)/2\). A real skew matrix has its nonzero singular values in repeated pairs. If \(r\) skew two-dimensional rotation blocks have strengths \(\sigma\ge2\sqrt{\det G}\), the coefficient space has a nonpositive subspace of dimension \(2r\). Its projection to the real spectral subspace of \(C\) strictly below \(\lambda\) is injective. Otherwise a nonzero trial in its kernel would have to be an actual threshold eigenfunction by the spectral theorem, forbidden by Experiment 1. Thus

\[
 N_C^<(k^2)\ge 2r,\qquad \lambda_{2r+2}^D(C)\le k^2
\]

when \(r>0\), adding the two physical threshold modes for the last conclusion. In particular every genuine first Dirichlet doublet satisfies the strict inequality \(\|M\|_{\rm op}<2\sqrt{\det G}\). No symmetry of the shell and no choice of phase coordinates is required. The angular momentum is also \(M_{ij}=2\int_C u((x_i-c_i)\partial_j-(x_j-c_j)\partial_i)v\), by the zero wall trace.

The elementary threshold is sharp as an obstruction distinguishing a traveling plane from an abstract eigenpair. On a planar concentric annulus take \(u=R(r)\cos(m\theta),v=R(r)\sin(m\theta)\), a common radial Dirichlet profile. Direct integration gives \(G_{11}=G_{22}=\pi\int rR^2,\ G_{12}=0,\ M_{12}=2mG_{11}\). At \(m=1\) one has equality, and the nonzero-coefficient affine expression \(yu-xv\) vanishes identically. On an annulus where this is the first doublet, no second strictly lower eigenvalue can be recovered. The rule in Experiment 1 excludes this degeneracy for the prescribed traveling wave. Such equality can indeed occur at the first doublet: on a disk the first angular \(m=1\) radial ground is the second and third Dirichlet mode with a positive gap on either side; concentric punctures of vanishing capacity preserve those fixed finite eigenvalue gaps, and exact rotations preserve the doublet.

More generally use any finite-dimensional subspace of pairs of real polynomials, modulo the constant pairs. After choosing representatives (constant additions are exact threshold modes orthogonal in the form), the displayed multiplier identity gives every Gram entry from real polynomial moments of \(G(x)\) and \(J(x)\). The nonpositive index of the calculated Gram is always a lower bound for the number of **strictly** subfrequency chamber eigenvalues by Experiment 1, even at singular matrices.

**What worked.** Two equal-energy real states can be mixed with opposite affine spatial coefficients to make two independent subfrequency directions. For the traveling wave the equality case costs the same strict index as a strict inequality. The full measured translation-jet tensor and its even-angular extension already have their own sharp flux identities. [Earlier angular flux theorem](even-angular-flux-of-a-shell.md)

## Experiment 3. Bound the unknown core and apply the test at a single frequency

Let the true outer material be a smooth connected \(D\), with a proposed buried \(K\Subset H\Subset D\), where \(H\) is a smooth guard. Suppose the physical continuation of the measured exterior field is known on \(A=D\setminus\bar H\) up to its guard trace \(f,g\) (normal out of \(H\)) and is compatible with the hypothesized physical rival throughout this annulus. Let a positive Helmholtz multiplier \(\phi\) exist on \(\bar H\). The weighted maximum principle for \(U/\phi\) gives

\[
 \int_{H\setminus K}|U|^2\le L=|H|(\max_H\phi)^2
                         \|f/\phi\|^2_{L^\infty(\partial H)} .
\]

Put \(B={\rm Re}\int_{\partial H}\bar f g\). The exact energy balance gives \(\int_{H\setminus K}|\nabla U|^2\le k^2L+B\), nonnegative under the hypothesis. The operator-norm error in the skew angular momentum computed on \(A\) is at most

\[
 \epsilon=\sup_{x\in H}|x-c|\sqrt{L(k^2L+B)} .
\]

Indeed test \(p^t Mq\) on real unit vectors; the skew expression is maximized for orthogonal pairs, and the corresponding rotation field has magnitude at most \(|x-c|\). Then use \(|J|\le|U|\,|\nabla U|\) and Cauchy–Schwarz. For the phase mass \(G_C\preceq G_A+LI\). It follows that if \(r\) skew blocks of \(M_A\) have singular strength at least

\[
 \epsilon+2\sqrt{\det(G_A+LI)},
\]

every such buried rival forces \(2r\) strictly lower chamber modes and two further physical threshold modes. If the strictly lower Dirichlet count of the connected outer \(D\) is less than \(2r+2\), strict domain comparison with the nonempty open buried material excludes every such rival. This uses only the one prescribed column continued in the tested outer annulus. Separate disjoint small guards give a sum of their individual mass, energy-error and angular-momentum error bounds.

**What worked.** The orbital test can use a quantitative core error even when the actual inner boundary and its curvature are unknown. The guard hypothesis is a real restriction; for general large unobserved regions the error can swamp all observable rotation blocks.

## Experiment 4. What simple squares do and do not add

For a real symmetric two-by-two matrix \(B\) put \(h=(u,v)B(u,v)^t\). Write \(V=(u,v)^t\). Since \(\Delta h=-2\lambda h+2\sum_j(\partial_jV)^tB(\partial_jV)\), the two-dimensional determinant identity

\[
 h\,(\partial_jV)^tB(\partial_jV)
       -\tfrac14(\partial_j h)^2
       =(\det B)(u\partial_jv-v\partial_j u)^2
\]

gives after integration

\[
 Q_{4\lambda/3}(h)=-\tfrac43\det B\int_C|J|^2 .
\]

The three-dimensional quadratic trial space is injective: a quadratic relation between independent real analytic phases makes their projective ratio constant on an ordinary patch, contrary to unique continuation. The integrated current norm is positive for the same reason. Thus at threshold \(4\lambda/3\) the exact quadratic inertia is one negative and two positive. At the physical threshold \(\lambda\) all these squares together provide at most one negative direction. The analogous complete degree-one homogeneous phase test, with the possible phase-winding refinement, is already [available separately](soft-angular-cut-mass-and-saturation.md).

**What failed.** Squaring the physical eigenstates does not create arbitrarily many subfrequency modes. The signed orbital term in spatially varying phase combinations is different and carries the extra information in Experiments 2–3.

## Experiment 5. Completeness of the multiplier tests on a nonzero chamber

Suppose $U$ has no zeros in $C$, as happens on a complete connected bounded component of the physical nonzero set with the stated Dirichlet traces. Let $I_s$ be the number of nonpositive eigenvalues, counted with multiplicity, of the real polynomial multiplier form in Experiment 2 on all coefficient pairs of degree at most $s$ modulo pairs of constants. Then

\[
        N_C^<(k^2)=\sup_s I_s.
\]

The inequality $I_s\le N_C^<$ follows from the strict eigenstate exclusion in Experiment 1. In the other direction take any $z\in C_c^\infty(C)$. Its real multipliers $zu/|U|^2$ and $zv/|U|^2$ are smooth and compactly supported; their combination equals $z$. Extend each by zero to a box around $C$ and approximate in $C^1$ by real polynomials, for instance by its multivariate Bernstein approximants on a slightly larger box. The resulting phase combinations converge to $z$ in $H^1$, since $u,v\in H^1(C)$. Thus polynomial combinations are dense in $H^1_0(C)$. Approximate a basis of the strictly subfrequency eigenspace to preserve its finite-dimensional strict negativity. The constant phase space is in the radical of $Q_\lambda$, so passing to the indicated quotient preserves this dimension. This also works if the interior common zero set is locally of zero relative $H^1$ capacity, by density of tests supported off that set. For an open shell containing a positive-capacity joint zero sheet the approximation gives the strict count on the cut-open set, and no equality with the intact shell count is asserted.

**What worked.** A complete chamber determines its entire strict subfrequency index from its one physical solution and polynomial moments. Since the index is finite, some finite degree attains the supremum. The proof gives no uniform degree sufficient at all shapes and frequencies. If the trial moments are known only outside a guard, their errors still have to be controlled as in Experiment 3.

## Experiment 6. A localized test with two exactly equal Rayleigh variations

Choose orthonormal real spatial vectors $e_1,e_2$ and a center $c$. Set $z=(x-c)\cdot(e_1+i e_2)$. For a holomorphic function $h(z)$ regular in a neighborhood of the projection of $\bar C$, define

\[
 \mathcal B(h)=\int_C |h'(z)|^2|U|^2 +\int_C J\cdot\operatorname{Im}(\bar h\nabla h).
\]

The real trial functions $\operatorname{Re}(hU)$ and $\operatorname{Im}(hU)$ have Gram matrix $\mathcal B(h)I_2$ for $Q_\lambda$. Indeed the gradients of the two scalar components of $h$ are orthogonal of common length $|h'|$. For both phase choices the same current coefficient is $(\operatorname{Re}h)\nabla\operatorname{Im}h-(\operatorname{Im}h)\nabla\operatorname{Re}h$. Multiplying $h$ by an arbitrary complex constant proves the off-diagonal entry vanishes. Using an antiholomorphic test $\bar h$ reverses just the current term.

If $h$ is a nonconstant rational function whose poles avoid the projection of $\bar C$, the zero case of this test also gives two **strictly lower** modes. The proof of Experiment 1 works on the connected physical exterior with the finitely many complex-coordinate pole planes removed: real codimension two affine planes do not disconnect a connected open subset. Subtract any constant term at infinity, since its physical real and imaginary parts are exact eigenstates. The leading Laurent power of what remains is $b z^p$ with an integer $p\ne0$. Along each generic ray the leading outgoing commutator coefficient is then $2ikp b[(e_1+i e_2)\cdot\omega]^pF(\omega)$, times the usual radial power $r^{p-1-(n-1)/2}$. The rational incident amplitudes have complete Laurent expansions with symbol estimates at infinity on this fixed ray. The demodulation argument works for negative $p$ as well. The same proof applies to a nonzero complex scalar multiple of $h$ and to $\bar h$. Consequently, the Hermitian form obtained by polarizing $\mathcal B$ on any finite complex family of such rational functions modulo constants contributes twice its nonpositive inertia to $N_C^<(k^2)$. There is no real linear dependence among the trials in that quotient by the same Laurent argument.

For the two tests $z^m,\bar z^m$, write $x_i=(x-c)\cdot e_i$, $J_i=J\cdot e_i$ and $r^2=x_1^2+x_2^2$. A chamber with at most one strictly lower eigenvalue must satisfy, for every $m\ge1$ and each choice of center and oriented two-plane,

\[
 \left|\int_C r^{2m-2}(x_1J_2-x_2J_1)\right|
       <m\int_C r^{2m-2}|U|^2 .
\]

**What worked.** Rational functions with poles outside the proposed chamber can emphasize selected spatial regions while preserving an exact pair of trial variations. **What failed.** A genuine sound-soft ball under a traveling plane is invariant under reflection in every meridional plane containing the illumination direction. For concentric guards, in the two-dimensional circular problem (and in a higher-dimensional meridional plane when the weight is reflection invariant), both the measured and exact signed orbital moments above vanish by oddness. Thus this particular centered-monomial test is blind on the circular example at every frequency; an unconditional exclusion of all buried rivals does not follow from it.

## Experiment 7. Real analytic functions of the physical phases

**Composition lemma.** Let $P$ be a real analytic function on a connected open neighborhood of the range of $(u,v)$ and its limiting unit circle. If $P(u,v)$ is a $k$-Helmholtz function on any nonempty open patch in the native physical exterior of a nonempty sound-soft solid, $P(s,t)=as+bt$ throughout that neighborhood. Real and imaginary parts give the complex-valued version. The center of the phase disk and all its points need not belong to the neighborhood.

By analyticity the composed field solves the equation throughout the native exterior. Write $I=e^{ikd\cdot x}$, $w=U-I$, and $p(t)=P(\cos t,\sin t)$. Replacing $U$ by $I$ in the equation for the composition makes an $O(r^{-\alpha})$ error including spatial derivatives up to order two, since those derivatives of $w$ have outgoing order $O(r^{-\alpha})$. Along any ray with $d\cdot\omega\ne0$, the periodic function $p''+p$ must consequently vanish. Subtract the corresponding real linear combination of the two phases, obtaining a residual $T$ vanishing on the entire unit circle. In analytic polar coordinates on a fixed annulus write

\[
 T(U)=(|U|^2-1)H(U),\qquad b(t)=H(\cos t,\sin t).
\]

On the far exterior the leading terms of $T(U)$ are

\[
 r^{-\alpha}\left[e^{ikr}F(\omega)e^{-ikd\cdot x}b(kd\cdot x)
      +e^{-ikr}\overline{F(\omega)}e^{ikd\cdot x}b(kd\cdot x)\right].
\]

The omitted term and its spatial derivatives of orders up to two are $O(r^{-\alpha-\min(\alpha,1)})$, by Taylor expansion about $I$ and the differentiated far expansion. The Fourier series of the two periodic factors and their second derivatives converge absolutely. A term with angular Fourier index $j$ and radial sign $\epsilon=\pm1$ acquires, on applying $\Delta+k^2$, leading multiplier $k^2(1-|\epsilon\omega+jd|^2)$. Choose a ray with $d\cdot\omega$ irrational and $F(\omega)\ne0$. All radial frequencies $\epsilon+j d\cdot\omega$ are distinct; their multipliers vanish only at $j=0$. Taking smooth Cesàro averages with demodulation at any one of these frequencies isolates that coefficient by dominated convergence of the absolutely convergent series. Hence both $e^{-it}b(t)$ and $e^{it}b(t)$ are constant. This forces $b=0$.

In particular $T(U)=O(r^{-2\alpha})$ solves Helmholtz. Projection on each spherical harmonic gives a radial linear combination of the incoming and outgoing Hankel modes. It is $o(r^{-\alpha})$, so both coefficients vanish by their large-radius asymptotics; no radiation hypothesis on the residual is needed. Thus $T(U)=0$ identically. If $T$ were a nonzero analytic function, take the first nonzero radial Taylor coefficient of $T$ along the unit circle. In a neighborhood of an open circular arc on which that coefficient is nonzero, the zero set of $T$ would coincide with the circle. An exterior open patch maps into that neighborhood because $U=I+o(1)$ and the nonconstant incident phase visits the arc arbitrarily far away. There $|U|=1$, hence everywhere by analytic continuation, contrary to the soft wall. If all radial jets vanish identically, analyticity already gives $T=0$. This completes the proof. The same final argument shows that the range of the two physical phases is a uniqueness set for real analytic functions near the range and the unit circle.

In any finite space of real analytic phase trials vanishing at $(0,0)$ and defined on a neighborhood as above, all nonpositive Gram directions modulo the linear phase trials debit **strictly lower** chamber eigenvalues, including equality. The zero condition on each trial at $(0,0)$ ensures its Dirichlet trace: on a bounded chamber all indicated derivatives are bounded if the trial is analytic around the compact range closure there. If the chosen trial span does not contain the linear phases, first adjoin them. A proposed algebraic identity between $u,v$ alone can never come from a nonempty soft scatterer under a traveling incident plane. The rigorous conclusion concerns exact analytic compositions. A merely smooth composition known to solve Helmholtz solely in a detached local patch need not propagate to the far field.

For homogeneous real phase polynomials $h=\rho^m a(\theta)$, $U=\rho e^{i\theta}$, $m\ge2$, the form can be evaluated without differentiating the measured amplitude:

\[
 Q_{m^2\lambda/(2m-1)}(h)=\frac1{2m-1}\int_C\rho^{2m-4}|J|^2
 \big[(m-1)(a')^2-m aa''-m^2a^2\big].
\]

Indeed the amplitude and phase equations are $\Delta\rho=\rho|\nabla\theta|^2-\lambda\rho$ and $\operatorname{div}(\rho^2\nabla\theta)=0$ off the joint zeros. Testing them by $\rho^{2m-1}a^2$ and $\rho^{2m-2}aa'$ respectively eliminates $|\nabla\rho|^2$ and $\nabla\rho\cdot\nabla\theta$ from the energy. These integrations can be performed with a cutoff zero for $\rho<\varepsilon$ and one for $\rho>2\varepsilon$; derivative errors are bounded by a constant times $\varepsilon^{2m-2}\int_{\rho<2\varepsilon}|\nabla U|^2$. All tests have vanishing Dirichlet trace. For $a=\cos(m\theta),\sin(m\theta)$ the bracket equals $(m-1)m^2$, providing a positive pair at the shifted threshold. To test the physical threshold add $(m-1)^2\lambda/(2m-1)$ times the trial mass. For $m=2$ the displayed identity recovers Experiment 4.

**What worked.** The unit circle visited by the incident plane and the two radial oscillations of its physical outgoing correction exclude every nonlinear analytic composition at exactly the physical spectral level. **What failed.** Strictness does not imply a universal number of negative directions at that level; even the complete quadratic form from Experiment 4 allows only one. General analytic trials still require an estimate of their individual Rayleigh forms.
