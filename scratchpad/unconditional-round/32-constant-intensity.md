# Can two cavity modes imitate the constant intensity of a traveling plane?

Fix two distinct compact sound-soft obstacles with one-sided \(C^2\) walls and connected native exteriors. Keep the frequency \(k>0\) fixed. Inside a large ball, consider pairs of fields that vanish on their respective obstacles and agree in the common exterior reaching infinity. Let \(h\) be the complex dimension of this space. Restriction to any discrepancy chamber embeds it in the Dirichlet eigenspace of that chamber at \(k^2\). Thus a double eigenvalue gives \(h\le2\). This includes nested and crossing pairs. [Construction of the space and proof of the embedding](common-sphere-test.md)

**Result.** If \(h\le2\) in any dimension, or \(h\le3\) in the plane, a convex test on one open ball decides whether *any* traveling plane matches the two obstacles. When all directions separate them, a finite signed comparison of point intensities certifies that conclusion. When a direction really matches, the only positive solutions of the test are multiples of the single plane's rank-one matrix. Earlier notes already establish this convex alternative for strictly nested obstacles. The enclosing-sphere construction extends it to crossing pairs and to the dimension of the simultaneously compatible native fields, which can be smaller than the chamber multiplicity. [All-dimensional nested doublet](../all-dimensional-convex-test-for-a-nested-doublet.md) · [Planar nested pair](../convex-intensity-test-for-a-planar-nested-pair.md) · [Original rank-one criterion](../finite-list-interior-layer-test.md)

## The quantities in the test

Choose concentric balls \(B_R\Subset B_{R'}\), with both obstacles strictly inside the smaller. Use the space \(V\) of compatible native pairs on \(B_{R'}\) defined above. On \(S_R=\partial B_R\) let \(f,q\) denote the common trace and outward normal derivative of a member. Its regular incident part on \(B_R\) is
\[
 P(x)=\int_{S_R}\big[\Phi^+_k(x-y)q(y)-f(y)\partial_{\nu_y}\Phi^+_k(x-y)\big]\,dS_y.
\]
Here \((-\Delta-k^2)\Phi_k^+=\delta_0\). On each native fluid inside \(B_R\), the field equals \(P-S^+_{\partial D_i}q_i\), where \(q_i\) is its wall conormal towards the fluid. This is Green's formula. The two wall layers agree in the outer collar, hence in the common exterior reaching infinity. When \(P=0\), the native fields extend as homogeneous outgoing Dirichlet solutions, so both vanish. When \(P\) extends to an entire incident field, this representation gives its two physical total fields. Conversely, applying the displayed integral to a physical pair gives its incident field inside \(B_R\). Green's formula for an entire incident field reproduces it, and the outgoing scattered field contributes zero by exterior Green's formula. These facts also show why an enclosing ball may pass through zeros of the regular spherical waves.

Choose a basis of \(V\) and form the column \(z=(P_1,\ldots,P_h)^t\) of its regular parts. On any connected ball \(B\Subset B_R\), choose a reference point \(x_0\). Seek a Hermitian matrix \(X\) satisfying
\[
 X\succeq0,\quad \operatorname{tr}X=1,\qquad
 z(x)^*Xz(x)=z(x_0)^*Xz(x_0)\quad(x\in B).
\tag{1}
\]
These are linear equalities on a compact convex set. A rank-one solution has \(|c^*z|\) constant and positive by independence of the regular parts. Write \(c^*z=a e^{i\phi}\) locally. Helmholtz gives \(\Delta\phi=0\), \(|\nabla\phi|^2=k^2\), and then \(0=\Delta|\nabla\phi|^2=2|D^2\phi|^2\). The incident field is a plane; its real unit direction equals \(\nabla(c^*z)/(ikc^*z)\). A physical match gives a rank-one solution by the same Green representation. We prove below that a higher rank cannot satisfy (1) under the hypotheses of the result.

**A finite certificate excluding all directions.** If (1) is infeasible and \(h>0\), there are at most \(h^2+1\) points \(x_j\in B\) and real weights \(a_j\), with \(\sum_j a_j=0\), such that
\[
                 \sum_j a_j z(x_j)z(x_j)^*\succ0.
\tag{2}
\]
Indeed project the trace-one positive cone onto the real span of \(z(x)z(x)^*-z(x_0)z(x_0)^*\). Its compact convex image misses zero. Its closest point to zero pairs strictly positively with every trace-one positive matrix, hence is positive definite. Extract a basis of at most \(h^2\) generating differences. Conversely, (2) contradicts (1) by taking the trace against \(X\). A selection of points that spans all the differences suffices; a certificate found at any set of points can be checked directly. A strictly positive least eigenvalue makes a certificate stable to sufficiently small errors in the sampled matrices. This calculation uses the two proposed geometries. It does not recover their compatible fields from the measured column alone. At \(h=0\) no illumination matches. Under the stated dimension bounds, convexity also gives at most one trace-one solution, since distinct rank-one solutions would average to a solution of rank two.

## A two-dimensional compatible space in any ambient dimension

We first treat ambient dimension \(n\ge3\). Suppose \(h=2\) and (1) has rank two. The space of *native* pairs is invariant under ordinary complex conjugation of the fields. Choose a real basis there, and write its regular parts as \(z=R+iI\), with \(R,I\) real two-vectors on \(B_R\). Changing basis preserves positivity, rank, and constancy; the trace may be normalized again. The entries of \(I\) extend to entire real Helmholtz fields. Indeed the real basis has real Cauchy data and \(\Im\Phi_k^+\) is a smooth entire radial Bessel wave. On spheres of large radius \(r\), every fixed derivative of \(I\) is \(O(r^{-(n-1)/2})\) uniformly in direction, by the outgoing kernel asymptotics on a compact source surface. [Hankel asymptotics](https://dlmf.nist.gov/10.17)

Put \(C=z^*Xz>0\). The positive definite real quadratic form on \((R,I)\) obtained from \(X\) can be written by completing squares as
\[
 C= |L R+M I|_{\mathbb R^2}^2+ I^t A I,
 \qquad A\succ0,\quad L\text{ invertible}.
\tag{3}
\]
Identify the two entries of \(LR+MI\) with the real and imaginary parts of a scalar Helmholtz solution \(Z\). Equation (3) continues to all of \(\mathbb R^n\). Here is the point that permits this continuation. For any real Helmholtz vector \(Y\) of constant squared length \(C\) on a ball, applying \(\Delta\) successively to \(|D^jY|^2\) gives \(|D^jY|^2=Ck^{2j}\), using the sum over all ordered indices. Its Taylor series about an interior point therefore converges globally, agrees locally with \(Y\), and still has constant norm by real analyticity. Apply this to \(Y=(\Re Z,\Im Z,A^{1/2}I)\). In particular \(|Z|\le\sqrt C\) everywhere.

Outside a sufficiently large ball \(Z=\rho e^{i\phi}\), where the phase has a single-valued lift since \(n\ge3\). Equation (3) gives \(\rho=\sqrt C+O(r^{1-n})\) with the same error for its first and second derivatives relative to the constant. The real and imaginary parts of Helmholtz yield
\[
 |\nabla\phi|^2=k^2+\Delta\rho/\rho=k^2+O(r^{1-n}),
 \qquad \Delta\phi=-2\nabla\log\rho\cdot\nabla\phi=O(r^{1-n}).
\]
Extend \(\phi\) smoothly through the inner ball. For \(f=\Delta\phi\), the convolution of \(f\) with the gradient of the Newton kernel for \(\Delta\) is \(O(r^{2-n})\). The bound follows by splitting the integral of \(|x-y|^{1-n}(1+|y|)^{1-n}\) at \(|y|=r/2\) and \(|x-y|=r/2\), then summing the outer tail. The difference from \(\nabla\phi\) is an entire bounded harmonic vector, hence constant. Its norm is \(k\). Consequently \(\chi=\phi-kd\cdot x\) satisfies, for some real unit vector \(d\),
\[
 |\nabla\chi|=O(r^{2-n}),\qquad
 2k\,d\cdot\nabla\chi=O(r^{1-n})-|\nabla\chi|^2=O(r^{1-n}).
\]
The integrable second bound gives a phase limit on each of the two ends of every line parallel to \(d\). The first bound, integrated transversely along a fixed segment at longitudinal infinity, makes these two limits independent of the transverse offset. On a line a distance \(b\) from the origin their difference is at most \(O(b^{2-n})\); sending \(b\) to infinity identifies them as a single \(c\). Integrate from any large \(x\) along the half-ray going away from the origin to get \(\chi(x)=c+O(r^{2-n})\) uniformly.

Write \(p=e^{i(kd\cdot x+c)}\). We now have \(T=Z-\sqrt C\,p=O(r^{2-n})\). Expanding \(|Z|^2\) in (3) proves that \(g=\Re(\overline p Z)-\sqrt C=O(r^{1-n}+r^{4-2n})\) belongs to \(L^2(\mathbb R^n)\), including dimension three. The distributional Fourier support of a bounded entire Helmholtz solution is on the frequency sphere. The Fourier support of \(g\) is therefore on the union of two translated spheres and the origin. That union has Lebesgue measure zero, so Plancherel gives \(g=0\). Since \(|Z|\le\sqrt C\), this forces \(Z=\sqrt C\,p\) pointwise, hence \(I=0\) by (3).

Both regular parts \(P_j\) are now real entire fields. Their real native totals differ from them by outgoing scattered waves. Those scattered waves are real on the collar and hence throughout the native exterior, so their incoming and outgoing radiation conditions force them to vanish. Thus both \(P_j\) vanish on the same nonempty native wall. Evaluating their globally constant positive intensity there gives a contradiction.

## Up to three compatible modes in the plane

Here a different argument covers both \(h=2\) and \(h=3\). Suppose (1) has rank \(s\). Factoring \(X\) gives \(s\) independent complex regular fields with constant sum of squared moduli \(C>0\). Write their real and imaginary parts as a vector \(Y\in\mathbb R^{2s}\). The Taylor argument above makes \(Y\) a bounded entire vector on the real plane. Constant-length Helmholtz fields are related to harmonic maps into spheres with constant energy density. Bryant describes his classification for flat and other constant-curvature surfaces. The following Fourier proof isolates the angular-support property used here. [Bryant's account, item 12](https://sites.math.duke.edu/~bryant/Writings.html.obs)

**Planar angular support.** Such a \(Y\) is a sum of sine and cosine waves on at most \(s\) unoriented axes. To see this, let \(\nu_a\) be the Fourier transform of each real component. These are distributions on the frequency circle, with no normal derivatives since the first power of \(|\xi|^2-k^2\) annihilates them. The Fourier transform of \(\sum_aY_a^2\) gives \(\sum_a\nu_a*\nu_a=0\) off the origin. For a pair of nonparallel circle points \(\xi,\eta\), their sum specifies the unique unordered pair of endpoints of a chord with that midpoint. Addition has nonsingular derivative there. In small disjoint arcs around the endpoints it is a diffeomorphism locally, and the only other preimage lies on the swapped arcs. The two distributional pushforwards are equal by symmetry. Consequently \(\sum_a\nu_a\otimes\nu_a=0\) near \((\xi,\eta)\). This is an identity on distributions and survives testing by products of smooth functions.

If the support occupied more than \(2s\) axes, choose \(2s+1\) small arcs on distinct axes and one test function on each giving a nonzero vector of coefficients in \(\mathbb C^{2s}\). Apply the preceding identity using each first arc and the antipode of each second arc. Reality of \(Y\) turns the coefficient vector on the antipodal arc into the complex conjugate on the original one, with the reflected conjugate test. This gives \(2s+1\) mutually Hermitian-orthogonal nonzero vectors, an impossibility. The support is therefore finite. Derivatives of point masses would give polynomial amplitudes times plane waves. A smooth frequency cutoff around each individual point isolates that polynomial wave by convolution with an integrable kernel. Since \(Y\) is bounded, the polynomial is constant.

For a nonzero frequency coefficient \(v_\xi\in\mathbb C^{2s}\), the identity at \(2\xi\) gives \(v_\xi\cdot v_\xi=0\) with the bilinear dot product. The real and imaginary parts of \(v_\xi\) span a real two-plane, are perpendicular and have equal positive length. Distinct axes give orthogonal real two-planes by applying the same identity at \(\xi+\eta\) and \(\xi-\eta\), since no other unordered pairs contribute. At most \(s\) such axes fit in \(\mathbb R^{2s}\).

**What the two physical walls add.** Let \(W_0\) be the \(s\)-dimensional span of the resulting compatible finite plane sums. Let \(F\) take an incident field in \(W_0\) to its common scattered far field. Then
\[
                         h\ge s+\operatorname{rank}(F|_{W_0}).
\tag{4}
\]
Indeed conjugate the *native* total fields. If the original incident field is \(P\) with wall conormal \(q_i\), the conjugated pair has regular incident part \(\overline P+(S^+-S^-)\overline q_i\) on the test ball. The layer difference is an entire superposition of plane waves with a smooth angular density. From the Fourier representation of \(\Im\Phi_k^+\), its density is a nonzero constant times the conjugate of the original scattered far field evaluated at the opposite direction. The density map thus has the stated rank. Smooth densities and atomic incident plane sums have trivial intersection as distributions on the circle; entire fields that agree on the test ball agree everywhere and have identical Fourier transforms. Taking the quotient by the atomic fields proves (4). At least one far field is nonzero, since otherwise all \(s\) incident fields would vanish on the same physical wall, contradicting their constant positive intensity there.

If \(s=2\), all incident sums in \(W_0\) use at most two axes. No nonzero sum on those axes has identically zero scattering from a nonempty bounded smooth solid. Otherwise a nonzero real quadrature of the incident sum would vanish on a compact smooth boundary component. In independent linear coordinates along the two axes that quadrature has the form \(A\cos(u-u_0)+B\cos(v-v_0)\), with \(A,B\ge0\). For \(A>B\) its zero curves are disjoint full graphs over \(v\), and for \(B>A\) exchange coordinates. When \(A=B>0\), the sum factors into two cosine factors, giving two transverse families of lines. A regular closed curve cannot turn from one line to another at their transverse intersection. A single active axis gives parallel lines. In all cases a compact embedded smooth boundary curve is impossible. Thus the scattering map on \(W_0\) is injective and (4) forces \(h\ge4\). If \(s\ge3\), its positive scattering rank already forces \(h\ge4\). This proves the planar assertion.

## Two checks and the remaining obstruction

In the [resonant concentric-disk doublet](common-sphere-test.md), the two free parts are nonzero multiples of \(J_1(kr)\cos\theta\) and \(J_1(kr)\sin\theta\). They vanish at the origin. Evaluate also at two points of the same small positive radius on perpendicular coordinate axes. Adding those two sample matrices and subtracting twice the matrix at the origin gives a strictly positive diagonal matrix. These three points exclude every incident plane at the exact double eigenvalue.

A general space of free fields need not have this property. For two independent axes \(u,v\), write \(p_d=e^{ikd\cdot x}\) and take \((p_u+p_v)/2,(p_{-u}-p_{-v})/2\). Their squared moduli sum to one. The span contains no plane because each coefficient in a given pair of distinct angular atoms can vanish only together with its partner. This verifies why the native sound-soft walls matter for (1).

**Distance from uniqueness.** For two compatible modes in any dimension, the remaining question is whether a strictly positive signed comparison (2) must always exist. A genuine rank-one plane still satisfies every identity above. The proof removes the possibility that a mixture creates a false positive in (1), and it gives a strict finite certificate in every negative case under the dimension hypotheses. It supplies neither a universal sign for those comparisons nor a restriction to two modes for an arbitrary candidate pair.
