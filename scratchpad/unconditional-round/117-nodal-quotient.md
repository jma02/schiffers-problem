# Angular moments of the companion trace at a simple third resonance

Let \(B\) be a connected planar \(C^2\) sound-soft host interior with connected exterior and \(\lambda_2(B)<t=\lambda_3(B)<\lambda_4(B)\). Take the exceptional prescribed traveling wave at \((\sqrt t,d)\). Its entire real phase \(f\) is physically normalized and has two nodal domains in \(B\). Let \(S=\{f=0\}\cap B\) and let \(g\) be the trace on \(S\) of the other phase continued from a visible domain. This trace is determined by the measured exterior and the host even when the second domain is hidden. A sequence of nonempty smooth strictly buried matches at parameters approaching \((\sqrt t,d)\) gives such a continuation and a common \(H^1_0(B)\) lift \(b\) of the companion that is free in both cells. The inner solids can have arbitrarily many components. [Threshold compactness](../two-and-three-nodal-domains-at-the-exceptional-direction.md)

Parametrize the interface once in order, identifying its endpoints if it ends on the outer wall, and identify the resulting circle with \(z=e^{is}\) by any homeomorphism preserving cyclic order. Normalized arclength is one choice. Form the complex numbers
\[
                  M_n=\int_S z^n g\,|\nabla f|\,d\ell .
\]
Then every such sequence requires
\[
                M_0=0,\qquad M_1\ne0,\qquad
                |M_n|\le n^2|M_1|\quad(n\ge1).                       \tag{1}
\]
For example, \(|M_2|>4|M_1|\) rules out all strictly buried matches in a neighborhood of the limiting frequency and direction. These are angular moments *along the known nodal interface*. They use the original single far-field column through continuation on the visible cell. The test imposes no \(C^1\) assumption on either trace of the companion, and its result is independent of the arbitrary multiple of \(f\) in a hidden-cell lift.

## Weighted phase energy from one side of the interface

Write \(J=f\nabla b-b\nabla f\) and \(\nabla H=\mathcal R J\), where \(\mathcal R\) rotates counterclockwise through a right angle. The divergence of \(J\) is zero by the weak field equations, as \(f\) vanishes on the screen. The Jordan interior admits a single-valued \(H\), up to a constant. On either cell \(C\) write \(F=|f|,\ \theta=\arctan(b/F)\), and \(e=|J|^2/(f^2+b^2)\). The earlier [phase and stream theorem](../the-companion-on-both-sides-of-a-third-mode-nodal-line.md) proves that \(x\mapsto(\theta(x),H(x))\) is injective on \(C\) under the physical sequence assumption. Its absolute Jacobian is \(e\), since \(\nabla\theta=\operatorname{sgn}(f)J/(f^2+b^2)\). The area formula and the angle range of length \(\pi\) give
\[
                 \int_C \eta(H)e\,dx\le \pi\int_{\mathbb R}\eta(s)\,ds
                \quad(0\le\eta\in C_c^\infty(\mathbb R)).           \tag{2}
\]

The following identity evaluates the whole left side from the trace, with its original Sobolev regularity:
\[
           \int_C\eta(H)e\,dx
                =\frac{\pi}{2}\int_S\eta(H)|g|\,|\nabla f|\,d\ell.   \tag{3}
\]
The limiting local work inequality bounds \(b\) on \(\overline B\), by the local subharmonic estimate for the globally joined physical phases. Inside any cell the interior Helmholtz gradient estimate bounds \(|\nabla b(x)|\) by a constant times \(1+1/\operatorname{dist}(x,\partial C)\). Since \(f\) is smooth and vanishes on \(\partial C\), \(J\) is bounded throughout \(B\). Thus \(H\) has a Lipschitz representative up to the wall. On a regular interface arc orient the tangent so that
\[
                            \partial_\ell H=g|\nabla f|.              \tag{4}
\]
This trace formula holds weakly. In a smooth normal collar of width \(\epsilon\), the average of the \(f\nabla b\) term against a bounded test tends to zero, since \(|f|=O(\epsilon)\) and the collar has vanishing area. The average of \(b\nabla f\) converges to its Sobolev trace. The same argument gives constant \(H\) along the connected outer wall, where both phase traces are zero. [Local boundedness and the weak screen relation](105-local-wall.md)

For (3) use \(Q(u,v)=\int_C(\nabla u\cdot\nabla v-tuv)\). Both maps \((F,b)\mapsto F\theta,b\theta\) are Lipschitz on the closed half-plane, with value zero at the origin. The first vanishes at \(F=0\), and the second takes value \((\pi/2)|b|\) there. The test \(\eta(H)F\theta\) lies in \(H^1_0(C)\), for instance by cutting off where \(F\le\epsilon\) and using \(|F\theta|\le(\pi/2)F\). Consequently \(Q(b,\eta(H)F\theta)=0\). The zero extension of the positive ground state \(F|_C\) satisfies \(-(-\Delta-t)F^0=\tau_C\), a positive \(H^{-1}\) boundary measure. On a regular internal arc it is \(|\nabla f|\,d\ell\). It ignores the polar singular points, and \(b\) vanishes on the outer wall. Thus \(Q(F,\eta(H)b\theta)=-(\pi/2)\int_S\eta(H)|g|\,|\nabla f|\,d\ell\). This test extends to \(H^1\) across the frontier by using \(|f|\), the global \(b\) and a Lipschitz extension of \(H\). Subtracting the two forms gives (3), since the term with \(\eta'\) contains \(J\cdot\nabla H=0\). The identity holds for each compatible hidden coefficient, since adding a constant times \(f\) on the hidden cell preserves \(J\) and the boundary trace.

## The stream height counts each orientation once

There is exactly one interior interface curve. Indeed a planar interior critical zero of an analytic Helmholtz solution has at least four alternating sign sectors. With only two global sign domains, compact disjoint sign trees would join alternating accesses outside a small disk around the zero, which is impossible by planar separation. Thus \(S\) has no interior critical point. The compact nodal graph of the entire \(f\) near \(\overline B\) is locally a finite union of analytic arcs, with finitely many singular points there. The \(C^1\) outer wall follows one analytic branch also at a singular point, since the branch tangents are distinct. Each interior interface component is therefore a loop or a simple arc ending on the wall, possibly at the same point at both ends. Each separately disconnects the Jordan interior. Two such components give at least three sign domains. The two-cell hypothesis forces exactly one. [Planar sign-sector argument](../../Schiffer_Ansh/scratchpad/soft-outer-current-first-doublet.md)

The Lipschitz stream on this curve is periodic after identifying endpoints, since the outer wall has a single stream value. With a consistent choice of orientation let \(\mu=g|\nabla f|\,d\ell=dH\). Combining (2) and (3) gives \(H_*|\mu|\le2\,ds\). Periodicity gives \(H_*\mu=0\) by integrating derivatives of primitives. In fact, writing \(m=\min_S H,\ M=\max_S H\) with endpoints included, we have the exact equalities
\[
                   H_*\mu^+=H_*\mu^-={\bf1}_{(m,M)}\,ds.             \tag{5}
\]
On an arc from a minimum to a maximum, integrating the derivative of any increasing primitive shows that \(H_*\mu^+\) dominates Lebesgue measure on \((m,M)\). The reverse arc gives the same lower bound for \(H_*\mu^-\). The preceding upper bound proves equality. In particular \(H\) is nondecreasing from the minimum to the maximum on one arc and nonincreasing on the other. Any extra backtracking would increase its total variation above \(2(M-m)\). The already established strict sign change of \(g\) gives \(M>m\). Thus the positive and negative parts of \(\mu\) are nonzero and supported on complementary closed arcs, with no atoms, even if the trace is rough or vanishes on subarcs. Previously the interface sign count used \(C^1\) one-sided fields throughout the interface. Equation (5) also specifies the two flux measures at every stream height.

## A test with two angular coefficients

Choose the ends of the positive arc in circle coordinates as \(z_1=e^{i(c-\beta)},z_2=e^{i(c+\beta)}\), \(0<\beta<\pi\). Then \(p(z)=\Re(e^{-ic}z)-\cos\beta\) has the sign of \(\mu\) on its two arcs. Since \(M_0=0\) and both parts have positive mass away from the two endpoints,
\[
                0<\int p\,d\mu=\Re(e^{-ic}M_1)\le |M_1|.
\]
For \(n\ge2\) interpolate \(z^n\) at \(z_1,z_2\) by the affine polynomial \(L_n(z)\). Its slope has modulus at most \(n\), by the difference-of-powers identity. The divided difference \((z^n-L_n(z))/[(z-z_1)(z-z_2)]\) is the sum of the \(\binom n2\) monomials \(z^a z_1^b z_2^c\) with \(a+b+c=n-2\). On the circle \(|(z-z_1)(z-z_2)|=2|p(z)|\). Integrating the polynomial identity therefore gives
\[
      |M_n|\le n|M_1|+n(n-1)\int |p|\,d|\mu|\le n^2|M_1|.
\]
The coefficient is sharp for this sign information alone. The difference of a unit point mass at angle zero and half a mass at each angle \(\pm\epsilon\) has moment ratio \((1-\cos n\epsilon)/(1-\cos\epsilon)\to n^2\). Convolution with a nonnegative smooth bump of support \(o(\epsilon)\) gives the same limit with smooth densities and separated signs. The qualitative nonvanishing also agrees with the classical first-harmonic sign-change principle. [Sturm–Hurwitz theorem](https://arxiv.org/abs/math/0308159)

There is a complete finite-moment rejection procedure for this sign condition if the simple bounds pass. Use \(M_{-j}=\overline{M_j}\). For one common pair \((c,a)\in(\mathbb R/2\pi\mathbb Z)\times[-1,1]\) every Toeplitz matrix \((T_{j-l})_{0\le j,l\le N}\) must be positive semidefinite, where
\[
          T_j=\tfrac12(e^{-ic}M_{j+1}+e^{ic}M_{j-1})-aM_j .
\]
These are integrals of squared trigonometric polynomials against \((\Re(e^{-ic}z)-a)\,d\mu\). Conversely positivity in every degree for the same pair makes that measure nonnegative, by uniform approximation of square roots of nonnegative continuous tests by trigonometric polynomials. The pairs feasible through degree \(N\) are nested compact sets, so a trace violating the two-arc sign condition fails at a finite degree. For the nonzero atomless signed trace of mass zero the endpoints \(a=\pm1\) cannot pass. This procedure checks consistency of the same two arc endpoints across different angular modes.

The cell formula (3) uses the weak equations and the ground state. The bound (2) uses the global injectivity inherited from exact first-doublet shells. Equality (5) and (1) are necessary tests for accumulating smooth rivals. A trace passing them can have one positive arc and one negative arc with a nonzero first harmonic. The argument gives no contradiction for every such column and establishes no smooth realization of a passing passive screen.
