# A positive inner pressure and an outer-trace test for arbitrary planar nested shapes

Suppose \(K\Subset D\) are planar Jordan solids with \(C^2\) walls. Fix \(k>0\) and a single traveling plane wave, and suppose the two sound-soft far fields agree. On the shell \(S=D\setminus\overline K\), let \(U\) denote the physical total field of \(K\), a complex Dirichlet eigenfunction. Its two real phases are independent. Its outer normal trace \(q_D\), taken from the physical field of \(D\), is fixed by that trial outer shape and the single illumination. The statements below allow arbitrary connected nonconvex \(K\). Write \(\Phi_K\) for its normalized exterior conformal coordinate.

## 1. Conformal Rellich identity with an automatically positive inner traction

Identify the plane with \(\mathbb C\), and a holomorphic function \(V\) with its real vector field. For every real phase \(v=\Re(e^{i\alpha}U)\) and \(V\) holomorphic on the shell and \(C^1\) up to its boundaries,
\[
 P_D(V;v)-P_K(V;v)=2k^2\int_S(\Re V')v^2,\qquad
 P_A(V;v)=\int_{\partial A}(V\cdot\nu_A)|\partial_{\nu_A}v|^2\,d\ell .
\]
Use the divergence-free real Helmholtz stress \(T=2\nabla v\otimes\nabla v-I(|\nabla v|^2-k^2v^2)\). Its trace in dimension two is \(2k^2 v^2\). The symmetric part of \(DV\) is \((\Re V')I\), and the Dirichlet wall traction is \(T\nu=|\partial_\nu v|^2\nu\). This yields the identity including its two orientations. [Stress derivation](stress.md)

Choose the intrinsic vector
\[
                    V_K=\Phi_K/\Phi'_K.
\]
In the physical exterior map \(g=\Phi_K^{-1}\) it is \(w g'(w)\), the direction of increasing log radius. Hence \(V_K\cdot\nu_K=|V_K|>0\) on the entire inner wall; no star center or convexity is required. For \(C^2\) boundaries one may first integrate up to a smooth conformal collar and pass to the wall: the first derivative of \(g\) extends continuously and nonvanishingly to it. The derivative inside the volume integral is locally integrable up to that wall; for instance \(C^2\) implies local \(C^{1,\gamma}\) boundary regularity for every \(\gamma<1\), and conformal boundary regularity plus interior Cauchy estimates gives \(|g''(w)|=O((|w|-1)^{\gamma-1})\). All identities are immediate under analytic boundary regularity as well.

Define the geometric deficit
\[
      A_-(K,D)=\int_S (1-\Re V'_K(z))_+\,dx .
\]
For a single real normalized Dirichlet eigenfunction at \(k^2\), or a whole \(L^2\)-orthonormal family \(v_j\) of real eigenfunctions at this same eigenvalue, there is the shape-independent bound
\[
                \sum_j |v_j(x)|^2\le\frac{e k^2}{4\pi}.
\]
Indeed the positive time-\(t\) Dirichlet heat kernel is bounded by the full planar heat kernel on its diagonal, by the maximum principle or killed Brownian motion. Its spectral expansion contains the orthogonal projection onto the chosen eigenfamily weighted by \(e^{-t k^2}\); set \(t=1/k^2\). Thus for each individual phase,
\[
 P_D(V_K;v)\ \ge\
 2k^2\left(1-\frac{e k^2}{4\pi}A_-(K,D)\right)\|v\|_{L^2(S)}^2 .   \tag{1}
\]
There is also a family version, for two orthonormal phases obtained by a real change of the two physical phase coordinates:
\[
              \sum_{i=1}^2 P_D(V_K;v_i)
                 \ge 2k^2\left(2-\frac{e k^2}{4\pi}A_-(K,D)\right). \tag{2}
\]
In (2) the outer fluxes must be transformed by the same real change and normalization as their shell eigenfunctions.

**What worked.** The conformal generator has positive inner-wall traction at every point even for a reentrant obstacle. Only the integrated loss of its conformal expansion rate enters the estimate, and orthogonality doubles the available threshold in the two-phase trace.

**Where it stops.** Strongly compressed harmonic-measure channels can make \(A_-\) large. No global sign of \(\Re V'_K\) is presumed.

## 2. A finite-pair test from nonnegative harmonic weights

For a nonnegative bounded outer test \(\varphi\), let \(H_\varphi\) solve the harmonic Dirichlet problem in the shell with traces \(\varphi\) on \(\partial D\) and zero on \(\partial K\). The subsolution \(\Delta |v|\ge-k^2|v|\), Green's identity and the zero Dirichlet traces imply
\[
          \int_{\partial D}\varphi\,|\Re(e^{i\alpha}q_D)|\,d\ell
               \le k^2\int_S H_\varphi |v|\,dx.
\]
One can first apply the identity above positive and negative small regular levels and pass to zero; the omitted interior nodal measure has the favorable sign. Therefore, whenever \(\Lambda=1-e k^2 A_-/(4\pi)>0\), a necessary condition for a collision is
\[
 2\Lambda\left(\int_{\partial D}\varphi\,|\Re(e^{i\alpha}q_D)|\,d\ell\right)^2
      \ \le\
 k^2\, P_D(V_K;\Re(e^{i\alpha}U))\,\int_S H_\varphi^2\,dx .        \tag{3}
\]
The right-hand pressure uses just \(V_K\), the wall geometry and the given outer normal data, with no inner field or normalization left. This holds simultaneously for all phases and weights. In conformal annular coordinates one may compute \(H_\varphi\) by the ordinary strip Poisson series. The inequality imposes no bound on the diameter or area of the shell.

A uniformly positively curved outer wall controls the vector used in its pressure independently of the smaller shape. More precisely suppose the tangent closed disk \(B_R(z-R\nu_D(z))\) contains \(\overline D\) at each \(z\in\partial D\). Then
\[
        0<V_K\cdot\nu_D\le |V_K|\le 2R\qquad\text{on }\partial D.
\]
Indeed the equilibrium-measure representation of the exterior Green function gives \(\Phi'_K(z)/\Phi_K(z)=\int_{\overline K}(z-y)^{-1}\,d\mu_K(y)\) for the unit equilibrium measure. It follows, for \(\nu=\nu_D(z)\) in complex notation, that
\[
          \Re(\nu\,\Phi'_K/\Phi_K)
          =\int\frac{(z-y)\cdot\nu}{|z-y|^2}\,d\mu_K(y)
          \ge\frac1{2R}.
\]
Taking the reciprocal gives the assertion. Every \(C^2\)-sufficiently close perturbation of a positively curved ellipse has such a uniform containing tangent radius: use the uniform lower curvature bound in a local tangent chart, and the strict supporting-line separation on pairs a fixed distance apart by compactness.

**What worked.** Harmonic measure transforms measured absolute normal flux into a lower bound on the mass stored behind the wall. The positive pressure identity supplies an independent upper bound, giving an explicit test of a proposed pair.

**Where it stops.** A failure of (3) excludes a collision. Satisfying the test does not construct an incident or scattered field.

## 3. A shape-space exclusion interval near any ellipse, including resonant enclosed chambers

Fix a filled ellipse \(E\), one wave \(k,d\), and \(\Delta<4\pi/(e k^2)\). There is a \(C^2\) neighborhood of \(E\) in which no true outer Jordan shape \(D\) has a strictly smaller connected matching rival with
\[
                        A_-(K,D)\le\Delta .
\]
Boundary geometry of the individual inner candidates is unrestricted, and their Hausdorff limits may have multiply resonant enclosed chambers.

Otherwise take a countersequence \(D_j\to E\) in \(C^2\), and a subsequential Hausdorff limit of its nested connected inner solids. The physical normal traces \(q_{D_j}\) stay uniformly bounded in \(L^2(\partial D_j)\) by the standard fixed smooth-wall pullback for the exterior Dirichlet scattering problem and local boundary estimates. For example \(C^2\) pullbacks give uniform local \(H^2\) estimates and the gradient-trace bound, with the enclosing-room \(H^1\) bounds supplied by exterior invertibility at the limiting smooth wall. The preceding tangent-disk argument gives \(|V_{K_j}|\le 2R\) uniformly on the outer walls. Equation (1) now bounds the two physical shell norms uniformly. The [nested Hausdorff argument](ellipse-screen-channels.md) proves that any such countersequence near an ellipse has diverging complex shell mass, even without prior knowledge of the limiting hull. This is a contradiction.

If the limiting inner hull fills \(E\), a stronger necessary condition is
\[
          \liminf_{j\to\infty} A_-(K_j,D_j)\ \ge \frac{8\pi}{e k^2}.
\]
The same source proves uniform divergence of the shell norms over *all* real unit phase combinations in this case. Diagonalize their real shell Gram matrix and normalize the orthogonal eigenphases as in that argument. Both normalization factors tend to infinity, hence the left side of (2) tends to zero by the fixed outer bound. This proves the stronger threshold.

**What worked.** The pressure argument excludes a specified geometric region even if trapped chamber eigenmodes exist. A control on the conformal deficit replaces a restriction on the topology of the Hausdorff limit.

**Where it stops.** This is a \(C^2\) neighborhood about a fixed ellipse. Mere filled-set Hausdorff closeness of the outer walls need not give either uniform outer pressure or a uniform covering tangent radius.

## 4. An analytic one-chamber example with an exactly diverging conformal deficit

Fix \(0<\theta<1\) and keep the true outer disk \(D=B_1(0)\) fixed. For \(0<a<1\) set \(h=1-a\), \(\eta=\theta(1-a^2)\), and
\[
       g_a(w)=w-\frac{\eta}{w-a},\qquad
       s_a=\frac{1-h}{\max_{|w|=1}|g_a(w)|} .
\]
Use \(s_a g_a\) as the normalized exterior map of the inner solid \(K_a\). Its two-to-one rational symmetry exchanges \(w\) and \(a-\eta/(w-a)\); the latter maps the closed exterior unit circle region onto the closed disk of center \(a(1-\theta)\) and radius \(\theta\), strictly inside the unit circle. Thus \(g_a\) is injective on the closed exterior, and its critical points \(a\pm i\sqrt\eta\) are strictly inside the circle. The resulting inner walls are regular analytic Jordan curves strictly inside \(D\).

Here \(s_a\to1\). Indeed away from \(w=1\) the boundary values converge locally to \(w\). For any sequence \(|w|=1\), \(w\to1\), the quotient \((w-a)/h\) either tends to infinity in modulus along a subsequence or tends to a finite \(1+it\) along a subsequence, by the unit circle equation. The subsequential limits of \(g_a(w)\) consequently lie on the circle bounding \(B_\theta(1-\theta)\), including its tangent point \(1\). This gives the upper bound on the limiting maximum, while \(g_a(-1)\to-1\) gives the lower bound.

The exact asymptotic is
\[
            \lim_{a\uparrow1}(1-a) A_-(K_a,B_1)=\pi\theta^2.
\]
For a fixed \(z\in B_1\) away from the chamber circle and \(z=1\), the two inverse roots of \(g_a(w)=z/s_a\) tend to \(z\) and \(1\). The first is interior to the parameter unit disk for large \(a\). For the second root the defining equation gives
\[
          (w-a)/h = \eta/[h(w-z/s_a)]\longrightarrow 2\theta/(1-z).
\]
This root has \(|w|>1\) eventually exactly when \(\Re[2\theta/(1-z)]>1\), equivalently \(z\in B_\theta(1-\theta)\). Hence the shell indicators converge almost everywhere in \(B_1\) to that chamber's indicator. In the chamber, at the exterior inverse root, differentiation gives
\[
 V'_{K_a}(z)-1=w\frac{g_a''}{g_a'}
 =w\left(\frac1{w-a-i\sqrt\eta}+\frac1{w-a+i\sqrt\eta}-\frac2{w-a}\right).
\]
The first two terms multiplied by \(h\) tend to zero at the fixed chamber point. Thus \(h(1-\Re V'_{K_a})_+\to\Re(1-z)/\theta\) there. Moreover \(h|w g_a''/g_a'|\) is uniformly bounded on the whole exterior since \(|w/(w-b)|\le(1-|b|)^{-1}\) there, and \(1-|a\pm i\sqrt\eta|\sim(1-\theta)h\). Dominated convergence now reduces the limit to the integral of \(\Re(1-z)/\theta\) over the chamber. Its average equals its value at the chamber center, namely one, proving the formula.

As a deterministic check, [the quadrature script](conformal_pressure_check.py) solves the inverse quadratic at equal-area polar midpoints. At \(\theta=0.4\) on a \(500\times1000\) grid, the scaled deficits for \(h=0.1,0.03,0.01,0.003,0.001\) were \(0.373513,0.453849,0.484604,0.497070,0.500830\), respectively, against the exact limit \(0.502655\) rounded to six decimals. Halving both grid sizes changed each value by less than \(0.0004\).

**What worked.** An explicit univalent rational map models a closing channel inside a fixed circular outer obstacle, with the exact rate and coefficient of loss of conformal expansion. Its free parameter can realize every chamber radius strictly between zero and one. For instance, for fixed \(k>j_{1,1}\) choose \(\theta=j_{1,1}/k\), where \(j_{1,1}\) is the first positive zero of \(J_1\). The limiting chamber then supports two independent real Dirichlet modes at the prescribed \(k^2\), the sine and cosine first angular modes, simultaneously with the divergence of the deficit.

**Where it stops.** This is a geometric example, and makes no claim that the two obstacles have identical scattering. Even for a connected analytic inner shape, enclosing radius and component count alone permit arbitrarily large deficit in (1).
