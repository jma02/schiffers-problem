# A missing incident chord forces exponential energy in a sound-soft shell

Fix a physical traveling plane wave \(e^{ikd\cdot x}\). Let \(K\Subset D\) be a candidate smaller and larger Dirichlet obstacle, with smooth boundary and connected exteriors. Put \(C=D\setminus\bar K\), and write \(q_D,q_K\) for the respective physical outer normal derivatives. At equality of their far fields the total field \(u_K\) vanishes on both walls of \(C\). Its outer Cauchy trace equals \(q_D\). All tests below use one observed far-field column at the indicated frequency.

## 1. An exact, exponentially concentrated Helmholtz test

Write \(m=N-1\). For a line \(\ell=x_0+\mathbb R d\) with \(x_0\cdot d=0\), set \(s=(x-x_0)\cdot d,\ y=x-x_0-sd\), and define
\[
 B_k(x)=\int_{S^{N-1}}\exp[-ka(1-d\cdot\omega)]e^{ik\omega\cdot(x-x_0)}\,d\omega.
\]
Here \(a\) is any fixed number larger than twice the supremum of \(|x-x_0|\) on \(\bar D\). This whole-space function is an exact Helmholtz solution. Define
\[
              J_k(\ell)=\int_{\partial D}q_D(x)\overline{B_k(x)}\,dS .
\]
By the outgoing single-layer formula, \(J_k\) is a known constant multiple of \(\int_{S^{N-1}}\exp[-ka(1-d\cdot\omega)]e^{ik\omega\cdot x_0}F_D(\omega,d)\,d\omega\). The \(d\) in the second argument never varies. At an equal-data buried rival, Green's formula also gives \(J_k=\int_{\partial K}q_K\bar B_k\).

For \(\rho=\sqrt{(a+is)^2-|y|^2}\) take the square root with positive real part. On the indicated compact region this real part is bounded below by a positive constant. The spherical integral defining \(e^{ak}B_k\) equals \(\int_S e^{k\rho d\cdot\omega}\,d\omega\): equality for real vector arguments by rotation extends holomorphically, or use the invariant moments of the sphere. Laplace's method near \(\omega=d\), valid uniformly in this compact complex sector, gives
\[
 B_k=(2\pi/k)^{m/2}\rho^{-m/2}e^{k(\rho-a)}(1+O(k^{-1})).
\]
In particular \(|B_k|+k^{-1}|\nabla B_k|\le C k^{-m/2}e^{-c k|y|^2}\). To verify strict quadratic decay, rationalizing gives \((a+is)-\rho=|y|^2/(a+is+\rho)\), whose quotient has positive real part uniformly on the compact set. Differentiating the holomorphic spherical integral gives the same estimate for the gradient, with one factor of \(k\).

If \(D\) is a fixed smooth strictly convex body with positive principal curvatures in dimension two or three, and \(\ell\) enters and exits transversely, then
\[
            J_k(\ell)=-2i(2\pi)^m k^{1-m}(1+o(1)),
               \qquad k\longrightarrow\infty. \tag{1}
\]
The estimate is uniform when \(x_0\) ranges over a compact subset of the interior of the projection of \(D\) onto \(d^\perp\). On the entrance patch the physical trace is \(q_D=e^{ikd\cdot x}(2ik\,d\cdot\nu+O(1))\), while on the exit patch it is rapidly decreasing after normalization by \(k\). The trace is \(O(k)\) globally. These expansions concern the physical plane wave. [Two-dimensional boundary asymptotics](https://arxiv.org/pdf/1609.02216) · [Three-dimensional boundary asymptotics, Theorems 2.1 and 3.1](https://webdoc.sub.gwdg.de/ebook/serien/e/MPI_Math_Nat/preprint2006_147.pdf)

Parametrize the entrance patch by \(y\), so \((d\cdot\nu)dS=-dy\), and put \(s=s(y)\). On the scale \(y=Y/\sqrt{k}\) the Gaussian in \(e^{iks}\bar B_k\) tends, after the \(k^{m/2}\) normalization, to
\[
          (2\pi)^{m/2}(a-is(0))^{-m/2}
                    \exp\big(-|Y|^2/[2(a-is(0))]\big).
\]
Its integral is \((2\pi)^m\). The complex Gaussian branch is fixed by positive real part. The previous uniform bound yields dominated convergence, also with varying entrance points in a compact transversal family. The exit contributes a lower-order term, and the remaining wall is exponentially suppressed. This proves (1).

The [three-dimensional ball calculation](chord_indicator_check.py) independently checks the normalization for the central chord and \(a=4\). Using physical partial waves and refined Simpson quadrature, the computed \(kJ_k/(-8i\pi^2)\) was \(0.79808+0.11942i\) at \(k=10\), \(0.99917+0.00110i\) at 50, and \(0.9999991+0.0000023i\) at 100. These figures only check the calculation. The asymptotic follows analytically above.

**What worked.** A small angular part of the measured complex column determines an explicitly normalized chord test. An exact solution supplies exponential transverse decay. **What failed.** The illuminated and shadow formulas impose curvature assumptions on the reference wall for (1); the exact single-frequency test itself applies to all smooth reference walls.

## 2. Localize the required energy and the negative inner-wall pressure

Suppose \(\ell\) is a positive distance from \(K\). At a collision the identity with the inner wall and (1) give \(\|q_K\|_{L^1(\partial K)}\ge c k^{1-m/2}e^{c'k}\) for all sufficiently large collision frequencies, with fixed positive constants. More is true away from the inner wall. Choose a compactly supported smooth transverse cutoff \(\chi(y)\) equal to one near the line center and zero before its support reaches \(K\). It may be chosen to transition only on a thin annulus of prescribed positive inner and outer radii less than \(\operatorname{dist}(K,\ell)\). Write \(T\) for the portion of this transition annulus lying in \(D\). Green with \(\chi B_k\) yields
\[
 \left|\int_{\partial D}q_D\overline{\chi B_k}\right|
   \le \|u_K\|_{L^2(T)}
        \left\|2\nabla\chi\cdot\nabla B_k+B_k\Delta\chi\right\|_{L^2(T)}. \tag{2}
\]
The left side differs from (1) by an exponentially small error. The residual on the right is \(O(k^{1-m/2}e^{-c_T k})\). In particular, possibly decreasing the fixed positive exponent, equality at a large \(k\) requires
\[
                           \|u_K\|_{L^2(T)}\ge e^{c_T' k}. \tag{3}
\]
This holds separately in every such complete transition annulus. In a planar strip it need not identify which of the two sides contains the large mass. A missing chord always exists for a fixed strictly nested pair with convex outer body: a point of the interior of the transverse projection of \(D\) sufficiently near a support point of this projection lies outside the compact projected \(K\). Its parallel line is a transversal chord.

For arbitrary unit \(e\) and real \(b\), the rank-one Rellich multiplier \(X(x)=(x\cdot e-b)e\) gives the exact identity
\[
 \int_{\partial K}(x\cdot e-b)(\nu_K\cdot e)|q_K|^2
  =\int_{\partial D}(x\cdot e-b)(\nu_D\cdot e)|q_D|^2
                     -2\int_C|\partial_e u_K|^2. \tag{4}
\]
Indeed the commutator of \(\Delta\) with \(X\cdot\nabla\) is \(2\partial_e^2\); Green and the zero traces prove (4). Zero extension to the slab of width \(w_e(D)\) between the supporting planes gives \(\int_C|\partial_e u_K|^2\ge\pi^2\|u_K\|_C^2/w_e(D)^2\), by one-dimensional Dirichlet Poincaré on the full supporting interval on each line. The outer integral in (4) is \(O(k^2)\), uniformly in \(e\) and bounded \(b\). Equations (3) and (4) thus require exponentially large inner flux on the subset where \((x\cdot e-b)(\nu_K\cdot e)<0\), **for every direction \(e\) and every bounded plane offset \(b\)**. In particular, absence of negatively oriented patches in even one such coordinate eliminates the collision at sufficiently high \(k\).

**What worked.** Exponential growth is forced inside an obstacle-free strip, and every directional stress identity must be balanced by negatively oriented parts of the buried boundary. If the smaller obstacle's physical response is even subexponential, a fixed strict nesting is excluded at every sufficiently high single frequency. **What failed.** Resonant scattering in general trapping geometries can have exponential resolvent growth. Mere nonintersection of the probe line with a trapping body supplies no global upper estimate for the physical plane-wave field.

## 3. A direction-uniform rival geometry and a single-frequency exclusion inequality

Suppose some \(e,b\) satisfy
\[
            (x\cdot e-b)(\nu_K(x)\cdot e)\ge0
                     \quad\text{on }\partial K. \tag{5}
\]
For example each nonempty line fiber of \(K\) parallel to \(e\) can be an interval meeting \(\{x\cdot e=b\}\). At all smooth upper/lower endpoints the sign follows from these interval and side properties; grazing endpoints have \(\nu_K\cdot e=0\). A union of separated balls with centers in one perpendicular plane satisfies (5). For genuinely nonconvex and trapping examples in three dimensions, take a smooth bounded planar body described by \(f(x,y)>0\), where \(0\) is a regular value and \(f<0\) outside a compact neighborhood, and set \(K=\{z^2<f(x,y)\}\). It satisfies \(z\nu_z\ge0\). Any exterior planar billiard trajectory of the original body stays an exterior billiard trajectory in the plane \(z=0\), since reflection at that plane has no vertical normal component. The planar body may be disconnected or have reentrant reflecting walls, subject to the admissible connected-exterior condition for \(K\).

At a collision (4) now bounds the entire shell field uniformly over this competitor class:
\[
             \|u_K\|_{L^2(C)}
              \le M_D\|q_D\|_{L^2(\partial D)},\qquad
             M_D=\frac{\operatorname{diam}(D)^{3/2}}{\pi\sqrt2}. \tag{6}
\]
The two support extrema of \(K\) in direction \(e\) show \(b\in[\min_K x\cdot e,\max_K x\cdot e]\). Thus \(w_e(D)\le\operatorname{diam}(D)\) and \(|(x\cdot e-b)(\nu_D\cdot e)|\le\operatorname{diam}(D)\). No curvature, area, topology, or independent resolvent bound on \(K\) enters (6). A generalization uses \(X(x)=Ax+b_0\): if the symmetric part \(S=(A+A^\top)/2\) is nonnegative and nonzero, and \(X\cdot\nu_K\ge0\), the same Green calculation controls \(2\int_C\nabla\bar u_K\cdot S\nabla u_K\). Directional Poincaré along an eigendirection of positive eigenvalue again controls \(\|u_K\|_2\).

For an **arbitrary** smooth true outer wall at an **arbitrary** single \(k\), choose a line and a transverse cutoff \(\chi\) supported in the candidate's missing tube. Every collision satisfying (5) must obey the computable inequality
\[
 |J_k(\ell)|\le\|q_D\|_{L^2(\partial D)}
   \left(\|(1-\chi)B_k\|_{L^2(\partial D)}
            +M_D\|(\Delta+k^2)(\chi B_k)\|_{L^2(D)}\right). \tag{7}
\]
This follows by adding back the exterior wall cutoff in (2) and using (6). A strict violation excludes every such rival missing the same tube; evaluation of the bound uses only the proposed true geometry and its one physical forward solution. In dimensions two and three with fixed positively curved outer body, any fixed strictly nested rival with (5) is therefore excluded at all sufficiently high single frequencies, even if the rival supports trapped rays in its exterior.

There is a quantitative projection consequence for **varying** unknown rivals at high \(k\). For each compact set \(Y\) inside the transverse projection's interior there exists \(A_Y\) such that every buried equal-data rival satisfying (5) has
\[
          \sup_{x_0\in Y}
          \operatorname{dist}\big(x_0,\operatorname{proj}_{d^\perp}\bar K\big)
                  \le A_Y\sqrt{\log k/k} . \tag{8}
\]
Indeed for a missing projected ball of radius \(\delta\), choose \(\chi=1\) up to \(\delta/3\) and zero from \(2\delta/3\), with derivative bounds \(C/\delta,C/\delta^2\). Use a common \(a\) for \(Y\). All terms on the right of (7) are bounded by
\[
                C k^{1-m/2}(1+k/\delta+\delta^{-2})
                                \exp(-c k\delta^2).
\]
Here the surface and volume domains are bounded and \(\|q_D\|_2=O(k)\). Formula (1) bounds the left below uniformly by \(c_Y k^{1-m}\). If \(\delta\ge A_Y\sqrt{\log k/k}\) with sufficiently large fixed \(A_Y\), the right is smaller, proving (8). In particular projected compact sets of a sequence of nested colliders of this class would converge in Hausdorff distance to the full projection: use (8) on fixed interior compacts, then exhaust the bounded convex projection.

**What worked.** A directional multiplier only needs the inner wall to have one nonnegative quadratic normal component. It applies to obstacles supporting trapping in other directions. The exact finite-frequency inequality checks a proposed inaccessible tube against measured scattering, and (8) gives a uniform shadow coverage constraint. **What failed.** A fixed pair can be separated at high \(k\) under (5), but a smaller rival varying with \(k\) can approach the projected silhouette. An arbitrary reentrant wall can have negative portions in every \(e,b\), where (6) no longer follows. No estimate uniform through tangential incidence was used in (8).

## 4. Arbitrary trapped smaller obstacles would need two exponentially close resonances

Keep a fixed \(K\Subset D\) in dimension two or three, with smooth boundaries, and assume the outer wall is strictly convex with positive principal curvatures. **There exist \(c>0\) and \(k_0\) such that every single-plane-wave collision at \(k\ge k_0\) requires at least two exterior Dirichlet scattering resonances of \(K\), counted with multiplicity, within \(e^{-ck}\) of \(k\) in the wavenumber plane.** Neither a star-shapedness nor a trapping condition is imposed on \(K\). The constants may depend on both fixed obstacles and can be taken uniform in the incident direction. The resonance count refers to the sheet adjacent to the positive real axis in dimension two.

Choose a missing transversal line as in Experiment 2, additionally requiring nonnormal incidence at the illuminated entrance point (\(\nabla_y s(0)\ne0\)). This is always possible: strict nesting leaves a nonempty open set of missing lines near the silhouette, whereas a strictly convex positively curved body has only one entrance point of normal incidence for fixed \(d\). These inequalities persist under small rotations of \(d\) and its line. By compactness of directions a finite cover of choices suffices if uniformity is needed.

The incoming and conjugate normal traces have different contributions on this line:
\[
   \int_{\partial D} q_D\overline{\chi B_k}
      \sim -2i(2\pi)^m k^{1-m},\qquad
   \int_{\partial D}\bar q_D\overline{\chi B_k}=o(k^{1-m}). \tag{9}
\]
Only the second estimate is new. On the entrance patch its additional oscillatory factor after Gaussian scaling is \(e^{-2ik s(Y/\sqrt{k})}\). Write \(L=\nabla s(0)\ne0\). After factoring out \(e^{-2ik s(0)}e^{-2i\sqrt{k}L\cdot Y}\), the remaining scaled integrand tends in \(L^1(dY)\) to a fixed complex Gaussian times \(e^{-iY^\top D^2s(0)Y}\). Indeed (1)'s bounded Gaussian supplies domination, the \(O(1)\) boundary-current remainder is smaller by \(1/k\), and Taylor expansion gives pointwise convergence. The Riemann–Lebesgue lemma now proves the second estimate. For a varying convergent sequence of lines and directions in a sufficiently small neighborhood of the chosen pair, factor out the linear form belonging to each member; its norm stays bounded below, and the remaining integrands still converge in \(L^1\). Thus the estimates hold uniformly on a smaller neighborhood.

Apply (2) to \(v_\theta=\Re(e^{-i\theta}u_K)\). By (9), for every \(\theta\) its wall pairing has magnitude bounded below by \(c_0 k^{1-m}\) when \(k\) is large, since the conjugate term is lower order. Consequently
\[
         \inf_{\theta\in\mathbb R}\|v_\theta\|_{L^2(T)}\ge e^{c_1 k}
                                                     \tag{10}
\]
for large collision frequencies. This is a lower bound on the **smaller** singular value of the two real shell fields.

In particular the negative-face conclusion of (4) has a rank-two form. Let \(g=(\Re q_K,\Im q_K)^\top\). For each \(e,b\) the real \(2\times2\) matrix \(\int_{\partial K}[-(x\cdot e-b)(\nu_K\cdot e)]_+gg^\top\) has least eigenvalue exponentially large at collision frequencies. Indeed test (4) on each \(v_\theta\) and use (10) and directional Poincaré. There is a positive lower exponent uniform in \(e\) and in bounded \(b\). A single high-amplitude Cauchy phase on the negatively oriented pieces cannot meet this requirement.

Take a fixed real smooth compactly supported spatial cutoff \(\zeta=1\) in a neighborhood of \(\bar D\). Form the two real fields \(w_1=\zeta\Re u_K,\ w_2=\zeta\Im u_K\) on the exterior of the smaller obstacle. They satisfy its Dirichlet wall condition. Their Gram matrix \(G\) in this entire exterior has least eigenvalue at least \(e^{2c_1 k}\) by (10). On the support of \(\nabla\zeta\), equality of the physical fields identifies \(u_K\) with \(u_D\), whose local \(C^1\) norm there is \(O(k^M)\) for a fixed \(M\). For example use the compact boundary layer of \(q_D=O(k)\) and the outgoing fundamental solution at positive separation, with the incident wave added. At \(h=1/k\) the compact pair \(w_j\) has residual \((-h^2\Delta-1)w_j\) bounded polynomially, since only the cutoff commutator remains. Right multiplication of the two columns by the real matrix \(G^{-1/2}\) yields two orthonormal exterior Dirichlet quasimodes at semiclassical energy 1 whose residuals are at most \(e^{-c_2/h}\), after decreasing the exponent to absorb the polynomial. Their supports lie in a fixed compact set independently of frequency. The Dirichlet boundary and smooth fields place them in the operator domain.

Apply Stefanov's multiplicity-preserving quasimode theorem to \(P(h)=-h^2\Delta_{\mathbb R^N\setminus\bar K}^{\rm Dir}\), a compact black-box perturbation with the ordinary Weyl upper bound on compactification. In Theorem 3 take \(a(h)=b(h)=1\), two orthonormal quasimodes, \(N_{\rm theorem}=0\), \(M_{\rm theorem}=4\), and \(R(h)\le e^{-c_2/h}\). Their independence survives perturbation of each by less than \(1/4\) in norm. Choose any fixed \(B>c_2\) in that theorem. The two resulting resonance energies lie within \(e^{-c_3/h}\) of 1 for any fixed \(c_3<c_2\) and sufficiently small \(h\), since only fixed polynomial and logarithmic losses occur. The formula \(\kappa=h^{-1}\sqrt{z}\) converts this to two resonances of the physical exterior Laplacian within \(e^{-c k}\) of \(k\), decreasing \(c\) once more. Apply the theorem along any sequence of collision frequencies tending to infinity; if no such sequence exists the stated large-\(k\) implication is immediate. [Stefanov, *Approximating resonances with the complex absorbing potential method*, Theorem 3, equations (39)–(41)](https://www.math.purdue.edu/~stefanop/publications/cap.pdf)

**What worked.** A nonnormal chord distinguishes the physical wave from its conjugate, so two independent exponentially accurate quasimodes survive in the smaller obstacle's actual exterior scattering problem. A lone simple exponentially narrow resonance cannot account for the collision. **What failed.** Resonance clusters of total multiplicity at least two are possible for trapped systems; the argument supplies a necessary spectral condition without excluding every such cluster. The proof treats fixed candidate pairs, since the constants in the quasimode-to-resonance step depend on the smaller obstacle.
