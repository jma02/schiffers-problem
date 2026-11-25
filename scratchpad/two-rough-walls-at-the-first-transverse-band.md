# A prescribed wave separates two rough parallel-wall approximations through any fixed shell index

Let \(S\) be a bounded smooth solid in \(\mathbb R^n\), \(n\ge2\), with connected wall \(\Gamma\) and connected exterior. Write \(r\) for signed distance, positive outside, and \(S_a=\{r\le a\}\) for the filled parallel solid at a small signed offset. Fix \(M\ge0\) and \(E<\infty\). For all sufficiently small \(h>0\), consider **any** two bounded sound-soft solids with smooth walls and connected individual exteriors satisfying
\[
 S_{-Mh^3}\subset K_h\subset S_{Mh^3},\qquad
 S_{h-Mh^3}\subset D_h\subset S_{h+Mh^3}.
 \tag{1}
\]
Every one traveling incident plane wave distinguishes these two solids whenever
\[
                         0<k^2\le \pi^2/h^2+E .                    \tag{2}
\]
The threshold in \(h\) works for all directions. For every fixed \(m\), an \(E=E(S,M,m)\) includes the first \(m\) actual Dirichlet eigenvalues of every such shell. The walls can fold inside their respective strips, have unbounded area or curvature, and have several components. The reference and the two exteriors can trap rays.

The smooth-width first-band argument treats a fixed face and a normal graph with a derivative bound. A separate rough sandwich argument uses simple low levels arising from a designed nonconstant leading width. Here the leading width is constant, and the exclusion applies at multiple levels. The smooth examples with exact double eigenvalues in the first several clusters satisfy (1) for a suitable fixed \(M\). [Fixed wall, smooth-width proof and exact doublets](thin-shells-at-a-fixed-nonconvex-obstacle.md) · [Rough envelopes at a width maximum](../Schiffer_Ansh/scratchpad/soft-widest-layer-high-frequency-discrimination.md)

## The operator seen by the first transverse mode

Suppose matches occur along \(h\downarrow0\). Write \(C_h=D_h^\circ\setminus K_h\). Rellich's lemma gives equality of the physical totals in the exterior of \(D_h\). The total \(U_h\) of \(K_h\) therefore has zero trace on both faces of \(C_h\). Its restriction is nonzero by unique continuation from infinity. Let \(m_h=\|U_h\|_{L^2(C_h)}\) and let \(v_h=U_h/m_h\) on the shell. Then \(v_h\) is a unit Dirichlet eigenfunction of energy \(k^2\).

The full comparison strip is \(-Mh^3<r<h+Mh^3\), of width \(L_h=h+2Mh^3\). Use \(t=(r+Mh^3)/L_h\), and write \(y\) for the normal foot on \(\Gamma\). Multiplication by \(\sqrt{L_hJ(y,r)}\), with \(J=\det(I+r\,d\nu)\), transfers its volume space to \(X=L^2(\Gamma\times(0,1),d\sigma\,dt)\). Shell functions are extended by zero. Put \(e(t)=\sqrt2\sin(\pi t)\) and \(If=f(y)e(t)\). Define
\[
 H_0=-\Delta_\Gamma+V_\Gamma,\qquad
 V_\Gamma=\tfrac14(\operatorname{tr}d\nu)^2-\tfrac12\operatorname{tr}((d\nu)^2).
\]
For \(c\) sufficiently large, the form of the full strip Laplacian shifted by \(-\pi^2/h^2+c\) controls uniformly
\[
 \|w\|^2+\|\nabla_\Gamma w\|^2+h^{-2}(\|w_t\|^2-\pi^2\|w\|^2).
 \tag{3}
\]
In fact its tangential gradient is \(\nabla_\Gamma w-\tfrac12(\nabla_\Gamma\log J)w\) with inverse parallel metric \(g_r^{-1}=g_0^{-1}+O(h)\). Normal integration by parts gives coefficient \(L_h^{-2}\) on \(\|w_t\|^2\) and potential \(\tfrac12\partial_r^2\log J+\tfrac14(\partial_r\log J)^2=V_\Gamma+O(h)\). All coefficient errors are uniform. In particular \(\mu_h=k^2-\pi^2/h^2\) has a uniform lower bound. Passing to a subsequence gives \(\mu_h\to\mu\), \(kh\to\pi\) and \(d_h\to d\). For bounded shifted energies (3) gives strong compactness in \(X\), strong convergence to the first mode also in \(L^2(\Gamma;H^1(0,1))\), and weak compactness of the tangential gradients. This follows from the gap to the second transverse eigenvalue and compactness of the first-mode coefficients on \(\Gamma\). [Parallel layer Hamiltonian and curvature potential](https://arxiv.org/abs/1303.4753)

We show that on a subsequence the shifted eigenfunction limit \(If\) satisfies
\[
           (H_0+V)f=\mu f,\qquad \|f\|_2=1,
               \qquad V\text{ real},\quad \|V\|_\infty\le4\pi^2 M .       \tag{4}
\]
The rough region between the two comparison strips can affect this potential. Identifying its pointwise value is unnecessary.

Let \(R_h\) denote the inverse of the shifted shell operator, extended by zero on the orthogonal complement of its volume space in \(X\). The positive inverses for the narrow strip \(Mh^3<r<h-Mh^3\) and the full strip bracket \(R_h\) in quadratic form order, by the variational supremum for the inverse. In the narrow strip use its own affine transverse coordinate before extending into \(X\). The two bracketing inverses converge strongly to
\[
 I(H_0+c+4\pi^2 M)^{-1}I^*,\qquad I(H_0+c-4\pi^2 M)^{-1}I^*
\]
respectively. To see this, the calculation for (3) bounds their solutions with bounded forcing. Test the weak equation against first-mode products in that strip's coordinates, integrate the normal derivative term by parts against \(e\), and let \(h\to0\). The scalar shift is \(\pi^2/(h\mp2Mh^3)^2-\pi^2/h^2\to\pm4\pi^2 M\). The narrow strip coordinate, composed with its zero extension, sends each first-mode product to \(If+o_X(1)\). Strong convergence to the unique limiting solution follows from compactness. The same trial products in the narrow strip for a fixed \(m\)-dimensional smooth tangential space bound the \(m\)-th shell eigenvalue above by \(\pi^2/h^2+O_{S,M,m}(1)\).

Diagonal extraction on dense forcing vectors and (3) give a strong operator limit of \(R_h\). Its range lies in \(I L^2(\Gamma)\), and self-adjointness gives its form \(ITI^*\) with \(T\) a positive self-adjoint operator on \(L^2(\Gamma)\). Passing the bracket to the limit yields
\[
 (H_0+c+4\pi^2M)^{-1}\le T\le(H_0+c-4\pi^2M)^{-1}.
\]
In particular \(T\) is injective. The variational expression for the form of the inverse on any \(f\) is \(\sup_g\{2\Re\langle f,g\rangle-\langle g,Tg\rangle\}\). It gives form domain \(H^1(\Gamma)\) for \(T^{-1}\), and shows that the form difference from \(H_0+c\) extends to a bounded real self-adjoint operator \(B\) of norm at most \(4\pi^2M\). Thus \(T^{-1}=H_0+c+B\), including equality of operator domains with \(H_0\).

To prove locality of \(B\), take real \(F,G\in L^2(\Gamma)\), shell solutions \(u_h=R_h IF\), \(w_h=R_h IG\), and real \(\chi\in C^\infty(\Gamma)\). Multiplication by \(\chi(y)\) preserves every shell Dirichlet space, including at folds. Subtract the two weak equations tested against \(\chi w_h,\chi u_h\). The normal parts cancel exactly. The terms containing \(\nabla_\Gamma\log J\) cancel each other as well. In the difference of tangential terms the factor with a derivative is weakly compact and the undifferentiated factor converges strongly in \(X\). Letting \(h\to0\), with \(u=TF,w=TG\), gives
\[
 \langle F,\chi w\rangle-\langle G,\chi u\rangle
       =\int_\Gamma (w\nabla u-u\nabla w)\cdot\nabla\chi.
\]
The right side is precisely the same difference for \(H_0+c\). Consequently \(B\) commutes with every smooth scalar multiplier on the dense operator domain and hence on \(L^2\). Taking \(V=B1\) shows \(B\chi=\chi V\) on smooth inputs. Its \(L^2\) operator bound gives \(|V|\le4\pi^2M\) almost everywhere by density. This proves the multiplier claim. Finally the unit shell eigenfunctions in the common coordinates satisfy \(v_h^{\rm flat}=(\mu_h+c)R_h v_h^{\rm flat}\). Their strong limit has norm one and satisfies (4). In particular \(f\) cannot vanish on any open patch of the connected \(\Gamma\), by elliptic unique continuation for bounded potentials. [Aronszajn's theorem](https://sites.math.washington.edu/~blwilson/Nodal/Aronszajn.pdf)

## The shell controls the conormal as a distribution

Write \(T_h(\phi)=m_h^{-1}\int_{\partial K_h}(\partial_{\nu_{K_h}}U_h)\phi\,d\sigma_h\), using bilinear testing. If a smooth extension \(\Phi\) takes the same boundary values on \(\partial K_h\) and vanishes near \(\partial D_h\), then
\[
       T_h(\phi)=-\int_{C_h}(\nabla v_h\cdot\nabla\Phi-k^2v_h\Phi).
       \tag{5}
\]
For tests smooth on a fixed tubular neighborhood, cut off in the \(r\) variable at scale \(h\), equal to one in \(|r|\le h/4\) and zero for \(|r|\ge h/2\). Since \(\|\nabla v_h\|=k=O(h^{-1})\) and the tube volume is \(O(h)\), (5) yields
\[
 h^{3/2}|T_h(\phi)|\le C(\|\phi\|_\infty+h\|\nabla\phi\|_\infty).       \tag{6}
\]
Only the strip supporting the cutoff enters the norms. At a fixed point \(x_0\in S^\circ\) a positive distance from \(\Gamma\), the outgoing single layer of the physical conormal equals the incident wave, up to a fixed sign depending on the fundamental-solution convention. This follows by extending the exterior total by zero inside \(K_h\) and using free outgoing representation. The fundamental solution \(\Phi_k^+(x_0-z)\) and its first derivative on the strip have polynomial bounds in \(k\). Applying (6) to this kernel gives \(m_h^{-1}\le C h^{-A}\) for some fixed \(A\), since the incident plane wave has modulus one there.

For any smooth \(g(y)\), (5) determines the weak limit of the normal derivative tested against its extension constant on normal fibers. Use \(\Phi(y,r)=g(y)\eta(t)\), with \(\eta=1\) near \(0\) and zero for \(t\ge1/2\). For small \(h\) it has the required traces on every actual wall. After multiplying (5) by \(h^{3/2}\), the tangential terms tend to zero by (3). The metric Jacobian tends uniformly to one, and its physical logarithmic derivative stays bounded. Strong transverse convergence, \(h/L_h\to1\) and \(kh\to\pi\) therefore give
\[
 h^{3/2}T_h(g)\longrightarrow
 -\int_\Gamma fg\,d\sigma\int_0^1(e'\eta'-\pi^2 e\eta)\,dt
 =\sqrt2\pi\int_\Gamma fg\,d\sigma .                                   \tag{7}
\]

## An interior test from a reference patch

Choose a small curved, strictly exposed patch on \(\Gamma\), for example near a farthest point from a fixed interior center. The enclosing sphere at that point gives a strict support plane and positive principal curvatures, and these properties persist on a smaller patch. After shrinking and moving slightly within it, the limiting incident direction \(d\) differs from \(-\nu(y)\) throughout. For any smooth \(g\) supported in a compact part of this patch use the interior test \(a(X)e^{-ik\rho}\), where \(X=y-\rho\nu(y)\), \(0<\rho_1<\rho<\rho_2\) are fixed small depths. Its support lies in all the \(K_h^\circ\) for small \(h\). The gradient of the incident phase \(d_h\cdot X-\rho\) stays bounded away from zero, so its volume pairing with the incident wave is \(O(k^{-N})\) for all \(N\).

Choose the smooth amplitude \(a\) so that the outgoing layer kernel tested by this function, after multiplication by \(2k/i\), equals on \(|r|<r_0\)
\[
       e^{ikr}\big(g(y)+O_{C^1}(r)\big)+R_h(y,r),\qquad
       \|R_h\|_\infty=O(k^{-1}),\quad \|\nabla R_h\|_\infty=O(1).
       \tag{8}
\]
Here \(O_{C^1}(r)\) denotes \(r\) times a uniformly \(C^1\) function. To verify (8), the stationary set of the volume phase \(|X-z|-\rho\) for a source at \(z=y+r\nu(y)\) consists of the feet of that same normal, and the stationary value is \(r\). For \(z\) near the compact reference wall, strict support excludes any stationary source far from the footprint. More explicitly stationarity in \(X\) requires \(z\) on the outward normal half-ray from \(X\). The segment leading to the foot is in the solid, and the normal half-ray after the foot stays in the open supporting half-space. Compactness gives the corresponding separations after restricting the source to a small fixed wall tube. At \(r=0\) the stationary Hessian in orthonormal tangential coordinates is \((I-\rho\,d\nu)/\rho\), positive definite. Stationary phase with parameters therefore gives a smooth leading amplitude at \((y,r)\). At \(r=0\) its value is \(\int a(y-\rho\nu)\sqrt{J(y,-\rho)}\,d\rho\). Taking \(a=g(y)\eta_0(\rho)/\sqrt{J(y,-\rho)}\), \(\int\eta_0=1\), realizes the desired \(g\). Off the stationary footprint, integration by parts in the volume variables is rapidly decreasing with first derivatives. The first remainder after restoring \(e^{ikr}\) has the two bounds in (8). [Stationary-phase calculation in the planar and general-dimensional inner test](thin-shells-at-a-fixed-nonconvex-obstacle.md)

Apply \(T_h\) to (8). By the interior single-layer identity its left side is \(O(k^{1-N}/m_h)\) for every \(N\). The polynomial bound on \(m_h^{-1}\) makes this negligible. The contribution of \(R_h\) after multiplying by \(h^{3/2}\) is \(O(h)\) by (6). There is also a direct bound for replacing the leading term by \(g(y)\) on the folded wall. Cut off their difference in \(|r|\le2(M+1)h^3\), identically one on \(|r|\le Mh^3\). The resulting extension has magnitude \(O(h^2)\), gradient \(O(h^{-1})\), and support of volume \(O(h^3)\). Thus (5) bounds its conormal pairing by
\[
        O(h^{-1} h^{3/2}h^{-1}+h^{-2}h^{3/2}h^2)=O(h^{-1/2}).
\]
After scaling this too is \(O(h)\). It follows that \(h^{3/2}T_h(g)\to0\) for every such \(g\). Equation (7) now forces \(f=0\) on the exposed patch, contradicting (4).

For fixed \(m\) this works in two-wall enclosures with arbitrarily large electrical diameter and with no lower bound on the separation of consecutive shell eigenvalues. Dilation transfers any instance to a preassigned positive wavenumber. The proof gives a qualitative thickness threshold and leaves higher transverse energies, and shapes outside the two positional sandwiches, open.

## A finite list of uncertain wall positions

Fix a closed interval of offsets strictly within the smooth tubular radius of \(\Gamma\). The proof is uniform if the reference \(S\) is replaced by \(S_a\) with \(a\) in that interval. In a contrary sequence extract \(a\to a_*\). The normal foot maps identify the smooth metrics, Jacobians and curvature potentials with smoothly converging coefficients on \(\partial S_{a_*}\). Its exposed patch persists on all the nearby parallel walls, with the same strict support and nonstationarity margins after restriction to a smaller patch. The compactness, bracketing and probe arguments then have exactly the limits used above.

Take any finite list with nominal offsets \(a_1<\cdots<a_N\) in this interval, span \(H=a_N-a_1\), and minimum consecutive gap \(g\). Let the candidate in slot \(i\) satisfy \(S_{a_i-Mg^3}\subset K_i\subset S_{a_i+Mg^3}\). For sufficiently small \(H\), each single prescribed direction separates **all** list entries at every \(0<k^2\le\pi^2/H^2+E\). For the pair \(i<j\) use reference \(S_{a_i}\) and thickness \(h=a_j-a_i\). Parallel offsets add in the fixed tube, and \(g\le h\le H\) gives both required inequalities. The threshold is independent of the list size.
