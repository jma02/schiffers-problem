# A close patch on one enclosing wall excludes equality at every frequency

Let \(K\subset\mathbb R^n\), \(n=2,3\), be a fixed smooth bounded sound-soft solid with connected exterior. For high frequencies assume that the conormal \(q=\partial_\nu U_K\) of its physical total for a real plane wave has \(L^2(\partial K)\) norm at most \(C k^P\), uniformly in the directions under consideration. Smooth nontrapping obstacles and smooth star-shaped obstacles satisfy this estimate with \(P=1\) by applying the exterior Dirichlet-to-Neumann bound to the scattered field, whose trace is minus the incident wave. [Baskin–Spence–Wunsch, Theorem 1.4](https://drbaskin.github.io/assets/pdf/bsw.pdf)

Let \(d_j\to d\) be real unit directions and let \(D_j\) be smooth solid enclosures of \(K\). On an open patch \(J\subset\partial K\) suppose their walls include the normal graphs \(y_j(s)=y(s)+t_j b_j(s)\nu(s)\), with \(t_j\downarrow0\), \(b_j\to b>0\) locally smoothly. Suppose the patch is illuminated and visible from the source, meaning the backward ray \(y(s)-\ell d\), \(\ell>0\), misses \(K\), and \(\beta(s)=-d\cdot\nu(s)>0\). Assume \(\nabla_J(\beta b)\ne0\) somewhere on \(J\). Then these enclosures cannot match \(K\) on a sequence of individual plane waves with any positive wavenumbers \(k_j\). The other portions of the outer wall can have arbitrary geometry and diameter.

## A probe on the fixed obstacle

Write \(P=e^{ikd_j\cdot x}\), use \(d\sigma\) for wall area, and take all amplitudes compactly supported inside a smaller visible patch of strict transverse incidence. For a smooth boundary phase \(\varphi\) whose tangential differential is strictly subunit, let \(a=\nabla_J\varphi-c\nu\), where \(c=\sqrt{1-|\nabla_J\varphi|^2}\). All phases used below have \(a=d_j+O(t_j)\) in each smooth norm, or \(a=d_j\). For small fixed positive \(\rho\) the tube \(X(s,\rho)=y(s)+\rho a(s)\) lies inside \(K\), with volume \(dx=L(s,\rho)d\sigma(s)d\rho\), \(L(s,0)=c\). Define \(\varphi^-(X)=\varphi(s)+\rho\). Take a fixed smooth \(\eta\) of integral one supported in a compact subinterval of these \(\rho\)'s. For a boundary amplitude \(F\), put \(\chi_0(X)=F(s)\eta(\rho)\sqrt{c/L(s,\rho)}\). Then
\[
 \frac{i}{2k}\int_{\partial K}q F e^{-ik\varphi}\,d\sigma
   =\int_{K}\chi_0(x)e^{ik(d_j\cdot x-\varphi^-(x))}\,dx+O(k^{-1}).
 \tag{1}
\]
Errors are uniform on smoothly bounded families with support in the smaller patch. In particular for \(\varphi=d_j\cdot y\) one has \(a=d_j,\ L=c=-d_j\cdot\nu\), and the right side is \(\int F(-d_j\cdot\nu)\,d\sigma+O(k^{-1})\).

Here are the details allowing polynomially large \(q\). The outgoing single layer of \(q\) equals \(P\) throughout the interior of \(K\). Integrate this identity against \(\chi e^{-ik\varphi^-}\) in the tube. For a source \(y_0\) on the wall, stationarity of \(|x-y_0|-\varphi^-(x)\) requires \(y_0\) on the backward ray from \(x\). Its only possible foot is \(s=s_0\) with \(y(s_0)=y_0\). Upstream visibility is stable on a compact transverse subpatch: a short initial segment lies outside by transversality, the remaining bounded segment has strictly positive distance from \(K\), and the distant tail lies outside a common ball. Stationarity is clean along the \(\rho\) variable. To check the determinant in dimensions two and three, use orthonormal wall coordinates at the foot. In the plane \(a^\perp\) put \(Y=\Pi_{a^\perp}dy\) and \(B=\Pi_{a^\perp}d_s X=Y+\rho\,d_s a\). The transverse Hessian matrix is \(B^\top B/\rho-(d_s a)^\top B=Y^\top B/\rho\). It is positive definite for short tubes and has determinant \(cL/\rho^{n-1}\). The outgoing fundamental solution and stationary phase therefore give the leading amplitude
\[
 \frac{i}{2k}e^{-ik\varphi(s_0)}
                \int\chi(X(s_0,\rho))\sqrt{L/c}\,d\rho .
\]
For \(n=3\) the factors are \(1/(4\pi\rho)\) and \(2\pi i/k\) times the inverse square root of the Hessian determinant. For \(n=2\) the outgoing Hankel expansion gives the same prefactor after one stationary integration. Off the enlarged foot patch the integral decreases faster than any power of \(k^{-1}\). Each subsequent stationary coefficient is a smooth, compactly supported function of the foot times \(e^{-ik\varphi}\). Use the displayed right inverse \(F\mapsto\chi_0\) to subtract the successive coefficients with smooth corrections \(\sum_{l=1}^N k^{-l}\chi_l\). Pair the arbitrarily accurate remainder against \(\|q\|_2\le Ck^P\). The corrections contribute \(O(k^{-1})\) in the volume integral. This proves (1). [Planar calculation and full stationary expansion](thin-normal-shells-beyond-the-first-band.md)

## A test that vanishes on the outer wall

Suppose a match occurs and abbreviate \(k=k_j,\ t=t_j\). Rellich's lemma gives equality of the exterior totals beyond \(D_j\), hence the total \(U_K\) vanishes on the prescribed outer patch. Choose \(f\) supported in a smaller patch on which \(b,\beta>0\) and a directional derivative of \(b\beta\) stays nonzero. Set the two boundary phases on the outer patch equal to \(d_j\cdot y_j\). Continue the first phase into the intervening strip by \(\psi_-(x)=d_j\cdot x\). For the second choose the outgoing normal root on the outer wall,
\[
 r_j=d_j-2(d_j\cdot\nu_j)\nu_j,\qquad
 \psi_+(y_j+\ell r_j)=d_j\cdot y_j+\ell .
\]
Here \(\nu_j\) is its outward unit normal, and negative \(\ell\) enters the strip. Both phases and their ray coordinates are smooth on a collar of fixed length. Taylor expansion from the outer wall back to \(y\in J\) gives, in each smooth norm on the compact patch,
\[
 \psi_+(y)-d_j\cdot y=-2t\,b_j(y)\beta_j(y)+O(t^2),
 \qquad \beta_j=-d_j\cdot\nu .
 \tag{2}
\]
In particular the inward root for the inner trace \(\varphi=\psi_+|_J\) is \(a=d_j+O(t)\). Since both are unit vectors, \(1-d_j\cdot a=O(t^2)\) with all derivatives.

Form two geometric-optics tests \(v_\pm=e^{-ik\psi_\pm}A_\pm\). In each amplitude use \(A_\pm=\sum_{l=0}^N(ik)^{-l}A_{\pm,l}\). On the outer wall prescribe the same value \(f(s)\) for both leading amplitudes and zero for every higher coefficient. Transport by \(L_\psi=2\nabla\psi\cdot\nabla+\Delta\psi\) with \(L_\psi A_0=0\) and \(L_\psi A_l=\Delta A_{l-1}\). These are ordinary differential equations along the rays over a fixed collar. All derivatives remain uniformly bounded. In the actual strip the tests have compact tangential support since the rays travel only \(O(t)\) and the data have a fixed support margin. The difference \(v=v_--v_+\) vanishes exactly on the outer wall and has \((\Delta+k^2)v=O_N(k^{-N})\). On the inner wall,
\[
 A_\pm=f+O_{C^m}(t),\qquad A_--A_+=O_{C^m}(t)
 \tag{3}
\]
for every fixed \(m\). Both statements follow by transport from identical boundary values, including the higher coefficients.

Green's identity on just this local strip, where \(U_K\) vanishes on each wall and \(v\) vanishes at the outer wall and near the sides, now gives
\[
 \left|\int_J q\,(v_--v_+)\,d\sigma\right|
                \le C_N t k^{P'}k^{-N}.
 \tag{4}
\]
Indeed in a fixed collar bounded by the parallel surfaces \(0\le r\le Ct\) the physical representation \(U_K=P-S_{\partial K}q\) gives \(\int|U_K|\,dx\le Ct(1+k)^{P'}\). For \(n=3\), the \(L^1\) integral of \(|x-y|^{-1}\) over any such parallel surface is uniformly bounded in \(y,r\). For \(n=2\), the large- and small-argument Hankel estimates give the same statement with kernel bounded by \(C(1+|\log |x-y||)\) for \(k\ge1\) on bounded sets. Integrate over \(r\), then use the polynomial conormal bound. This linear factor \(t\) holds even when \(t\) is smaller than every power of \(1/k\).

Extract a subsequence with \(kt\to\lambda\in[0,\infty]\).

- If \(\lambda=\infty\), (1) on the plane phase gives the limit \(\int f\beta\,d\sigma\) after multiplication by \(i/(2k)\). For the reflected phase, the mismatch on its interior test rays is
\[
 d_j\cdot X-\varphi^-(X)=2t\,\beta_j b_j+O_{C^m}(t^2).
\]
Integration by parts on the patch with large parameter \(kt\) gives limit zero by the nonzero derivative. This contradicts (4) for \(f\ge0\) nonzero.
- If \(0<\lambda<\infty\), the reflected side instead converges to \(\int f\beta\,e^{2i\lambda\beta b}\,d\sigma\) using (1). Vanishing of its difference from \(\int f\beta\,d\sigma\) for all \(f\) would force \(e^{2i\lambda\beta b}=1\) throughout the patch, contrary to the nonzero derivative.
- If \(\lambda=0\), divide the inner trace difference by \(kt\) **before** applying (1). Equations (2)–(3) show that
\[
 (v_--v_+)/(kt)=e^{-ikd_j\cdot y}F_j,\qquad
 F_j\longrightarrow -2i f\beta b
\]
smoothly on the patch. In fact \((A_--A_+)/(kt)=O(1/k)\), and the phase quotient follows by Taylor expansion of the exponential since \(kt\to0\). Applying (1) now gives the limit \(-2i\int f\beta^2 b\,d\sigma\) after multiplication by \(i/(2k)\). Dividing (4) by \(kt\) preserves rapid decay, again a contradiction. This case only needs \(b\) nonzero of definite sign on the patch.

This proves the high-frequency assertion. For enclosures inside a fixed ball \(B\), matching entails \(k_j^2\ge\lambda_1(B)>0\) by the nontrivial Dirichlet shell field and domain monotonicity. If \(k_j\to k_*>0\), continuity of physical scattering on a fixed smooth obstacle gives \(C^1\) convergence of \(U_K(k_j,d_j)\) on the compact exterior collar. Its zero values at \(y\) and \(y+t_jb_j\nu\) imply, by integrating the normal derivative along that segment and taking the limit, \(\partial_\nu U_K(k_*,d)=0\) throughout the patch. Its Dirichlet trace is also zero there, contradicting boundary Cauchy uniqueness and its nonzero incident wave.

Even for enclosures of unbounded diameter, \(k_j\to0\) is impossible. In three dimensions the Laplace single-layer wall operator \(S_0\) is invertible and \(S_k\to S_0\) on the smooth fixed wall. Thus \(q\to S_0^{-1}1\) and \(U_K\to 1-S_0(S_0^{-1}1)\) in exterior \(C^1\) on a compact collar, where \(S_0\) in the latter expression is the layer potential. This limiting function vanishes on the wall, tends to one at infinity, and has strictly positive exterior normal derivative by the maximum principle and Hopf's lemma.

For completeness in dimension two write \(S_0\) for the logarithmic layer with kernel \(-(2\pi)^{-1}\log|x-y|\) and \(Jq=\int_{\partial K}q\). The Hankel expansion gives \(S_k=S_0+\alpha_k J+R_k\), with \(\alpha_k=-(\log(k/2)+\gamma)/(2\pi)+i/4\) and \(R_k=O(k^2|\log k|)\) from \(L^2\) to wall \(H^1\). The remainder kernel and its first derivatives obey this bound uniformly on bounded collars, by the \(O((k|x-y|)^2[1+|\log(k|x-y|)|])\) remainder and its differentiated expansion. Let \(e\) be the logarithmic equilibrium density normalized by \(Je=1\), with \(S_0e=C_e\) constant on the wall. The map \(S_0\) on zero-mass densities in \(L^2\) is an isomorphism onto \(\{F\in H^1:\int eF=0\}\). Indeed its elliptic order is \(-1\); a zero-mass kernel element has decaying potential outside, is zero on both sides by Dirichlet uniqueness, and hence has zero density by the jump formula. The augmented system with an adjustable boundary constant and specified mass is likewise injective by the exterior energy identity, and Fredholm of index zero. These facts also apply when \(C_e=0\).

Write \(q=Qe+\sigma\), \(J\sigma=0\), in the wall identity \(S_k q=P|_{\partial K}=1+O_{H^1}(k)\). Integration against \(e\) and inversion on zero-mass densities give
\[
  (C_e+\alpha_k)Q=1+O(k)+O(k^2|\log k|\,\|q\|_2),\qquad
  \|\sigma\|_2\le C(k+k^2|\log k|\,\|q\|_2).
\]
Absorption yields \(\sigma=O_{L^2}(k)\) and \((C_e+\alpha_k)Q=1+O(k)\). On compact exterior collars the resulting scaled total \((C_e+\alpha_k)U_K\) tends in \(L^2\) to \(C_e-S_0e(x)\) by the potential representation. The uniform extensions up to the wall obey Dirichlet data zero. Boundary elliptic estimates applied on successively smaller collars to the difference, whose Laplacian is \(-k^2(C_e+\alpha_k)U_K\), give \(C^1\) convergence there. The limiting harmonic function is zero on the wall, tends to \(+\infty\) logarithmically at infinity, and again has strictly positive exterior normal derivative. In either dimension the two zero traces on every short normal segment would force this derivative to vanish. For the relation of the planar logarithmic capacity to the low-frequency exterior Dirichlet-to-Neumann map, see [Christiansen–Datchev](https://arxiv.org/abs/2210.05744).

The high-frequency proof uses only the inner wall and its physical total on this strip. It also applies to moving inner walls converging smoothly to \(K\) if their conormals are uniformly polynomially bounded and their local visibility is stable. For intersecting obstacles one must verify that the outer patch is on the boundary of the common unbounded exterior, where equality of the far fields enforces the required zero trace. When the graph is locally inward relative to a reference wall, the other obstacle is the inner scatterer on that patch and its physical estimates are the ones needed.
