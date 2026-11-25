# Uniform control of scattered waves after finitely many charge constraints

Scale the wavenumber to one. Let \(D\) be any bounded admissible sound-soft solid in \(\mathbb R^n\), \(n\ge2\), with inhomogeneous Sobolev capacity \(\operatorname{cap}_{H^1}(D)\le A\). Fix any bank of \(M\) incident plane waves \(e^{id_j\cdot x}\), \(d_j\in\mathbb S^{n-1}\). There is a coefficient subspace \(S_D\subset\mathbb C^M\), depending on the actual true obstacle and bank, of codimension at most
\[
                          h=\lfloor C_n A^2\rfloor .                 \tag{1}
\]
For every coefficient vector \(a\in S_D\) the exact outgoing scattered wave for \(I_a=\sum_j a_j e^{id_j\cdot x}\), extended as \(-I_a\) over the solid, has a decomposition \(w=H+g\) satisfying
\[
 \|H\|_{H^1(\mathbb R^n)}\le C_n\sqrt A\,\|a\|_1,\qquad
 \|g\|_{W^{m,p}(\mathbb R^n)}
       \le C_{n,m,p}\, A\,\|a\|_1
\]
for any finite integer \(m\ge0\) and \(2n/(n-1)<p\le\infty\). Thus a row of a row-isometric projection onto eligible combinations has the same bounds with \(\|a\|_1\le\sqrt M\). The estimates are uniform in the obstacle diameter, location, component count and shape regularity constants. On an originally unscaled obstacle use \(\operatorname{cap}_{H^1}(kD)\) and the corresponding scaled waves.

## Hilbert–Schmidt estimate for the smooth part of the outgoing resolvent

Let \(Y=(1-\Delta)^{-1}\) be the Yukawa resolvent. The outgoing resolvent at unit wavenumber decomposes as \(R^+=Y+A_0+B\), where
\[
     \|A_0\|_{H^{-1}\to H^1}\le1/3
\]
and \(B\) is convolution with a smooth kernel \(b\) all of whose derivatives satisfy
\[
          |\partial^\gamma b(x)|\le C_{\gamma,n}
                   (1+|x|)^{-(n-1)/2}.                               \tag{2}
\]
Indeed take the short heat splitting of the Helmholtz and Yukawa resolvents. The symbol of \(Y^{-1}A_0\) is \(2\int_0^T e^{t(1-|\xi|^2)}dt\). The smooth kernel is \(e^T G_T*(\Phi-\Psi)\) for the heat kernel \(G_T\), outgoing fundamental solution \(\Phi\) and Yukawa kernel \(\Psi\). Differentiate the Gaussian. For \(|x|\ge2\), split the integral in its source variable \(y\) into \(|y|\ge |x|/2\), where the physical fundamental solutions obey the displayed decay, and its complement, where Gaussian decay absorbs their polynomial integral growth and their integrable singularities. This proves (2), including all derivatives. [Outgoing resolvent decomposition](../Schiffer_Ansh/scratchpad/capacity-all-dimensions.md)

Choose a real \(\chi\in C_c^\infty\) equal to one on a neighborhood of \(D\) and with \(\|\chi\|_{H^1}\le2\sqrt A\); the empty obstacle is immediate. Take \(X_D\subset H^{-1}(\mathbb R^n)\) to be all distributions supported in \(D\), with the Yukawa scalar product. Let \(K_D:X_D\to X_D\) represent the sesquilinear form \(\langle\tau,B\sigma\rangle\) by this scalar product. In this pairing one can replace \(B\) by the smooth operator with kernel
\[
                         q(x,y)=\chi(x)b(x-y)\chi(y),
\]
since both test charges are supported in the region where \(\chi=1\). Under the unitary identification \(Y^{1/2}:H^{-1}\to L^2\), the full-space representative of that localized form has kernel obtained by applying \((1-\Delta_x)^{1/2}(1-\Delta_y)^{1/2}\) to \(q\). The Hilbert–Schmidt norm is exactly the \(L^2\) norm of this transformed kernel by Plancherel. Its square before summation is equivalently the sum of the squared \(L^2\) norms of \(q\), its first derivatives in each variable separately, and its mixed derivatives \(\partial_{x_i}\partial_{y_j}q\). By the product rule each is bounded in \(L^2\) by \(C_n\|\chi\|_{H^1}^2\), using only bounded kernel derivatives through order two. Compression to the closed subspace \(Y^{1/2}X_D\) cannot increase the Hilbert–Schmidt norm. Thus
\[
                            \|K_D\|_{\rm HS}\le C_n A.                \tag{3}
\]

## Exact physical combinations

For each incident combination let \(\sigma(a)\in X_D\) be its physical charge, obtained by applying \(-\Delta-1\) to the extended scattered wave. The trace matches on \(\partial D\), and \(\sigma(a)\) is the compactly supported physical conormal surface distribution, in \(H^{-1}\) for this fixed admissible obstacle. The outgoing representation is \(w=R^+\sigma(a)\). For all \(\tau\in X_D\) the total vanishes in the weak sense
\[
                     \langle\tau,R^+\sigma(a)+I_a\rangle=0 .
\]
For instance the total is locally Lipschitz, is zero on the whole solid and grows at most linearly in distance from its smooth wall in its outer collar. A compact localization can therefore be approximated in \(H^1\) by functions vanishing near \(D\), by cutting out a shrinking collar. This proves the displayed identity for all supported test charges. The map \(a\mapsto\sigma(a)\) is complex linear from the physical forward problem.

Let \(E_D\) be the span of the right singular vectors of \(K_D\) with singular values \(>1/3\). Its dimension is bounded by \(9\|K_D\|_{\rm HS}^2\). Impose the homogeneous conditions \(\sigma(a)\perp E_D\) in \(X_D\), giving (1). On this subspace \(\|K_D\sigma(a)\|\le\|\sigma(a)\|/3\). Testing its own weak equation against \(\sigma(a)\), the \(Y\) term is \(\|\sigma(a)\|^2\); each of the absolute values of the \(A_0\) and \(B\) forms is at most \(\|\sigma(a)\|^2/3\). The incident functional has norm at most \(\|\chi I_a\|_{H^1}\le C\sqrt A\,\|a\|_1\), because \(|I_a|\) and \(|\nabla I_a|\) are at most \(\|a\|_1\). Therefore
\[
                       \|\sigma(a)\|_{H^{-1}}
                              \le C_n\sqrt A\,\|a\|_1 .                \tag{4}
\]
The argument uses the exact scattering solutions for the true obstacle. It requires no inverse bound on the discarded charge directions.

## Integrable source representation of the smooth field

Put \(u=Y\sigma(a)\), so \(\|u\|_{H^1}=\|\sigma(a)\|_{H^{-1}}\). The identity \(\chi\sigma(a)=\sigma(a)\) gives in distributions
\[
 \sigma(a)= f_0-\operatorname{div} f,\qquad
 f_0=\chi u+\nabla\chi\cdot\nabla u,\qquad f=\chi\nabla u .
\]
By Cauchy–Schwarz,
\(\|f_0\|_{L^1}+\|f\|_{L^1}\le C\|\chi\|_{H^1}\|\sigma(a)\|_{H^{-1}}\).
Thus there is an integrable scalar and vector source of total \(L^1\) norm at most \(C_n A\|a\|_1\), regardless of the diameter of its support. Take \(H=(Y+A_0)\sigma(a)\), \(g=B\sigma(a)\). The bound for \(H\) follows from (4). The function \(g\) is the convolution of \(b\) with \(f_0\) minus the sum of the convolutions of its derivatives with the corresponding components of \(f\). Equation (2) puts the required kernel derivatives in every \(L^p,\ p>2n/(n-1)\), as well as \(L^\infty\). Young's inequality proves the asserted \(W^{m,p}\) estimates. No integrability at the endpoint exponent is required.

For an orthonormal set of at most \(M\) such coefficient rows the vector of their scattered fields has the corresponding finite-dimensional vector estimates, with constants allowed to depend on \(M\). These forward bounds alone do not give a pointwise decay radius uniform over translated or widely distributed true solids.
