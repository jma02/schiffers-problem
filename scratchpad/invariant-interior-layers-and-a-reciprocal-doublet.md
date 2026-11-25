# An exact finite pencil and a lossless realization of its last root

Take strictly nested smooth sound-soft obstacles \(K\Subset O\) with connected exteriors and shell. Fix \(k>0\). Write \(Q\) for the complex span of outer conormals of the real shell Dirichlet eigenspace at \(k^2\), of dimension \(m\). Let \(S\) be the outgoing single layer on \(\Gamma=\partial O\), restricted to the filled interior, and \(\Lambda\) the outgoing exterior Dirichlet-to-Neumann map, using the material outward normal \(\nu\) throughout. A finite space computed from this one pair gives exactly its matching complex plane waves, including their angular derivatives that also match. At multiplicity two or three its dimension is at most one, in every spatial dimension.

### Computing the space

For a Cartesian unit vector \(e_j\), put \(e_j^\top=e_j-\nu_j\nu\) and define
\[
 T_j q=\operatorname{div}_\Gamma(qe_j^\top)-\Lambda(\nu_j q)
       = e_j^\top\cdot\nabla_\Gamma q-\kappa\nu_j q-\Lambda(\nu_jq).
\]
Then \(\partial_j S q=S T_j q\) throughout \(O\). Indeed differentiate the kernel in the field point, transfer the negative tangential source derivative by integration by parts, and use \(Dg=S\Lambda g\) inside \(O\) for the double layer with kernel \(\partial_{\nu_y}\Phi^+(x-y)\). The last identity follows from exterior Green representation evaluated at an interior point. The formulas make sense for \(q\in H^{1/2}(\Gamma)\) with \(T_jq\in H^{-1/2}\). The interior single layer is injective on \(H^{-1/2}\) by trace continuity, exterior outgoing uniqueness and the normal jump.

Start with \(W_0=Q\) and compute
\[
 W_{r+1}=\{q\in W_r:T_jq\in W_r\text{ for all }j\}.
\]
Equality of successive spaces ends the iteration. There are at most \(m\) strict dimension drops. All the functions \(T_j b\) for an original basis \(b\) can be computed once, with at most \(nm\) scalar exterior Dirichlet solves. Each subsequent inclusion is a finite linear calculation, for example using the Gram matrix of the original traces and their images in \(H^{-1/2}\). The resulting \(W\) is the largest subspace of \(Q\) invariant under these derivatives. Its restricted matrices commute and satisfy \(\sum_jT_j^2=-k^2 I\), by the interior identities and injectivity of \(S\).

On each simultaneous generalized eigenspace the restricted matrices have the form \(T_j=\xi_jI+N_j\), with commuting nilpotents \(N_j\). Evaluating the vector-valued first-order equations for a basis of \(S W\) at a base point in \(O\), matrix exponentiation gives entire continuations of the form \(e^{\xi\cdot x}P(x)\) with polynomial factors. The joint eigenspace itself is one-dimensional, since \(\partial_j H=\xi_jH\) forces a scalar multiple of the exponential. Its exponent satisfies \(\xi\cdot\xi=-k^2\). Every resulting function is a matching incident field by the single-layer gluing criterion. Conversely every matching pure exponential belongs to \(S W\) since its one-dimensional span is derivative-invariant. More generally a matched exponential polynomial belongs to \(S W\) precisely when its entire space of iterated derivatives consists of matched incidences. An individually matched polynomial-times-plane input need not bring all its derivatives along. [Layer gluing for the specified pair](finite-list-interior-layer-test.md)

In the plane just \(T_+=T_1+iT_2\) suffices, using \(m\) exterior solves since
\[
             T_+q=(i\partial_s-\Lambda)(\nu_+q),\qquad \nu_+=\nu_1+i\nu_2 .
\]
On its largest invariant subspace \(T_+\) is invertible since \(\partial_+H=0\) and Helmholtz imply \(H=0\). There \(T_-=-k^2T_+^{-1}\) by the interior identities and injectivity. Thus the one-operator calculation gives exactly the same \(W\). For an alternative finite computation, choose a projection \(P:H^{-1/2}\to Q\), set \(A=PT_+|_Q\) and \(D=(I-P)T_+|_Q\). Then
\[
                W=\bigcap_{j=0}^{m-1}\ker(DA^j).
\]
Cayley–Hamilton makes this intersection \(A\)-invariant, and \(D=0\) there gives invariance under \(T_+\). The converse follows by iteration.

The polynomial \(p(c)=\det(cI-T_+|_W)\), taken as one when \(W=0\), has exactly the complex matching directions as roots under \(c=ik(d_1+i d_2)\). There is one Jordan block per root. Its length \(s\) is the exact order to which the analytic far-field difference column vanishes there. In fact the plane with this parameter is
\[
 P_c(x)=\exp\big[(c(x_1-i x_2)-k^2c^{-1}(x_1+i x_2))/2\big].
\]
The functions \(\partial_c^jP_c\), \(0\le j<s\), span the local Helmholtz solutions of \((\partial_+-c)^sH=0\). Differentiate \(\partial_+P_c=cP_c\) to see the Jordan chain, then prove spanning by induction, subtracting a particular primitive of \((\partial_+-c)H\) in that chain. For \(s=1\), Helmholtz also gives \(\partial_-H=-k^2H/c\), fixing the exponential. Matching throughout this chain is equivalent to the vanishing of the corresponding far-field derivatives by linearity and holomorphic dependence on the analytic incidence. It also puts the chain in \(S W\). The earlier compressed polynomial can have extraneous roots which its full boundary equation subsequently checks. This polynomial removes them before root finding. [Chiral boundary equation](outer-dtn-at-a-shell-doublet.md) · [Angular local algebra and its existing multiplicity bound](complex-incidence-collision-ideal.md)

### The reciprocal pair at small multiplicity

An exponent \(ikz\), \(z=a+ib\) on \(z\cdot z=1\), has distinct conjugate exponent \(ik(-\bar z)\) since \(|a|^2=1+|b|^2\). A single root having a generalized block of dimension at least two supplies two independent polynomial-times-plane waves at \(z\) and their two conjugates at \(-\bar z\) as shell modes. Real and imaginary quadratures are independent by continuation to the native exterior and independence of distinct exponential polynomials modulo real-space decay. The same four-mode argument applies to two distinct roots on different conjugate pairs. [Independence at complex exponents](complex-incidence-collision-ideal.md)

It remains to include roots at both \(z\) and \(-\bar z\). If the real quadratures of their two physical totals were dependent on the shell, a nonzero combination would have zero real part throughout the native connected exterior. Its incident real part tends to zero at infinity and hence is identically zero by exponential-polynomial independence. The corresponding scattered combination, being purely imaginary and outgoing, vanishes. The incident combination therefore vanishes on the physical obstacle wall. Up to a constant phase it has the form
\[
                  e^{-kb\cdot x}\Re(Ce^{ika\cdot x}),\qquad C\ne0 .
\]
This cannot vanish on the boundary of a bounded open set. Each nonempty section of the open set by a hyperplane \(a\cdot x=t\) has a boundary point of the open set on that hyperplane, and the attained \(t\)'s include an interval. Thus both reciprocal roots likewise require four real shell modes. In a nested pair the continuation can use the smaller obstacle for the real sound-soft problem. Its totals also vanish on the outer wall, which suffices for the same argument in the boundary model below.

Consequently for \(m\le3\) the invariant space \(W\) is zero or a line, with a single simple complex root in the latter case. In particular a real and an evanescent incidence cannot both match. For a planar pair invariant under a common reflection a surviving root must be fixed by reflection. Its unit complex direction must then be one of the two real axial directions. These counts extend the small-multiplicity test to the whole complex quadric, including its conjugate pairs. [Real antipodal rank argument](planar-prescribed-wave-index.md)

### A positive finite-rank boundary law with an exact root and prescribed index

Fix a genuine sound-soft outer ball \(O=B_R\), any \(k>0\), and any prescribed real or complex unit direction \(z\). For every integer \(j\ge0\) one can choose a strictly smaller concentric ball and a real positive smoothing Robin operator \(B\) of rank \(2+j\) on its surface such that:

* the actual exterior scattering column agrees with that of the soft outer ball for the entire incident wave \(P_z\),
* the shell Laplacian with soft outer wall and this inner boundary condition has exactly \(j\) eigenvalues below \(k^2\) and exactly two at \(k^2\),
* \(z\) is the only complex plane-wave direction that matches.

In particular one can prescribe the root on or off the physical circle and put it at the first shell doublet \(\lambda_2=\lambda_3=k^2\) by taking \(j=1\).

Continue the outer ball's physical total into an inner collar using its analytic Cauchy data and the noncharacteristic sphere. These data are analytic by analytic elliptic boundary regularity with analytic Dirichlet data. Compactness and local Cauchy uniqueness give a uniform collar. Write \(u_1,u_2\) for its real and imaginary quadratures. Their outer conormals are real-linearly independent, since a vanished quadrature with both zero traces would continue to infinity, where a nonzero real quadrature of \(P_z\) cannot decay. The traces \(f_1,f_2\) of \(u_1,u_2\) on the parallel sphere \(\Sigma\) a distance \(t\) inside are independent for sufficiently small \(t\). Dividing by \(-t\) gives convergence to the independent outer conormals under radial identification.

Use \(n_C\) on \(\Sigma\) pointing out of the collar into the buried ball. Let \(Nf=\partial_{n_C}v_f\), where \(v_f\) solves Helmholtz in the collar with inner trace \(f\) and zero outer trace. For small \(t\) the real collar form
\[
          a_k(v,v)=\int_C(|\nabla v|^2-k^2|v|^2)
\]
is coercive on all functions with zero outer trace, by the one-dimensional radial Poincaré inequality with constant \(O(t^2)\) for squared norms. Thus \((f,h)_N=\langle N f,h\rangle=a_k(v_f,v_h)\) is an inner product equivalent to the \(H^{1/2}(\Sigma)\) norm squared in its quadratic form. Choose smooth real \(N\)-orthonormal vectors \(h_1,h_2\) spanning \(F=\operatorname{span}_{\mathbb R}(f_1,f_2)\), and \(j\) more smooth real \(N\)-orthonormal vectors \(h_3,\ldots,h_{j+2}\) orthogonal to \(F\). For a real \(\epsilon>0\) set
\[
 B=\sum_{a=1}^2 (Nh_a)\otimes(Nh_a)
       +(1+\epsilon)\sum_{a=3}^{j+2}(Nh_a)\otimes(Nh_a).
\]
The rank-one operators use the ordinary \(L^2(\Sigma)\) inner product, so \(B\) is positive, real symmetric and smoothing. For every \(f\in F\) one has \(Bf=Nf\). Impose \(\partial_{n_C}U=BU\) on \(\Sigma\) in the exterior of the smaller ball. The continued outer total satisfies this condition. The homogeneous outgoing problem is unique by real boundary flux and Rellich. Existence for general incidence follows from Fredholm perturbation of the exterior Neumann problem by the finite-rank smoothing operator. This is a passive, reciprocal scattering problem at the real measurement frequency.

For the collar spectrum write \(v=v_0+v_f\), with \(v_0\) zero on both walls. These components are \(a_k\)-orthogonal. The shifted shell form is the positive \(a_k(v_0,v_0)\) plus \(\langle(N-B)f,f\rangle\). In the \(N\)-orthogonal trace decomposition it vanishes on \(F\), is \(-\epsilon\|f\|_N^2\) on the next \(j\) directions, and equals \(\|f\|_N^2\) on the remaining complement. The min–max principle and the kernel characterization give the stated index and exact doublet. The reciprocal-pair argument uses the genuine outer zero wall, so no second direction can match this model. The modified shell still has real coefficients and the incoming/outgoing conjugate quadratures used in that argument.

There is a passive time-domain realization if frequency dependence of the wall law is required. Use the positive boundary mass \(M=B/k^2\) and the condition \(\partial_{n_C}u+M\partial_t^2(u|_\Sigma)=0\). Its conserved energy for a closed system is the bulk wave energy plus \(\tfrac12\langle M\partial_tu,\partial_tu\rangle_\Sigma\), by integration by parts. At frequency \(\kappa\) the coefficient is \(\kappa^2M\), whose quotient by \(\kappa\) has nonnegative operator imaginary part in the upper half-plane. At the specified \(k\) the boundary law and shifted collar form are exactly as above. The generalized collar eigenproblem with this positive boundary mass also has the same index and nullity at \(k^2\), by the min–max principle in the mass inner product.

This construction gives the full column equality with the actual outer soft ball. Earlier buried self-adjoint Robin operators on a finite spherical harmonic block produced agreement of finitely many coating Taylor coefficients for two backgrounds. The inner operator here depends on the prescribed wave and couples locations over the whole inner surface. The original question still requires a second ordinary sound-soft wall. Outer radiation, flux, the complex pencil, reciprocity, and the index of a doublet all coexist with its last physical root in this modified problem. [Finite-block buried Robin construction](../Schiffer_Ansh/scratchpad/one-born-confocal-cusp-and-matrix-obstruction.md) · [Reciprocal unitary single-root example](single-complex-root-unitary-model.md)

### A local real Robin wall realizing one evanescent root

There are also a genuine soft disk, a strictly smaller strictly convex analytic planar obstacle with a **local real scalar Robin condition**, and a nonreal direction \(z\) for which the full scattering columns agree. The shell again has \(\lambda_2=\lambda_3=k^2\), with no further multiplicity. At any prescribed positive wavenumber the example can realize every sufficiently evanescent direction by adjusting the size and orientation of the pair. This supplies an example with a single root off the physical circle even when both boundary conditions are local.

Write \(\zeta=z_1+iz_2\), so \(z_1-iz_2=1/\zeta\). The outer disk's radial conormal \(q=\sum q_ne^{in\theta}\) is given by
\[
                q_n=-\frac{2i}{\pi}\frac{i^n\zeta^{-n}}{H_n^{(1)}(k)} .
\]
Indeed the incident radial coefficient is \(i^n\zeta^{-n}J_n(kr)\), and imposing its zero total trace gives this derivative by the Hankel Wronskian. Choose small \(L>0\) and set \(\zeta=k/L\) for sufficiently small positive \(k\). Then, with \(A=q_1\), the relative error \(\|q/A-e^{i\theta}\|_{C^2}\) can be made arbitrarily small, say below \(\eta\). To check the sum uniformly, \(Y_0,Y_1<0\), \(|Y_0|<|Y_1|\) and \(|Y_1|\ge c/k\) at small \(k\). The three-term recurrence inductively gives \(|Y_{n+1}|\ge(n/k)|Y_n|\) for \(n\ge1\). Thus \(|q_n|\le C L^n/(n-1)!\) for positive \(n\), and \(|q_{-n}|\le C(k^2/L)^n/(n-1)!\). Also \(|A|\sim L\) and \(q_0\to0\) as \(k\downarrow0\). Choose \(L\), then \(k\), to get the stated \(C^2\) error. [Generating function](https://dlmf.nist.gov/10.12) · [Wronskian](https://dlmf.nist.gov/10.5) · [Recurrence](https://dlmf.nist.gov/10.6) · [Small-argument limits](https://dlmf.nist.gov/10.7)

Use inward distance \(t=1-r\) in the analytically continued collar and put \(J=\Im(\bar U\nabla U)\). There is a single-valued stream \(\nabla\Psi=\mathcal R J\), with \(\mathcal R\) rotation by \(\pi/2\), since the current is divergence-free and its flux through the outer zero wall vanishes. Write \(p(\theta)=\Im(\bar q q')/|A|^2\), which is \(C^1\)-close to one. Then
\[
 \Psi(1-t,\theta)-\Psi(1,\theta)=|A|^2t^3[p(\theta)+O(t)]/3 .
\]
Indeed \(\partial_t\Psi=J_\theta=r^{-1}\Im(\bar U\partial_\theta U)\) and \(U=-tq+O(t^2)\). For each sufficiently small \(t_0>0\) the corresponding level of height \(|A|^2t_0^3/3\) above the outer wall is a smooth closed graph \(t=h(\theta)\). The implicit equation after division by \(t_0^3\) gives \(h/t_0=1+O(\eta)+O(t_0)\) in \(C^1\), with \(k,L\) fixed before making \(t_0\) small. Throughout the open collar \(\rho=|U|>0\). On the inner graph \(J\cdot n_C=0\), so \(\beta=\partial_{n_C}U/U\) is a smooth real function. Impose \(\partial_{n_C}v=\beta v\) on this newly chosen inner wall. The continued physical total solves this local exterior problem, which has outgoing uniqueness by flux and Rellich. Its two real quadratures are linearly independent shell modes.

The stream and the graph are real analytic, and \(h/t_0\) stays bounded in \(C^2\) for fixed \(k,L\) by differentiating the implicit equation. Thus the inner graph is strictly convex for small \(t_0\). Fixing \(L\) permits every sufficiently small positive \(\zeta\), by setting the dimensionless wavenumber \(k=L\zeta\). Rotation and reflection allow arbitrary arguments and the reciprocal modulus. The relation \(4|\Im z|^2=(|\zeta|-|\zeta|^{-1})^2\) and spatial dilation give the prescribed-frequency assertion.

For the precise index let \(\phi=\arg U\) locally. Uniformly on the collar, \(\rho/(|A|t)=1+O(\eta)+O(t_0)\) and \(|\nabla\phi|^2=1+O(\eta)+O(t_0)\). The tangential estimate follows from the conormal approximation. The radial phase derivative is \(O(t_0)\), because the wall equation gives \(\partial_r^2 U=-q\) at \(r=1\), a real multiple of \(q\). For a smooth shell function \(v\) with zero outer trace set \(f=v/\rho\). Its shifted Robin form is exactly
\[
             \int_C\rho^2\big(|\nabla f|^2-|\nabla\phi|^2|f|^2\big).
\]
This follows by integration by parts using \((-\Delta-k^2)\rho=-\rho|\nabla\phi|^2\) and \(\partial_{n_C}\rho=\beta\rho\). The quotient of a smooth zero-trace function by \(\rho\) is smooth up to the exterior wall from the collar, since \(\rho/t\) is positive and smooth there.

Use \(s=t/h(\theta)\) to compare with the product cylinder \(0<s<1\). After division by \(|A|^2t_0^3\) the shifted form is bounded below by
\[
 (1-\delta)\int s^2 (t_0^{-2}|f_s|^2+|f_\theta|^2)\,ds\,d\theta
       -(1+\delta)\int s^2|f|^2\,ds\,d\theta ,
\]
where \(\delta\) can be made arbitrarily small by the successive choices above. Indeed the polar area is \((1-sh)h\,ds\,d\theta\), and the gradient terms are \(h^{-2}|f_s|^2+(1-sh)^{-2}|f_\theta-sh'f_s/h|^2\). In the product space with weight \(s^2\), impose orthogonality to \(1,\cos\theta,\sin\theta\). The reference gradient form there is at least four times the squared norm for sufficiently small \(t_0\). The angular frequencies of absolute value at least two have this bound directly. Each of the other three frequencies has zero radial mean in weight \(s^2\) and satisfies a positive weighted radial Poincaré inequality, which is the Neumann Poincaré inequality on radial functions in the three-dimensional unit ball. Thus the shifted form is strictly positive under three linear constraints. Applying these constraints to smooth eigenfunctions gives at most three nonpositive modes. Its kernel already has the two real quadratures, and a connected local Robin problem with a Dirichlet outer boundary has a simple lowest eigenvalue by the variational absolute-value argument and the strong maximum principle. It follows that exactly one eigenvalue lies below \(k^2\) and exactly two equal it. The four-mode argument on the outer soft wall excludes every other complex matching direction.
