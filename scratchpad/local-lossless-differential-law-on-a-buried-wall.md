# A local lossless boundary law on a strictly smaller wall reproduces a finite bank exactly

Let \(O\subset\mathbb R^n\), \(n\ge2\), be a bounded sound-soft solid with connected exterior and connected embedded real-analytic wall \(\Gamma\). Prescribe any \(k>0\) and finitely many real incident traveling plane waves at that frequency. For every sufficiently small \(h>0\) let \(\Sigma_h\) be the inner parallel wall at distance \(h\). There is a single scalar tangential differential operator \(A_h\) on \(\Sigma_h\) such that the boundary condition
\[
              \partial_\nu U=A_h(U|_{\Sigma_h})
\]
reproduces every prescribed outer Dirichlet total field throughout the exterior of \(O\). Here \(\nu\) points from the smaller solid into its exterior. The operator has finite even order, real analytic coefficients, a positive elliptic principal symbol, and a self-adjoint realization on the closed wall. The resulting scattering problem is uniquely solvable for every incidence at the chosen frequency and obeys both reciprocity and conservation of flux. The outer solid can be asymmetric.

The same constructed operator works for the whole bank. It depends on the bank, the frequency and the inner wall. In particular even *locality*, losslessness, the outgoing condition, an entire closed Dirichlet outer zero wall and the exact measured exterior fields together permit a strictly smaller scatterer with a different boundary law. Ordinary sound-soft competitors require zero trace on the inner wall itself. Here its physical traces span a nonzero space. Earlier [finite-rank buried wall models](invariant-interior-layers-and-a-reciprocal-doublet.md) couple distant surface points.

## Interpolation by a local self-adjoint operator

On a compact connected analytic Riemannian manifold \(M\) without boundary, let \(f_1,\ldots,f_m\) be independent real analytic functions. Prescribe real analytic outputs \(g_1,\ldots,g_m\) satisfying
\[
             \int_M g_i f_j=\int_M f_i g_j\quad (1\le i,j\le m).
             \tag{1}
\]
This symmetry is necessary for self-adjoint interpolation and suffices even with a positive elliptic principal symbol.

At every \(x\), some finite order \(N_x\) makes the jet map from \(\operatorname{span}\{f_i\}\) injective. Otherwise the descending kernels stabilize at a nonzero subspace of germs flat at \(x\), contradicting analytic continuation on connected \(M\). Injectivity persists locally, so one jet order \(N\) works on the whole compact manifold. Use the metric on the bundle of covariant jets through order \(N\), and let \(J(x)\) have columns \(j^N f_i(x)\). Define the real differential operator
\[
                  Lu=(J^tJ)^{-1}J^t j^N u.
\]
Its values are in \(\mathbb R^m\) and \(Lf_i=e_i\), the \(i\)-th constant coordinate vector.

Use column notation \(f=(f_i)\), \(g=(g_i)\), and set \(P=g f^t=S+K\), with \(S^t=S\), \(K^t=-K\). By (1) every entry of \(K\) has mean zero. There exists a skew matrix \(X=(X_{ij})\) of real analytic tangent vector fields with \(\operatorname{div} X_{ij}=2K_{ij}\). For example take the gradients of the zero-mean solutions of the scalar Poisson equations, using the Laplacian \(\operatorname{div}\nabla\). The first-order matrix operator
\[
             B=S+X\cdot\nabla+\tfrac12\operatorname{div}X
\]
is formally self-adjoint by integration by parts and the skew matrix symmetry. On constants \(Be_i=(S+K)e_i=g f_i\).

Define \(Tu=g^tLu\) and
\[
                    A_0=T+T^*-L^* B L.
\]
This scalar real differential operator is formally self-adjoint. It maps \(f_i\) to \(g_i\) because \(T f_i=g_i\) and \(T^*f_i=L^*(g f_i)=L^*BL f_i\). All formal adjoints use the Riemannian surface measure.

One may prescribe positive ellipticity without altering these outputs. Choose an integer \(r\) with \(2r>N+1\), set \(D=(1-\Delta_M)^r\), and put
\[
      D_0u=Du-\sum_i(Df_i)(Lu)_i,\qquad
      Q=D_0^*D_0+(\nabla L)^*(\nabla L)
                      +(I-f^tL)^*(I-f^tL).
\]
Then \(Q f_i=0\), \(Q\ge0\), and its principal symbol is \(|\xi|^{4r}\). Its real kernel is exactly \(F=\operatorname{span}\{f_i\}\). In fact \(\nabla Lu=0\) and \(u=f^tLu\) imply that the coordinates \(Lu\) are constant. Therefore \(A=A_0+tQ\) for \(t>0\) is elliptic of order \(4r\), since \(\operatorname{ord} A_0\le2N+1\). Its realization on \(H^{4r}(M)\) is self-adjoint on \(L^2(M)\) by elliptic regularity and formal symmetry. All coefficients in this construction are analytic. Poisson inversion occurs only in constructing the coefficients. Evaluating the resulting boundary operator is local.

If the compression \((\int f_i g_j)\) is negative definite, one can choose \(t\) so that \(A\) has precisely \(m\) negative eigenvalues and no zero eigenvalue. The nonnegative elliptic form of \(Q\) controls the \(H^{2r}\) norm on \(F^\perp\) by elliptic estimates, compactness and the computed kernel. The lower-order form of \(A_0\) is bounded in this norm. Thus \(A\) is strictly positive with a coercive form on \(F^\perp\) for large \(t\), and its compression to \(F\) is strictly negative. The min-max principle gives exactly \(m\) negative eigenvalues. For a kernel vector split into \(F\) and \(F^\perp\) parts, eliminate its \(F\) part using the invertible negative compression. The resulting form on \(F^\perp\) is the positive compression plus a nonnegative finite-rank form. Hence the vector vanishes.

## Applying the interpolation to the actual scattering fields

Choose a real basis \(v_1,\ldots,v_m\) from the real and imaginary parts of the outer Dirichlet totals. Each extends analytically across the compact analytic wall into a common collar by analytic Dirichlet regularity. Their outer conormals \(q_i\) are independent. A linear combination with conormal zero already has zero Dirichlet data and vanishes by Cauchy uniqueness. Pulling the traces \(f_i=v_i|_{\Sigma_h}\) and \(g_i=\partial_\nu v_i|_{\Sigma_h}\) back along the parallel normal coordinates gives
\[
                       f_i=-h q_i+O(h^2),\qquad
                       g_i=q_i+O(h).
\]
Consequently the \(f_i\) are independent for all sufficiently small \(h\), and their compression matrix is \(-h\) times the positive definite conormal Gram matrix plus \(O(h^2)\), including the parallel-surface Jacobian. Its symmetry (1) holds exactly by Green's bilinear identity between the two walls, since all \(v_i\) vanish on the outer one. Thus the interpolation applies with exactly \(m\) negative eigenvalues if desired. For a single traveling plane wave, \(m=2\). A vanishing real quadrature would continue to infinity, where its nonzero incident standing wave cannot equal a decaying scattered part. [Morrey and Nirenberg on analytic elliptic boundary regularity](https://onlinelibrary.wiley.com/doi/abs/10.1002/cpa.3160100204)

On the exterior of the inner solid, the continued totals already satisfy the Helmholtz equation, the incident and outgoing conditions, and the chosen boundary condition. For the homogeneous outgoing problem a solution with trace \(w\) has real boundary pairing \(\langle Aw,w\rangle\). Its outgoing flux at infinity vanishes, hence so does the solution by Rellich uniqueness. For existence with arbitrary smooth incident data, let \(\Lambda_k\) denote the outgoing exterior Dirichlet-to-Neumann operator on the smaller wall. The equation for the scattered trace has operator \(\Lambda_k-A:H^{4r}\to L^2\). Its index is zero because \(c-A\) is an isomorphism for some real \(c\) below its spectrum, and \(\Lambda_k-c\) is compact on this scale. Injectivity just proved gives existence and elliptic regularity. Bilinear Green reciprocity holds since the real differential operator is symmetric for the bilinear pairing too. For every prescribed incidence uniqueness identifies the scattering solution with the continued outer field on the whole exterior of the smaller wall.

The ordinary inner Dirichlet condition fails on the chosen bank by independence of the traces. The construction tests arguments that use only the global conservations and locality of an inner boundary response. It leaves the prescribed sound-soft Schiffer problem open.
