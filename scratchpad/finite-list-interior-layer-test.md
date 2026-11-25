# Interior intensities identify the only possible traveling incidence of a nested doublet

Let \(K\Subset O\) be bounded sound-soft solids in \(\mathbb R^n\), \(n\ge2\), with \(C^2\) walls and connected exteriors. Assume the filled outer interior \(O\) and the shell \(C=O\setminus\overline K\) are connected. At a fixed \(k>0\) let \(\phi_1,\ldots,\phi_m\) be a real basis of the shell's Dirichlet eigenspace at \(k^2\), and let \(b_j=\partial_\nu\phi_j|_{\partial O}\) with the normal pointing out of \(O\). Inside any ball \(B\Subset O\), form the outgoing Helmholtz single layers
\[
 H_j(x)=\int_{\partial O}\Phi_k^+(x-y)b_j(y)\,dS_y,\qquad
 z(x)=(H_1(x),\ldots,H_m(x))^t .
\]
These fields use only the specified pair of shapes and its eigenspace. The ball may lie entirely inside \(K\).

Fix \(x_0\in B\), and in the real space of \(m\times m\) Hermitian matrices define
\[
 \mathcal V=\operatorname{span}_{\mathbb R}
  \{z(x)z(x)^*-z(x_0)z(x_0)^*:x\in B\},\qquad
 \mathcal N=\mathcal V^\perp ,
\]
using the trace inner product. The pair matches for some real traveling plane wave at this \(k\) precisely when \(\mathcal N\) contains a nonzero rank-one Hermitian matrix. After choosing its sign, factor it as \(cc^*\). Its matching direction is the real unit vector
\[
                  d=\frac{\nabla(c^*z)(x_0)}{ik(c^*z)(x_0)} .
\]
Thus the orientation, as well as the existence of a matching wave, is tested using the shell alone. The test applies at interior eigenfrequencies of either *filled* solid.

**Exact doublet.** For \(m=2\) a match occurs precisely when \(\dim_{\mathbb R}\mathcal V=3\) and the nonzero generator of \(\mathcal V^\perp\) has determinant zero. The matching direction is then unique. At most five points, counting \(x_0\), suffice to span the intensity differences. A selection spanning the full difference space is required for an equivalence. An arbitrary selection of five points whose four differences are independent already certifies rejection of every direction. One can obtain the rank and null space without selecting points by integrating the \(4\times4\) real Gram matrix of the four components of the differences over \(B\).

## Recovering the actual incident wave by a Green representation

With this choice of normal the zero extension of the exterior Dirichlet total for \(O\) is \(P_d-S^+_{\partial O}q\), where \(P_d=e^{ikd\cdot x}\) and \(q\) is its exterior normal derivative in direction \(\nu\). If the pair matches, the inner obstacle's field in \(C\) is a shell mode with outer conormal \(q\). It follows that \(P_d\) belongs to the complex span of the \(H_j\) on \(B\).

Conversely, suppose \(P_d=S^+_{\partial O}q\) on \(B\), where \(q\) is the outer conormal of a complex shell mode \(\phi\). Analyticity propagates this identity throughout connected \(O\). Outside \(O\), \(P_d-S^+_{\partial O}q\) is its physical zero-Dirichlet total. The layer jump and its identically zero interior difference give precisely \(q\) as exterior conormal. Glue \(\phi\) to that exterior total across all of \(\partial O\). The normal and Dirichlet traces match, so this gives the physical total for \(K\) and proves equality of the columns. The functions \(H_j\) are independent even on \(B\). An interior-zero single layer also vanishes outside by its zero trace and outgoing uniqueness. Its jump is zero, and the corresponding shell mode vanishes by Cauchy uniqueness.

If a nonzero Helmholtz field \(H\) has constant modulus on \(B\), write it locally as \(ae^{i\theta}\), \(a>0\). Its equation gives \(\Delta\theta=0\) and \(|\nabla\theta|^2=k^2\). Applying \(\Delta\) to the second equation yields \(2|D^2\theta|^2=0\), so \(H\) is a scalar multiple of a real traveling plane wave. Independence excludes a zero constant for \(H=c^*z\), \(c\ne0\). Its intensity is constant precisely when \(cc^*\perp\mathcal V\). This proves the general criterion and recovery formula. Finite sampling follows by extracting a basis from the generating differences in the \(m^2\)-dimensional Hermitian space.

## Why the doublet leaves just one real null direction

Suppose a match occurs and \(S^+_{\partial O}q=P_d\) inside \(O\). Taking the real spatial conjugate replaces the outgoing kernel by the incoming kernel. Since \(\overline q\) is also the conormal of a shell mode, a second member of the same interior span is
\[
 W=S^+_{\partial O}\overline q
   =P_{-d}+(S^+_{\partial O}-S^-_{\partial O})\overline q
   =P_{-d}+h\qquad\text{inside }O .
\]
Here \(h\) is entire with a smooth angular Herglotz density: the outgoing-minus-incoming fundamental solution is a nonzero constant times the Fourier transform of surface measure on \(kS^{n-1}\). The density is nonzero. Otherwise the Fourier restriction of \(\overline q\,dS\), hence of \(q\,dS\) by conjugation and reflection, would vanish on the frequency sphere. The scattered field of \(O\) would have zero far field, impossible since \(P_d\) has no zeros on \(\partial O\). In particular \(h(x)=o(1)\) on real rays to infinity. The two entire functions \(P_d,W\) are independent by their distinct angular atoms. At \(m=2\) they therefore give a basis for the full interior span and analytically continue it to real space.

In this basis a constant Hermitian quadratic expression on \(B\) has the form
\[
      a+2\Re(c\,\overline{P_d}W)+b|W|^2=\text{constant}
\]
and the identity extends by real analyticity to \(\mathbb R^n\). Along \(x=td\) the cross term is \(2\Re(c e^{-2ikt})+o(1)\), while \(|W|^2\to1\). Hence \(c=0\). If \(b\ne0\), the constant-modulus lemma makes \(W\) a single real plane wave. Its angular distribution has both the \(-d\) atom and the nonzero smooth density of \(h\), contradicting Fourier uniqueness. This proves \(b=0\). Only the form \(|P_d|^2\) remains. In particular the whole null space is real one-dimensional and generated by a rank-one matrix. This uses the physical nonzero radiation of the particular prescribed plane wave.

## A positive quadratic test for a prescribed direction

The same interior fields give a direct alternative for a specified \(d\). In the coefficient basis of their span let \(M(d)\) be the Hermitian Gram matrix of \(H\mapsto\nabla H-ikdH\) in \(L^2(B;\mathbb C^n)\). For \(|d|=1\) the term \(k^2|d|^2\int_B |H|^2\) is constant in \(d\); therefore the matrix entries restrict to affine functions of \(d\). Its determinant is a nonnegative spherical polynomial of degree at most \(m\), and its zeros are exactly the matching directions.

At an actual doublet match \(d_*\), the determinant has a strictly positive tangential Hessian on \(S^{n-1}\). Indeed the map \(T(d)H=\nabla H-ikdH\) at \(d_*\) has kernel exactly the plane-wave line. A tangent \(v\ne0\) could have zero quadratic coefficient for its smallest squared singular value only if \(ikvP_{d_*}\) belonged to \(T(d_*)\operatorname{span}\{P_{d_*},W\}\). This follows by minimizing the first-order residual over the complementary one-dimensional space, on which \(T(d_*)\) is bounded below. Such an \(H\) would satisfy \(\nabla(H/P_{d_*})=ikv\) on \(B\), giving \(H=(ikv\cdot x+C)P_{d_*}\) globally by the entire extensions just proved. The right side is unbounded on real space, whereas \(P_{d_*}\) and \(W\) are bounded there. Thus every tangential quadratic coefficient is positive. The other squared singular value is positive at \(d_*\) and multiplication gives the determinant claim.

This is an exact test for the specified geometric pair. A universal exclusion would have to show that the three-dimensional difference space with rank-one orthogonal complement can never occur for a physical shell. Neither spectral multiplicity nor the affine pencil alone implies that assertion. [Comparison with the outer conormal test](finite-list-shell-and-overlap-audit.md)

## Real conormals recover the unoriented axis from one shell mode

At a doublet collision let \(b\) be the outer conormal of any nonzero *real* shell mode. Its interior layer has an entire extension of the form
\[
        H_b^{\rm ent}=aP_d+\overline a\,P_{-d}+h_b,\qquad a\ne0 ,
\]
where \(h_b\) has smooth angular Herglotz density. Indeed membership in the complex span of \(P_d,W\) gives the two atoms. For real \(b\), \(\Im S^+ b\) is already a smooth-density Herglotz wave everywhere. Subtracting the conjugate expression cancels both atoms and forces their coefficients to be conjugates. Vanishing of both coefficients implies \(H_b=0\) by the basis \(P_d,W\), which is impossible. Thus real \(b\mapsto a\in\mathbb C\) is a real linear isomorphism of two-dimensional spaces. For the two real basis modes, the vector of leading standing waves is a fixed invertible real linear image of \((\cos(kd\cdot x),\sin(kd\cdot x))\). The smooth remainders tend to zero uniformly at real infinity. In particular
\[
                 \liminf_{|x|\to\infty}\|z^{\rm ent}(x)\|>0.
\]
A demonstrated simultaneous decay of the continued interior pair along even one escaping sequence excludes a match.

There is also a local high-derivative test using just the one real \(b\). Take \(x_0\in B\) and put
\[
 D_l(v)=(ik)^{-l}\partial_v^l H_b(x_0),\qquad v\in S^{n-1}.
\]
At a match,
\[
 D_l(v)=(A+(-1)^l\overline A)(v\cdot d)^l+
             O(l^{-(n-1)/2}),\qquad A=a\,e^{ikd\cdot x_0}.
\]
The error is uniform in \(v\), by the bounded angular density and the integral of \(|v\cdot\omega|^l\) over the sphere. Consequently \(\limsup_l|D_l(v)|>0\) exactly for \(v=\pm d\). Equivalently, with \(w_l(v)=|D_{2l}(v)|^2+|D_{2l+1}(v)|^2\),
\[
       \frac{\int vv^t w_l(v)\,dv}{\int w_l(v)\,dv}
                        \longrightarrow dd^t .
\]
Indeed the two leading squared terms have total mass comparable to \(l^{-(n-1)/2}\) since \(A\ne0\), are exponentially small off every pair of caps about \(\pm d\), and the integrated cross and error-square terms are \(O(l^{-(n-1)})\). This recovers the same unoriented axis from every real eigenfunction. The finite intensity test selects the orientation.

**The exterior continuation issue.** The native outgoing layers on the *outside* of \(\partial O\) decay on every real ray. They need not be the analytic continuations of their interior determinations. There is a geometric obstruction to identifying them by moving the complex field point while keeping the real source contour fixed. For \(z=x+i\eta\) the real \(y\) at which \((z-y)\cdot(z-y)=0\) form the sphere
\[
          y\in x+\eta^\perp,\qquad |y-x|=|\eta|.
\]
For \(\eta=0\) this is the singleton \(x\). Along a continuous complex path these compact sets vary continuously in Hausdorff distance, including when \(\eta\) passes through zero. Starting at a real interior point, the property that the whole sphere lies inside \(O\) is both open and closed along a path on which the sphere never meets \(\partial O\). It therefore cannot end at a real exterior point. This argument also covers \(n=2\), where a nondegenerate sphere is a pair of points. Further use of native exterior decay requires a specific mechanism for source-contour deformation and determination tracking.

## Tangential degeneracy requires two extra shell modes per direction

For arbitrary \(m\) at a matching direction \(d_*\), the kernel of \(T(d_*)\) on the interior layer space is still exactly the plane-wave line. As in the first-order minimization above, the tangential Hessian of \(\det M\) vanishes on \(v\perp d_*\) precisely when
\[
                  (ikv\cdot x)P_{d_*}\ \in\ \operatorname{span}\{H_j\}
                      \quad\text{on } B.
\]
No entire continuation of the full \(m\)-dimensional space is required. The one matching layer in this formula extends as the displayed affine-times-plane solution. Since \(v\perp d_*\), it solves Helmholtz, and the same Green jump proof identifies it as a matched incidence. Equivalently the directional derivative at \(d_*\) of the difference of the two far-field columns is zero.

If the tangent null space has real dimension \(r\), take a real basis of these \(v\). The interior space then contains \(P_{d_*}\) and the \(r\) corresponding differentiated waves. Conjugating their conormals as above produces \(r+1\) further incident fields with the conjugate leading waves at \(-d_*\), each corrected by a smooth-density Herglotz field. These \(2r+2\) functions are complex-linearly independent. In the angular Fourier distribution the original atom and its independent first tangent derivatives at \(d_*\) are independent of the corresponding jets at \(-d_*\) and of all smooth densities. Thus
\[
                      2+2r\le m .
\]
In particular the tangential Hessian is positive definite at every collision of a triple shell eigenspace as well. Additional independent matching smooth-density waves increase the left-hand side by their dimension.
