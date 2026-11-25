# One traveling wave and the first spectral band of a thin enclosing shell

Fix a bounded \(C^\infty\) planar Jordan solid \(K\) with connected exterior. Its boundary can be nonconvex and its exterior can trap rays. Let \(s\in\mathbb R/L\mathbb Z\) be arclength, \(\nu(s)\) the exterior unit normal, and \(\kappa\) the signed curvature with \(\partial_s\nu=\kappa\,\partial_s\gamma\). Enclose \(K\) by the normal graph at distance
\[
           H_h(s)=h+h^3 W_h(s), \qquad \|W_h\|_{C^1}\le B ,
\]
where each enclosing wall is \(C^2\) and \(h>0\) is small. Denote the resulting solid by \(D_h\) and the open shell by \(C_h\).

For each fixed \(E,B<\infty\), for all sufficiently small \(h\), **\(K\) and every such \(D_h\) give different far fields for every single incident direction and every \(0<k^2\le\pi^2/h^2+E\)**. For every prescribed \(M\) this excludes all frequencies through the first \(M\) shell eigenvalues, uniformly in the admitted width profiles. In particular the test reaches resonant shells and allows the inner body to be chosen in advance. The argument controls the normal derivative of the actual field on an exposed piece of \(K\); it needs no resolvent estimate in the possibly trapping exterior. A result below realizes arbitrarily many exact doublets within this range.

## The inner physical normal derivative on an exposed arc

Every such \(K\) has an open strictly exposed arc with positive curvature. Take a farthest point from any fixed interior center. The enclosing circle there gives a strictly supporting tangent and curvature at least its reciprocal radius. A smaller open arc has positive curvature and each of its tangent lines strictly supports \(K\): this follows from local strict convexity and compact separation of the rest of \(K\) from the original line. Thus the outward normal ray from each point of the smaller arc is disjoint from the whole body. For every limiting incidence \(d_*\) there is an open subarc \(J\) where \(d_*+\nu(s)\) stays bounded away from zero, since the normal varies strictly.

Write \(q=\partial_\nu U_K\) for the physical conormal for incidence \(d\). The outgoing single layer with this density equals \(e^{ikd\cdot x}\) in \(K^\circ\), by the representation of the exterior Dirichlet solution extended by zero. The sign convention of the layer is immaterial to the estimate. At one fixed interior \(x\) the Hankel kernel is bounded by \(C k^{-1/2}\) on the wall, so \(\|q\|_{L^2(\partial K)}\ge c\sqrt{k}\) for large \(k\). For each \(f\in C_c^\infty(J)\), each integer \(N\), and \(d\) sufficiently close to \(d_*\), we have
\[
        \left|\int_{\partial K}f q\,ds\right|
           \le C_{N,f}k^{-N}\|q\|_{L^2(\partial K)} .
\tag{1}
\]

Here are details of the oscillatory test. In a small inner tube \(x=\gamma(s)-t\nu(s)\), use \(\chi(x)e^{-ikt}\) supported where \(s\in J,\ 0<t_1<t<t_2\), with \(t_2\) below the tubular radius. Its pairing with the plane wave is \(O(k^{-P})\) for every \(P\), by integration by parts in \(x\) since \(\nabla(d\cdot x-t)=d+\nu(s)\). On pairing with the layer, interchange the wall and volume integrals. For fixed wall point \(y=\gamma(s_0)\), a stationary point in \(x\) of \(|x-y|-t\) requires \(y\) on the ray from \(x\) in the outward normal direction at \(\gamma(s)\). Before the foot that ray is in the interior, and after it the whole ray misses \(K\). Thus \(y=\gamma(s)\) is the only possible foot. At \(s=s_0\) the phase is zero and its second derivative in \(s\) is \((1-\kappa(s_0)t)/t>0\). Stationary phase in \(s\) and the outgoing Hankel expansion therefore give, uniformly in \(y\),
\[
 \int_{K^\circ}\chi(x)e^{-ikt}\Phi_k^+(x-y)\,dx
  =\frac{i}{2k}\int\chi(\gamma(s_0)-t\nu(s_0))
                     \sqrt{1-\kappa(s_0)t}\,dt+O(k^{-2}).
\]
The constants use \(\Phi_k^+=i H_0^{(1)}(k|x-y|)/4\). Off a slightly enlarged foot patch the full \(x\)-gradient is bounded away from zero and repeated integration by parts applies. Subsequent coefficients on the wall are smooth and supported at the feet of the amplitude. The leading map onto \(C_c^\infty(J)\) has a right inverse by taking \(\chi=f(s)\eta(t)/\sqrt{1-\kappa(s)t}\) with \(\int\eta=1\), with a constant scalar adjustment. Iterate this right inverse to cancel each successive coefficient by adding a power of \(k^{-1}\) times a smooth amplitude in the same tube. This gives any fixed order of remainder uniformly along the compact wall. After pairing with \(q\), the polynomially bounded reciprocal of its norm absorbs the incident remainder. This proves (1), including for sequences through resonances of the filled interior. [Single-layer convention](finite-list-interior-layer-test.md) · [Hankel large-argument expansion](https://dlmf.nist.gov/10.17)

## The low shell modes retain a nonzero smooth component on that arc

Assume matches along \(h\to0\); pass to \(d\to d_*\). In \(C_h\), normalize the coincident physical field by its shell \(L^2\) norm to obtain a unit Dirichlet eigenfunction \(v_h\). In coordinates \(x=\gamma(s)+tH(s)\nu(s)\), \(0<t<1\), put \(A=1+tH\kappa\) and \(w_h=\sqrt{HA}\,v_h\), writing \(H=H_h\). The transformed Dirichlet form, periodic in \(s\), is
\[
 \int A^{-2}\left|w_s-t(H'/H)w_t-
  \tfrac12(H'/H+tH\kappa'/A)w\right|^2
 +H^{-2}|w_t|^2-\frac{\kappa^2}{4A^2}|w|^2\,ds\,dt .
\tag{2}
\]
In (2) the integral covers all three summands. The last potential follows by integrating the normal derivative cross term and using the zero wall trace. Related effective curvature operators are standard in thin Dirichlet tubes. [Freitas and Krejčiřík](https://arxiv.org/abs/math/0602470)

Subtract \(\pi^2 h^{-2}\|w\|^2\) and call the resulting form \(a_h\). Put \(V_h=-2\pi^2 W_h-\kappa^2/4\). Compare with
\[
 b_h(w)=\|w_s\|^2+h^{-2}(\|w_t\|^2-\pi^2\|w\|^2)+\int V_h|w|^2.
\]
For a constant \(C_0\) making \(b_h+C_0\|\cdot\|^2\) positive, the two forms satisfy
\[
       |a_h(w)-b_h(w)|\le C h\big(b_h(w)+C_0\|w\|^2\big).
\tag{3}
\]
Indeed \(A=1+O(h)\), \(H'/H=O(h^2)\), and \(H^{-2}=h^{-2}-2W_h+O(h^2)\). In the difference of normal energies multiply the pointwise-in-\(s\) nonnegative transverse excess \(\int_0^1 (|w_t|^2-\pi^2|w|^2)dt\) by \(H^{-2}-h^{-2}=O(1)\). Its relative cost is \(O(h^2)\). Expanding the longitudinal square costs \(O(h)\) on the same shifted norm. All constants are uniform for the stated \(B\).

In particular \(k^2-\pi^2/h^2\) lies in a fixed bounded interval for the putative matches. Project \(w_h\) onto \(e_1(t)=\sqrt2\sin\pi t\). By (3), its longitudinal derivative is bounded and the orthogonal remainder is \(O(h)\) in \(L^2_sH^1_t\), by the second transverse eigenvalue. After extraction \(W_h\to W\) uniformly, \(k^2-\pi^2/h^2\to\mu\), and \(w_h\to f_0(s)e_1(t)\) strongly in \(L^2_sH^1_t\) with \(\|f_0\|_2=1\). Testing against \(\eta(s)e_1(t)\) using the polarized estimate (3) gives
\[
          -f_0''+(-2\pi^2W-\kappa^2/4)f_0=\mu f_0 .
\]
Uniqueness for this one-dimensional equation prevents \(f_0\) from vanishing on any open arc. Also a fixed finite-dimensional space of tests \(\eta e_1\) in (3) bounds any fixed ordered shell eigenvalue above by \(\pi^2/h^2+C_{M,B,K}\), as asserted.

Let \(b=\partial_\nu v_h|_{\partial K}\) in the solid's outward normal direction. The Rellich multiplier identity with a vector field equal to the outward shell normal on its inner wall and zero on the outer wall gives \(\|b\|_2^2\le C h^{-1} k^2\). Such a field has size \(O(1)\), first derivatives \(O(h^{-1})\); the integrated stress identity bounds the boundary integral by \(C h^{-1}(\|\nabla v_h\|^2+k^2\|v_h\|^2)\). Thus \(h^{3/2}b\) is \(L^2\)-bounded. To compute its weak limit in Green's formula, take a smooth test \(\zeta(s,t)\) with \(\zeta(s,1)=0\) and arbitrary inner trace. Use the physical test \((HA)^{-1/2}\zeta\) and multiply the identity by \(h^2\). The boundary term is \(-\int h^2 H^{-1/2}b\,\overline{\zeta(s,0)}ds\). On the form side the longitudinal and potential terms of (2) vanish in the limit; integration of the normal cross term still has zero boundary contribution because \(w_h=0\) there. Strong transverse convergence leaves
\[
   \iint f_0(e'_1\overline{\zeta_t}-\pi^2 e_1\overline\zeta)
       =-\sqrt2\,\pi\int f_0\,\overline{\zeta(s,0)}\,ds .
\]
Since \(h^{1/2}H^{-1/2}\to1\) uniformly, \(h^{3/2}b\rightharpoonup\sqrt2\pi f_0\). But \(b\) is a scalar multiple of the physical \(q\), and (1), even to first order, forces this limit to vanish on \(J\). This contradiction proves the exclusion.

## Keeping the inner body fixed while realizing any finite number of exact doublets

Given the planar \(K\) above and \(M\ge1\), a choice of outer wall exists for **each sufficiently small** \(h\) such that
\[
       \lambda_{2m}(C_h)=\lambda_{2m+1}(C_h)
       =\frac{\pi^2}{h^2}+\left(\frac{2\pi m}{L}\right)^2+O(h),
       \qquad 1\le m\le M .
\]
All these clusters are isolated and have multiplicity exactly two. Neither a common symmetry nor a change to \(K\) is required. Set \(W=-\kappa^2/(8\pi^2)-V_p/(2\pi^2)\), where \(V_p\) is the sum of the first \(M\) pairs of harmonics \(\cos(4\pi m s/L),\sin(4\pi m s/L)\) with coefficients \(p\in\mathbb R^{2M}\). The effective longitudinal operator in (3) is exactly \(-\partial_s^2+V_p\). In particular at \(p=0\) its first \(M\) levels after its ground state are the stated doublets.

For clarity the exact adjustment can be made without differentiating the thin-shell limit. For each low cluster choose a fixed small spectral circle in the renormalized energy plane. For all small real \(p\) the circles stay in uniform resolvent gaps for the comparison operator \(b_h\): its first transverse mode gives the effective operator and all higher transverse modes start at \(3\pi^2/h^2-O(1)\). Inequality (3), polarized on the shifted form norm, gives \(O(h)\) differences of the two resolvents on the fixed circles, uniformly in \(p\). Indeed sandwich the form difference by \((b_h+C_0)^{-1/2}\), and invert there by the Neumann series, since \(\sup_{\lambda\in\sigma(b_h)}|(\lambda+C_0)/(\lambda-z)|\) is bounded on these circles. Contour integration for the projection and for the energy times projection gives the same closeness for both. Use as reference bases the original sine and cosine times \(e_1\), project onto each cluster, and orthonormalize by the positive inverse square root of its Gram matrix. For small \(p,h\) this defines real frames, continuous in \(p\). Their reduced real symmetric matrices differ from the effective ones by \(O(h)\).

Take the diagonal difference and twice the off-diagonal entry of each matrix. The resulting map \(F_h(p)\in\mathbb R^{2M}\) is uniformly \(O(h)\)-close to its effective counterpart \(F_0(p)\). At zero the effective cluster matrices are scalar; their derivatives are the potential variation paired with products of the sine and cosine modes. The two traceless entries of cluster \(m\) extract exactly the two order-\(2m\) Fourier coefficients of \(V_p\), times the same nonzero normalization. Hence \(DF_0(0)\) is invertible. On a sufficiently small fixed parameter ball about zero the degree at the origin is \(+1\) or \(-1\), and the origin stays off the boundary images through the straight homotopy to \(F_h\). A zero \(p_h\) of \(F_h\) exists, with \(|p_h|=O(h)\) by local invertibility of \(F_0\). The two reduced eigenvalues in each cluster are then exactly equal, and the comparison proves the claimed order and shifts. If \(K\) is analytic, all resulting outer graphs are analytic. If \(K\) has trivial Euclidean symmetry group, so do all sufficiently close such enclosing bodies: the centroids converge, and a sequence of nontrivial symmetries would give a nontrivial limiting orthogonal symmetry. For rotations with angle tending to zero, take a power with angle tending to \(\pi\); reflections already have nonidentity subsequential limits.

For positively curved convex \(K\), each of these pairs is in fact separated at **every** positive frequency once the thickness is small enough. The fixed-\(K\) outgoing-ray theorem excludes every enclosing rival above a direction-uniform threshold \(k_*(K)\). Below this threshold choose \(2h<j_{0,1}/k_*(K)\) and apply the one-sided convex layer bound. For a nonconvex \(K\) the inner physical conormal argument above supplies separation through the prescribed doublets directly. [Fixed inner body at high frequency](homothetic-single-wave-all-frequencies.md) · [One-sided convex layer bound](../Schiffer_Ansh/scratchpad/range.md)

## Bounded first-band energy in every spatial dimension

The exclusion for \(k^2\le\pi^2/h^2+E\) and every fixed ordered index holds for a smooth bounded solid with connected smooth boundary \(\Gamma\) and connected exterior in \(\mathbb R^n,\ n\ge2\). In normal coordinates the volume factor at physical depth \(\xi\) outside is \(J(\xi,s)=\det(I+\xi S(s))\), where \(S=d\nu\) on the tangent space. Multiplication by \(\sqrt{H J(tH,s)}\) transfers the problem to the product measure of \(\Gamma\times(0,1)\). The tangential inverse metric differs from that at zero by \(O(h)\), and the mixed term from varying the width is still \(-t(\nabla H/H)w_t\). The normal integration by parts gives a bounded potential with limit
\[
 V_\Gamma=\tfrac14(\operatorname{tr} S)^2-\tfrac12\operatorname{tr}(S^2).
\]
Indeed the potential is \(\tfrac12\partial_\xi^2\log J+\tfrac14(\partial_\xi\log J)^2\). Thus the same form comparison holds with effective operator \(-\Delta_\Gamma+V_\Gamma-2\pi^2W\). Compactness of the first transverse projection in \(L^2(\Gamma)\), the inner conormal Green identity and its stress bound are unchanged. The limit has norm one and cannot vanish on an open patch by elliptic unique continuation on the connected \(\Gamma\). [Aronszajn's unique continuation theorem](https://sites.math.washington.edu/~blwilson/Nodal/Aronszajn.pdf)

At a farthest point the enclosing sphere gives a positive definite second fundamental form and a whole patch of strictly supporting tangent planes. On a smaller patch avoiding the incident inward normal, the test in (1) now has \(n-1\) stationary tangential variables. In an orthonormal frame their Hessian is \((I-tS)/t\). The Hankel amplitude contributes \(k^{(n-3)/2}\), stationary phase contributes \(k^{-(n-1)/2}\), and the leading wall operator is again a nonzero constant times \(k^{-1}\int\chi\sqrt{\det(I-tS)}\,dt\). The fixed interior layer bound gives \(\|q\|_2\ge c k^{-(n-3)/2}\), sufficient for arbitrary orders in the nonstationary incident integral. This proves the same contradiction in dimension \(n\). The planar construction of consecutive exact pairs of eigenvalues uses the one-dimensional closed wall and is separate from this dimensional extension.
