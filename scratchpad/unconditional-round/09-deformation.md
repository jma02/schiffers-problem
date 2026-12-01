# One-sided wall displacements break a match at every frequency

Suppose two distinct sound-soft arrays have the same full complex far field for the prescribed real plane wave at \((k,d)\). There is an exposed wall patch on which **every nonzero one-sided local graph bump destroys equality at all positive frequencies and all real incident directions**. A second result gives a test for spatially analytic deformations. The existence of a match for the original pair remains open.

## An exposed patch that cannot be moved, even after retuning the wave

Write \(E_i\) for the connected exterior of array \(D_i\) and \(G\) for the unbounded component of \(E_1\cap E_2\). Relabel so that a bounded component \(C\) of \(E_1\setminus\overline G\) is nonempty. There is an open patch of \(\partial C\) inside \(E_1\). Indeed, connect a point of \(C\) to a point in \(G\) by a path in \(E_1\), and consider its first exit from \(C\). At such a boundary point inside \(E_1\) a wall chart of \(D_2\) has a connected exterior half meeting \(G\). Its interior half belongs to \(C\). The common total field from \(D_1\) extends analytically across the patch and vanishes on it. This construction allows contacts elsewhere on the arrays. [Discrepancy construction](../angular-obstruction.md)

The real part of the total field is nontrivial by the incident asymptotics. On some smaller patch its normal derivative is nonzero. Otherwise the real part has zero Dirichlet and Neumann traces on an open wall patch, which gives zero on a ball by extending zero from one side and unique continuation. By the analytic implicit function theorem this smaller patch is a real-analytic graph \(x_n=f(y)\), \(y\in B\subset\mathbb R^{n-1}\). Use a cylinder compactly inside \(E_1\) meeting only this wall. Shrink it so that the exterior side of the graph belongs to \(G\).

Replace the graph by \(x_n=f(y)+b(y)\), where \(b\in C_c^2(B)\) is nonzero and either \(b\ge0\) or \(b\le0\). Require its height small enough to preserve the graph chart, and leave the rest of \(D_2\) fixed. For example a vertical displacement with a transverse cutoff realizes this modification by an ambient diffeomorphism supported inside the cylinder and fixing \(D_1\). Its derivative in the vertical variable stays positive when the height is small. This maps \(G\) to the new unbounded common exterior, so the modified patch remains exposed.

**Claim.** The pair consisting of \(D_1\) and this modified \(D_2\) has different far fields for every real \(k'>0\) and every \(d'\in S^{n-1}\).

Suppose it matches. In the cylinder the nontrivial real analytic solution \(v=\Re U_1(k',d')\) vanishes on the modified graph, by the common exterior equality and continuity. Its restriction to the old analytic graph vanishes on the unchanged open collar of \(B\), hence on all of \(B\). In analytic graph coordinates it factors as
\[
                  v(x)=(x_n-f(y))\,H(x)
\]
with \(H\) analytic near the old graph. On the modified graph above every point where \(b\ne0\), \(H\) vanishes.

Choose an open ball in \(\{b\ne0\}\) tangent to its zero set, by centering it at any nonzero point and expanding to the nearest zero. Compact support in \(B\) ensures the contact point \(y_*\) is interior to \(B\). The one-sided sign gives \(\nabla b(y_*)=0\). At \(p=(y_*,f(y_*))\) let \(L\) be the linear part of \(x_n-f(y)\) in translated coordinates. Let \(Q\) be the lowest nonzero homogeneous term of \(H\) there. Every projected direction pointing strictly into the tangent ball has a short ray in \(\{b\ne0\}\). Its lift to the modified graph has initial velocity \((e,\nabla f(y_*)\cdot e)\), because \(\nabla b(y_*)=0\). Vanishing of \(H\) on that lift gives \(Q(e,\nabla f(y_*)\cdot e)=0\). These vectors fill an open cone in \(\ker L\). Polynomial continuation on the hyperplane shows \(L\mid Q\).

The first nonzero homogeneous term of \(v\) is \(LQ\). It is harmonic by the Helmholtz equation, and it is divisible by \(L^2\). A harmonic polynomial with such a factor has zero Cauchy data on \(L=0\), so is zero. This contradiction proves the claim. The argument uses only \(C^1\) regularity of the modified graph at the contact point. It works also for any competing obstacle whose exterior contains the cylinder and sees the whole modified patch from the unbounded common exterior. The original matching assumption is one way to obtain the old analytic patch.

## A necessary condition on both physical quadratures for smooth deformations

Let \(T_t=\mathrm{id}+tV+o(t)\) in \(C^1\) on an enclosure, with \(T_t\) ambient diffeomorphisms carrying the two arrays to admissible arrays. Assume continuity of these deformations in \(C^2\), for instance \(T_t=\mathrm{id}+tV\) for a smooth \(V\) with bounded derivative. Then \(C_t=T_t C\) is a discrepancy component of the new pair. Write \(\lambda=k^2\), \(K=\ker(-\Delta_C^D-\lambda)\) over the reals, and
\[
              P=\operatorname{span}_{\mathbb R}
                  \{\Re U_1(k,d)|_C,\ \Im U_1(k,d)|_C\}\subset K .
\]
The two quadratures are independent. A real linear relation would continue to the exterior where the corresponding incident sinusoid cannot decay. Each restriction is in \(H^1_0(C)\) by truncating its positive and negative parts away from zero, using continuity and the continuous zero trace on \(\partial C\).

Put \(A_V=(\operatorname{div}V)I-DV-DV^T\). The first variation of the Dirichlet forms at \(\lambda\) is the symmetric bilinear form
\[
 H_V(u,z)=\int_C \big[(A_V\nabla u)\cdot\nabla z
                  -\lambda(\operatorname{div}V)uz\big]\,dx,\qquad u,z\in K .
\]
If the deformed pairs match along any sequence \(t_j\to0,\ t_j\ne0\), at real waves \((k_j,d_j)\to(k,d)\), then there is a real \(\mu\) such that
\[
 H_V(u,z)=\mu\int_C uz\,dx
       \quad\text{for every }u\in P,\ z\in K.                 \tag{1}
\]
Thus \(P\) lies in one eigenspace of the finite symmetric matrix representing \(H_V\) in an \(L^2(C)\)-orthonormal basis of \(K\). The directions \(d_j\) may approach \(d\) at any rate.

To prove (1), pull back either matching quadrature to \(w_j\in H^1_0(C)\). The pulled-back energy and mass forms satisfy
\[
 a_j=a_0+t_j a'_V+o(|t_j|),\qquad
 m_j=m_0+t_j m'_V+o(|t_j|)
\]
in form norm on \(H^1_0(C)\), by change of variables. Their derivatives give \(a'_V-\lambda m'_V=H_V\). Extension by zero to an enclosing ball gives compact Dirichlet resolvent on \(C\) even at irregular seams. Min–max comparison of the pulled-back Rayleigh quotients gives \(|k_j^2-\lambda|=O(|t_j|)\). Indeed only the finitely many indices in the isolated \(\lambda\)-cluster can approach \(\lambda\), and each quotient is distorted by factors \(1+O(|t_j|)\).

The pulled-back native fields converge in \(H^1\) on the enclosing truncated exterior of \(D_1\), hence on \(C\). To see this, extend the deformations with a cutoff to the identity near a larger enclosing sphere, keeping them unchanged on both arrays and on \(C\). On the fixed truncated native exterior the transformed Helmholtz energy and mass coefficients converge in \(L^\infty\), the spherical outgoing Dirichlet-to-Neumann map converges in operator norm near \(k>0\), and the plane-wave forcing there converges. Invertibility of the limiting exterior problem gives norm convergence of solutions. This uses smoothness of the native wall only. Thus \(w_j\to u\) for the corresponding unperturbed quadrature. Test \(a_j(w_j,z)=k_j^2m_j(w_j,z)\) against \(z\in K\) and subtract \(a_0(w_j,z)=\lambda m_0(w_j,z)\). Dividing by \(t_j\) and passing to a subsequence with \((k_j^2-\lambda)/t_j\to\mu\) proves (1) for both quadratures on the same subsequence.

For a velocity supported at the exposed smooth patch, integration by parts gives
\[
 H_V(u,z)=-\int_{\partial C\cap\operatorname{supp}V}
              (V\cdot\nu)\,\partial_\nu u\,\partial_\nu z\,dS .
\]
Indeed the mixed stress tensor of \(u,z\) is divergence free in the interior. Both gradients are normal on the smooth patch and the normal boundary term gives the displayed sign for the outward normal of \(C\). The support of \(V\) stays away from the rough seam. Related localized domain variations are studied by Dabrowski. [A localized domain perturbation which splits the spectrum of the Laplacian](https://www.sam.math.ethz.ch/sam_reports/reports_final/reports2017/2017-34_fp.pdf)

Take an \(L^2(C)\)-orthonormal basis \(u_1,u_2\) of \(P\). At a point where its conormal vector is nonzero, rotate the basis so that \(\partial_\nu u_2=0\) there. Shrink the patch so \(|\partial_\nu u_1|>2|\partial_\nu u_2|\) and \(|\partial_\nu u_1|\) is bounded below. Every normal speed of one sign supported there and nonzero on the wall then gives \(H_V(u_1,u_1)\ne H_V(u_2,u_2)\). This violates (1), even for a cavity eigenvalue of high multiplicity. The strict inequality persists under small \(C^1\) changes of \(V\) on the enclosure, including spatially analytic approximations that move both arrays. For instance convolution of a compactly supported smooth velocity with a narrow Gaussian gives globally real analytic bounded velocities with bounded derivatives and convergence in \(C^1\).

One velocity can handle every initial collision in a compact positive frequency band. Returning frequencies belong to the fixed discrete Dirichlet spectrum of \(C\). At each such frequency only finitely many real directions can return, since the restrictions of totals for distinct returning plane waves are linearly independent in the finite-dimensional cavity eigenspace. Independence follows by continuation of a putative linear relation to infinity and the positive squared mean of a nonzero sum of distinct plane exponentials along a generic ray. For each of the finitely many waves the nonzero-conormal set is open dense on the same exposed patch by Cauchy uniqueness. Choose a point in their intersection and shrink the patch to meet all of the strict inequalities above, using a separate orthonormal basis for each physical two-plane. A common one-signed bump and a sufficiently close analytic velocity approximation violate (1) at them all. If the perturbed pair had a collision somewhere in the band for arbitrarily small nonzero \(t\), compactness of the frequencies and directions and continuity of scattering would produce an initial collision contradicting (1). This proves separation for arbitrarily small nonzero amplitudes of either sign, including when the arrays cross or touch elsewhere. The lower bound obtained by taking the minimum over the compact wave band can tend to zero with \(t\).

## What the initial measurement supplies

For the fixed unequal shapes, first-order agreement in frequency would give a Dirichlet generalized eigenfunction forced by \(2kU_1\) on \(C\). Testing against \(U_1\) forces its positive mass to vanish. The joint frequency and incidence ideal even contains the frequency coordinate, which excludes compensation by nondifferentiable incidence retuning at fixed shapes. For nested shapes the signed difference of delay functionals is exactly \(2k\) times the positive shell mass. All three conclusions use variation of the forward problem away from the prescribed measurement. [Frequency identity](../frequency-crossing.md) · [Joint incidence ideal](../complex-incidence-collision-ideal.md) · [Nested delay ordering](../nested-delays.md)

Similarities explain why some changes of shape do carry a hypothetical match. A common translation preserves equality by multiplying both receiver patterns by the same phase. A common dilation by \(1+t\) carries a match to \(k/(1+t)\). On \(K\) the formula above indeed gives \(H_V=-2\lambda m_0\) for \(V(x)=x\). These exact families provide no further illumination of the original shapes at their fixed scale. An unconditional proof on this route would require a reason the original single column forces its frequency slope, or forces a return under a wall displacement satisfying one of the obstructions above. The Helmholtz and scattering identities used here supply neither implication.
