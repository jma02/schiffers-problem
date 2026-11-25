# Local deformations that preserve an exact shell doublet and break every plane-wave match

Let \(K\Subset O\) be bounded \(C^2\) sound-soft solids with connected exteriors and connected shell \(C=O\setminus\overline K\) in \(\mathbb R^n\), \(n\ge2\). Fix \(k>0\) such that \(k^2\) has *exactly* multiplicity two in the Dirichlet spectrum of \(C\). The outer obstacle \(O\) and this double eigenvalue will both stay fixed.

Fix any point \(x\in\partial K\), any open neighborhood \(P\) of that point, and any positive finite integer \(s\). There is a real analytic \(s\)-parameter family of deformations \(K_a\), for small \(a\in\mathbb R^s\), supported in \(P\), with \(K_0=K\) and \(s\) independent normal velocities at zero. The shell \(O\setminus\overline K_a\) has \(k^2\) as an exact doublet, of the same index, for every \(a\). There are constants \(c,\delta>0\) such that for every sufficiently small nonzero \(a\),
\[
  \inf_{\substack{|k'-k|\le\delta\\d\in S^{n-1}}}
  \|F_O(k',d)-F_{K_a}(k',d)\|_{L^2(S^{n-1})}\ \ge c\,|a| .
\]
Here each \(F\) is the full observed far-field column of one actual plane-wave experiment. No geometric symmetry or entirely extendible shell eigenfunction is assumed. If the original pair already differs in every direction at \(k\), the left side is bounded below by a positive constant independent of small \(a\), by compactness.

**Wall controls.** Take an orthonormal real eigenbasis \(\phi_1,\phi_2\), and write \(b_i=\partial_{\nu_K}\phi_i\) on the inner wall, where \(\nu_K\) points into the shell. Flatten a coordinate patch as a \(C^2\) graph and use smooth compactly supported vertical translations with an ambient cutoff. Its normal speed is the smooth scalar height speed times a continuous nonzero factor. All perturbed walls are \(C^2\), with real analytic dependence on the finite deformation parameters after pullback.

The isolated two-mode Dirichlet cluster has a real analytic \(2\times2\) symmetric matrix representation near the origin, using the Riesz projection and an analytic orthonormal frame. At the double eigenvalue its derivative for a normal speed \(v\) is the inner-wall Hadamard matrix
\[
                    H(v)_{ij}=\int_{\partial K} v b_i b_j\,dS .
\]
The sign is positive for motion into the shell. Changes of frame do not alter the formula at the scalar matrix. These three real functionals on speeds are independent even when restricted to any nonempty wall patch. A nontrivial quadratic identity in \(b_1,b_2\) would force their projective ratio into a finite set. On a small open part where \(b_1\ne0\), this would force a constant ratio, contrary to Dirichlet Cauchy uniqueness for the corresponding real eigenfunction. Boundary regularity gives continuous conormals; no conormal can vanish identically on an open patch. Three smooth correcting bump functions with independent Hadamard matrices therefore exist in any chosen patch. Smooth speeds supported there with \(H(v)=0\) form an infinite-dimensional space.

**Localizing the velocities.** Suppose the original pair matches at \(d_*\). This is the only possible orientation. The map \(G:d\mapsto F_O(k,d)-F_K(k,d)\) has injective real tangential derivative at \(d_*\). The interior-layer proof gives both facts. Indeed a vanished first directional derivative supplies a matching affine-times-plane wave, its opposite-atom conjugate, and both ordinary returning waves, requiring at least four independent shell modes. [Interior-layer and angular-jet proof](finite-list-interior-layer-test.md)

Let \(T(v)\) be the shape derivative of \(F_K(k,d_*)\) at the inner obstacle. It is injective on real continuous normal velocities induced by the smooth controls above. Its physical outgoing derivative has Dirichlet value \(-v\,q\), where \(q=\partial_{\nu_K}U_K\). A zero far field gives a zero derivative field by Rellich and hence \(vq=0\). The nonzero set of \(q\) is dense by boundary Cauchy uniqueness. In particular the space
\[
              \mathcal B=\{v:T(v)\in\operatorname{ran}D_dG(d_*)\}
\]
has real dimension at most \(n-1\). One may choose a smaller patch \(P'\subset P\), still containing \(x\), in which no nonzero element of \(\mathcal B\) is supported. Indeed the subspaces of \(\mathcal B\) supported in a decreasing sequence of closed neighborhoods of \(x\) eventually stabilize; their intersection is zero since a continuous function cannot be supported at the single point. This proves a local constraint on *all* velocities in \(P'\), not merely on a chosen finite list.

Choose \(s\) independent test speeds in \(P'\) satisfying \(H(v)=0\), and add three controls there for the full symmetric matrix. The ordinary analytic implicit function theorem corrects the three added control parameters by \(O(|a|^2)\) so that the cluster matrix remains exactly \(k^2 I\). Spectral isolation preserves both its multiplicity and its index. This constructs the claimed family. If the pair was already distinguishable at every incidence, the same construction needs no exceptional velocity space.

**Frequency, angle and shape cannot cancel to first order.** At a matching base write \(U\) for the common total on the outer exterior, continued into \(C\) using \(K\). Suppose a combined velocity \((v,\dot k,\dot d)\) of the constructed family has vanishing derivative of the column difference. In the outer exterior the two total derivatives agree by Rellich. To see this for varying \(k\), differentiate the exterior representation of their *difference* on a fixed enclosing sphere. Its undifferentiated exterior Cauchy data are zero at the match, so the derivative of the outgoing kernel makes no contribution. The common derivative thus has zero trace on the fixed outer wall. Its continuation \(\dot U\) through the shell from the perturbed inner obstacle obeys
\[
  (-\Delta-k^2)\dot U=2k\dot k\,U,\qquad
  \dot U|_{\partial O}=0,\quad
  \dot U|_{\partial K}=-v q .
\]
Pair with \(\overline U\) in the shell, using the shell-outward normal \(-\nu_K\) on \(\partial K\). Green's identity gives
\[
              2k\dot k \int_C|U|^2
                    =\int_{\partial K}v|q|^2=0 .
\]
The last equality holds because \(U\) is in the complexified two-mode eigenspace and \(H(v)=0\). Thus \(\dot k=0\). Vanishing column derivative now requires \(T(v)=D_dG\,\dot d\); the small-support property forces \(v=0\), and injectivity of \(D_dG\) gives \(\dot d=0\).

The derivative of the column-difference map from all the finite real variables \((a,k',d)\) to \(L^2(S^{n-1})\) is therefore bounded below at \((0,k,d_*)\). Differentiability gives a constant times \(|a|+|k'-k|+\operatorname{dist}(d,d_*)\) as a lower bound nearby. Outside a small direction neighborhood the unperturbed difference has a positive minimum at \(k\), and this persists by uniform continuity on the remaining compact direction set. This proves the quantitative conclusion.

This describes a deterministic way to break any prospective match while keeping the full spectral obstruction and holding the outer wall fixed. At the unmodified central shape the result gives no contradiction. [Previous construction using a pinned entire standing mode](../Schiffer_Ansh/scratchpad/soft-entire-chamber-doublet.md)

## Preserving the same doublet while clearing any prescribed compact wave band

The \(s\) velocities can instead be chosen so that the estimate \(c|a|\) holds for **every \(k'\) in any prescribed compact positive interval** \(I\), in all orientations, while the shell doublet is still pinned at the original \(k\). This does not require the other shell resonances to be doublets.

Let \(Y=I\times S^{n-1}\). At \(a=0\) the column difference \(G(y)\) vanishes at only finitely many \(y\in Y\). A returning frequency must be a shell Dirichlet eigenfrequency. At any fixed one, the number of returning directions is at most the complex eigenspace dimension: the returning physical totals are independent in the shell because a linear relation continues to the inner exterior, where its incident finite sum of distinct plane waves cannot be outgoing. For instance on a ray giving distinct dot products, its squared Cesàro mean is the sum of the squared coefficient magnitudes.

At each of these finitely many zeros \(y_j\) the map \(T_j:v\mapsto\partial_K F_K(v;y_j)\) is injective on the infinite-dimensional space of wall controls supported in any prescribed patch and satisfying \(H(v)=0\) for the *specified* doublet. Let \(N=n+s+1\). Choose \(N\) continuous real output functionals \(\pi\) on the realified angular \(L^2\) space so that every \(\pi T_j\) is onto \(\mathbb R^N\) on those supported controls. For a single \(j\), use \(N\) independent output vectors and continuous dual functionals. The nonvanishing of a finite determinant is an open dense condition on the \(N\)-tuple of functionals, so finitely many \(j\)'s can be handled together.

In a small closed wave chart at \(y_j\), \(S_j=\{\pi G(y)\}\) is compact subanalytic with dimension at most \(n\), by real analyticity of the wave-parameter map. Its tangent cone at zero has dimension at most \(n\). A generic \(s\)-plane in \(\mathbb R^N\) meets that cone only at zero. Indeed the cone directions have dimension at most \(n-1\); the \(s\)-planes passing through one such direction have codimension \(N-s\) in the Grassmannian. Surjectivity of \(\pi T_j\) now supplies a single tuple of \(s\) inner-wall velocities \(v_1,\ldots,v_s\) whose images are independent and span such an avoiding plane for every \(j\). For clarity, take a finite-dimensional control dictionary surjecting for all the finitely many \(j\); each avoidance condition is open dense in the \(s\)-fold dictionary, so their finite intersection is nonempty. [The tangent-cone method for common ambient deformations](../Schiffer_Ansh/scratchpad/common-deformation-one-wave-model.md)

Carry out the same three-bump implicit correction, preserving the exact shell doublet and the chosen linear velocities. If the asserted bound failed along \(a_l\to0\), compactness would give \(y_l\to y_j\) at a match and \(a_l/|a_l|\to u\) with \(|u|=1\). Joint differentiability in shape, uniformly for \(y_l\to y_j\), gives
\[
           \frac{\pi G(y_l)}{|a_l|}
               \longrightarrow \pi T_j\left(\sum_{\alpha=1}^s u_\alpha v_\alpha\right).
\]
This vector is nonzero by independence, lies in the chosen plane, and lies in the tangent cone to \(S_j\) by its definition. The contradiction gives the uniform lower bound. If there are no initial matches in \(Y\), ordinary compactness suffices. This strengthening selects the perturbation using \(I\); it does not give a single positive lower bound over an unbounded frequency range.
