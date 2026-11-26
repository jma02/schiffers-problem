# Both physical quadratures must amplify at a compactly buried pocket

Let the filled smooth planar Jordan enclosures \(D_j\) converge in Hausdorff distance to a smooth Jordan solid \(Q\). Let \(K_j\Subset D_j^\circ\) be smooth sound-soft solids with connected exterior, and put \(L_j=D_j^\circ\setminus K_j\). All sets lie in a fixed ball \(B\). Fix a compact set \(E\Subset Q^\circ\). Assume that along every subsequence, every weak \(H^1_0(B)\) limit of zero-extended tests \(v_j\in H^1_0(L_j)\) vanishes almost everywhere outside \(E\). Mosco convergence to a strictly buried pocket gives this hypothesis. The one-sided formulation also permits incomplete recovery, disconnected limits and residual capacitary measures inside \(E\).

If the full complex far fields agree for a unit-amplitude traveling plane wave at every index, with \(0<k_j\le K<\infty\) and arbitrary incident directions \(d_j\), the *physical native total field of the inner solid* satisfies
\[
 \min_{\alpha\in\mathbb R}
 \big\|\Re(e^{-i\alpha}U_{K_j}(\,\cdot\,;k_j,d_j))\big\|_{L^2(L_j)}
 \longrightarrow\infty .                                                   \tag{1}
\]
Equivalently, the smaller eigenvalue of the real \(2\times2\) shell Gram matrix of \(\Re U_{K_j},\Im U_{K_j}\) tends to infinity. There is no size ratio, nodal count, or multiplicity bound in (1). In particular a sequence with a uniform shell mass bound for even one adaptively chosen unit phase cannot match indefinitely. For example, a common local \(L^2\) bound for the inner obstacles' native outgoing solutions on a fixed measurement ball, uniformly over a bounded band and directions, suffices to separate all sufficiently advanced pairs throughout that band. Such a bound is an additional physical hypothesis.

## Transfer of a wall moment through the shell

Extract a subsequence of matches with \(k_j\to k\) and \(d_j\to d\). At a match, exterior uniqueness identifies the two native totals outside \(D_j\). The inner solid is strictly buried at each finite index, so its own total solves the homogeneous Helmholtz equation in a neighborhood on *both* sides of \(\partial D_j\). Its trace there is zero and its derivative along the normal pointing out of \(D_j\) is the exterior conormal \(q_j=\partial_\nu U_{D_j}\). On \(\partial K_j\) the inner total has its native zero Dirichlet trace. Hence both real and imaginary shell restrictions are real Dirichlet eigenfunctions at \(k_j^2\). A unit real incident phase cannot vanish identically on an open fluid set, by unique continuation to infinity and the nondecaying incident plane wave. Poincaré on the common ball consequently gives \(k_j^2\ge\lambda_1(B)>0\).

Fix a smooth nonnegative \(h\) compactly supported in \(B\), with support disjoint from \(E\). Let \(b_j\) solve the ordinary real harmonic Dirichlet problem on \(L_j\), with value \(h\) on \(\partial D_j\) and zero on \(\partial K_j\). It lies between zero and \(\|h\|_\infty\). For \(U_j=U_{K_j}|_{L_j}\), Green's second identity gives the exact moment formula
\[
 \int_{\partial D_j}h q_j\,ds=-k_j^2\int_{L_j} b_j U_j\,dx.                \tag{2}
\]
The outward shell normal on its outer wall is exactly the normal used to define \(q_j\). On each inner wall both Dirichlet traces vanish, so both terms in Green's boundary integrand vanish regardless of the inner conormal.

We claim that these harmonic lifts have asymptotically zero overlap with *every* normalized shell eigenfunction at a bounded energy. Choose open sets \(E\Subset V\Subset V'\Subset B\setminus\operatorname{supp}h\), and a smooth cutoff \(\eta\) supported in \(V'\), equal to one on a neighborhood of \(\overline V\). The zero extension of \(\eta b_j\) belongs to \(H^1_0(L_j)\). Testing harmonicity with \(\eta^2 b_j\) gives its uniform energy bound, since \(b_j\) is bounded. Pass to a weak \(H^1\), strong \(L^2(B)\) limit \(b\) of \(\eta b_j\). It is nonnegative, supported in \(E\) up to null sets, and belongs to \(H^1_0(V)\) after restriction there.

On \(V\) the zero extensions of \(b_j\) are subharmonic. Indeed they are nonnegative harmonic functions in the fluid, with zero value along all walls there. Their outward derivatives on those walls are nonpositive. Integration by parts gives \(\int_V\nabla b_j\cdot\nabla\phi\le0\) for nonnegative smooth compactly supported tests \(\phi\), using the local zero extensions in this integral. Passing to the limit gives the same inequality for \(b\). Testing with \(b\) by nonnegative smooth approximation yields \(\int_V|\nabla b|^2\le0\), so \(b=0\). Consequently the full sequence \(b_j\) tends to zero in \(L^2(V)\).

For any real unit shell eigenmodes \(v_j\) at the bounded energies \(k_j^2\), the energy identity bounds their zero extensions in \(H^1_0(B)\). The one-sided hypothesis and \(L^2\) compactness give \(\|v_j\|_{L^2(B\setminus V)}\to0\). On \(V\) use the strong convergence just proved, and elsewhere use the uniform bound on \(b_j\). Thus \(\int_{L_j}b_j v_j\to0\), uniformly over the unit sphere of the full real eigenspace. The argument uses no identification of a limiting eigenfunction.

## Two exterior tests quantify the required amplification

Let \(q\) be the native conormal of \(Q\) at the limiting \((k,d)\). Its complex values span \(\mathbb R^2\) on every nonempty open reference wall arc. Otherwise some nonzero real phase of the exterior field has both Dirichlet and Neumann data zero on that arc. Boundary Cauchy uniqueness and continuation make the phase vanish throughout the exterior. At infinity its incident cosine has nondecaying extrema and the scattered part decays. Thus choose two smooth nonnegative physical tests \(h_1,h_2\), each supported in a small ball about a point of one such arc and away from \(E\), for which the two complex integrals \(\int_{\partial Q}h_mq\,ds\) are real-linearly independent.

For any fixed \(h_m\) a second Green identity on the *exterior* gives
\[
 \int_{\partial D_j}h_mq_j\,ds=
 \int_{B\setminus D_j}U_{D_j}(\Delta h_m+k_j^2 h_m)\,dx .
\]
The zero-extended enclosing totals converge strongly in \(L^2(B)\) to the enclosing reference total after taking a slightly larger truncation ball. This is the planar exterior stability for filled Hausdorff-convergent connected Jordan solids. Consequently the measured matrices \(M_j\), whose \(m\)-th rows consist of the real and imaginary parts of the moment for \(h_m\), converge to an invertible matrix. In particular \(\sigma_{\min}(M_j)\ge c>0\) eventually on this subsequence. This physical-coordinate convergence needs only fixed smooth tests. [Exterior compactness under filled Hausdorff convergence](a-large-rough-enclosure-separates-a-buried-disk-on-every-bounded-band.md)

Write \(\Pi_j\) for orthogonal projection in real \(L^2(L_j)\) onto its entire Dirichlet eigenspace at \(k_j^2\). Lift the two selected tests as above, and set
\[
 \epsilon_j^2=\|\Pi_j b_{j,1}\|_2^2+\|\Pi_j b_{j,2}\|_2^2 .
\]
The uniform overlap estimate gives \(\epsilon_j\to0\). Applying (2) to the real combination \(u_{j,\alpha}=\Re(e^{-i\alpha}U_j)\), whose coefficient vector \((\cos\alpha,\sin\alpha)\) has norm one, proves
\[
  \sigma_{\min}(M_j)
    \le k_j^2\epsilon_j\,\|u_{j,\alpha}\|_{L^2(L_j)}
      \qquad\text{for every }\alpha.                                    \tag{3}
\]
Every converging sequence of wave parameters admits this argument, with its own pair of fixed tests. This proves (1) on the full matching sequence. Formula (3) also gives a single-pair amplitude lower bound from two exterior moments, two harmonic Dirichlet solves and the resonant shell projection. When \(\epsilon_j=0\) and \(M_j\) is invertible it directly excludes the match.

## Divergence of the measured frequency slope

There is also an exterior consequence. Use the planar outgoing normalization \(u^s=e^{ik\rho}\rho^{-1/2}(A(\omega)+O(\rho^{-1}))\). Let \(A_j\) be the common pattern and \(G_j=\partial_k(A_{K_j}-A_{D_j})\) at the matching frequency, holding the incident direction fixed during differentiation. Then
\[
 \left|G_j(d_j)\right|+\|G_j\|_{L^2(\mathbb S^1)}\longrightarrow\infty,
 \qquad \|G_j\|_{C(\mathbb S^1)}\longrightarrow\infty .                    \tag{4}
\]
In particular a common bound on the inner and outer one-wave frequency slopes in the uniform norm excludes late matches. The derivative is an additional observable.

Indeed on a circle \(S\) strictly enclosing both obstacles let \(U\) denote their common total and \(w=\partial_k(U_{K_j}-U_{D_j})\). At the matching frequency \(w\) satisfies homogeneous Helmholtz outside \(S\) and is outgoing with far field \(G_j\). To see the radiation condition, write the scattered difference as the outgoing solution operator at \(S\) applied to its trace. The trace is zero at the match, so only the derivative of the trace survives on differentiating. With \(\partial_\rho\) directed out from the circle, the differentiated Green identity in each native exterior, subtracted at equality, gives
\[
  2k_j\int_{L_j}|U_j|^2\,dx
   =\int_S\big(w\partial_\rho\overline U-\overline U\partial_\rho w\big)\,ds
   =c_{k_j}^{-1}G_j(d_j)-2ik_j\int_{\mathbb S^1}
                     G_j(\omega)\overline{A_j(\omega)}\,d\omega ,
 \qquad c_k=\frac{e^{i\pi/4}}{\sqrt{8\pi k}} .                            \tag{5}
\]
For the last equality, pairing \(w\) against \(e^{-ik_jd_j\cdot x}\) in the surface integral gives \(c_{k_j}^{-1}G_j(d_j)\) by the exterior representation of \(w\) with the outgoing fundamental solution \(iH_0^{(1)}/4\). Pairing it against the conjugate of the common scattered field allows the circle to be sent to infinity. The outgoing asymptotics and their radial derivatives give the second term in (5). This directly expresses the delay difference through the forward frequency slope and a bounded angular test of the full slope. [Differentiability and the outgoing difference](frequency-crossing.md) · [Nested delay identity](nested-delays.md) · [Hankel large-argument asymptotics](https://dlmf.nist.gov/10.17)

The common \(A_j\) have uniformly bounded \(L^2\) norms since they are the far fields of the enclosing solids. Exterior compactness gives bounded enclosing Cauchy data on \(S\), and the same exterior representation bounds the far fields uniformly. All \(k_j\) stay in a compact positive interval. The left side of (5) diverges by (1), so Cauchy–Schwarz in (5) gives (4). The earlier strict delay ordering yields a positive slope functional at each nested collision. The buried-pocket condition forces its divergence on a fixed bounded frequency band.

Earlier reflected-ray estimates prove large near fields at high frequency for geometrically different buried-source configurations. Here the frequency stays bounded, the compact pocket can have any size strictly inside the limiting enclosure, and the smaller physical quadrature must amplify. The conclusion is necessary for equality of the two far fields. Sequences with unbounded amplification remain available to the sign and other geometric tests. [Reflected-ray amplification](reflected-rays-and-buried-rival-far-field-gaps.md) · [An exact ceiling for the disk sign test](a-ceiling-on-the-disk-conormal-sign-test.md)
