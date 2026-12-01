# What an exposed-wall pole can detect

An outgoing Green pole on a rival wall annihilates the common sphere data. Its pairing with the incident residual is the native plane total at the pole. A normal dipole tests a derivative and requires a correction elsewhere on the wall. Together these sources give a complete test on any one exposed patch, for crossing as well as nested obstacles. In a physical resonant annulus the minimum correction norm grows as the inverse three-halves power of the window width.

## Sphere tests supported on an exposed wall

Fix a positive wavenumber and two bounded sound-soft solids with one-sided \(C^2\) walls and connected exteriors. On the enclosing sphere \(S=S_R\), let \(W\) be the space of outgoing residuals of the common interior field pairs \(V\). Write \(K\) for the obstacle whose exterior \(E_K\) contains the wall patch being probed. Take a relatively open piece \(\Gamma\) of the other wall, accessible from the unbounded common exterior and contained in \(E_K\). Both sides of \(\Gamma\) belong locally to \(E_K\). Choose two nonempty, disjoint, relatively open patches \(A,P\) with compact closures in \(\Gamma\), and fix a continuous unit normal \(\nu\). The native component of every common field vanishes on \(\Gamma\). [Definition and finite dimensionality of \(W\)](common-sphere-test.md)

For smooth sphere residual \(s=q-T^+f\), let \(u_s\) be its native solution inside \(S\), with zero trace on \(\partial K\). If \(G_K\) is the outgoing Dirichlet Green kernel of \(-\Delta-k^2\), then

\[
 u_s(y)=\int_S G_K(x,y)s(x)\,dS_x\quad(y\in E_K\cap B_R).
 \tag{1}
\]

Indeed, Green's formula for the two fields gives \(\int_S (G_K q-f\partial_rG_K)\). The outgoing derivative of \(G_K\) on \(S\) is \(T^+G_K\), and \(T^+\) is symmetric in the bilinear pairing by the exterior Green identity. Conversely the native single layer on \(S\) in (1) has exactly the prescribed residual by its derivative jump. There is no choice of an inner Dirichlet inverse at the frequency. In particular \(u_{b_d}=U_K(\cdot,d)\), the physical total.

Choose a real field basis \(v_1,\ldots,v_h\) of the real common solutions, hence also a complex basis of \(V\), and write \(Q(y)=(\partial_\nu v_j(y))_{j=1}^h\) using their native components. Form the real matrix

\[
 M_P=\int_P Q(z)Q(z)^T\,dS_z .
\]

It is positive definite. A combination with zero conormal on an open subset of \(P\) already has zero pressure there. Cauchy uniqueness in the native domain, then agreement on the outer annulus and continuation in the other domain, kills the whole pair.

For each \(p\in A\), two sphere functionals annihilate \(W\).

\[
 \begin{split}
 L_p(s)&=u_s(p),\\
 D_{p,P}(s)&=\partial_\nu u_s(p)-
        Q(p)^TM_P^{-1}\int_P Q(z)\partial_\nu u_s(z)\,dS_z .
 \end{split} \tag{2}
\]

For \(h=0\), omit the correction. Formula (1) represents these functionals by native Green monopoles and normal dipoles on the enclosing sphere. In (2), the first trace of each common mode vanishes and the second term exactly reproduces its conormal.

**Completeness on one patch.** If both tests vanish for every \(p\in A\), put \(a=M_P^{-1}\int_P Q\partial_\nu u_s\). On \(A\) the field \(u_s-\sum a_jv_j\) has zero pressure and conormal. Unique continuation gives equality on the entire connected truncated native exterior. Taking the sphere residual puts \(s\in W\). Thus whenever a prescribed plane distinguishes the geometries, some test in (2) detects it, even with \(A,P\) chosen in advance on an arbitrarily small exposed patch. This conditional detection statement does not require opening or gluing crossing chambers. Both fields used on the patch are native to \(K\). At an actual match all the tests vanish, including the dipole tests where \(\partial_\nu U_K(p,d)\ne0\).

**Approximation by polynomial sphere tests.** Let \(\psi\) be the smooth sphere kernel of either test in (2), and let \(w_j\) be the sphere residual of \(v_j\). Choose spherical harmonics \(r_i\) so \(H_{ji}=\int_S w_j r_i\) is invertible. Such a finite choice exists because harmonic moments separate the \(h\) linearly independent residuals. For the spherical harmonic truncation \(P_N\) set

\[
 e_{Nj}=\int_S w_j P_N\psi,\qquad
 \psi_N=P_N\psi-\sum_i r_i(H^{-1}e_N)_i.
\]

Each polynomial \(\psi_N\) annihilates \(W\) exactly. Smooth harmonic truncation gives \(P_N\psi\to\psi\) in every fixed \(C^m(S)\) norm, and \(e_N\to0\) because \(\psi\) annihilates \(W\). Thus the polynomial pairings against \(b_d\) converge to the value in (2). A bare pole with \(U_K(p,d)\ne0\) yields a finite-degree separating test in this way. When \(U_K(p,d)=0\), every sequence converging to the pole kernel on the sphere has pairing tending to zero (already \(L^2(S)\) convergence suffices). The example below realizes this alternative on physical walls.

## Exact cost of the dipole correction

Suppose the correction to the unit dipole at \(p\) consists of an \(L^2(P)\) normal dipole density \(t\), with arbitrary additional monopoles supported on the exposed wall. The condition for annihilating \(W\) is \(\int_P Qt=Q(p)\) when the correction is subtracted. The monopoles have zero pairing with all the common modes. The unique minimum-norm choice is

\[
 t_*(z)=Q(z)^TM_P^{-1}Q(p),\qquad
 \|t_*\|_{L^2(P)}^2=Q(p)^TM_P^{-1}Q(p).
 \tag{3}
\]

Indeed any other choice differs by a function orthogonal to the real component functions of \(Q\) in the complex \(L^2\) space. In particular for every real vector \(a\) with \(a^TQ(p)\ne0\),

\[
 \|t\|_{L^2(P)}\ \ge \frac{|a^TQ(p)|}{\|a^T Q\|_{L^2(P)}}.
 \tag{4}
\]

On a window of diameter \(\epsilon\) and area \(O(\epsilon^{n-1})\), a common conormal bounded there by \(O(\epsilon^m)\) forces growth at least \(c\epsilon^{-m-(n-1)/2}\). This estimate concerns the wall correction in the specified source class.

There is a corresponding Runge obstruction on a strictly nested smooth pair. Suppose \(K\Subset O^\circ\), \(C=O^\circ\setminus K\) is connected, and \(\Sigma=\partial O\). Let \(\mathcal Q_C\) be the outer conormals of the full Dirichlet eigenspace of \(C\) at \(k^2\). The closure in \(L^2(\Sigma)\) of traces of native physical totals with smooth Herglotz incident densities is exactly \(\mathcal Q_C^\perp\).

Let \(h\) be orthogonal to the traces and form the outgoing native single layer on \(\Sigma\) with density \(\bar h\). Its far field at \(\theta\) is a nonzero constant times \(\int_\Sigma U_K(y,-\theta)\bar h(y)\,dS_y\) by mixed reciprocity. This vanishes at every direction by the orthogonality assumption and smooth dependence on direction. Rellich gives zero in \(E_O\). Continuity across \(\Sigma\) makes the interior field a Dirichlet eigenfunction on \(C\), including zero trace on \(\partial K\). The layer jump identifies \(\bar h\) with its outer conormal. Conversely the zero extension of any such mode to \(E_K\) is precisely the outgoing potential of its conormal, by the weak equation and exterior uniqueness. It has zero far field. Conjugation preserves the eigenspace, proving the claim. The argument identifies the extra moment conditions on a complete interface between the native and outer walls. [Mixed reciprocity derivation](05-reciprocity.md) · [Free-space Herglotz approximation](https://doi.org/10.1017/S0013091500000626)

In particular one can approximate an arbitrary \(L^2\) trace on \(\Sigma\setminus P\) while leaving a nonempty relatively open window \(P\) uncontrolled. Its missing trace must cancel every eigenspace moment. With a real basis of \(\mathcal Q_C\) in place of \(Q\), and \(b=\int_{\Sigma\setminus P}Qf\) for the target trace \(f\), the sharp infimum of limiting window norms is \((b^TM_P^{-1}\bar b)^{1/2}\). The completed target using the minimum-norm correction belongs to \(\mathcal Q_C^\perp\), so the density theorem attains this infimum in the limit. Conversely the moments of any approximating traces on the controlled portion tend to \(b\), forcing that lower bound by (3). For unit-mass approximate point evaluations around \(p\), the moments tend to \(Q(p)\). The full eigenspace on a nested shell can exceed the common continuable space used in (2).

**A sharp exponent on physical walls.** Use the genuine planar concentric disks of radii \(2,b\) at \(k=1\) from the [annular doublet calculation](common-sphere-test.md). Both order-one shell modes extend, and their outer conormals can be normalized as \(Q=(\cos\theta,\sin\theta)^T\). For \(p\) at angle \(\pi/2\) and \(P=\{|\theta|<\epsilon\}\), (3) gives exactly

\[
 \|t_*\|_{L^2(P)}=
 \big[b(\epsilon-\tfrac12\sin(2\epsilon))\big]^{-1/2}
 \sim \sqrt{\frac{3}{2b}}\,\epsilon^{-3/2}.
\]

The cross moment vanishes by oddness and \(b\int_{-\epsilon}^{\epsilon}\sin^2\theta\,d\theta=b(\epsilon-\tfrac12\sin(2\epsilon))\). Here the same exponent is sharp for localized Runge traces and corrected adjoint dipoles. These disks are distinguished by every plane.

## A bare pole can be blind for two actual obstacles

In the plane, at any prescribed \(k,d\), the two-window construction supplies a smooth sound-soft host \(K\) whose physical field has a simple exterior zero at \(p\). Take a large disk strictly containing \(K\) and \(p\). Move a point of its boundary to \(p\) by a smooth ambient isotopy supported away from \(K\). Such an isotopy is obtained by transporting a small ball along a smooth path in the connected native exterior with a compactly supported time-dependent vector field. The resulting smooth outer solid \(O\) strictly contains \(K\) and has \(p\in\partial O\). [Physical vortex construction, §9](../../Schiffer_Ansh/scratchpad/soft-outer-current-first-doublet.md)

The bare wall test at \(p\) gives exactly \(L_p(b_d)=0\) while its kernel \(G_K(\cdot,p)\) has the full fundamental pole there. The obstacles nevertheless give different columns. A simple planar zero is isolated, so nearby points of \(\partial O\) have nonzero native pressure and their monopoles separate this very pair. The example rules out deducing a nonzero pairing from a unit singular coefficient and accessibility at a specified point.

**Resonant examples with the same blind pole.** For this strengthening take the computer-assisted cubic example, whose wall lies in \(B_{2.525}(0)\) and whose simple vortex satisfies \(|p|>6.619495\) at the specified incidence. Write \(e=p/|p|\) and \(O_s=\overline B_s(p-se)\). These disks all have \(p\) on their boundary and increase to the open half-plane behind the tangent at \(p\), together with that point. Hence they strictly enclose \(K\) for all sufficiently large \(s\). The eigenvalues of \(C_s=O_s^\circ\setminus K\) vary continuously with \(s\) by smooth changes of variables fixing \(K\). At any fixed large \(s_0\), only finitely many eigenvalues lie below or at \(k^2\). For every index \(j\), a sufficiently large \(s\) allows \(j\) disjoint translates of a disk with first eigenvalue below \(k^2\) to fit in \(C_s\). Min-max then gives \(\lambda_j(C_s)<k^2\). Thus \(k^2=\lambda_j(C_s)\) occurs for arbitrarily high \(j\), at unbounded radii since any bounded subfamily has a uniform eigenvalue count. [Cubic vortex certificate and host bounds](../../Schiffer_Ansh/scratchpad/cubic-near-shadow-vortex.md)

At each such radius the sphere space is nonzero when the enclosing spheres are chosen concentric with \(O_s\) and sufficiently close to it. Every shell eigenfunction extends to a full exterior collar of the outer circle by analytic Dirichlet boundary regularity and analytic continuation across the circle. Finitely many basis elements admit a common collar by compactness. Their restrictions on its exterior side supply the field for the outer obstacle, so all shell modes enter \(V\). The same unit Green pole at \(p\) misses the plane for every one of these resonant pairs. Rotation and dilation give the construction at any prescribed planar \(k,d\). This argument gives unbounded spectral index and makes no multiplicity claim beyond nonzero resonance.

**A blind pole at multiplicity at least two.** Let \(T\) rotate the plane by \(2\pi/3\) around the origin. From the same cubic host and exterior vortex construct the native solid

\[
 K_L=\bigcup_{j=0}^2 T^j(Le+K),\qquad e=p/|p|.
\]

For large \(L\) these three smooth components are disjoint. In fixed coordinates \(z=x-Le\) near \(p\), their total, multiplied by \(e^{-ikLe\cdot d}\), converges in \(C^1\) to \(U_K(z,d)\). Indeed, represent scattering by a sum of three native outgoing solutions with unknown boundary inputs on the separate components. On any other component the value of such a solution, with its first local derivatives, is \(O(L^{-1/2})\) times a fixed boundary data norm, by the radiating Green representation on a fixed surrounding curve. Translation and rotation preserve these estimates. The three coupled boundary equations therefore invert by a norm-convergent Neumann series on the product of the component trace spaces. The same estimate holds for the returned field on a closed ball about \(p\) in base coordinates. Smooth dependence of the kernels on the placement gives continuity in \(L\). This is the separated-copy estimate used in the [multiple-vortex construction, §9](../../Schiffer_Ansh/scratchpad/soft-outer-current-first-doublet.md).

Since the original zero is simple, for large \(L\) there is a unique nearby simple zero \(p_L=Le+p+O(L^{-1/2})\) of the physical three-component total. To see uniqueness, shrink the reference ball so the derivative differs from its invertible central derivative by less than half its least singular value. The perturbation then preserves injectivity and the nonzero boundary degree. Uniqueness and continuity of the fields give continuity of \(p_L\). Set \(R_L=|p_L|\) and take \(O_L=\overline B_{R_L}(0)\). Now \(R_L=L+|p|+O(L^{-1/2})\), while all three solids lie in \(\overline B_{L+2.525}(0)\). The outer wall strictly encloses them, passes through the simple zero, and preserves the threefold symmetry.

On \(C_L=B_{R_L}(0)\setminus K_L\), restrict the Dirichlet Laplacian to the character \(v(Tx)=e^{2\pi i/3}v(x)\). Its ordered eigenvalues are continuous in \(L\). Locally the domains are related by a continuous family of smooth changes of variables commuting with \(T\), translating the three inner walls in their disjoint neighborhoods and moving the outer circle radially in its separate collar. The pulled-back Rayleigh quotients give continuity by min-max. The central disk \(B_{L-2.525}(0)\) lies in \(C_L\). Its character subspace has infinitely many Dirichlet modes (for example angular order one and all radial indices). Zero extension and dilation therefore bound every fixed-index shell character eigenvalue by a constant times \((L-2.525)^{-2}\). At a fixed initial \(L_0\), the character eigenvalues tend to infinity with their index. It follows that infinitely many indices attain \(k^2\) at some \(L\ge L_0\), with these placements unbounded by continuity and enclosure in a fixed disk on bounded placement intervals.

At every such placement complex conjugation supplies an independent eigenfunction in the other nonreal character. The circular collar argument puts both in \(V\), giving \(h\ge2\). The Green monopole at \(p_L\) has unit singular coefficient and exactly zero pairing with \(b_d\). Nearby wall points still distinguish the two genuine obstacles. Thus the one-point obstruction persists even with room for both plane-wave quadratures. The construction gives a lower bound on multiplicity. The rotational symmetry would also replicate any actual column match in three incident directions. The geometric premise is the existing computer-assisted vortex outside the convex hull of the cubic host.

For the general pair, excluding a zero on an entire exposed patch together with the conormal identity in (2) still requires information tying the continued common modes to the prescribed traveling wave. Neither the localization of a pole nor the freedom to put its compensating density in a smaller window forces a nonzero pairing. The formulas do not prove unrestricted uniqueness.
