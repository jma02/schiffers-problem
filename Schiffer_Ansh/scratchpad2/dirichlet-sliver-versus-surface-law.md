# What an ordinary thin sound-soft layer can reproduce at one prescribed direction

Let \(\Sigma=\partial B\) be a fixed smooth Jordan reporting curve. Write \(\nu\) for the normal pointing out of the bounded interior \(B\). Suppose the native field of a proposed sound-soft host continues as a Helmholtz solution \(U^+\) throughout the closed exterior of \(\Sigma\), with its original traveling incidence and outgoing scattered wave. At \(\Sigma\) let \(g=U^+|_\Sigma,\ h=-\partial_\nu U^+\), using the exterior-side derivative. The following tests use that single prescribed physical direction.

* If \(k^2\notin\sigma_D(B)\), let \(V\) be the regular free interior solution with trace \(g\) and \(\Lambda_Bg=\partial_\nu V\). For the proposed far field to be a limit of ordinary sound-soft obstacles supported in shrinking tubes about \(\Sigma\), it is necessary at every point where \(g\ne0\) that
\[
                      h+\Lambda_Bg=-m(s)g,\qquad m(s)\in[0,\infty).       \tag{1}
\]
  Any violation gives a positive far-field distance for all sufficiently thin material tubes, with no prescribed number of pieces, aperture width, or trapped-field bound. If \(g\) is nowhere zero and the data are smooth, this test is also sufficient for approximation by finite arrays of disjoint tiny sound-soft disks.
* For **any fixed regular analytic Jordan host \(D\)**, every \(k>0\) and prescribed incident direction, every sufficiently close but fixed inward parallel \(\Sigma_t\) violates the integrated form of (1). Consequently all ordinary sound-soft materials supported in a sufficiently thin neighborhood of that fixed parallel are separated from the true far field by a positive distance. The open deep cavity can be macroscopic. The thickness and far-field distance depend on the chosen parallel. The result includes \(k^2\in\sigma_D(D)\).
* In contrast, the [local lossless surface law](isolated-plane-local-surface-law.md) on the same inward parallel can reproduce the exact full column at only that prescribed real direction. Ordinary Dirichlet fillings also obey the finite-dimensional obstruction in Experiment 4, even without a thin-support assumption.

## Experiment 1. A pointwise signed-flux test without a bound on the hidden field

Take any sequence of admissible sound-soft materials \(K_j\subset N_{\eta_j}(\Sigma)\), \(\eta_j\downarrow0\), whose far fields converge in \(L^2(S^1)\) to that of \(U^+\). Zero-extend the physical Dirichlet fields \(U_j\) across the solid. They are uniformly locally bounded in \(H^1\). Here is the normalization argument, including the role of the excluded interior eigenvalue. In a large fixed ball containing the support with an exterior annular margin, an unbounded sequence of \(L^2\) norms could be divided by these norms. An intermediate circle in the free outer annulus has bounded normalized traces by interior elliptic regularity. The outgoing exterior Dirichlet solution on that circle bounds the normalized field on a larger ball, including its vanishing normalized incident part. Testing against a cutoff times the field gives the local Caccioppoli \(H^1\) bound, uniformly in the holes since that test vanishes on all of them. By compactness the normalized subsequence converges strongly in \(L^2\) on the original ball to a unit field. The limit outside \(\Sigma\) is outgoing with zero far field by convergence on that intermediate circle and the vanishing normalized data. Thus it vanishes there by Rellich. It is a free Helmholtz solution in \(B\), and its \(H^1\) trace there is zero. Nonresonance forces it to vanish also in \(B\), a contradiction. This proves the boundedness assertion. The same compactness without normalization identifies the limit as \(U^+\) outside and \(V\) inside.

Fix any real projection \(v_j\) of the total wave and any compactly supported nonnegative smooth weight \(\chi\). The admissible test \(\chi v_j\) gives
\[
    \int \chi(|\nabla v_j|^2-k^2v_j^2)+v_j\nabla\chi\cdot\nabla v_j=0.
\]
Pass to the limit by weighted weak lower semicontinuity of the gradient energy and strong local \(L^2\) convergence. Integrate the resulting inequality by parts on the two sides of \(\Sigma\). If \(g_\alpha,h_\alpha\) are the same real projections of the traces, then
\[
               \int_\Sigma \chi\, g_\alpha(h_\alpha+\Lambda_Bg_\alpha)\le0 .
\]
For smooth limiting data this holds pointwise for every real projection. At a nonzero complex trace regard \(g\) and \(h+\Lambda_Bg\) as vectors in \(\mathbb R^2\). A second vector whose projection product with the first is nonpositive in *every* direction must be its nonpositive scalar multiple: perturb a direction orthogonal to the first on both sides. This proves (1). If it fails, a sequence with tube thickness and far-field error both tending to zero would contradict the theorem, providing the asserted positive gap. No relation at a zero of \(g\) is asserted by this pointwise argument.

**What worked.** Testing a single physical wave in every real quadrature makes an integrated passivity inequality pointwise. Nonresonance bounds the field by excluding a normalized trapped state in the empty deep room. **Limit.** At a reporting surface with resonant interior, a normalized hidden eigenmode defeats this compactness argument.

## Experiment 2. A constructive converse where the trace stays nonzero

Assume (1) holds with continuous bounded \(m\ge0\) on all of \(\Sigma\). The two fields together solve the outgoing transmission equation \((-\Delta-k^2)U+m\, U\,\delta_\Sigma=0\), since their outward derivatives sum to \(-mg\). To approximate this real surface absorption-free potential, partition \(\Sigma\) into arclength cells of length \(\epsilon=|\Sigma|/N\) with centers \(x_j\). Use outer radius \(r=\epsilon/5\). These exterior balls are disjoint for large \(N\), by tubular smoothness. In cell \(j\) put one closed sound-soft disk of radius
\[
          r_j=r\,\exp[-2\pi/(\epsilon m(x_j))],
\]
omitting the disk where \(m(x_j)=0\). The arrays have connected exterior and lie in a shrinking material tube. If \(m\equiv0\), a single vanishing disk gives the same free limit.

Let \(w_\epsilon\) equal zero on the disks, one outside the outer balls, and the logarithmic radial interpolant in each annulus. It converges strongly to one in local \(L^2\), and its total squared gradient is \(\sum_j\epsilon m(x_j)\), uniformly bounded. Its gradient converges weakly to zero. The physical fields on these arrays are locally \(H^1\)-bounded by the same normalization argument as in Experiment 1, now without assuming bounded far fields: a normalized blowup limit is outgoing for vanishing incident wave, and the corrector equation derived next identifies its homogeneous limit as the zero field. One can first normalize the local ball norms, use the exterior-circle continuation and Caccioppoli estimates already proved, and apply the argument below to that bounded normalized sequence.

Test with \(w_\epsilon\zeta\) for smooth compactly supported \(\zeta\). The only new gradient term is evaluated by
\[
 \int\nabla w_\epsilon\cdot\nabla(\zeta U_\epsilon)
       =\sum_j\epsilon m(x_j)\fint_{\partial B_r(x_j)}\zeta U_\epsilon .
\]
This is the explicit annular flux identity and the inner circle term is zero. The term with \(U_\epsilon\nabla w_\epsilon\cdot\nabla\zeta\) tends to zero by weak gradient convergence and strong \(L^2\) convergence. The difference between each outer-circle average and the average on its arclength cell is bounded by \(C\|\nabla(\zeta U_\epsilon)\|_{L^2(B_{2\epsilon}(x_j))}\). Subtract the ball mean, flatten the curve at scale \(\epsilon\), and apply the ordinary trace and Poincaré inequalities on the rescaled fixed ball; in dimension two the gradient norm is invariant. The cells' enlarged balls have bounded overlap, so the weighted sum of these errors is \(O(\sqrt\epsilon)\). The traces of a locally \(H^1\)-bounded sequence converge strongly in \(L^2(\Sigma)\) along the compact subsequence. The sum hence converges to \(\int_\Sigma m\zeta U\). The other weak equation terms converge directly to their unperforated integrals. We obtain precisely the desired transmission equation. An outgoing homogeneous solution for finite real \(m\) has zero exterior by the imaginary flux identity and Rellich, then zero interior by its zero Cauchy data. This justifies the normalization argument and identifies the unique limit. Smooth convergence on an exterior reporting circle gives far-field convergence.

This gives necessity and sufficiency when \(g\) is nowhere zero, where (1) itself gives a smooth \(m\) from smooth data. The construction concerns convergence of columns, not exact equality for the approximating solids. Homogenization of Dirichlet perforations along a planar curve is also studied in [Borisov, Cardone and Durante, *Homogenization and norm-resolvent convergence for elliptic operators in a strip perforated along a curve*](https://www.cambridge.org/core/journals/proceedings-of-the-royal-society-of-edinburgh-section-a-mathematics/article/abs/homogenization-and-normresolvent-convergence-for-elliptic-operators-in-a-strip-perforated-along-a-curve/DBC52BF9FA81224760A216FB444AB5E8).

**What worked.** The two-dimensional logarithmic disk capacity realizes each nonnegative pointwise surface coefficient with ordinary smooth, separated, sound-soft material. **Limit.** At zeros of a general prescribed trace the scalar ratio may become unbounded; the bounded-coefficient construction requires a separate hypothesis there.

## Experiment 3. Every analytic host has inward interfaces that fail the test

Write \(\Gamma=\partial D\), \(B_t\) for the region inside its inward parallel at distance \(t\), and \(v\) for a real quadrature of the analytically continued true wave. Put \(q=\partial_{\nu_D}v|_\Gamma\). In transported arclength, \(g_t=v|_{\Sigma_t}=-tq+O(t^2)\), \(h_t=-\partial_{\nu_{B_t}}v|_{\Sigma_t}=-q+O(t)\), with smooth norms on the fixed curve. Let \(\Pi\) be orthogonal projection in real \(L^2(\Gamma)\) onto the outer conormals of the Dirichlet eigenspace of \(D\) at \(\lambda=k^2\); take \(\Pi=0\) if it is not an eigenvalue. Then for all sufficiently small \(t>0\),
\[
   \int_{\Sigma_t} g_t(h_t+\Lambda_{B_t}g_t)
             =t\|(I-\Pi)q\|_{L^2(\Gamma)}^2+O(t^2).                 \tag{2}
\]
To verify the resonant case, transport the inward domains by a smooth fixed vector field with displacement exactly \(-t\nu_D\) on \(\Gamma\), using a small diffeomorphism \(x\mapsto x+tX(x)\). The transported uniformly elliptic forms and mass forms depend real analytically on the scalar parameter. The isolated finite-rank spectral projection and diagonalization of the resulting real-analytic symmetric matrix provide real analytic eigenbranches \(\lambda_j(t),\phi_j(t)\) in this cluster, orthonormal in \(L^2(B_t)\). Uniform smooth elliptic regularity gives \(O(t)\) convergence of transported conormals. For smooth fixed coordinates one can differentiate the pulled-back boundary problem and bootstrap the resolvents on a contour. If \(q_j=\partial_{\nu_D}\phi_j(0)|_\Gamma\), the first-order matrix at this multiple eigenvalue is \(\int_\Gamma q_i q_j\). Indeed the Eulerian derivative \(\dot\phi_j\) has trace \(q_j\) on \(\Gamma\) for unit inward boundary speed, and satisfies \((-\Delta-\lambda)\dot\phi_j=\dot\lambda_j\phi_j\). Testing against each initial eigenvector gives \(\int_\Gamma q_iq_j=\dot\lambda_j\delta_{ij}\). This matrix is positive definite by Cauchy uniqueness; hence \(\lambda_j(t)=\lambda+t\gamma_j+O(t^2)\), \(\gamma_j=\|q_j\|_2^2>0\). All other spectral values stay separated, so \(k^2\notin\sigma_D(B_t)\) for all positive sufficiently small \(t\).

Lift \(g_t\) into \(B_t\) by any smooth function \(w_t\) of \(H^2\) norm \(O(t)\), using a fixed smooth extension after transport. With \(H_t=-\Delta_D\) on \(B_t\), \(L=-\Delta-\lambda\) the differential expression and \(Q(v)=\int(|\nabla v|^2-\lambda v^2)\), the free interior solution is \(w_t-(H_t-\lambda)^{-1}Lw_t\). Its energy is
\[
   \int_{\Sigma_t} g_t\Lambda_{B_t}g_t
      =Q(w_t)-\langle Lw_t,(H_t-\lambda)^{-1}Lw_t\rangle .
\]
The expression away from the cluster is \(O(t^2)\). For a cluster state,
\[
  \langle Lw_t,\phi_j(t)\rangle
     =(\lambda_j(t)-\lambda)\langle w_t,\phi_j(t)\rangle
       +\int_{\Sigma_t}g_t\,\partial_\nu\phi_j(t)
     =-t\langle q,q_j\rangle_\Gamma+O(t^2).
\]
Thus the singular contribution is \(-t\sum_j\langle q,q_j\rangle^2/\gamma_j+O(t^2)=-t\|\Pi q\|^2+O(t^2)\). The outer term is \(t\|q\|^2+O(t^2)\), proving (2). When the host is nonresonant only the bounded resolvent contribution occurs.

At least one of the two real physical quadratures has \(q\notin\operatorname{ran}\Pi\). Otherwise their conormals can each be matched by a host eigenfunction with zero Dirichlet data. Gluing both eigenfunctions to the genuine physical exterior gives an entire weak Helmholtz total field; subtract its traveling plane and apply outgoing uniqueness to obtain zero scattered field. The plane has nonzero modulus on the true wall, contradiction. Choose this quadrature in (2). For every sufficiently small fixed positive \(t\) the integral is strictly positive, contrary to Experiment 1. This supplies a nonzero far-field gap for all material contained in a sufficiently thin tube about that parallel, regardless of deep enclosed room size.

At the fixed \(k\) these conclusions are uniform over **all unit incident directions**. The sum of the squared complementary norms for the two native quadratures is continuous and positive on the compact direction sphere. The remainders in (2) are uniform because the native exterior solves and their analytic collar extensions form a bounded family on a slightly smaller collar. For example apply the analytic Dirichlet boundary estimates on fixed charts with their uniform exterior Sobolev bound. The compactness proof of the gap also permits \(d_j\to d_*\) since the incident planes and the true far fields converge. The permitted material thickness and gap depend on the fixed surface; neither is asserted uniform as \(t\) tends to zero.

More generally take a fixed smooth inward normal speed \(a(s)\ge0\) which is positive on some open wall patch. The reporting surface is the normal graph \(x-ta(x)\nu_D(x)\). The same calculation gives
\[
 \int_{\Sigma_t}g_t(h_t+\Lambda_{B_t}g_t)
     =t\,\operatorname{dist}^2_{L^2(a\,ds)}
         (q,\{\partial_\nu\phi:\phi\in\ker(H_D-\lambda)\})+O(t^2).
\]
Indeed \(g_t=-ta q+O(t^2)\), and the differentiated cluster Gram becomes \(\int_\Gamma a q_iq_j\). It remains positive definite by Cauchy uniqueness on the open patch. Equality of a native conormal to a combination of eigentraces on that patch gives equality along the whole connected analytic wall by the identity theorem, so the same gluing contradiction applies. Zeros of the speed on other patches are allowed.

**What worked.** At a host resonance the empty-room impedance cancels precisely the squared projection onto the eigenspace conormals to first order. One prescribed traveling wave always leaves a nonzero complementary component in at least one quadrature. **Limit.** Solids distributed through the interior instead of concentrated about this one fixed surface fall outside the conclusion.

## Experiment 4. A finite-dimensional obstruction for every ordinary hidden filling

Now let any ordinary sound-soft solid \(K\) be buried inside \(B\), with arbitrary shape. For each transmitted real Helmholtz field \(v\) in \(A=B\setminus K\) let \(f=v|_\Sigma,\ Hf=-\partial_\nu v|_\Sigma\), with the same inward sign as above. For an independent set of imposed traces one can use any actual transmitted solutions; no invertibility of the Dirichlet problem at \(k\) is needed. On their span,
\[
       \langle f,H f\rangle=-\int_A(|\nabla v|^2-k^2v^2).
\]
The matrix formed on these traces is symmetric by the pairwise Green identity. A positive subspace of dimension \(r\) therefore zero-extends through \(K\) to an \(r\)-dimensional strictly negative subspace in \(H^1(B)\). Its dimension is at most the number \(N^N_{<}(B,k^2)\) of Neumann levels of the empty \(B\) strictly below \(k^2\). Consequently the positive differential surface law in the [control construction](isolated-plane-local-surface-law.md) cannot be approximated uniformly on any fixed \(N^N_{<}+1\) independent traces by ordinary sound-soft fillings, even if they leave large nearly trapped cavities. In an orthonormal test basis the matrix error is at least the least eigenvalue of the target positive compression. This is a test of a law on multiple boundary inputs; it does not treat those inputs as measurements of the original plane wave.

For that one measured wave alone the two real quadratures already give a positive definite exterior flux matrix on a sufficiently short reporting collar, by coercivity of the zero-outer-wall collar form. Thus approximating both physical Cauchy pairs on that interface requires at least **two** negative directions of the hidden room's mixed form (Dirichlet on the inner material, free trace on the reporting surface). For example, suppose all deep core of \(B\) at distance at least \(s\) from \(\Sigma\) is material. Zero-extend across \(K\) in the whole inward collar. The normal-ray integrals give \(\|v\|_2^2\le C s^2\|\nabla v\|_2^2\) and \(\|f\|_{L^2(\Sigma)}^2\le Cs\|\nabla v\|_2^2\), with \(C\) uniform for small \(s\) by bounded normal Jacobians. Hence \(\langle f,Hf\rangle\le-cs^{-1}\|f\|_2^2\) for small \(s\). This cannot approximate the positive work of even one nonzero physical quadrature. This deep-filled situation differs from Experiment 1, where only the material lies near \(\Sigma\) and the deep room is free.

**What worked.** Min–max bounds the positive index of every Dirichlet filling by the same empty-room count. A genuinely thin fluid layer has the opposite impedance sign and a diverging \(1/s\) bound. **Limit.** Two physical Cauchy channels alone cannot invoke the higher-dimensional obstruction when the hidden room has two or more negative directions. The thin-material result handles a macroscopic empty room by a separate interface test.

## Higher dimensions

Experiments 1, 3 and 4 work in every dimension \(n\ge2\) for a bounded smooth reporting interior with connected exterior and compact smooth boundary, and, in Experiment 3, a connected real-analytic true boundary. The trace compactness, local energy inequality and Hadamard conormal Gram use the usual hypersurface measure. For Experiment 2 in \(n\ge3\), take a quasi-uniform surface mesh with cells of area \(A_j\asymp\epsilon^{n-1}\), centres separated by \(c\epsilon\), and disjoint outer balls of a smaller fixed radius \(r=c'\epsilon\). Such meshes follow for example by the surface Voronoi cells of a maximal separated net in fixed smooth charts. Set
\[
   r_j^{\,2-n}=r^{\,2-n}+
                 {(n-2)|S^{n-1}|\over m(x_j)A_j}
\]
where the density is positive, and omit the other balls. The radial harmonic corrector has annular energy \(m(x_j)A_j\). The trace-average error between an outer sphere and its surface cell is bounded by \(C\epsilon^{1-n/2}\|\nabla(\zeta U_\epsilon)\|_{L^2(B_{C\epsilon})}\) from a rescaled smooth patch trace inequality and the lower area bound on each cell. Weighting by the cell areas and summing with bounded overlap again gives an \(O(\sqrt\epsilon)\) error. All other parts of the proof are unchanged.
