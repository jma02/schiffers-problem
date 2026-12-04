# How many fixed positive receivers resolve a translated nested pair at the natural decay rate?

Fix a dimension \(n\ge2\). There are constants \(x_n>0\) and \(b_n>0\), depending only on \(n\), with the following property. Let \(K\Subset D\subset \overline B_R(0)\) be bounded sound-soft solids with \(C^2\) boundaries and connected exteriors. Prescribe one plane-wave direction \(d\) and \(k>0\) with \(kR\le x_n\). Write \(G=F_K(\cdot,d)-F_D(\cdot,d)\), and let \(G_c(\omega)=e^{ik(d-\omega)\cdot c}G(\omega)\) be the difference after a common arbitrary translation by \(c\). With normalized sphere measure \(d\sigma\), the same \(n\) smooth strictly positive masks in every experiment obey
\[
 w_j(\omega)=\frac{2+\omega_j}{3},\qquad
 \max_{1\le j\le n}\left|\int w_jG_c\,d\sigma\right|
 \ \ge\ b_n\,\frac{\|G\|_\infty}{\max(1,k|c|)^{(n-1)/2}} .
\]
No convexity, inner capacity lower bound, boundary derivative bound or lower bound on the thickness of the inclusion is imposed. The guaranteed value is positive for every proper strictly nested pair. For any \(n-1\) smooth strictly positive real masks, this same pair has arbitrarily distant common placements where **all** readings are \(O((k|c|)^{-(n+1)/2})\). Thus \(n\) is the minimum number of such masks for a uniform lower bound at the displayed decay rate. The lower statement concerns asymptotic decay and does not assert exact simultaneous zeros of \(n-1\) complex readings. The proof gives an existence threshold in each dimension. A separate three-dimensional estimate gives explicit electrical sizes.

## 1. An angular estimate

Set \(m=n-1\), \(r=k|c|\) and \(v=c/|c|\) when \(c\ne0\). The common incident phase \(e^{ikd\cdot c}\) does not affect moduli. For a constant angular pattern, let \(f(r)=\int e^{-ir\omega\cdot v}\,d\sigma\). This is real, independent of \(v\), and the readings are \((2f+i v_j f')/3\). For \(r\ge1\), \(y=r^{m/2}f\) satisfies
\[
   y''+\left(1-\frac{m(m-2)}{4r^2}\right)y=0.
\]
Consequently \(\mathcal E=y^2+(y')^2\) satisfies \(|\mathcal E'|\le |m(m-2)|\mathcal E/(4r^2)\), and \(\mathcal E(1)\ge\cos^2(1)\) by sphere averaging. For \(A=\max(2|f|,|f'|/\sqrt n)\),
\[
 \mathcal E(r)^{1/2}
 \le r^{m/2} A\sqrt{1/4+(\sqrt n+m/4)^2}.
\]
At least one coordinate has \(|v_j|\ge1/\sqrt n\). The maximum reading is therefore at least \(b_n^0 r^{-m/2}\), where
\[
    b_n^0=\frac{\cos(1)e^{-|m(m-2)|/8}}
                  {3\sqrt{1/4+(\sqrt n+m/4)^2}}.
\]
For \(0\le r\le1\) the real contribution \(2f/3\ge2\cos(1)/3\) suffices.

For \(M=m+2\) and all \(a\in C^M(S^m)\), the Fourier integral obeys
\[
   \left|\int a(\omega)e^{-ir\omega\cdot v}\,d\sigma\right|
     \le C_n\|a\|_{C^M}\,\max(1,r)^{-m/2}.
\]
To see uniformity in \(v\), rotate \(v\) to the pole. Caps of radius \(r^{-1/2}\) about each stationary point contribute \(O(r^{-m/2})\). On the neighboring smooth dyadic annuli of radius \(\rho\) the phase gradient has size comparable to \(\rho\). Integrating by parts \(M\) times against the gradient divided by its squared norm costs at most \(C_n \rho^m(r\rho^2)^{-M}\|a\|_{C^M}\) on each annulus, including the derivatives of its cutoff. The geometric series converges since \(2M>m\). The remaining region has nonzero phase gradient and costs \(O(r^{-M})\). The small-\(r\) bound is direct. Thus if \(G/G(d)\) is sufficiently close to one in \(C^M\), the lower bound follows with a dimension-only constant, for instance \(b_n=b_n^0/4\) after reducing the allowed error so that \(\|G\|_\infty\le2|G(d)|\).

For the converse take any fixed \(n-1\) smooth positive real functions \(u_i\). Apply Borsuk–Ulam to \(v\mapsto(u_i(v)|G(v)|)_{i=1}^{n-1}\) on \(S^{n-1}\). At the resulting \(v,-v\) the two leading stationary terms for each \(u_iG\) have equal magnitudes. Their relative phase is the same for every \(i\), as the \(u_i\) are positive real. The physical \(G\) below is everywhere nonzero. Along that fixed ray choose \(r_j\to\infty\) cancelling the two leading stationary terms exactly. The uniform two-pole expansion then gives the simultaneous \(O(r_j^{-m/2-1})\) remainder for these finitely many masks. [Sphere stationary-phase formula](nested-positive-receiver-translation-zeros.md)

## 2. Uniform static comparison on a fixed annulus

Scale lengths by \(R\), so the guard is \(\overline B_1\) and \(t=kR\). Use \(J\) for either scaled obstacle. Write \(U_J^e\) for the total field at incidence \(e\), and \(T_t\) for the exact outgoing exterior Dirichlet-to-Neumann map on \(S_4=\partial B_4\), with normal toward increasing radius. In \(\Omega_J=B_4\setminus J\), the variational form for \(U_J^e\) and the load are
\[
   a_{t,J}(u,v)=\int_{\Omega_J}(\nabla u\cdot\nabla\bar v-t^2u\bar v)
                     -\langle T_t u,v\rangle_{S_4},\qquad
   g_{t,e}=(\partial_\nu-T_t)e^{it e\cdot y}.
\]
The test space consists of \(H^1\) functions with zero trace on \(\partial J\). Extending each by zero in \(J\) gives \(\|v\|_{H^1}^2\le C_n(\|\nabla v\|_2^2+\|v\|_{L^2(S_4)}^2)\) uniformly, by the fixed-ball Poincaré inequality with boundary trace. The trace map on \(S_4\) is also uniformly bounded by using the free exterior collar.

For spherical degree \(\ell\), the exact \(T_t\) eigenvalue is
\[
   -\frac{\ell+n-2}{4}
       +t\,\frac{H^{(1)}_{\ell+(n-2)/2-1}(4t)}
                   {H^{(1)}_{\ell+(n-2)/2}(4t)} .
\]
The magnitude of the quotient is at most one if \(\ell+(n-2)/2\ge1/2\). The magnitude of \(H^{(1)}_\nu(x)\) is even in real order and is nondecreasing for \(\nu\ge0\) by the positive Nicholson integral. Hence the exact map differs from the static map there by at most \(t\) even in the \(L^2\) multiplier norm. Only the two-dimensional mean mode requires separate treatment. [Hankel recurrences and reflection in order](https://dlmf.nist.gov/10.6) · [Nicholson integral](https://dlmf.nist.gov/10.9.E30)

For \(n\ge3\), the static map is strictly negative including its mean. Real coercivity of the form is uniform in \(J\) and all sufficiently small \(t\). The zero-frequency total solution \(V_J=1-p_J\), where \(p_J\) is the Newtonian capacitary potential, has uniformly bounded \(H^1(\Omega_J)\) by coercivity and its fixed constant-wave load. Subtract the equations for \(U_J^e\) and \(V_J\). Both the change in load and the form residual are \(O_n(t)\) in the dual norm. Hence \(\|U_J^e-V_J\|_{H^1}\le C_n t\). On \(S_3\) we have \(1-p_J\ge1-3^{2-n}\) by comparison to the unit ball. All angular derivatives of orders \(1\) through \(M\) of the incident load are \(O_{n,M}(t)\). The left operator is independent of incidence, so the corresponding derivatives of \(U_J^e\) have \(H^1\) norms \(O_{n,M}(t)\). Here and below angular derivatives may be taken in finitely many sphere charts with smaller compact subcharts, or as iterated infinitesimal rotations.

## 3. Uniformity in the plane when logarithmic capacity can tend to zero

Let \(n=2\). Write \(-z_t\) for the exact mean-mode eigenvalue of \(T_t\). Small-argument cylinder asymptotics give \(s=\Re z_t\sim [4\log(1/t)]^{-1}\), \(|z_t|\le2s\), and \(\arg z_t=O(s)\). Use the hybrid map \(\widetilde T_t\) with this exact eigenvalue on constants and the static eigenvalues \(-|\ell|/4\) on all nonconstant modes. Set \(\tilde a\) to be the static energy form with this hybrid boundary map. Its real part is at least \(c s\|v\|_{H^1}^2\) by the preceding trace inequality. The exact form has the same lower bound up to reducing \(c\), since \(\|T_t-\widetilde T_t\|_{L^2\to L^2}\le t\) and \(t+t^2=o(s)\). [Cylinder functions at the origin](https://dlmf.nist.gov/10.8)

Let \(a_J=\operatorname{cap}_{\log}(J)\le1\) and \(\mu_J\) be its mass-one equilibrium measure. Set
\[
 \psi_J(y)=\int\log|y-z|\,d\mu_J(z)-\log a_J,\qquad
 C_J=\frac{z_t}{1/4+z_t\log(4/a_J)},\qquad V_J=C_J\psi_J .
\]
The function \(\psi_J\) is harmonic in the exterior, positive there and zero on the conductor. On \(S_4\) its mean is \(\log(4/a_J)\), its mean radial derivative is \(1/4\), and all nonconstant modes satisfy the static exterior DtN law, by the exterior Laurent expansion of the logarithmic potential. Thus \(\partial_\nu V_J-\widetilde T_t V_J=z_t\) exactly. The uniform coercivity gives \(\|V_J\|_{H^1}\le C\) because the load has size \(O(s)\). Since \(\log(4/a_J)>0\), \(|\arg C_J|\le2|\arg z_t|=O(s)\) uniformly. At \(S_3\), \(\psi_J\ge\log(2/a_J)\) and
\[
     |V_J|\ge
       \frac{s\log(2/a_J)}{1/4+2s\log(4/a_J)}\ge c s .
\]
For the last bound write \(\log(4/a_J)=\log(2/a_J)+\log2\) and use \(\log(2/a_J)\ge\log2\). This lower bound holds even when \(a_J\) is arbitrarily small compared with \(t\).

Subtract the hybrid problem for \(V_J\) from the exact native problem. The loaded difference from the constant incident plane is \(O(t)\), and the mass term and nonconstant modal error in the form applied to \(V_J\) are \(O(t)\). The exact coercivity implies \(\|U_J^e-V_J\|_{H^1}\le C t/s\). Every angular derivative of \(U_J^e\) from order one through \(M\) also has norm \(\le C_M t/s\) by direct differentiation of the incident load, whose constant term is independent of \(e\). We have retained the same mean DtN in both equations, so there is no \(O(s)\) error in this comparison.

## 4. Pass to the nested far-field difference and its capacity scale

In \(\tfrac52<|y|<\tfrac72\) there are no obstacles. Interior elliptic regularity upgrades the \(H^1\) difference and angular derivative bounds to the same order in sup norm on \(S_3\), uniformly in \(J\). For the difference equation the only interior source is a multiple of \(t^2 V_J\), with all required interior derivatives bounded uniformly by harmonicity and the established \(H^1\) bound. Let \(h_J=1-p_J\) in \(n\ge3\) and \(h_J=|C_J|\psi_J\) in \(n=2\). The bounds obtained so far imply on \(S_3\)
\[
  |U_J^e-h_J|\le\eta_n(t) h_J,\qquad
  |\partial_e^\alpha U_J^e|\le\eta_n(t) h_J,\quad 1\le|\alpha|\le M ,
  \qquad \eta_n(t)\longrightarrow0 .
\]
One may take \(O_{n,M}(t)\) in \(n\ge3\) and \(O_M(s+t/s^2)\) in the plane. Define \(H_J>0\) by \((\Delta+t^2)H_J=0\) in \(B_3\setminus J\), with value \(h_J\) on \(S_3\) and zero on \(\partial J\). For small \(t\) the Dirichlet maximum principle holds because \(t^2<\lambda_1(B_3)\). Applying it to all real projections of the differences shows that the same bounds hold in the region with \(H_J\) in place of \(h_J\). At the native wall the bounds hold for normal derivatives with \(\partial_\nu H_J\) in place of \(H_J\), by the one-sided derivative from the fluid for these zero traces. Also \(H_J\ge h_J\) and \(\partial_\nu H_J\ge\partial_\nu h_J>0\), by the same principle since \(h_J\) is harmonic.

Use scaled coordinates in the integral below and let \(\gamma_{n,k}\ne0\) be the far coefficient of the outgoing point fundamental solution, in the convention \(u^s\sim |x|^{-(n-1)/2}e^{ik|x|} F\). The bilinear Green identity and reciprocity give, up to a fixed sign depending on the far-field convention,
\[
 G(\omega)=\gamma_{n,k}R^{n-2}
       \int_{\partial D} U_K^d\,\partial_\nu U_D^{-\omega}\,dS.
\]
Here \(\partial D\) denotes the scaled outer wall and \(\nu\) points into its exterior. Indeed the corrective scattered solution in the outer exterior has prescribed trace from the inner total field on that wall, and Green's identity with the outer reciprocal total field evaluates its radiation. Only the original incident column is being measured.

Set \(P=\int_{\partial D} H_K\,\partial_\nu H_D\,dS>0\), in the same scaled coordinates. By the preceding physical estimates both factors in the undifferentiated integral divided by their positive references are within \(\eta_n(t)\) of one. Differentiating in \(\omega\) only acts on the reciprocal factor and costs \(O_{n,M}(\eta_n(t))P\) for each order one through \(M\). Thus \(G\) divided by the nonzero complex constant \(\pm\gamma_{n,k}R^{n-2}P\) tends to one in \(C^M\), uniformly over all proper strictly nested pairs. This proves §1's hypothesis and the theorem.

There is also a physical lower scale in terms of capacities. For \(n\ge3\), \(P\ge\operatorname{cap}(D)-\operatorname{cap}(K)\) in scaled coordinates. Integrate \((1-p_K)\partial_\nu(1-p_D)\) and use symmetry of the Newton kernel and \(p_D=1\) throughout \(K\). In the plane,
\[
     P\ge2\pi |C_D C_K|\log(a_D/a_K).
\]
In fact \((2\pi)^{-1}\partial_\nu\psi_D\,dS=d\mu_D\), and \(\int\psi_K\,d\mu_D=\log(a_D/a_K)\) by symmetry of the logarithmic kernel and the constant equilibrium potential throughout \(D\). These inequalities concern the scaled \(P\); the physical margin includes the factor \(|\gamma_{n,k}|R^{n-2}\). [Three-dimensional capacity comparison and Green identity](../scratchpad/one-angle-ordered-capacity-gap.md)

**Experiment outcome.** Radial Helmholtz energy gives a quantitative all-radius baseline. The static comparison on a fixed surrounding sphere puts every sufficiently small nested pair, including a vanishing increment, in its angular neighborhood. The planar constant outgoing mode needs its exact logarithmic impedance to make the comparison uniform as the material capacity collapses. This proof supplies a dimension-dependent size threshold without an explicit numerical value for each \(n\).

## 5. A necessary and sufficient test for masks adapted to a given pattern

At arbitrary frequency the following question has a sharp answer. Given a nontrivial smooth complex angular difference \(G\) on \(S^{n-1}\), may one choose fixed smooth strictly positive real masks from knowledge of \(G\), such that at least one reading is \(\ge c_G/\max(1,r)^{(n-1)/2}\) for every translation of dimensionless length \(r\)? This holds if and only if
\[
                    \min_{v\in S^{n-1}}\{|G(v)|+|G(-v)|\}>0 .
\]
When this condition holds, exactly \(n\) masks suffice and \(n-1\) always fail at the stated rate. When it fails, no finite number of smooth masks achieves the rate. In the small nested regime of §§1–4 the explicitly fixed masks are independent of \(G\). Here the masks can depend on the candidate difference. This mathematical test applies to any actual known pair of predicted columns at one illumination.

Necessity of the displayed condition follows by stationary phase along a ray where both coefficients vanish. Every fixed smooth mask gives \(O(r^{-(n+1)/2})\) on that ray. For the receiver count the Borsuk–Ulam argument of §1 still works in the presence of zeros. At a balanced pair for a bank of strictly positive masks, the displayed condition ensures that both \(G(v)\) and \(G(-v)\) are nonzero, and all leading terms can be cancelled at once.

For sufficiency write \(a=|G(v)|\), \(b=|G(-v)|\). Initially choose \(w_j=(C+v_j)/(C+1)\) as functions of the receiver variable \(v\), with \(C>1\). At the two stationary directions the vector of differences of the coefficient **magnitudes** is
\[
          \frac{C(a-b)\mathbf 1+(a+b)v}{C+1}.
\]
It can vanish only at \(v=\pm\mathbf 1/\sqrt n\). These two points give the same obstruction by antipodal reversal, and at most one value of \(C\) is exceptional since \(a+b>0\). Choose \(C\) from \(\{2,3\}\) to avoid it. Compactness gives a positive minimum for the maximum magnitude imbalance over the receivers. The reverse triangle inequality in the two-pole expansion now gives the claimed lower bound for all sufficiently large \(r\), uniformly in direction. Every sufficiently small \(C^{n+1}\) perturbation of the masks preserves this lower bound with half its coefficient on the same large-radius interval, by the uniform Fourier estimate in §1 applied to the perturbation times \(G\).

It remains to remove simultaneous zeros on one compact closed ball of translation vectors \(x\), using the readings \(L_j(x)=\int w_j(\omega)G(\omega)e^{-ix\cdot\omega}\,d\sigma\). At most one \(x\) can have its entire set of angular values \(G(\omega)e^{-ix\cdot\omega}\) on a real line through zero in \(\mathbb C\). Two such points \(x,y\) would make \(e^{-i(x-y)\cdot\omega}\) line-valued on an open patch on which \(G\ne0\); continuity would then make \((x-y)\cdot\omega\) constant on that patch, forcing \(x=y\). If the exceptional point exists in the ball and all readings vanish there, change one mask by an arbitrarily small smooth bump supported near a direction with nonzero angular value. That reading is now bounded away from zero in a neighborhood. All changes are taken small enough to preserve strict positivity and the large-radius margin.

The remaining common zero set for these masks in the ball is compact. For every point of it select two smooth real bump functions whose angular integrals against \(G(\omega)e^{-ix\cdot\omega}\) are real-linearly independent. Such functions are obtained by localization near two directions with noncollinear values, and independence persists on a neighborhood of the point. Use a finite collection covering the compact zero set. Permit each mask to vary independently by each of the finitely many bumps, with small real coefficients \(p\in\mathbb R^P\). Near the old zero set, the joint evaluation \((x,p)\mapsto (L_1(x,p),\ldots,L_n(x,p))\) has coefficient derivative of real rank \(2n\), by the two independent directions in each receiver block. On the rest of the compact ball the old maximum was bounded away from zero, after taking suitably smaller neighborhoods of the zero set. Thus all new common zeros for small \(p\) would belong to this submersion region.

The zero manifold in this region has dimension \(n+P-2n=P-n<P\). Its coefficient projection on a compact ball of positions and a small closed coefficient cube is closed and has empty interior. For the latter statement use finitely many local smooth charts on the compact zero set. A bounded Lipschitz image of a bounded subset of \(\mathbb R^{P-n}\) in \(\mathbb R^P\) cannot contain a ball, by covering it with cubes of side length tending to zero. Choose a rational coefficient vector in any resulting small open complementary set. The new masks have no common zero on the bounded ball and retain their large-radius lower bound. Compactness gives a positive margin over the finite radii as well. A common positive rescaling can ensure that all masks have values at most one. This is an existence and deterministic selection principle without probabilistic assumptions.

**Experiment outcome.** One opposing pair of true angular zeros is the exact obstruction to attaining the natural translation decay rate with a finite bank adapted to \(G\). The fixed all-geometry construction starts with a choice between two affine mask banks and uses small perturbations only to remove compact-radius coincidences. Its margin depends on the actual pattern.

## 6. Two fixed positive masks attain the next decay rate in every dimension

For each \(n\ge3\), reduce the dimension-dependent electrical-size threshold if necessary. Then just **two** fixed positive smooth masks give, uniformly over all the strictly nested obstacles from the opening theorem,
\[
     \max_{j=1,2}\left|\int w_jG_c\,d\sigma\right|
         \ge b'_n\,\frac{\|G\|_\infty}{\max(1,k|c|)^{(n+1)/2}},
         \qquad b'_n>0 .
\]
Take \(w_1=1\), \(w_2=(2+\omega_1+\omega_1^2-1/n)/4\). Both take values in \((0,1]\). This power is sharp for two through \(n-1\) masks by the common Borsuk–Ulam cancellation of §1. For the same pair **one** smooth strictly positive full-sphere mask always has arbitrarily distant exact complex zeros, by the [closed-wavefront flux argument, §7](nested-positive-receiver-translation-zeros.md). In the plane two masks already achieve the faster power of §1.

First consider the pure monopole \(G=1\). Keep the normalization of §1 and temporarily omit the harmless divisor 4 from \(w_2\), writing \(W(\omega)=2+\omega_1+\omega_1^2-1/n\). The first response is \(f(r)\). For \(r>0\), differentiating its Euclidean radial transform once and twice shows that the other response is
\[
 (2-1/n) f+i v_1 f'-v_1^2 f''-(1-v_1^2)f'/r .
\]
At any positive root of \(f\), its derivative is nonzero by uniqueness for its radial differential equation and \(f(0)=1\). At that root, the second response is exactly
\[
                  i v_1 f'+(n v_1^2-1)f'/r .
\]
Its imaginary and real parts cannot both vanish. Thus the two monopole readings have no common zero on any compact ball of translation vectors.

We now show there are dimension-only \(c,\epsilon>0\) giving the asserted next-order lower bound for every \(G\) with \(\|G-1\|_{C^M}<\epsilon\), with \(M=m+8\). If this failed, there would be \(G_\ell\to1\) in this norm and locations \(r_\ell v_\ell\) for which the maximum reading times \(\max(1,r_\ell)^{m/2+1}\) tends to zero. Bounded locations would give a common zero for the pure monopole. On a subsequence we can therefore take \(r_\ell\to\infty\), \(v_\ell\to v\). We suppress the index below. Write \(A_1=G,\ A_2=WG\) and \(P_j=(\Delta_{S^m}-m(m-2)/4)A_j/(2A_j)\). All amplitudes are uniformly bounded away from zero for large \(\ell\). Set \(q_j=|A_j(-v_\ell)/A_j(v_\ell)|\), and put
\[
       u=e^{2ir-i\pi m/2}
          \frac{G(-v_\ell)/G(v_\ell)}{|G(-v_\ell)/G(v_\ell)|}.
\]
The phase \(u\) is common since both masks are positive real. The two-pole expansion through second order, divided by its incoming leading factor (including the radial power), is
\[
 o(r^{-1})=1+q_j u+
   \frac{i}{r}\{P_j(v_\ell)-q_j uP_j(-v_\ell)\}+O(r^{-2}),\qquad j=1,2.
\]
The correction coefficients are derived in [the stationary-phase recurrence, §6](nested-positive-receiver-translation-zeros.md). Uniformity here requires only bounded \(C^M\) norms. In a fixed quadratic stationary-phase chart the \(O(r^{-2})\) normalized remainder is bounded by a constant times \(r^{-2}\int|\xi|^4|\widehat b(\xi)|d\xi\) for the localized smooth amplitude \(b\), by Taylor expansion of its quadratic Fourier phase. Our derivative count bounds this moment. Away from the two caps repeated integration by parts suffices. Normalized probability area changes both common incoming and outgoing factors by the same constant.

Both \(q_j=1+O(1/r)\) and \(u=-1+O(1/r)\) now follow. Since \(q_2/q_1=W(-v_\ell)/W(v_\ell)\), the limiting direction has \(v_1=0\). Take the imaginary parts of the displayed equations, multiply by \(r\), and subtract. The term \(r(q_2-q_1)\Im u\) tends to zero. What remains requires
\[
 \Re\big(P_2(v_\ell)+P_2(-v_\ell)-P_1(v_\ell)-P_1(-v_\ell)\big)\longrightarrow0 .
\]
Since \(G\to1\) in \(C^M\), this expression instead tends to \(2/(2-1/n)>0\). Indeed \(\Delta\omega_1=-m\omega_1\) and \(\Delta(\omega_1^2)=2-2n\omega_1^2\), so at both \(v\) and \(-v\), \(\Delta W/W=2/(2-1/n)\), while the constant potential in \(P_j\) cancels. This contradiction gives the uniform positive lower bound.

The small-body proof in §§2–4 controls any fixed finite angular order. Applying it with \(M=m+8\) gives the required closeness after dividing \(G\) by its nonzero reference value. The lower bound is consequently uniform even for nested changes with vanishing capacity contrast.

**Experiment outcome.** The quadratic term in the second mask supplies a real second-order coefficient that differs from the monopole's at every direction of possible joint leading cancellation. Two masks therefore attain the one-extra-power bound, and one fixed positive mask fails even at the level of exact nonvanishing. No quantitative value of the new size threshold or of \(b'_n\) is asserted.

### Adapted two-mask version at arbitrary frequency

Let \(G\) be any smooth angular pattern satisfying the no-antipodal-common-zero condition of §5, and put \(\alpha=\min_v(|G(v)|+|G(-v)|)>0\). For a sufficiently small fixed \(\epsilon>0\) depending on \(G\), take \(w_1=(|G|^2+\epsilon)^{-1/2}\) and \(w_2=W w_1\), with \(W\) from §6. Positive constant rescalings can bound both by one. These two masks give a lower bound \(c_G r^{-m/2-1}\) for all sufficiently large \(r\) in every dimension. In \(n=3\) arbitrarily small further smooth perturbations of the two masks give \(c'_G/\max(1,r)^{2}\) at **all** translations.

Indeed if the leading moduli simultaneously balance at \(v\), strict increase of \(a/\sqrt{a^2+\epsilon}\) forces \(|G(v)|=|G(-v)|\ge\alpha/2\). Then \(W(v)=W(-v)\) gives \(v_1=0\). Near every such pair one may divide by each nonzero amplitude as in §6. The additional term in \(\Re(P_2-P_1)\), beyond \(\Delta W/(2W)\), is \(\nabla\log|w_1G|\cdot\nabla W/W\). At points where \(|G|\ge\alpha/2\), it is \(O_G(\epsilon)\) uniformly since \(|w_1G|=|G|/\sqrt{|G|^2+\epsilon}\). Thus the summed coefficient difference at antipodes is still bounded strictly away from zero for sufficiently small fixed \(\epsilon\). Any sequence of far placements with both scaled readings tending to zero would limit to a balanced direction by the leading expansion, then contradict this next coefficient just as in §6. This bound persists for all sufficiently large placements under sufficiently small \(C^{m+8}\) perturbations of the masks. Otherwise a convergent sequence of small perturbations and radii tending to infinity would give exactly the same contradiction at a limiting balanced pair of the original masks.

For the bounded placements in dimension three, use the compact perturbation argument of §5 with just two receiver blocks. Its real codomain dimension is four and the position space has dimension three, so the bad coefficient projection still has empty interior after treating the possible single collinear-phase placement. The perturbation preserves the far lower bound. This gives an all-frequency result for prescribed angular data, allowing angular zeros separately at either pole.
