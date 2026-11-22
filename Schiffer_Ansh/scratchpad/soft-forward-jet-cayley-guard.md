# A forward-jet support bound for arbitrary soft solids, with exact extinction-matched nested examples

Use \(u^s(r\omega)=e^{ikr}F(\omega,d)/r+O(r^{-2})\) in three dimensions. For every admissible soft obstacle \(K\) fitting in a ball of radius \(2/k\) **about any unknown center**, the following universal single-wave estimates hold:
\[
 k\,\Im F_K(d,d)<5.751,\qquad k\sup_{\omega}|F_K(\omega,d)|<6.456,
 \qquad k\big|\partial_v|F_K|(\omega,d)\big|<8.158.
\]
The slope is along a unit-speed angular geodesic (a one-sided metric slope at a zero). These constants are certified upper bounds. The same calculation works at every \(kR<\pi\) with radius-dependent constants and gives higher angular jets for a centered guard. No convexity, curvature, star center, component count, or trapping restriction is imposed on the putative inside solid. A measured slope exceeding the third bound forces every generator to have minimum enclosing radius greater than \(2/k\). In particular its diameter exceeds \(\sqrt{8/3}\,2/k\) by Jung's theorem.

The first angular derivative genuinely adds information to extinction. At any fixed \(k,d\) there are smooth connected strictly nested \(K_0\Subset D_L\), with \(K_0\) a prescribed nonempty bounded smooth connected solid in a radius-\(2/k\) ball and \(L\) arbitrarily large, having **exactly identical** \(\Im F(d,d)\) and integrated total scattering cross section. The true outer forward modulus slope tends to infinity. Thus that one derivative rules out the actual strictly buried \(K_0\) and every solid in any radius-\(2/k\) ball. The construction does not require the full complex forward value to match.

## 1. Order a positive angular response under hard Dirichlet barriers

Write \(S_K=I+(ik/2\pi)F_K^{\rm op}\) for the free-identity angular scattering operator. Suppose \(K\Subset W\), where the known \(W\) is smooth with connected exterior and its first interior Dirichlet eigenvalue exceeds \(k^2\). A positive angular cut \(z=e^{2i\alpha}\ne1\) can be chosen so that no scattering eigenphase crosses it on the positive barrier from the free problem to \(W\). For example, for a ball \(W=B_R\), any \(0<\alpha<\pi-kR\) suffices. Define
\[
 X_\alpha(S)=\cot\alpha\,I-i(z+S)(z-S)^{-1}.
\]
For \(w=e^{-2iu}\) on the clockwise arc \(0\le u<\pi-\alpha\), its scalar value is
\[
 \chi_\alpha(w)=\cot\alpha-\cot(\alpha+u)
           =\frac{\sin u}{\sin\alpha\,\sin(\alpha+u)}.
\]
Then
\[
              0\le X_\alpha(S_K)\ \le X_\alpha(S_W)=M .
\]
Here and below the tested cut is regular for \(S_W\).

For detail, impose the scalar standing cut \(z\) on a sufficiently large computational sphere, whose radius avoids the countably many Hankel trace zeros. Denote its free form by \(a\), its domain by \(X\), and its zero-trace restrictions for the two solids by \(a_K,a_W\) (zero continuation inside the solid). These bounded selfadjoint Fredholm forms have finite negative index. Since the cut is not 1, the free form has zero kernel. For general \(W\) the standing Green/inertia proof of the relative shell count gives \({\rm ind}_-(a)={\rm ind}_-(a_W)\) and invertibility at every sufficiently small regular positive cut: use the free Green function for the initial background in that proof, and \(N_W^\le(k^2)=0\). This index statement does not require a determinant branch. For a spherical guard one can avoid that theorem entirely: along balls of increasing radius \(r\le R\) all clockwise partial-wave half-angles lie between 0 and \(kr\), because the spherical Hankel phase speeds are positive and at most 1. Thus the cut stays regular. Domain-form continuity gives a constant negative index along this smooth path, and the shrinking ball tends to the free form by its vanishing capacity and compactness of the truncated energy embedding. [Standing Green and inertia proof](soft-nested-relative-phase-index.md)

The inclusions of the restricted spaces give \({\rm ind}_-(a_K)={\rm ind}_-(a_W)={\rm ind}_-(a)\). Also \(a_K\) has zero kernel. Indeed any finite-dimensional subspace on which the invertible free form is nonpositive has dimension at most its full negative index, by projection to its negative spectral subspace. The negative subspace of \(a_K\) plus its nullspace would violate this. The path adding \(t1_K\) in the free problem and the path adding \(t1_{W\setminus\bar K}\) on the native exterior of \(K\), each for \(0\le t\le\infty\), have the endpoints free, \(K\), \(W\). Their standing forms increase, and their negative indices remain between the equal initial and final indices. No finite parameter on either leg has a cut kernel: the derivative on a supposed kernel is the integral over the added open set of the squared field, strictly positive by unique continuation, so its crossing would decrease the negative index. The scattering matrices converge to the claimed Dirichlet endpoints in smooth angular kernel norms by the positive-barrier energy estimate. If a wall can touch the guard sphere, slightly enlarge the containing sphere and pass the explicit estimates down to the limit. [Positive-barrier endpoint proof](nested-one-wave-finite-jet-and-phase.md)

Along each cut-free leg the generator \(Q=iS^*S'\) is positive by the real-frequency volume identity. Direct differentiation gives
\[
      X_\alpha(S)'=2(z-S)^{-*}Q(z-S)^{-1}\ge0.
\]
Integration and endpoint continuity prove the claimed order. Since \(X_\alpha(I)=0\) and \(S-I\) is smoothing, all of these angular responses have smooth kernels. Their quadratic inequalities therefore hold on deltas and on differentiated angular deltas by smooth regularization.

## 2. Extinction, arbitrary receiver jets, and the explicit ball test

For \(u\) in the indicated arc,
\[
 \frac{|1-e^{-2iu}|^2}{\chi_\alpha(e^{-2iu})}
  =4\sin\alpha\,\sin u\sin(\alpha+u)
     \le 2\sin\alpha(1+\cos\alpha)=C_\alpha .
\]
All scattering eigenvalues of the nested positive path lie on that clockwise arc: they start at 1 and \(X_\alpha\ge0\) excludes the complementary arc. Consequently \(|I-S_K|^2\le C_\alpha M\). Also \(|1-e^{-2iu}|/\chi_\alpha(e^{-2iu})=2\sin\alpha\,\sin(\alpha+u)\le2\sin\alpha\). Normal spectral calculus therefore factors \(S_K-I=X_\alpha(S_K)^{1/2}T X_\alpha(S_K)^{1/2}\) with \(\|T\|\le2\sin\alpha\). For any angular test distributions \(g,h\) this proves
\[
 \|(S_K-I)g\|_2^2\le C_\alpha\langle Mg,g\rangle,\qquad
 |\langle(S_K-I)g,h\rangle|
    \le2\sin\alpha\langle Mg,g\rangle^{1/2}\langle Mh,h\rangle^{1/2}.
\]
This yields a directly computable guard bound for the true physical angular jet using no trial inner scattering solve. For \(g=\delta_d\) the left first expression is \(k^2\|F_K(\cdot,d)\|_2^2/(4\pi^2)\); the optical theorem is \(k\,\Im F_K(d,d)=k^2\|F_K\|_2^2/(4\pi)\). [One-wave optical normalization](soft-finite-observations-nested-countertest.md)

For the centered guard ball let \(x=kR<\pi\), \(0<\alpha<\pi-x\), and set
\[
 a_l=\frac{j_l(x)}{j_l(x)\cos\alpha-y_l(x)\sin\alpha},\quad
 A_0=\sum_{l\ge0}(2l+1)a_l,\qquad
 A_1=\sum_{l\ge0}(2l+1)\frac{l(l+1)}2a_l .
\]
The summands \(a_l\) are positive and decay superexponentially; they are precisely \(\sin\alpha\) times the eigenvalues of \(M\). This follows from \(S_{B_R,l}=-\overline{h_l^{(1)}(x)}/h_l^{(1)}(x)\) and the continuous phase originating at zero radius. The angular kernel addition theorem gives \(M(\omega,\omega)=A_0/(4\pi\sin\alpha)\). For \(h=\partial_v\delta_\omega\), \(\langle Mh,h\rangle=A_1/(4\pi\sin\alpha)\) since \(P_l'(1)=l(l+1)/2\). Thus
\[
 k\,\Im F_K(d,d)\le\tfrac{1+\cos\alpha}2 A_0,\quad
 k|F_K(\omega,d)|\le A_0,\quad
 k|\partial_v F_K(\omega,d)|\le\sqrt{A_0A_1}.
\]
Higher derivative norms follow by differentiating the same explicit kernel at its diagonal. Translating the entire obstacle multiplies its column by \(e^{ik(d-\omega)\cdot c}\). The extinction, absolute value, and angular derivative of the *absolute value* are therefore independent of this arbitrary center. Retaining the phase in an angular derivative requires either the center or a centered demodulation.

For \(x=2\) choose \(\tan(\alpha/2)=7/20\), hence \(\sin\alpha=280/449,\ \cos\alpha=351/449\). The positive-power and alternating Bessel series, outgoing recurrence and rational tail estimate through \(l=22\) enclose the three displayed upper bounds by \(5.751,\ 6.456,\ 8.158\). For the moment tails use \(|j_l(2)|\le2^l/(2l+1)!!\) and the certified monotone negative bound \(y_{22}<y_{21}<-1\), which persists at all subsequent orders. [Interval calculation](soft_forward_jet_guard_check.py)

## 3. Extinction matches the buried ball but the forward modulus slope grows without bound

Scale to \(k=1\), let \(K_0=B_1\), and fix transverse \(v\perp d\). There is a physical point \(z\) on the positive \(d\)-axis where adding one small soft ball strictly **decreases** extinction to first order in radius. Indeed
\[
 U_{K_0}(rd;d)U_{K_0}(rd;-d)
   =1+r^{-1}\{F_{K_0}(d,d)+e^{2ir}F_{K_0}(d,-d)\}+O(r^{-2}).
\]
The unperturbed forward imaginary part is positive by the optical theorem and nonzero scattering (a plane wave cannot vanish on the wall). Choose arbitrarily large \(r\) with \(\Im(e^{2ir}F_{K_0}(d,-d))\ge0\); fix one where the remainder is smaller. The small-soft-ball formula for \(B_t(z)\) at forward observation gives the column change \(-tU_{K_0}(z;d)U_{K_0}(z;-d)+o(t)\). Thus its imaginary part is negative for all sufficiently small \(t>0\). Choose a fixed small \(t_+\) with a strict extinction decrement, keeping the entire main cluster's complex forward value near \(F_{K_0}(d,d)\). [Small physical ball formula](soft-finite-observations-nested-countertest.md)

Now choose a still smaller fixed radius \(\rho>0\). Its forward amplitude \(f_\rho=F_{B_\rho}(d,d)=-\rho+O(\rho^2)\) has strictly positive imaginary part by the optical theorem. It can be chosen with that imaginary part smaller than half the preceding decrement. Choose \(0<t_-<t_+\) so small that the decrement there is less than half \(\Im f_\rho\). Increase the main ball radius from \(1\) to \(1+\eta\) by a sufficiently small fixed \(\eta>0\) to retain both strict inequalities. Call the resulting two-component main cluster \(A(t)\). Its forward amplitude \(f_A(t)\) stays near that of \(K_0\) on the full parameter interval, and \(\Im(\overline{f_A(t)}f_\rho)\ge c\rho>0\) there since the limiting \(K_0\) amplitude has positive imaginary part and \(f_\rho/\rho\to-1\).

Put the last sphere at \(Lv\) and take \(L\to\infty\). Uniformly for \(t\in[t_-,t_+]\), elementary separated-obstacle layer inversion gives
\[
 F_{A(t)\cup(B_\rho+Lv)}(d,d)=f_A(t)+f_\rho+O(L^{-1}),\qquad
 L^{-1}\partial_vF_{A(t)\cup(B_\rho+Lv)}(d,d)\longrightarrow-i f_\rho.
\]
For the derivative, the remote phase \(e^{i(d-\omega)\cdot Lv}\) differentiates to \(-iL\) at forward observation. The interactions are \(O(1/L)\) in the local layer densities and in the bounded-coordinate observation kernels. Their differentiated far-field contribution is \(O(1)\) after differentiating the translational phase once. The fixed main cluster has bounded derivative uniformly on its compact radius interval. Thus the modulus slope divided by \(L\) tends, uniformly up to the stated \(t\)-dependence, to \(\Im(\overline{f_A(t)}f_\rho)/|f_A(t)+f_\rho|\), bounded strictly below. [Separated field and differentiated receiver estimate](nested-one-wave-finite-jet-and-phase.md)

The two signs of the extinction difference from \(K_0\) persist at \(t_-,t_+\) for sufficiently large \(L\). At each fixed \(L\) join the three balls by a smooth thin neighborhood of an embedded tree, varying continuously with \(t\). The limiting arcs have zero \(H^1\) capacity in three dimensions. Mosco recovery away from the balls and arcs and uniqueness of the limiting free problem give convergence to the separate balls uniformly in \(t\) on the compact parameter interval, also for the first observation derivative. The same proof is given in the linked finite-jet construction. Choose the tube widths small enough to keep both endpoint extinction signs and the uniform lower slope, then apply the intermediate value theorem. The resulting connected \(D_L\) strictly contains \(K_0\), has the exact same extinction, and has arbitrarily large forward modulus slope. Standard uniform polynomial approximation of the smooth defining functions before the final intermediate-value step also permits nonsingular real-algebraic outer walls. The argument works with any prescribed nonempty smooth connected \(K_0\) with connected exterior: the sign-selecting far-ray product, optical positivity and small-ball response apply verbatim; use a small outward parallel offset of \(K_0\) in place of the increased ball radius. The only use of the angular guard size of \(K_0\) is in the conclusion that all rivals fitting that size are ruled out. [Continuous approximation preserving exact observations](soft-finite-observations-nested-countertest.md)

For any candidate inside *any* radius-two ball the measured complex column must now differ at forward observation or in some first forward angular derivative: equality of both jets would give equal modulus slope since \(F(d,d)\ne0\). Consequently the grazing Gaussian asymptotic detects a nonzero difference at order \(\tau^0\) or \(\tau^{-1}\) on some appropriate fixed silhouette for each such pair. This inference uses the previously derived angular-jet formula, without requiring a full aperture comparison or a shell-frequency perturbation. [Grazing Gaussian forward jets](soft-complete-grazing-gaussian-receivers.md)

**What worked.** The positive, cut-free scattering Cayley transform orders every unknown inclusion against its entire guard operator; it therefore tests finite plane-wave angular jets as well as extinction. A distant positive-capacity scatterer amplifies the forward slope, while an independently tuned local addition restores the exact original extinction.

**Where it stops.** The explicit trace-order estimate uses a guard whose first Dirichlet eigenvalue exceeds the physical energy, or a verified cut with zero flow. This subfrequency requirement is on the putative inner support, not on the discrepancy between the two compared obstacles. A separate compactness argument gives existence of finite guard bounds through the second Dirichlet eigenvalue but lacks the explicit constants above. These criteria give no exclusion when every applied measured threshold is satisfied. [Second-threshold guard bound](one-wave-second-guard-threshold.md)
