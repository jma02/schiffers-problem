# The optimal one-column receiver under a conormal-pressure budget

Let \(\Gamma\) be a specified planar smooth soft candidate wall, \(s>0\) a bounded weight with positive infimum (for example \(s=(x-c)\cdot\nu\)), and \(C\) a necessary upper bound on the weighted conormal norm. Work with unnormalized arclength and angular measure. Normalize the measured column to \(y=-\sqrt{8\pi k}\,e^{-i\pi/4}F\), and set
\[
 Tq(\omega)=\int_\Gamma e^{-ik\omega\cdot x}q(x)\,ds,\qquad
 T:L^2(\Gamma,s\,ds)\longrightarrow L^2(S^1,d\theta).
\]
Then \(T^*g=s^{-1}\int g(\omega)e^{ik\omega\cdot x}\,d\theta\). Thus its weighted norm is the \(L^2(ds/s)\) norm of the entire receiver trace. The normalization and pressure bounds are derived in [the Gaussian wall comparison](gaussian-beam-conormal-and-eccentric-ellipse.md). All results below test the specified **pressure relaxation**, in which \(q\) initially varies independently of the interior wall condition.

## 1. Exact error tolerance, not a signal-to-noise proxy

The compact set \(T\{q:\|q\|_s\le C\}\) is convex and closed: the Hilbert ball is weakly compact and \(T\) is Hilbert–Schmidt. Its exact distance from a measured angular vector \(y\) is
\[
 D_C(y)=\sup_{\|g\|_2\le1}\big(\Re\langle y,g\rangle-C\|T^*g\|_s\big).
 \tag{1}
\]
This follows by taking the unit vector from the closest point of the closed convex set to \(y\), using zero if \(y\) belongs to it. A normalized-column noise bound \(\epsilon\) permits a feasible source **if and only if** \(D_C(y)\le\epsilon\). Equivalently the infimum budget is
\[
 \sup_g {(|\langle y,g\rangle|-\epsilon\|g\|_2)_+\over\|T^*g\|_s};
\]
a positive numerator with zero denominator gives infinity and \(0/0\) contributes zero. In particular tests dividing by very small receiver traces must keep the noise subtraction inside the numerator.

If \((\sigma_j,u_j,v_j)\) is a singular system, \(y_j=\langle y,u_j\rangle\), and \(y_\perp\) is the projection onto \(\ker T^*\), the minimal exact-source norm is \((\sum |y_j|^2/\sigma_j^2)^{1/2}\) provided \(y_\perp=0\) and the series converges; otherwise it is infinite. For \(C>0\), if that series exceeds \(C^2\), choose the unique \(\lambda>0\) satisfying \(\sum\sigma_j^2|y_j|^2/(\sigma_j^2+\lambda)^2=C^2\). Then
\[
 D_C(y)^2=\|y_\perp\|^2+\sum_j {\lambda^2|y_j|^2\over(\sigma_j^2+\lambda)^2}.
\]
If the series is at most \(C^2\), the distance is just \(\|y_\perp\|\). These follow by minimizing \(\|Tq-y\|^2+\lambda\|q\|_s^2\). For a forward-only star-shaped test the stronger form of the Morawetz bound is an *affine* pressure ball. Its center is \(q_*=I[\alpha-ik(r-d\cdot(x-c))]/s\), with \(\alpha=1/2\), and radius squared is \(\|q_*\|_s^2-2k^2\int_K(1-d\cdot(x-c)/r)\,dx\). Use (1) on \(y-Tq_*\) with this smaller radius.

Interior Dirichlet resonances affect two distinct null spaces. The source kernel \(\ker T\) consists exactly of conormals of interior Dirichlet eigenfunctions at \(k^2\). In fact an outgoing single layer with zero far field is zero outside, has zero interior trace, and its conormal jump gives this representation; conversely Green represents each such eigenfunction by its conormal layer in the interior, zero outside. If there are several solid components use their direct sum. The receiver kernel \(\ker T^*\) consists of the Herglotz waves with \(L^2\) angular densities whose trace vanishes on \(\Gamma\), which requires an entire extension for a nonzero such eigenfunction. These two kernels need not have the same dimension.

If closeness to the **physical** charge is required, a minimum-norm source can discard a genuine interior null component. There is an exact finite correction when the continuation's Dirichlet condition has separately been checked. Let \(q_0\) be any source with the measured transform, \(S_k\) the outgoing simple layer, and \(\phi_j\) real orthonormal interior Dirichlet eigenfunctions at \(k^2\). Sources in this fiber take the form \(q_0+\sum b_j\partial_\nu\phi_j\). For the physical solid \(S_kq=I\) throughout the interior by the zero-filled total-field representation. Since \(S_k\partial_\nu\phi_j=\phi_j\) inside, one must take
\[
 b_j=\int_K (I-S_kq_0)\overline{\phi_j}.
\]
If the boundary trace \(S_kq_0=I\) on \(\Gamma\) is valid, this choice is also sufficient for the interior equality, by interior eigenfunction expansion of the difference. It recovers the physical \(q\) and its pressure without a spurious favorable choice of null component. The extra finite moment constraints are bounded linear equalities on \(q\); with noisy far data one can restrict the pressure ball to this affine subspace before applying separation. In general if \(Lq=b\) consists of the extra moment constraints, the section is empty unless its minimum-norm center \(p=L^\dagger b\) has norm at most \(C\) and \(b\in\operatorname{ran}L\). Otherwise use \(T|_{\ker L}\), \(y-Tp\), and \((C^2-\|p\|_s^2)^{1/2}\) in (1).

## 2. Both real pressure quadratures from the same one wave

For a buried candidate, polarizing the shell Rellich identity gives a real \(2\times2\) matrix \(M\) with \(Q^*Q\preceq M\), where \(Q:\mathbb R^2\to L^2(\Gamma,s\,ds;\mathbb R)\) has columns \(\Re q,\Im q\). For example \(M_{ij}=\int_{\partial D}s_D q_{D,i}q_{D,j}\); subtracting the known \(2k^2\int U_iU_j\) on any reached subregion improves it. Failure of \(M\succeq0\) already excludes the candidate. A total source and both individual real transforms give exactly the same angular information: with \(Jy(\omega)=\overline{y(-\omega)}\),
\[
 Y=[(y+Jy)/2,(y-Jy)/(2i)].
\]
Both columns belong to the real Hilbert space \(Y_{\rm sym}=\{z:Jz=z\}\) with real inner product. This real-linear splitting preserves the norm, \(\|Y\|_{\rm HS}=\|y\|_2\). Let \(T_{\mathbb R}\) be the real-source transform into \(Y_{\rm sym}\).

The necessary and sufficient condition for the matrix pressure relaxation is
\[
 \ker M\subset\ker Y,\qquad YM^\dagger Y^*\preceq T_{\mathbb R}T_{\mathbb R}^* .
 \tag{2}
\]
For a proof, \(Q^*Q\preceq M\) is equivalent to \(Q=L M^{1/2}\) with a contraction \(L\). The inequality in (2) defines a contraction on \(\operatorname{ran}T_{\mathbb R}^*\) by \(T_{\mathbb R}^*g\mapsto (YM^{\dagger/2})^*g\). Extend continuously, put zero on the orthogonal complement, and take adjoints. This factors \(YM^{\dagger/2}\) through \(T_{\mathbb R}\) and proves sufficiency under the kernel condition. It also shows the smallest possible Loewner Gram is \((T_{\mathbb R}^\dagger Y)^*(T_{\mathbb R}^\dagger Y)\) if the two source lifts exist. Adding kernel components can only increase it.

The exact noisy distance in this sharper relaxation is
\[
 \sup_{\|G\|_{\rm HS}\le1}
 \left[\operatorname{tr}(G^*Y)
       -\left\|T_{\mathbb R}^*G M^{1/2}\right\|_*\right],
 \tag{3}
\]
where \(G\) has two real receiver columns in \(Y_{\rm sym}\). Indeed the pressure section is the image of the contraction ball by \(L\mapsto T_{\mathbb R}LM^{1/2}\). It is compact since there are only two columns. Its support is the displayed nuclear norm by singular-value decomposition; at most two singular values occur. Formula (3) preserves phase correlations that are lost upon replacing \(M\) by the scalar bound \(\operatorname{tr}M\).

## 3. Gaussian synthesis, identical raw-data errors, and observation costs

For \(m\) receivers \(g_j\), compute the Gram matrices \(N_{ij}=\langle g_j,g_i\rangle\), \(H_{ij}=\langle T^*g_j,T^*g_i\rangle_s\), and the data vector \(a_j=\langle y,g_j\rangle\), using complex inner products linear in the first argument. The **exact best finite-family noise margin** is
\[
 \max_{z^*Nz\le1}\left(\Re z^*a-C\sqrt{z^*Hz}\right).
\]
The finite result is a lower bound on (1). At zero noise the largest pressure-normalized response is \((a^*H^\dagger a)^{1/2}\), or \(+\infty\) when \(a\notin\operatorname{ran}H\); this quantity is meaningful even with linearly dependent trial functions. Gaussian angular kernels have analytic known \(N_{ij}\): for pure heat kernels it is the heat kernel with time \(t_i+t_j\) at their difference of centers.

Allowing finite sums of translated copies of **one fixed-width** circle heat kernel attains the supremum (1) in the limit. Indeed every Fourier multiplier \(e^{-tm^2}\) is nonzero, so a function orthogonal to all its translates has identically zero Fourier series. An explicit finite lift of \(e^{im\theta}\) using \(N>2|m|\) equally spaced centers is
\[
 {2\pi e^{tm^2}\over N}\sum_{j=0}^{N-1}
         e^{im\alpha_j}p_t(\theta-\alpha_j),\qquad \alpha_j=2\pi j/N.
\]
It leaves only the aliases \(n=m+\ell N\), with coefficients \(e^{-t(n^2-m^2)}\); the sum of their absolute values away from \(n=m\) is bounded by \(2e^{-tN(N-2|m|)}/(1-e^{-tN(N-2|m|)})\). Errors at most \(\delta\) independently in the individual Gaussian *readings* can accumulate to \(2\pi e^{tm^2}\delta\) in this lift. If the readings are calculated from one and the same perturbed angular column, the relevant error is instead bounded by the \(L^2\) norm of the synthesized receiver times the raw-data error. As the aliases vanish this norm tends to \(\sqrt{2\pi}\), even though the sum of the absolute synthesis weights can be large.

For a **single** ordinary angular Gaussian, independently of any wall,
\[
 \|p_t\|_2^2={1\over2\pi}\sum_{m\in\mathbb Z}e^{-2tm^2}
 \le {1+\sqrt{\pi/(2t)}\over 2\pi}.
\]
For the [eccentric example](gaussian-beam-conormal-and-eccentric-ellipse.md) this norm is at most \(56.162\). The proven margin in \(|B_D|-|B_K|\) exceeds \(3.54-0.018\), so an error of **0.0125 in the angular \(L^2(d\theta)\) norm of the original \(F\)** preserves strict separation of the observed receiver value from every admitted noiseless candidate value. Distinguishing two independently noisy predictions requires the sum of their error bounds to be below the same threshold. This is a tolerance in the far field's specified normalization, not a percentage or a pointwise noise level.

## 4. A single common receiver can provably lose information about wall choice

Take two disjoint circular trial walls \(\Gamma_i=\partial B_a(c_i)\) at \(J_0(ka)\ne0\), with a common sufficiently large constant pressure budget. The angular vector \(y_i(\omega)=e^{-ik\omega\cdot c_i}\) is produced on \(\Gamma_i\) by the constant density \([2\pi a J_0(ka)]^{-1}\). The midpoint of \(y_1,y_2\) therefore passes every single global receiver test using the maximum support bound over the two candidates. But it belongs to **neither** image, even without a pressure bound. Indeed its outgoing continuation is a nonzero multiple of \(\Phi_k(x,c_1)+\Phi_k(x,c_2)\). A layer on \(\Gamma_i\) existing for these data would continue analytically through the other center; the logarithmic singularity there contradicts equality by exterior continuation. Compactness of the two budget images gives positive individual separation distances. Two individually chosen receiver tests can reject both with positive noise margins despite the failure of every single simultaneous separating receiver. This example concerns the stated source relaxation.

**What worked.** A pressure ball or real two-phase matrix prior gives an exact, noise-aware source-range test and controlled finite Gaussian approximations. It distinguishes resonant invisible charges from forbidden observation directions. **Limit.** For an unspecified wall family, optimizing a *single common receiver* against the largest support function of all members tests their closed convex hull, which can strictly exceed their union. Testing each wall individually, or supplying independent geometric compactness, is needed to infer membership in the union. An error in the pressure budget itself must be propagated separately, particularly if that budget is estimated by unstable inward continuation.
