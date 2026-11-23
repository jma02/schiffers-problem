# Ordered soft walls from a finite bank of one-wave receivers

Fix one real $k>0$ and one plane wave with incident direction $d$. All obstacles in this note are sound-soft with connected exterior. A finite union of disjoint smooth walls is allowed. Fix an arbitrary nonempty open aperture of observation directions. Write $q_A$ for the exterior normal derivative of the physical total field on the wall of $A$ and $q_{A,-\omega}$ for the reciprocal plane-wave conormal. The outward shape derivative in the normal velocity $v$ is

\[
 D F_A[v]\,(\omega)=c_k\int_{\partial A}v\,q_A q_{A,-\omega}\,dS,\qquad c_k\ne0.
\]

All combinations of receiver evaluations below have known constant $c_k$ absorbed into their coefficients. A complex evaluation costs at most two ordinary real quadratures. No additional illumination of the unknown object is used.

## 1. Calibration from the aperture

For a fixed smooth wall, the complex span of the reciprocal conormals with $\omega$ in the aperture is dense in $C^j(\partial A)$, for each fixed nonnegative integer $j$. Here is the dual proof to specify the norm and the absence of an interior-eigenfrequency condition. A continuous complex functional on $C^j$ gives a distribution $g$ of finite order on the compact boundary. Its outgoing exterior Dirichlet solution with trace $g$ is defined by the exterior Poisson operator, or by transposition. Its far field, up to a nonzero constant, is the pairing of $g$ with the reciprocal conormal. Indeed this is Green's formula for smooth $g$ and extends to distributions by the smooth boundary kernel at every separated observation sphere. Distributional Dirichlet solvability can equally be defined on a truncated annulus with the exact outgoing map at the outer boundary: use an interior collar Poisson parametrix for the Laplacian plus $k^2$, then solve away the smooth residual by the invertible exterior Dirichlet problem. The resulting solution is smooth away from the inner wall and has $g$ as distributional trace. If the pairings vanish throughout the aperture, angular analyticity and Rellich uniqueness give the zero exterior solution, hence $g=0$. Hahn–Banach proves the assertion. On a fixed compact finite-dimensional collection of adjoint probes their pulled-back conormals vary continuously in $C^j$ for shape graphs sufficiently close in $C^{j+3,\mu}$, $0<\mu<1$, by the boundary estimates for the pulled-back exterior problem.

**Nonzero conormal in any dimension.** If $|q_D|\ge c>0$ on the reference wall, approximate $\overline q_D$ uniformly by one fixed finite combination of these conormals. For every wall $A$ in one sufficiently small $C^{2,\mu}$ graph neighborhood the same combination gives $\Re(q_A p_A)\ge c^2/2$, after shrinking the approximation error and neighborhood. If $h_B-h_A\ge0$ in normal coordinates on $\partial D$, integration along the straight graph path gives

\[
 \operatorname{Re}\sum_\ell b_\ell(F_B-F_A)(\omega_\ell)
 \ \ge c_1\int_{\partial D}(h_B-h_A)\,dS.
\]

The graph's positive normal projection and area Jacobian stay bounded above and below. The same inequality with a positive factor depending on $\theta$ holds if at every point of the path the integral of the signed speed against $|q|^2\,dS$ is at least $\theta$ times the corresponding absolute-speed integral. Choose the approximation error relative to $\theta$. The ordered result has no lower bound on the size or width of the displacement.

## 2. Fixed planar truth, sharp resolution near finite-order zeros

Use a smooth periodic coordinate of fixed period $2\pi$ on each boundary component. Suppose the zeros of $q=q_D$ consist of finitely many sites of finite orders $m_i$. Set $\nu=\max_i(m_i+(m_i\bmod 2))$ with $\nu=0$ if there are no zeros. The geometric prior for a graph $h$ over $D$ is a fixed bound

\[
 \sum_{\ell\in\mathbb Z}e^{\sigma|\ell|^{1/s}}|\widehat h(\ell)|\le A,\qquad s\ge1,\quad \sigma>0.
\]

The constants below can depend on that bound, the reference geometry, the fixed wave and the aperture. Write $H=\|h\|_\infty$ and $L_H=1+\log(A/H)$, enlarging $A$ to cover differences if needed. There exists one signed real combination $T$ of a fixed finite list of aperture evaluations such that for every sufficiently small $H>0$ and every $h\ge0$,

\[
    T(F_{D_h}-F_D)\ge cH L_H^{-s(\nu+1)}. \tag{1}
\]

For inward perturbations the sign reverses. Consequently the same single real output (implemented by the finite bank) distinguishes the fixed reference from every sufficiently close ordered competitor satisfying this prior. Its spatial noise modulus has order at most $\delta(1+\log(1/\delta))^{s(\nu+1)}$.

To prove (1), near a zero use the signed coordinate $x$ centered there and write $q=x^m b(x)$ with $b$ smooth and nonzero. As the local target reciprocal conormal take $\overline b$ if $m$ is even, and $x\overline b$ if $m$ is odd. Away from the sites use $\overline q$. A smooth positive partition combines the targets with $\Re(q p)\ge c|x|^{m+(m\bmod2)}$ in each site patch and a strictly positive lower bound elsewhere. Approximate this target in $C^1$ by the aperture span and interpolate its zero values at the odd sites exactly: approximate the finitely many disjoint value cardinal bumps, then invert their near-identity evaluation matrix. The resulting error on an odd patch is $O(\eta |x|)$, on an even patch $O(\eta)$, where $\eta$ is arbitrarily small. This preserves the lower bound with the stated powers.

For completeness, a bounded Fourier prior and the elementary trigonometric Bernstein inequality give

\[
 \|h\|_{C^j}\le C_j H L_H^{sj},\qquad j=1,2,3 .
\]

Indeed truncate at $N=C_{\sigma,s}L_H^s$ so that the weighted tail, even after three derivatives, is $O(H)$; the retained polynomial has sup norm $O(H)$ and its $j$th derivative has sup norm $O(HN^j)$. Thus at a point of maximum $h$ there is an interval of length $cL_H^{-s}$ on which $h\ge H/2$. The integral there of the calibrated kernel is bounded below by $cL_H^{-s(\nu+1)}$ even for an interval meeting a zero. Finally the quadratic Taylor remainder of the physical far field, uniformly in observation direction, is $O(\|h\|_{C^3}^2)=O(H^2 L_H^{6s})$. This follows by pulling the Dirichlet variational problem to a fixed smooth annulus with the exact outer outgoing map, using the locally convergent inverse-operator expansion and the separated far-field kernel. In particular the remainder is lower order than the asserted signal.

**Sharpness for the physical full column.** Choose a site attaining $\nu$ (any site if $\nu=0$). In its periodic coordinate use the normalized even bump

\[
 h_b(x)=H_b\left|\frac{\sin(bx/2)}{b\sin(x/2)}\right|^{2p},
 \qquad H_b=c\exp[-\sigma(pb)^{1/s}],\qquad b\longrightarrow\infty .
\]

Here $p$ is an integer with $2p>\nu+1$, and on the other components use zero. This is an outward trigonometric polynomial of bandwidth $p(b-1)$. Its Fourier coefficients are nonnegative before translation and have sum $H_b$, since the normalized squared Dirichlet sum is a Fejér polynomial and the power has value one at zero. Thus it satisfies the fixed bound above and has height $H_b$. Uniformly in $\omega$, the smooth physical integrand of the native Hadamard formula, including the coordinate Jacobian, has Taylor series up to order $m$ beginning with $c_\omega x^m$. No analytic wall is required for this finite Taylor statement. For odd $m$, this term integrates to zero on a symmetric fixed coordinate interval about the site. On that interval the surviving contribution is bounded by $C H_b\int |x|^\nu\min(1,(b|x|)^{-2p})dx\le C H_b b^{-\nu-1}$. For even $m$, bound the leading term in absolute value by the same estimate. Off the interval the tail contributes $O(H_b b^{-2p})$. The physical quadratic remainder is $O(H_b^2 b^6)$ uniformly over the full receiver circle. Together with (1) this gives

\[
 cH_b b^{-\nu-1}\le\|F_{D_{h_b}}-F_D\|_{C^0(S^1)}
                       \le C H_b b^{-\nu-1}.
\]

The same lower bound holds for the calibrated reading. Sup distance of normal graphs from the fixed wall equals their filled Hausdorff distance for sufficiently close one-sided graphs in its tubular neighborhood. The sharp logarithmic loss is already present for a single fixed truth and the complete one-wave far field.

## 3. A uniform finite bank for two moving planar walls

Now $A$ and $B$ both vary near the reference. Use a small convex $C^{D+3,\mu}$ neighborhood, where $D=\max_i m_i(m_i+1)/2$ (take $D=1$ if smaller). Both graphs obey the preceding Fourier prior. Put $h=h_B-h_A$, $H=\|h\|_\infty$ and $m=\max_i m_i$ (zero when there are none). There is one **fixed finite receiver bank** $\mathcal R$ and a constant $c>0$ such that for every sufficiently close ordered pair

\[
        \|\mathcal R(F_B-F_A)\|\ge c H L_H^{-s(2m+1)}. \tag{2}
\]

In particular no growth in receiver count is needed as the desired resolution increases. Here the finite-dimensional readout norm is allowed because the best signed coefficient vector may depend on the base $A$. The same bank applies to signed displacements satisfying

\[
 \int_{\partial D}h\, W_A |q_A|^2\,dS
 \ \ge\theta\int_{\partial D}|h|\,W_A |q_A|^2\,dS,\qquad \theta>0 ,
\]

where $W_A>0$ includes the normal projection and area Jacobian. This test is based at $A$; (2) uses only the known ordering if $h\ge0$. All physical traces in this formula are pulled back to the common reference chart.

**Uniform relative calibration when zeros move or split.** On each of finitely many disjoint intervals $I_i$ containing a zero choose a fixed complex phase so the real projection $f_i$ of the moving $q_A$ satisfies $f_i^{(m_i)}\ge c>0$. Outside their interiors $|q_A|\ge c'>0$. The following real-variable estimate has no separation condition on lower derivatives or zeros. On a fixed interval, a real $f$ with $|f^{(m)}|\ge c>0$ admits a list of $D_m=m(m+1)/2$ nodes in that interval, repetitions allowed, such that

\[
            |f(x)|\ge c_m\prod_{j=1}^{D_m}|x-z_j|.
\]

For $m=1$ choose a minimizer of $|f|$. For the induction use the nodes $w_j$ for $f'$. By Rolle's theorem $f'$ has at most $m-1$ roots, so $f$ is monotone on at most $m$ successive intervals. On each one choose the minimizer $z$ of $|f|$. For $x$ on that interval $|f(x)|\ge|\int_z^x f'|$. The derivative has constant sign there. The integral of $|\prod(u-w_j)|$ over the segment is at least $c_D|x-z|\prod|x-w_j|$: normalized polynomial norms on a unit interval bound the endpoint value by its $L^1$ norm. Multiply in nodes from the other monotonicity intervals, adjusting the constant by their uniformly bounded distances. Pad to degree $D_m$ with endpoints. This proves the assertion.

At the reference approximate $\bar q_D$ in $C^D$ and also approximate, by finite aperture spans, finitely many cutoff polynomials equal to $1,x,\ldots,x^{D_{m_i}-1}$ on each $I_i$ and zero on the other intervals. Fix all directions used in these approximations. At every nearby $A$ the initial residual $p_A-\bar q_A$ is arbitrarily small in $C^D$. Adjust using the polynomial probes so that the residual has zero confluent divided differences at every prefix of the local node lists. For the exact polynomials the divided-difference matrices are triangular with unit diagonal, uniformly invertible over the compact space of all node configurations; disjoint cutoffs make the full matrix block diagonal. A $C^D$ perturbation preserves this uniformly, since all divided differences are bounded by the derivative norm divided by the factorial of their order. The corrections have arbitrarily small coefficients uniformly in $A$. By the Hermite interpolation remainder in integral form,

\[
  |p_A-\bar q_A|\le C\eta\prod_j |x-z_j|\le C'\eta |q_A|
\]

on each $I_i$, and the same relative estimate follows from absolute approximation off the intervals. All signed coefficient vectors have uniformly bounded norms. Consequently an ordered or signed-cone native derivative is bounded below by a fixed multiple of $\int |h|W_A |q_A|^2$.

On every interval $J$ of sufficiently small length $r$ in a zero patch, $\int_J |q_A|^2\ge c r^{2m_i+1}$. To see this, test $f_i^{(m_i)}$ against a nonnegative smooth bump of unit height supported in $J$, integrate by parts and apply Cauchy–Schwarz. The lower bound on $f_i^{(m_i)}$ gives a quantity $\gtrsim r$, and the $L^2$ norm of the differentiated bump is $O(r^{1/2-m_i})$. On the rest of the wall a positive lower bound is available; the interval-cover Lebesgue number, or taking a half subinterval, handles patch endpoints. Apply this estimate where $|h|\ge H/2$ and use the same uniform Taylor remainder as in §2 to obtain (2). The uniform neighborhood can also be shrunk so that every pair falls below the required height threshold.

The same argument gives an algebraic modulus on a bounded $C^K$ class, with the stated neighborhood regularity and integer $K>2m+7$. Periodic interpolation gives $\|h\|_{C^j}\le C H^{1-j/K}$ for $j=1,3$. The derivative signal is at least $cH^{1+(2m+1)/K}$ and the remainder $O(H^{2-6/K})$ is smaller. For the fixed truth use $\nu$ in place of $2m$.

**What worked.** Native shape calibration gives a fixed signed test at one base and a fixed finite bank on a whole ordered neighborhood. Hermite correction prevents pressure zeros that move or split from invalidating the relative approximation. Positive Fejér powers show which logarithmic loss cannot be removed even with all receivers. **What failed.** Sup-norm approximation alone cannot preserve a sign margin at a pressure zero. For two moving walls the best fixed-base scalar need not keep its sign at a displaced zero; the movable calibration in a finite bank proves (2) without asserting a sharp uniform exponent for all such pairs. For unrestricted smooth graphs, the Taylor estimate here does not compare to the weighted signal without a common bound controlling how narrow the displacement can become.

## 4. Uniform control of the entire outgoing difference from point readings

After possibly enlarging the same fixed aperture bank, the local ordered and signed-cone classes of §§1–3 satisfy the stronger estimate

\[
 \sup_{\omega\in S^{n-1}}|F_B(\omega,d)-F_A(\omega,d)|
 \le C\max_{j}|F_B(\omega_j,d)-F_A(\omega_j,d)|.
 \tag{3}
\]

The constant and list are independent of resolution. The receiver aperture can be arbitrarily small in advance. The same conclusion applies to the fixed isolated finite-type case and the three-dimensional moving transverse-vortex case in ordered-pressure-vortices.md. When the conormal is nowhere zero this follows directly from the positive path integral in §1: the derivative at every direction is bounded above by a constant times the absolute-speed integral, and that integral along the path is controlled by the signed reading.

For the cases with zeros, put $I=\int |h|W_A |q_A|^2\,dS$ at the base. As proved above, one finite combination of uniformly bounded coefficients has real native derivative at least $c I$. Moreover the uniform shape Taylor error $E=C\|h\|_{C^3}^2$ satisfies $E=o(I)$ on the stated priors, so $I\le C\|\mathcal R(F_B-F_A)\|_\infty$. In the fixed isolated case use the relative calibration to $\bar q_A$ (matching full jets) for this particular estimate.

To approximate all angular outputs, take a finite $C^D$ net for the compact family $\omega\mapsto q_{D,-\omega}$ on the reference, in the regularity used for the corresponding Hermite corrections. Approximate each net member by a finite span of aperture conormals using §1, and add all these directions to the bank. Compactness and uniform shape continuity ensure the same bounded coefficients give arbitrarily small fixed absolute error for each moving target $q_{A,-\omega}$. Correct these residuals at the same node lists or jet sites used above. The matrices and resulting coefficients are uniformly bounded independently of $A,\omega$, and the residuals now satisfy

\[
 \left|q_{A,-\omega}-\sum_j c_j(A,\omega)q_{A,-\omega_j}\right|\le \eta |q_A|.
\]

Thus each native derivative differs from a bounded finite combination of sampled derivatives by at most $C\eta I$, even for signed $h$. Transfer each derivative to the actual secant with error at most $CE$. The preceding control of $I$ gives (3). The same argument covers any fixed number of receiver angular derivatives, since their reciprocal conormal families are compact in the needed smooth topology. Shrinking the neighborhood and using a finite covering of a compact base class gives one bank for all sufficiently close comparable pairs whenever each base has such a local estimate. Extending (3) to separated comparable pairs additionally follows if their full columns differ on the compact separated set: certify each positive norm at an aperture point by angular analyticity and pass to a finite subcover. No unconditional compact separated-pair uniqueness is used here.

For the improved fixed-base planar $C^K$ bound with only $K>\nu+7$, the same proof uses the stronger kernel in §2. Take $I$ instead to be the integral of $|h|$ times a positive weight comparable near each zero to $|x|^{m_i+(m_i\bmod 2)}$, bounded below elsewhere. Approximate the family of target conormals in $C^1$ and interpolate their *values* exactly at the odd sites. This yields residual $O(\eta |x|)$ near such sites and $O(\eta)$ elsewhere, which again costs only $C\eta I$ after multiplication by $q$. The size bound for $I$ from §2 then dominates the Taylor error already in this larger neighborhood for nonnegative graphs.

The point readouts in (3) may also be duplicated with smooth aperture-average readouts if an $L^2$ full-column norm is used for noise. Approximate each reciprocal incidence by a normalized smooth angular average supported near its chosen point in the same aperture. Repeat the absolute approximations and finite jet corrections with these smooth averages directly; compactness maintains their strict matrix and calibration margins. This gives the matching lower bound in §2 also for full $L^2$ angular data, alongside the uniform upper bound.
