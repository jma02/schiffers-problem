# The original asymmetric oval has strictly nested equal-Gaussian perturbations

Fix the actual outer wall \(D\), the single incident plane \(I=e^{16ix_1}\), the waist \(p=z_D(e^{2.12i})\), and the original 96-direction Gaussian scalar \(A\) in [the eccentric-oval experiment](../../gaussian-beam-nested-ovals.md). The waist and all weights remain fixed as the obstacle varies. The following calculation constructs distinct sound-soft real-analytic Jordan solids \(K\Subset D\), arbitrarily close to \(D\) in every finite \(C^m\) norm, with **exactly the same complex scalar** \(A_K=A_D\).

## 1. Three explicitly prescribed inward velocities

Write \(z(\theta)=z_D(e^{i\theta})\), let \(v=|z'|\), and set \(n=-iz'=v\nu\), where \(\nu\) is the unit exterior normal. For \(m=36,50,108\), put
\[
 b_m(\theta)=\left[\tfrac12(1+\cos(\theta-2\pi m/384))\right]^{120}.
\]
The three-parameter family is \(z_{\mathbf s}=z-\sum_m s_m b_m n\). For small \(\mathbf s\), these are embedded analytic normal graphs. If all three parameters are positive, \(\sum_m s_m b_m>0\) everywhere since the three nonnegative bumps have different zero points. The new closed solid is strictly inside the original one.

Let \(q_I\) denote the physical total conormal of the incident plane, and \(q_W\) the total conormal associated to the *known test field*
\[
 W(y)=\sum_j w_j e^{-16i\omega_j\cdot(y-p)}.
\]
The three derivatives of \(A\), with one common sign, equal
\[
 H_m=\int_0^{2\pi} b_m(\theta)\,\big(v q_I\big)(\theta)\big(v q_W\big)(\theta)\,d\theta .
\tag{1}
\]
Indeed the Eulerian derivative for a normal velocity \(h\) solves the outgoing Dirichlet problem with trace \(-h q_I\). Applying the bilinear far-field reciprocity formula gives \(\delta A=\int_\Gamma h q_I q_W\,ds\). Here \(h=-v b_m\), hence the sign of all parameter derivatives is negative. Only the original incident plane is measured. One can obtain differentiability by pulling the Dirichlet problem with exact outgoing boundary condition on an enclosing circle to the fixed domain. A cutoff displacement that is the identity near the enclosing circle gives an analytic small perturbation of the invertible variational operator, so differentiating its inverse is legitimate.

If the triangle of the three complex \(H_m\) contains the origin in its interior, their real-linear map to \(\mathbb R^2\) has rank two and one-dimensional kernel with a vector having all three coordinates strictly positive. The implicit function theorem on the two real components of \(A\) gives a local level curve \(\mathbf s(\tau)=\tau \mathbf b+O(\tau^2)\) with that positive tangent. The three parameter derivatives stay positive on a small interval around zero. Across that interval, the inward normal displacement increases strictly at every point of the base wall, giving a continuously and strictly nested chain of obstacles with identical scalar, including \(D\) itself.

One may also prescribe uniform recession before applying localized corrections. Use \(z-\big(\tau+\sum_m s_m b_m\big)n\) instead. If the baseline moment for the constant \(1\) is \(H_0\), choose positive \(a_m\) solving \(\sum a_mH_m=-H_0\). Such coefficients exist since the three moment vectors positively span the plane and there is a strictly positive null vector. Fix one \(s_m=a_m\tau\); two independent remaining columns allow the other two \(s_m(\tau)=a_m\tau+O(\tau^2)\) to be solved for by the same theorem. For small positive \(\tau\), the inward normal displacement is at least \(1.2\tau\) at every point. This version avoids relying on the tiny tails of distant individual bumps for strict containment.

The full measured column genuinely changes along the chain. If its first derivative were identically zero, Rellich's lemma would make the outgoing shape derivative vanish throughout the exterior. Its boundary trace is \(-h q_I\) with \(h\) strictly negative everywhere. This would give both zero Dirichlet and zero Neumann data for the physical total field on its boundary, contradicting unique continuation and the incident plane. The angular far-field derivative is analytic, so in the plane only finitely many individual receiver angles can have zero derivative at the base obstacle. At any other fixed angle a real projection of the complex reading has strictly monotone derivative locally, distinguishing all nearby members of the equal-Gaussian chain.

## 2. Controlling the physical derivative

The [Arb verifier](../../gaussian_benchmark_inward_cone.py) fits both incident fields with 256 interior sources at \(0.88z(2\pi j/256)\). It treats the proposed coefficients as dyadic inputs and checks each conormal independently of the conditioning of the proposal. Write \(\tilde q_I,\tilde q_W\) for the conormals of these approximate total fields, \(f\) for their respective trace residual, and \(h_*=x\cdot\nu>1.5\). The [exterior star-shaped Rellich estimate](../../mfs-beam-residual-validation.md) implies
\[
 \|q-\tilde q\|_{L^2(ds)}
 \le \frac{2(2.53\,\|\nabla_\Gamma f\|_2+41\,\|f\|_2)/\sqrt{1.5}
              +\sqrt{2.53}\,\|\nabla_\Gamma f\|_2}{\sqrt{1.5}} .
\tag{2}
\]
Here the true wall is inside radius \(2.53\), \(k=16\), and \(1.2<v<2.78\). The last speed lower bound follows from the leading Laurent term minus the sum of the derivative tails. Formula (2) uses the physical outgoing error between fields with identical incident part.

The verifier integrates on 1,536 real wall nodes using the analytic strip \(|\Im\theta|\le0.038\). If an analytic integrand on the strip has supremum \(M\), the angular mean error is at most \(2M/(e^{1536(0.038)}-1)\), by its Fourier coefficient bounds. To integrate \(|f|^2\), multiply the holomorphic continuation by its Schwarz conjugate. The same applies to \(f'\) and \(v\tilde q\). Then
\(\|f\|_{L^2(ds)}^2\le2.78\int |f|^2\,d\theta\) and
\(\|\nabla_\Gamma f\|_{L^2(ds)}^2\le(1/1.2)\int |f'|^2\,d\theta\).

The minimum real distance from a source to the wall is \(0.18\) since the star kernel contains the disk of radius \(1.5\). Both Laurent coordinate continuations \(z,z^\#\) move by at most \(B=0.038 S\), where \(S\) bounds their first derivatives on the strip. If the real source distance is \(r\), its holomorphic continuation as the square root of the bipolynomial distance moves by at most \(B\). Indeed the two complex linear factors, divided by their corresponding real-parameter base values, lie in the disk \(D(1,B/r)\). For \(0<b<1\), the principal logarithm maps \(D(1,b)\) to a convex set: along its simple image boundary \(\log(1+be^{i\theta})\), the tangent angle has positive derivative \(\Re(1/(1+be^{i\theta}))\). Consequently the geometric mean of the two normalized factors also lies in \(D(1,B/r)\). The real part of the resulting Hankel argument stays above one. On real arguments at least \(2\), \(|H_0^{(1)}|^2+|(H_0^{(1)})'|^2\) is decreasing by the Bessel equation, and is below one at \(2\). The ODE norm along the complex perturbation is at most two, controlling both the Hankel function and its derivative. The analytic tangential and conormal-times-speed distance derivatives are bounded by \(S(r+B)/(r-B)\), maximal at the minimal real distance. These bounds, including the sum of absolute proposed source strengths below 3,000, are checked in the verifier.

For the product moments (1), the same strip applies to the approximating conormals times speed, with \(|b_m|\le[(1+\cosh(0.038))/2]^{120}\). If \(\epsilon_I,\epsilon_W\) are the bounds in (2), then the additional physical error in each integral is at most
\[
 2.78\left[\epsilon_I\|\tilde q_W\|_2+
             \epsilon_W\|\tilde q_I\|_2+\epsilon_I\epsilon_W\right].
\]
Finally the verifier computes the three signed distances of the origin to the sides of the approximate triangle. They have the same sign and exceed the entire absolute error for each complex vertex. Every support function of the triangle changes by at most this error under the physical corrections, so the true triangle also contains the origin in its interior.

An independent 4,096-node calculation using Taylor enclosures for the radial Hankel kernels gave approximate vertices \(1.2531+0.4460i,\ 2.6932-3.3434i,\ -24.0963+12.5907i\), a common physical vertex-error radius below \(0.000359\), and minimum edge distance above \(0.94359\). Thus the physical positive-span test has margin above \(0.9432\).

The explicit three-parameter chain is separated by **the exact forward receiver \(j=0\)** in the original bank. The native 1,536-node calculation treats the reciprocal field \(e^{-16ix_1}\) as a third boundary solve. Put \(J_m=\int b_m(vq_I)(v q_{-d})\,d\theta\), and normalize the positive true tangent coefficients by \(\sum\lambda_m=1\). These coefficients are the three cyclic determinants \(\Im(\bar H_{m'}H_{m''})\) divided by their sum. Enclosing the physical \(H_m,J_m\) and those determinants gives \(\Re\sum\lambda_mJ_m>1.3\). The actual inward derivative has the common minus sign, so its real projection at forward is strictly monotone on a small interval about the reference. This receiver is already among the 96 terms of the exactly equal Gaussian sum.

**What worked.** The measured scalar has no local monotonicity on strictly inward displacements at this particular oval. Three wall velocities let the two real receiver components cancel exactly on a curve of nested shapes.

**What failed.** A large coherent outer reading does separate the designated smaller obstacle, and some whole interior disks of competitors, but its coherence does not exclude competitors near the true boundary. The collision established here concerns a single complex scalar, so it does not yield equal full far fields.
