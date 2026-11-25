# An enclosing-disk bound for the original 96 Gaussian receivers at unknown location

For the single incident wave \(e^{16ix_1}\) and the original, unfiltered scalar of [the eccentric oval experiment](gaussian-beam-nested-ovals.md), every smooth sound-soft obstacle contained in a disk of radius **0.132855625** has normalized scalar magnitude **below 24.568797**. The measured outer obstacle has certified magnitude **above 24.56890**. The disk center can be anywhere in the plane. The competitor may have many components, trapping, or thin passages. No equality hypothesis is imposed on its other receivers. At radius \(1/8\) the elementary angular-correlation ceiling is **23.577550**. The radius-\(0.8\) result from the oval experiment assumes a prescribed disk and star-shaped competitors.

## 1. A positive quadratic form on all the physical surface charges

Let the obstacle \(K\) be compactly contained in \(B_R(c)\). Set \(x=kR<j_{0,1}\) and move the coordinate origin to \(c\), dividing the wave by the unit scalar \(e^{ikd\cdot c}\). Choose the positive horizontal axis along the prescribed incident direction \(d\). Put \(q=\partial_{\nu_K}U\), oriented from the obstacle into the fluid. The Dirichlet trace identity reads \(\Phi*q=I=e^{ikd\cdot y}\) on \(\partial K\), where \(\Phi=(i/4)H^{(1)}_0\) is the outgoing fundamental solution. Define
\[
 Q_m=\int_{\partial K}J_m(k|y|)e^{-im\arg y}q(y)\,ds(y).
\]
For real \(t\), the kernel \(\Re\Phi+t\Im\Phi\) has the disk expansion
\[
 G^D_{B_R,k}(y,z)+\tfrac14\sum_{m\in\mathbb Z} A_m
       J_m(k|y|) J_m(k|z|)e^{im(\arg y-\arg z)},\qquad
 A_m=t-Y_m(x)/J_m(x).
\]
Indeed \(\Re\Phi=-Y_0/4\); Graf's addition formula and subtracting the regular Dirichlet extension of its wall values give the displayed coefficient. The \(\Im\Phi=J_0/4\) part contributes \(t/4\) in every degree. The correction series converges absolutely on compact subdisks. The Dirichlet Green operator of \(-\Delta-k^2\) on \(B_R\) is positive as a quadratic form by the first eigenvalue bound. Surface charges are admissible in \(H^{-1}(B_R)\) by the trace theorem. Since the real and imaginary parts of \(\Phi\) are separately real symmetric, their quadratic forms on \(q\) are real even for complex \(q\). Testing the decomposition on \(q\) and using the trace identity gives
\[
 \sum_m A_m |Q_m|^2
 \le 4\Re\left[(1-it)\sum_m i^m\overline{Q_m}\right].
\]
All \(J_m(x)\) for \(m\ge0\) are positive since their first positive zeros are at least \(j_{0,1}\). The even sequence \(Y_m/J_m\) tends to minus infinity, by its fixed-argument large-order behavior. Choose \(t>\sup_m Y_m(x)/J_m(x)\), set \(a_m=A_m^{-1}\), and \(M=\sum_m a_m\). Completing the square gives
\[
 \sum_m A_m|Q_m-2(1-it)i^m a_m|^2\le 4(1+t^2)M.
\tag{1}
\]
The positivity argument holds for every placement of the wall inside the disk and does not require invertibility of a boundary integral equation on the obstacle.

## 2. The receiver support function

For the incident direction \(d\) and relative receiver angles \(\phi_j\), let the finite weights be positive with \(\sum w_j=1\). The original receiver phases after the translation are \(z_j=w_j e^{ik(p-c)\cdot\omega_j}\). Up to the same unit scalar as above, the normalized physical scalar is
\[
 A_K=\sum_m (-i)^m B_m Q_m,\qquad B_m=\sum_j z_j e^{im\phi_j}.
\]
Write \(P(\phi)=\sum_m a_m e^{im\phi}\), a real even function. The support bound of (1) and the triangle inequality give the location-free estimate
\[
 |A_K| \le 2\sqrt{1+t^2}\left[
 \sum_j w_j |P(\phi_j)|
 + \left(M\sum_{j,l} w_jw_l |P(\phi_j-\phi_l)|\right)^{1/2}\right].
\tag{2}
\]
For the center of (1), sum \(a_m B_m\) first. For its weighted radius, expand \(\sum_m a_m |B_m|^2\) as a double sum over receiver phases. Both subsequent absolute-value bounds hold uniformly in \(c\). Every receiver of total variation at most one also has the simpler pointwise ceiling \(4\sqrt{1+t^2}M\). The result for containment in a closed radius-\(R\) disk follows by first using a slightly larger radius and then taking a limit. The series converge uniformly for \(x\) near each certified argument by the same recurrence tail bound.

For the original benchmark, \(\phi_j=2\pi j/96\) and \(w_j\) is proportional to \(\exp[36(\cos\phi_j-1)]\). [The Arb verifier](gaussian_location_free_disk_bound.py) uses real ball arithmetic at 128 bits, includes both infinite harmonic tails, and computes the following upper bounds.

| \(kR\) | \(t\) | Receiver | Ceiling |
|---:|---:|---|---:|
| 2 | 6.36 | Any unit-total-variation weights | 24.565164 |
| 2 | 6.674 | Original Gaussian | 23.577550 |
| 2.05544 | 7.78656 | Original Gaussian | 24.568880 |

For the tail, initialize \(Y_{21}<Y_{20}<-1\) by Arb. The order recurrence and \(2m/x>2\) keep \(Y_m\) decreasing for all larger \(m\). The real-argument Poisson integral gives \(0<J_m(x)\le(x/2)^m/m!\), so the sum of the omitted \(a_m\) is bounded by a geometric majorant including both signs of \(m\).

**What worked.** Positivity of the guard-disk resolvent controls the exact physical charges even if their pointwise conormals are large. Completing the square uses both parts of their complex boundary identity. Angular correlations of the original Gaussian increase the certified radius from \(0.125\) to \(0.128465\).

**What failed.** Translating the disk loses the individual waist phases. Optimizing (2) numerically gives a crossing near \(kR=2.05544109\) or \(R=0.128465068\), yielding little room to increase the last certified value with this formula. This numerical crossing is only diagnostic. The proof uses the first guard eigenvalue and discards the nonnegative interior energy; it does not cover all trapping rivals in the prescribed radius-\(0.8\) disk.

## 3. Bilinear reciprocity increases the certified radius

Use the real basis \(J_0,\sqrt2J_m\cos(m\theta),\sqrt2J_m\sin(m\theta)\) for positive \(m\), with Bessel functions evaluated at \(k|y|\). Write \(T(u,v)=\int_{\partial K}I_v q_u\,ds\) for the bilinear response to two incident fields with coefficient vectors \(u,v\) in this basis. It is symmetric. Indeed, each \(I_v=\Phi*q_v\) on the wall and the single-layer kernel is symmetric in its two arguments. Formula (1) holds for arbitrary finite linear combinations of plane waves \(I_u\), with center \(2(1-it)a_m u_m\) and squared radius \(4(1+t^2)\sum a_m|u_m|^2\). Here the sum over the real basis has one entry for \(m=0\) and two for \(m\ge1\). In particular,
\[
 |T(h,h)-2(1-it)N|\le2\sqrt{1+t^2}\,M_h,\qquad
 N=\sum a_m h_m^2,\quad M_h=\sum a_m|h_m|^2 .
\tag{3}
\]
When \(A_0=0\) and \(h_0=0\), omit the monopole in (3). This follows directly by completing the square on the remaining coefficients, or by taking \(t\) down to \(Y_0(x)/J_0(x)\) from above. All other \(A_m\) remain positive at the argument used below.

For each receiver, let \(u\) be the coefficients of the plane from \(d\), \(v\) those of the plane from \(-\omega\), and \(h_\pm=(u\pm v)/2\). The unweighted receiver amplitude, after removing its unit translation phase, is \(T(u,v)=T(h_+,h_+)-T(h_-,h_-)\). Take the angular bisector of \(d\) and \(\omega\) as the coordinate axis, and write their signed angles as \(-\phi/2,\phi/2\). The real-basis plane coefficients at angle \(\beta\) are \(1,\sqrt2 i^m\cos(m\beta),\sqrt2 i^m\sin(m\beta)\). The receiver test coefficients \(v\) are their complex conjugates at \(\beta=\phi/2\). It follows that even orders of \(h_+\) have squared norm \(c_m\cos^2(m\phi/2)\), odd orders \(c_m\sin^2(m\phi/2)\), where \(c_0=1\), \(c_m=2\) for positive \(m\). The roles of sine and cosine are reversed for \(h_-\). For both \(h_\pm\), even-order coefficients are real, odd-order coefficients purely imaginary.

Choose \(t_+\) for the plus test and \(t_-=Y_0(x)/J_0(x)\) for the minus test, whose monopole vanishes. Denote the corresponding sums of \(a_m |h_{\pm,m}|^2\) over even and odd orders by \(E_\pm,O_\pm\), respectively. Equation (3) bounds each point reading by
\[
 2\left|(1-it_+)(E_+-O_+)-(1-it_-)(E_--O_-)\right|
 +2\sqrt{1+t_+^2}(E_++O_+)+2\sqrt{1+t_-^2}(E_-+O_-).
\tag{4}
\]
Multiply by the original \(w_j\) and sum. This pointwise estimate works for every phase induced by shifting the disk. Varying \(t_+\) with angle is legitimate since each inequality applies to the same physical obstacle. Antipodal directions use either bisector.

The [same Arb verifier](gaussian_location_free_disk_bound.py) bounds the weighted sum at **\(kR=2.12569\)** by **24.568796332**. It checks the positive denominators, uses fixed decimal \(t_+\) at each point, and sums both order tails. The comparison with \(24.56890\) certifies the claimed radius \(2.12569/16=0.132855625\).

The [sharpened physical residual certificate](gaussian-benchmark-disk-collision.md) gives \(|A_D|>24.57753\) on the same original receiver. Against this sharpened lower bound (4) excludes every \(R\le\mathbf{0.132880625}\), since the validator obtains \(24.577462769\) at \(kR=2.12609\).

**What worked.** Bilinear reciprocity preserves the complex center of both quadratic tests. The difference phase has zero monopole, permitting its cheaper support parameter even at the limit where the monopole weight vanishes. No additional incident direction is measured.

**What failed.** These bounds still require \(kR<j_{0,1}\). Keeping \(t_-=Y_0/J_0\) and numerically optimizing \(t_+\) per angle puts the benchmark crossing near \(kR=2.12570\). This estimates the limit of that chosen optimization and does not identify an extremizing physical obstacle.
