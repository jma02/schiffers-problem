# Simultaneous illumination by small sound-soft disks with a uniform bound for every incident direction

Work in the plane at \(k=1\). Write \(P_d(x)=e^{i d\cdot x}\),
\(d\mu=dS/(2\pi)\) on \(S^1\), and let
\[
  H_g(x)=\int_{S^1}g(\omega)e^{-i\omega\cdot x}\,d\mu(\omega).
\]
For a finite union \(A\) of open disks with pairwise disjoint closures,
\(\mathcal B_A f\) is the outgoing field with Dirichlet trace \(-f\)
on \(\partial A\). The input only needs to solve the Helmholtz equation
near those disks. Use the norms
\[
  \|u\|_R=\sup_{\overline B_R}|u|,\qquad
  \|v\|_{\mathrm{out},R}=\sup_{|x|\ge 2R}\sqrt{|x|}\,|v(x)|.
\]

**Lemma.** Fix \(R>0\), distinct directions \(d_1,\ldots,d_J\) (opposite
directions are allowed), and a closed ball \(Z\) in a finite-dimensional
real parameter space. Let \(p_j(z)=H_{a_j(z)}\) for smooth complex
densities \(a_j(z)\) depending continuously and affinely on \(z\in Z\).
Set
\[
        L_0=\int_{S^1}\sum_{j=1}^J\sup_{z\in Z}|a_j(z,\omega)|\,d\mu(\omega).
\]
For every \(\delta>0\) there is a finite family \(A(z)\) with fixed
centers and continuously varying positive radii less than one. The
closed unit disks about the centers are disjoint and lie outside
\(\overline B_{2R}\). Write \(V_d=P_d+\mathcal B_{A(z)}P_d\). Then
\[
\begin{aligned}
  \sup_{j,z}\|V_{d_j}-p_j(z)\|_R &<\delta,\\
  \sup_z\|\mathcal B_{A(z)}v\|_R &\le \delta\|v\|_{\mathrm{out},R},\\
  \sup_{d\in S^1,z\in Z}\|V_d\|_R &\le C(J,L_0).
\end{aligned}
\]
The second estimate holds for every outgoing Helmholtz field outside
\(\overline B_R\). The response operators into \(C(\overline B_R)\) are
continuous in \(z\) in operator norm on these inputs, and \(V_d\) is
jointly continuous in \((d,z)\) there. The total perimeter of the
disks can be made smaller than any prescribed positive number, uniformly
in \(z\). The constant in the last estimate is independent of the
tolerance, the radii, the derivatives and suprema of the densities,
and the separation of the distinct directions.

## Preparing the two rings

Approximate \(P_{d_j}\) on \(\overline B_R\) to error less than
\(\delta/3\) by \(H_{\chi_j}\), using a nonnegative smooth density
of integral one supported near \(-d_j\). The error is bounded by
\(R\sup_{\omega\in\operatorname{supp}\chi_j}|\omega+d_j|\).
Put
\[
 \kappa=\sqrt{2/\pi}\,e^{-i\pi/4},\qquad
 g_j(z)=a_j(z)-\chi_j,\qquad b_j(z)=g_j(z)/(-i\kappa).
\]
Choose a smooth positive \(G\) with
\[
 G(\omega)>2\sum_j\sup_z|b_j(z,\omega)|,\qquad
 \int G\,d\mu\le 1+2(L_0+J)/|\kappa|.
\]
Such a majorant follows from uniform smooth approximation of the
continuous right side of the first inequality and a small upward shift.
For each fixed tolerance the set of \(g_j(z)\) is compact in \(L^1\),
so \(H_{g_j(z)}(x)\to0\) uniformly in \(j,z\) as \(|x|\to\infty\).
Indeed a finite \(L^1\) net of trigonometric polynomials suffices, and
each of their angular modes decays by the Bessel asymptotic.

Use \(m\) groups. One group, with integer resolution \(n\), consists
of two rings of radii \(r=n\) and \(r=n+c\), where \(c=5\pi/2\).
Both use the directions \(\omega_l=(\cos(2\pi l/n),\sin(2\pi l/n))\)
for \(0\le l<n\). At \(y=r\omega_l\) take a disk of radius \(t\) defined by
\[
\begin{aligned}
 \alpha_r(z,\omega)&=G(\omega)+
      2\Re\sum_j b_j(z,\omega)e^{-ir(1+d_j\cdot\omega)},\\
 \eta(t):=\frac{\pi}{2\log(1/t)}
       &=\frac{\alpha_r(z,\omega_l)}{2m\sqrt n}.
\end{aligned}
\]
Thus \(0<\alpha_r<2G\). All radii are continuous in \(z\), and the
group perimeter is at most
\(4\pi n\exp[-\pi m\sqrt n/(2\|G\|_\infty)]\).
Centers on different rings at the same angular index are \(c\) apart.
At cyclic index distance \(1\le l\le n/2\) the separation is at least
\(2n\sin(\pi l/n)\ge4l\), including on different rings.

For a regular input \(f\) of sup norm at most one on the closed unit
disk about \(y\), the isolated disk response at \(s=|x-y|\ge2\) satisfies
\[
 S_{y,t}f(x)=-i\eta(t) f(y)H_0^{(1)}(s)+O(\eta(t)^2 s^{-1/2}),
 \qquad |S_{y,t}f(x)|\le C_0\eta(t)s^{-1/2}.
\]
The constants are absolute for all sufficiently small \(t\). These are
the [single disk estimates in the one-wave proof](https://github.com/jma02/schiffers-problem/blob/e24dac2bc77ce711866ba834196bbd9a941d4d8b/one_wave_pair.tex#L364).
The monopole error is \(O(\log^{-2}(1/t))\), and the higher orders cost
\(O(t^2)\). We will choose \(n\) arbitrarily large for each fixed \(m,G\).

For input \(P_{d_j}\), uniformly on a previously fixed compact set of
\(x\)'s and over all parameters, the sum of isolated responses of the
group is
\[
 \frac{-i\kappa}{2m}\sum_{r=n,n+c}
 \frac1n\sum_{l=0}^{n-1}\alpha_r(z,\omega_l)
     e^{ir(1+d_j\cdot\omega_l)} e^{-i\omega_l\cdot x}+o(1).
\]
Indeed \(H_0^{(1)}(|x-y|)=\kappa n^{-1/2}e^{ir-i\omega_l\cdot x}
+O(n^{-3/2})\), and the sum of the single disk errors is \(O(n^{-1/2})\)
for fixed parameters of the construction.

We show that this converges to \(H_{g_j(z)}/m\). The term with \(b_j\)
is its Riemann sum. The \(G\) term and all other terms with \(b_i\)
have nonzero angular phase vectors \(d_j\) and \(d_j-d_i\), respectively.
Terms with \(\overline{b_i}\) have vector \(d_j+d_i\). If \(d_i=-d_j\),
their phase is the constant \(e^{2ir}\). The two leading terms cancel
exactly because \(e^{2ic}=-1\) and the angular grids are identical.

For every fixed nonzero phase vector \(a\), the normalized sums
\[
   \frac1n\sum_l F(2\pi l/n)e^{in\varphi(2\pi l/n)},
   \qquad \varphi(\theta)=a\cdot(\cos\theta,\sin\theta),
\]
tend to zero uniformly for bounded \(C^1\) amplitudes \(F\). This includes
the extra factor \(e^{ic\varphi}\) of the second ring and the compact
set of \(x,z\) above. Delete short arcs about the finitely many points
where \(\varphi'(\theta)\in\mathbb Z\). The omitted fraction can be made
arbitrarily small. On each remaining interval write \(u_l=e^{in\varphi(2\pi l/n)}\).
The ratio \(u_{l+1}/u_l=\exp(2\pi i\varphi'(2\pi l/n)+iO(1/n))\) is uniformly
separated from one and has successive differences \(O(1/n)\).
Substitute \(u_l=(u_{l+1}-u_l)/(u_{l+1}/u_l-1)\) and sum by parts.
The unnormalized sum on each interval is bounded independently of \(n\),
including the two ends. Let the deleted lengths tend to zero. The
Riemann sums for the nonoscillatory terms also converge uniformly by the
uniform derivative bounds. This proves the stated convergence.

## Repeated scattering and a bound independent of the tolerance

For inputs of sup norm at most one on each unit disk, two different
estimates apply to a group.

* Within the group, omitting the response at its own unit disk, each
row has absolute sum bounded by \(D/m\), with \(D\ge1\) a constant
times \(1+\|G\|_\infty\). This follows by summing
\((4l-1)^{-1/2}\) up to \(n/2\) for both rings and adding the same-index term.
* On \(\overline B_{n/2}\) the absolute sum is bounded by \(B/m\),
where \(B\ge1\) depends only on \(J,L_0\). In fact the distance is at least
\(n/2\), and summing the disk estimate gives at most a constant times
\((mn)^{-1}\sum_l G(\omega_l)\). For all sufficiently large \(n\) the
average is at most \(1+\int G\,d\mu\).

Fix \(\lambda=4B\), then an integer \(m\ge4D\) as large as necessary
below. On each group take the product of the regular Helmholtz spaces
on its closed unit disks with maximum sup norm. Let \(M_{sr}\) map data
on group \(r\) to the sum of their isolated scattered fields on group
\(s\), omitting self-interaction. Choose \(n_1,\ldots,n_m\) successively
large so that both absolute bounds above apply, and at step \(s\)

1. The target disk and all earlier unit disks lie in \(B_{n_s/2}\).
The new unit disks lie outside \(\overline B_{2R}\), are separated by
more than two from the earlier ones, and have
\(\sup_{j,z}|H_{g_j(z)}|<1/m\) on them.
2. On the target and all earlier unit disks the new group's isolated
sum for each prescribed plane wave is within \(1/m^2\) of
\(H_{g_j(z)}/m\), uniformly in \(z\).
3. The inward groups acting on this new group satisfy
\(\sum_{r<s}\|M_{sr}\|<e^{-\lambda}/(4m)\), uniformly in \(z\).
4. The new group's perimeter is below the desired total divided by \(m\).

These choices use uniform decay, convergence on a fixed compact set,
decay from finitely many previously chosen disks, and the perimeter bound,
respectively. All four requirements hold for arbitrarily large \(n_s\).

In the weighted norm \(\max_s e^{\lambda s/m}\|f_s\|_\infty\), the row
contribution of groups \(r>s\) is bounded by
\[
     \frac{B}{m}\sum_{l\ge1}e^{-\lambda l/m}
       =\frac{B}{m(e^{\lambda/m}-1)}\le \frac14.
\]
The diagonal costs at most \(D/m\le1/4\) and earlier groups at most
\(1/(4m)\). Thus \(\|(I-M)^{-1}\|_{\infty\to\infty}\le4e^\lambda\)
in the unweighted norm. Let \(Q\) take all inputs to the sum of their
isolated responses on \(\overline B_R\), so \(\|Q\|\le B\).
Then
\[
           \mathcal B_{A(z)}f|_{\overline B_R}=Q(I-M)^{-1}f .
\]
Indeed \(\xi=f+M\xi\) is the total input to each individual disk from
the original input and all other disks. The sum of the isolated responses
to \(\xi\) cancels \(f\) on every boundary and is outgoing.

Every plane wave has unit norm on all the unit disks. The equality
therefore bounds \(\|V_d\|_R\) by \(1+4Be^\lambda\) for **every**
\(d\in S^1\). Also
\[
    \|\mathcal B_{A(z)}v\|_R
       \le \frac{4Be^\lambda}{\sqrt{n_1-1}}\,\|v\|_{\mathrm{out},R}.
\]
For each prescribed plane wave, on group \(s\) the total isolated
contribution of later groups differs by at most \(1/m\) from
\((m-s)H_{g_j(z)}/m\), itself at most \(1/m\) there. Consequently
\(\|MP_{d_j}\|_\infty\le(D+3)/m\) and
\(\|QP_{d_j}-H_{g_j(z)}\|_R\le1/m\). Using
\((I-M)^{-1}-I=(I-M)^{-1}M\) gives
\[
 \|\mathcal B_{A(z)}P_{d_j}-H_{g_j(z)}\|_R
       \le \frac{1+4Be^\lambda(D+3)}{m}.
\]
Choose \(m\) large enough to make the last bound below \(\delta/3\),
then \(n_1\) sufficiently large for the return coefficient to be below
\(\delta\). This proves all the estimates.

Finally, the centers and input spaces are fixed throughout \(Z\).
The single-disk operators into the other disks and the target vary
continuously in operator norm with the radius. For this, truncate the
circular Fourier series at the unit circle. The trace and its radial
derivative have a uniformly summable high-order bound of the form
\(C(1+l)(2t)^l\) on unit-norm inputs, by the single-disk estimate's
proof, after choosing all \(t<1/4\). Each retained coefficient depends
continuously in operator norm by interior derivative estimates for the
inputs and nonvanishing of the Hankel denominators. Exterior Green
representation propagates the convergence to distances at least two.
The finite sums \(M,Q\), the uniformly bounded inverse, and thus the
response are continuous in \(z\). Restriction of the plane wave to the fixed
unit disks is continuous in \(d\). This finishes the proof.

**What worked.** Pairing the rings removes the constant phase at opposite
incidences. The bound on the response for all other directions depends
only on the integral of the majorant because only the same-group
interaction requires its maximum, absorbed by the choice of \(m\).

**Where it stops.** The lemma gives approximate local inputs and a small
return operator for one common array. Exact matching of prescribed
observables, or equality of two complete patterns, requires an additional
argument.
