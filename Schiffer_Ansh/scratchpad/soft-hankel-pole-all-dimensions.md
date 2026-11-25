# Every-dimensional acoustic point poles and a uniform subsonic mass bound

In a nested pair, the discrepancy is the shell between the two soft boundaries. In an interlocking pair, use both discrepancy fluids, each seen from its own physical solution. The conormal endpoint allocation, full hull convention, and pointwise three-dimensional normalization are given in [the outer-solid capacity proof](soft-pole-outersolid-capacity.md).

## 1. Pointwise inequality

Let \(n\ge2\), \(\nu=(n-2)/2\), and use the outgoing fundamental solution \(\Phi_{n,k}(r)=(i/4)(k/(2\pi r))^\nu H_\nu^{(1)}(kr)\). Put \(M(r)=|\Phi_{n,k}(r)|\) and \(c(r)=\partial_r\arg\Phi_{n,k}(r)\). The Bessel Wronskian gives
\[
       c(r)=\frac{k}{(\pi kr/2)|H_\nu^{(1)}(kr)|^2},
       \qquad  (\Delta+k^2)M=-\delta_0+c(r)^2M .
\]
The second formula follows from the radial polar decomposition off zero. The inward flux of the modulus at a small pole sphere tends to one by the fundamental Bessel asymptotics, including the planar logarithm. The smooth radial term is locally integrable: in two dimensions \(c(r)^2M(r)=O(r^{-2}|\log r|^{-3})\), and in \(n\ge3\) it is \(O(r^{n-4})\). Thus no other distribution supported at the pole occurs, by small-sphere integration or regularizing \(M\).

For a strictly nested soft pair use the positive endpoint measure \(\mu=(\Delta+k^2)b\) before subtracting its interior phase contribution. At the receiver \(z\), convolution yields
\[
       (M*\mu)(z)=-b(z)+\int_\Omega M(|x-z|)c(|x-z|)^2 |U(x)|\,dx .
\]
Subtract the volume lower bound on \(\mu\) and take absolute values of its wall-layer contributions to obtain
\[
 \int_\Omega M(|x-z|)
      [c(|x-z|)^2-|\nabla\arg U(x)|^2]_+ |U(x)|\,dx
       \ \ge\ b(z)+\sum_i|I(z)-\widetilde U_i(z)|.
\]
One may first justify the inequality almost everywhere by positive convolutions and use a nonnegative smooth receiver approximation. The version at each \(z\) follows by continuity of the right-hand side and of the positive-part integral: away from the diagonal dominated convergence applies, while the near-diagonal contribution is uniformly bounded by the shrinking \(L^1\) mass of \(c^2M\) times \(\sup|U|\). For interlocking pairs use the two discrepancy measures as in Experiment 2. The right-hand side is at least two on the filled hull when the two physical walls have no common accessible conormal of positive area. With such a common charge, the hull bound is twice the modulus of the effective incident field obtained by subtracting its shared single layer. No Newton equilibrium integration is claimed here with the radius-dependent kernel.

In dimension three \(c=k\) and this recovers the preceding Newton bounds. In dimensions at least four the Nicholson integral for \(|H_\nu^{(1)}|^2\) increases strictly with \(\nu\ge1/2\) at fixed positive argument, so \(c<k\) at every finite radius. Near the pole \(c(r)\) is of order \(k(kr)^{n-3}\). In dimension five,
\[
       M(r)=\frac{\sqrt{1+k^2r^2}}{8\pi^2r^3},\qquad
       c(r)=\frac{k^3r^2}{1+k^2r^2},\qquad
       c(r)^2M(r)=\frac{k^6r}{8\pi^2(1+k^2r^2)^{3/2}} .
\]
The receiver automatically ignores any region where the actual local phase speed exceeds this smaller radial speed. In the plane \(c>k\) and the extra integrable near-pole term must be retained. [Hankel Wronskians](https://dlmf.nist.gov/10.5.E2) · [Nicholson integral](https://dlmf.nist.gov/10.9.E30)

**What worked.** The natural acoustic pole supplies its own radial phase speed. Replacing it by \(k\) would discard a strict gain throughout space for \(n\ge4\) and would give the wrong sign near planar poles. **Limit.** The radial weight need not be a Newton potential, so the simple three-dimensional interpretation through ordinary electrostatic capacity does not directly carry over.

## 2. Uniform subsonic mass in dimensions four and higher

Define \(s_i(x)=[k^2-|\nabla\arg U_i|^2]_+|U_i|\) on each physical discrepancy \(\Omega_i\). Let \(D_n=k^{-n}\sup_{r>0}M(r)c(r)^2\). This is independent of \(k\) by radial scaling, is finite for \(n\ge4\) by the small-radius estimate \(O(r^{n-4})\) and the outgoing large-radius decay \(O(r^{-(n-1)/2})\), and is positive. Since \(c<k\),
\[
 M[c^2-|\nabla\arg U_i|^2]_+|U_i|
   \le k^{-2}Mc^2\,s_i .
\]
The radial function \(Mc^2\) is analytic for \(r>0\) and is nonconstant by its large-radius decay, so it is strictly below its supremum at almost every point. Positive right-hand mass in the point-source inequality forces \(s_i>0\) on a positive-volume set for at least one \(i\). At any receiver in the filled hull for an equal-data pair without common wall area this proves
\[
          k^{n-2}\sum_i\int_{\Omega_i}s_i>\frac{2}{D_n}.
\]
The sum reduces to the single shell in a strictly nested pair. A shared accessible conormal contributes its effective incident amplitude as in the companion note.

In dimension five \(D_5=(8\pi^2)^{-1}\max_{t>0}t/(1+t^2)^{3/2}=1/(12\sqrt3\,\pi^2)\). The maximum occurs at \(t=1/\sqrt2\), since the derivative is \((1-2t^2)/(1+t^2)^{5/2}\). Thus the dimension-five lower bound is exactly \(24\sqrt3\,\pi^2\) for \(k^3\sum_i\int s_i\).

In dimension four \(M c^2=k^4/[2\pi^3(t|H_1^{(1)}(t)|)^3]\). The recurrence for \(H_1\) and the derivative of \(H_0\) give
\[
       \frac{d}{dt}\big(t^2|H_1^{(1)}(t)|^2\big)
         =2t^2(J_0J_1+Y_0Y_1)=-t^2\frac{d}{dt}|H_0^{(1)}(t)|^2>0 .
\]
The strict sign is immediate by differentiating the positive Nicholson integral with decreasing \(K_0(2t\sinh u)\). The small-\(t\) limit of \(t|H_1^{(1)}|\) is \(2/\pi\), so \(D_4=1/16\) and \(k^2\sum_i\int s_i>32\).

**What worked.** Bounding \(Mc^2\) gives a shape-independent amount of subsonic amplitude for every collision in \(n\ge4\). The stated constants for \(n=4,5\) are the exact suprema for these radial point-probe kernels. The lower bounds are not asserted sharp over actual physical collisions.
