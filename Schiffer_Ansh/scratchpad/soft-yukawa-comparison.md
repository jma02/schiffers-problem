# Comparing a sound-soft obstacle to a decaying Yukawa field

In three dimensions put \(N(x)=1/(4\pi |x|)\), \(Y_m=e^{-m|x|}N\), \(G_k=e^{ik|x|}N\), and let \(\mu_K\) be the positive unit equilibrium charge of the true solid \(K\), so \(p=N*\mu_K=1\) on \(K\). Set
\[
 H_m=\|(N-Y_m)*\mu_K\|_\infty,\qquad A=1+k^2/m^2 .
\]
One prescribed plane wave at frequency \(k\) identifies \(K\) against **all** admissible sound-soft rivals if for some \(m>0\)
\[
         A H_m+\frac{2A H_m}{1-H_m}<1.
\]
In particular one may take \(m=k\) and \(H_k<(7-\sqrt{41})/4\). This permits unbounded total Newton capacity, overall diameter and component count. The constants are sufficient.

## Experiment 1. The auxiliary field obeys a positive comparison principle

For continuous complex wall data \(f\), let \(V[f]\) solve \((-\Delta+m^2)V=0\) separately inside and outside the obstacle, with the same trace \(f\) and decay at infinity. Its distributional charge \(\sigma=(-\Delta+m^2)V\) is supported on the wall. The maximum principle applied to all constant real rotations of \(V\) gives two bounds, valid throughout space:
\[
   |V[f]|\le\|f\|_\infty p,\qquad
   |V[f]|\le\frac{\|f\|_\infty}{1-H_m}\,Y_m*\mu_K .
\]
For the first, \(p\) is a positive Yukawa supersolution and equals one on the wall. For the second, \(Y_m*\mu_K=p-(N-Y_m)*\mu_K\ge1-H_m\) on the wall and is a positive Yukawa solution on both sides. The construction inside each solid uses its bounded Dirichlet solution. Each comparison field decays or is dominated at infinity as required.

The outgoing Helmholtz potential of \(\sigma\) is
\[
       W[f]= V[f]+(m^2+k^2)G_k*V[f].
\]
For smooth data this follows by applying \(-\Delta-k^2\). The Yukawa field and its derivatives away from the wall decay exponentially, so the convolution is well-defined, outgoing, and \(W[f]\) solves the homogeneous Helmholtz equation off the wall. For continuous data the same assertions follow by uniform approximation and the positive Yukawa envelope; equivalently the distributional equation and outgoing uniqueness suffice. The resolvent identity \(N*Y_m=(N-Y_m)/m^2\) follows directly from the Fourier transform, or by subtracting the fundamental solution equations. Since \(|G_k|=N\),
\[
   \sup_x |W[f](x)-V[f](x)|
      \le C\|f\|_\infty,\qquad C=\frac{A H_m}{1-H_m}.
\]
The correction is continuous: convolve a bounded exponentially decaying function with the locally integrable outgoing kernel. The boundary equation \(f+(W[f]-V[f])|_{\partial K}=-I|_{\partial K}\) therefore has a solution in the continuous trace space with \(\|f\|_\infty\le(1-C)^{-1}\). Its outgoing field is the physical scattered wave.

**What worked.** Exponential decay makes the resolvent difference an absolutely convergent volume potential. Positivity of the Yukawa solution replaces differentiation of capacitary cutoffs, even for complex oscillatory unknown wall charges. **Limit.** The comparison uses a fixed positive majorant and discards cancellation in \(G_k*V\).

## Experiment 2. Enclose a discrepancy using the same charge

Choose \(A H_m<t<1-2C\). Outside \(L_t=\{p\ge t\}\) the scattered modulus is at most \((t+C)/(1-C)<1\). The complement of \(L_t\) is connected: a bounded component of the open sublevel would attain a strict interior harmonic minimum, whereas the exterior of a sufficiently large ball lies entirely in this sublevel. Therefore every rival is confined to \(L_t\) by continuation along nonzero paths from infinity. On the other hand \(Y_m*\mu_K\ge t-H_m>0\) everywhere in \(L_t\), hence
\[
       k^2\|N*\mathbf1_{L_t}\|_\infty
        \le \frac{k^2}{m^2}\frac{H_m}{t-H_m}<1.
\]
Schur's bound on the restricted Newton kernel gives \(\int_{L_t}|v|^2\le\|N*\mathbf1_{L_t}\|_\infty\int|\nabla v|^2\) for every compactly supported finite-energy \(v\). An unequal pair gives a nonzero Dirichlet eigenfunction with eigenvalue \(k^2\) on a discrepancy inside \(L_t\), in contradiction. [Discrepancy lemma](finitely-many.md) · [Newton-kernel form inequality](soft-capacitary-clouds.md)

For \(m=k\) the existence of \(t\) is \(2H_k+4H_k/(1-H_k)<1\), with the indicated smaller root. For use with any explicit carrier measure \(\lambda\), \(N-Y_m=N*(m^2Y_m)\) is the Newton potential of a probability density. Thus \(p\le N*\lambda\) implies \(H_m\le\|(N-Y_m)*\lambda\|_\infty\). In fact \(N-Y_k\le(4/3)J_k\) for \(J_k=k/[4\pi(1+k|x|)]\). In the radial variable \(x=k r\), for \(0<x<3\) the derivative of \(\log[(1+x)/(1-x/3)]-x\) equals \((x-1)^2/[(1+x)(3-x)]\ge0\). For \(x\ge3\) the inequality follows from \(1-e^{-x}\le1\). Thus **\(h_k(K)=\|J_k*\mu_K\|_\infty\le1/9\) suffices**, since \(1/9<3(7-\sqrt{41})/16\). The explicit wire, network and sublinear-growth estimates in the [positive-charge tests](soft-curved-wire-networks.md) carry over with the same \(1/9\) bound on their potential ratios.

**What worked.** The same Yukawa envelope bounds both the error of the auxiliary field and the size, in the Dirichlet energy norm, of every possible discrepancy. **Limit.** This criterion evaluates a static property of the true candidate. It need not certify a general obstacle at the prescribed frequency.

## Experiment 3. Keep the pointwise correction and improve the bound

With \(b(x)=(N-Y_m)*\mu_K(x)\), \(H=\|b\|_\infty\), and \(a=k^2/m^2\), the bound on the correction at the particular point \(x\) is \((1+a)b(x)\|f\|_\infty/(1-H)\). At that same point the Yukawa lift costs at most \((p(x)-b(x))\|f\|_\infty/(1-H)\). Adding first, then applying the inverse trace bound, gives
\[
    |W[f](x)|\le \frac{p(x)+a b(x)}{1-(2+a)H}.
\]
Consequently it suffices to choose \((1+a)H<t<1-2(1+a)H\), or simply **\(3(1+k^2/m^2)H_m<1\)**. The Newton bound in Experiment 2 then still excludes every discrepancy. Taking \(m=3k/2\) gives the sufficient condition \(h_k<15/104\) on the original bounded kernel \(J_k\), including \(h_k\le1/7\). The pointwise ratio \((N-Y_{3k/2})/J_k\le8/5\) follows as follows. For \(0<r<5/3\) the derivative of \(\log[(1+r)/(1-3r/5)]\) is at least \(3/2\) by maximizing the quadratic in its denominator. For \(r\ge5/3\), \(1-e^{-3r/2}\le1\) suffices. Here \(r\) is electrical distance. [Independent proof of the pointwise bound](intrinsic-capacity-yukawa-independent-audit.md)

**What worked.** The same positive local quantity \(b(x)\) controls the correction and subtracts from the Yukawa lifting bound. Taking separate suprema in Experiment 2 discards that information.

## Experiment 4. Capacity alone, and a simple test on arbitrarily many balls

Write \(a_K=\operatorname{cap}(K)/(4\pi)\) for the true conductor's Newtonian capacitary radius. There is no diameter assumption. At every \(x\) the probability measure \(d\mu_K/(4\pi a_K)\) gives the random variable \(s=|x-y|^{-1}\) a mean \(p(x)/a_K\le1/a_K\). This is a deterministic integration inequality. The function \(s(1-e^{-m/s})\), extended continuously to zero, is increasing and concave, with second derivative \(-m^2 e^{-m/s}/s^3\). Jensen therefore gives the sharp static bound
\[
               H_m(K)\le 1-e^{-m a_K}.
\]
Equality holds at the center of a ball. The same calculation for \(ks/(s+k)\) yields \(h_k\le ka_K/(1+ka_K)\). Taking \(m=k\) in Experiment 3 proves the explicit shape-independent result
\[
             k\,\frac{\operatorname{cap}(K)}{4\pi}
                      <\log(6/5)\quad\Longrightarrow\quad
                  \text{one-wave uniqueness against every soft rival}.
\]
The earlier energy cutoff gave \(1/8\) in place of \(\log(6/5)=0.18232\ldots\). Both thresholds apply to the true obstacle alone, even when it has very large diameter. [Earlier capacity theorem](capacity-independent.md)

If \(K\) is covered by finite balls with radii \(a_i\) and centers \(c_i\), its equilibrium potential is dominated by the sum of their static equilibrium potentials. For one ball the function \((N-Y_m)*\mu_i\) is bounded by \(\min(1-e^{-ma_i},a_i/|x-c_i|)\), by the concavity just proved and the explicit Newton potential of a sphere. Convolve the comparison with \(m^2Y_m\ge0\) to majorize \(H_m(K)\) by the supremum of the sum of these bounds. Choosing a nearest center shows that it suffices for
\[
 \max_i\left[1-e^{-m a_i}+
   \sum_{j\ne i}\min\left(1-e^{-m a_j},
             \frac{2a_j}{|c_i-c_j|}\right)\right]
 <\frac1{3(1+k^2/m^2)} .
\]
The distance term can be read as infinity for coincident centers. In particular \(k\max a_i\le1/10\) and \(\max_i\sum_{j\ne i}a_j/|c_i-c_j|\le1/32\) suffice at \(m=k\), since \(1-e^{-1/10}<1/10\) and \(1/10+1/16<1/6\). This improves both constants of the [previous multiscale-room estimate](soft-separated-small-solids.md). The weighted minimum also covers overlapping balls or clusters of particularly small total local capacity.

**What worked.** The static potential of a conductor never exceeds its boundary value. Concavity converts this pointwise electrical constraint into a sharp bound on the modified kernel integrated against the equilibrium charge. **Limit.** Equality in the static bound for a ball does not imply sharpness of the scattering threshold.
