# Two physical limits in which the single-column norm tends to zero at positive capacity

In three dimensions, an \(L^2(S^2)\) smallness-to-small-capacity statement cannot be uniform both over unbounded spatial enclosures and over unbounded frequencies. The examples use actual finite sound-soft arrays of smooth balls. They give two separate failures of uniformity: one at a fixed arbitrary positive frequency, and another in a fixed spatial enclosure. Neither example asserts equality of the patterns of two distinct obstacles.

## Experiment 1. A uniform charge estimate for many small separated spheres

Put \(M\) radius-\(a\) balls at centers \(p_i\), separation at least \(\ell>4a\), and assume
\[
         ka\ll1,\qquad \sup_i\sum_{j\ne i}\frac a{|p_i-p_j|}\ll1.   \tag{1}
\]
The constants in these two strict smallness requirements are numerical. The total variation of the physical single-layer charge \(q_i\,ds\) on each ball is at most \(Ca\), uniformly in \(M,k,d\).

Indeed write \(b_i(\theta)=a q_i(p_i+a\theta)\). The integral equation that \(I-Sq\) vanish on the spheres has diagonal leading part the unit-sphere Laplace single layer \(S_0:L^2(S^2)\to H^1(S^2)\). It is an isomorphism, since its angular eigenvalue is \(1/(2l+1)\), obtained by matching the interior \(r^l\) and exterior \(r^{-l-1}\) harmonic traces across the sphere. The self-remainder kernel \((e^{ika|\theta-\phi|}-1)/(4\pi|\theta-\phi|)\) has bounded magnitude \(O(ka)\) and first tangential derivatives \(O((ka)^2)\) for \(ka\le1\), by Taylor's formula; the bounds are enough in the \(L^2\to H^1\) norm. For the \(i,j\) cross interaction the scaled kernel is \(a e^{ik|p_i-p_j+a(\theta-\phi)|}/(4\pi|p_i-p_j+a(\theta-\phi)|)\). Its magnitude and first angular derivatives are bounded by \(C(a/|p_i-p_j|)(1+ka+a/|p_i-p_j|)\). Taking \(\ell^\infty\) in the grain index and the fixed Sobolev norms on each sphere gives inversion by a Neumann series around the diagonal under (1). The incident traces have uniform \(H^1(S^2)\) norm since \(ka\le1\). Thus \(\|b_i\|_2\le C\), proving the charge estimate after scaling. This effective charge produces the physical scattered field by exterior uniqueness. Its normal jump also gives the usual physical single-layer density since small \(ka\) is nonresonant inside each ball.

The exact spherical Fourier kernel is \(\int_{S^2}e^{-ik\omega\cdot(y-z)}d\omega=4\pi\operatorname{sinc}(k|y-z|)\). Fubini with these finite complex measures gives
\[
           \|F\|_2^2\le C\left(Ma^2+
                              \frac{(Ma)^2}{k\ell}\right),             \tag{2}
\]
with \(F\) normalized as their spherical Fourier transform. The diagonal pairs of grains use \(|\operatorname{sinc}|\le1\). On different grains \(|y-z|\ge\ell/2\). In three dimensions the standard physical far field has the same estimates with a fixed factor \(1/(4\pi)\), independent of \(k\).

For a capacity lower bound take the probability measure giving mass \(1/M\) uniformly to each sphere. Its Newtonian energy is at most
\[
         C\left(\frac1{Ma}+
              \frac1M\sup_i\sum_{j\ne i}\frac1{|p_i-p_j|}\right).
\]
The self-energy of a uniform unit-mass sphere is \(1/(4\pi a)\), and off-diagonal distance is comparable to center separation. The reciprocal energy bounds the union's Newtonian capacity from below, by Cauchy–Schwarz against every capacitary test (or the energy variational characterization).

**What worked.** Testing the squared full-column norm integrates the oscillating phases of distinct grains. A pointwise-in-observation charge estimate alone would only give \(O(Ma)\) for the whole column.

## Experiment 2. Fixed frequency, escaping enclosure

Fix any \(k>0\) and \(c>0\), put \(a=c/M\), and arrange the centers on a line with consecutive separation \(\ell_M=M\). The interaction sum is at most \(C a\log(M+1)/\ell_M\to0\). Formula (2) gives \(\|F\|_2\to0\), while the capacitary trial above yields \(\liminf\operatorname{cap}(\bar K_M)\ge c/C>0\). This holds for any incident direction. One may take arbitrarily large \(c\) before taking the limit.

**What worked.** Sparse coherent scatterers keep their total Newtonian capacity as their angular radiation becomes nearly orthogonal. **Where it stops.** Their enclosing radius grows; this is not a counterexample with \(R,k\) both fixed.

## Experiment 3. Fixed enclosure, escaping frequency

In the unit cube use a cubic grid of \(m^3=M\) centers, pitch \(\ell=1/m\), with \(a=c/m^3\) and \(k=m^2\). Choose a fixed sufficiently small \(c>0\). Then \(ka=c/m\), \(k\ell=m\), and summing center shells with \(O(s^2)\) lattice points at distance comparable to \(s/m\) gives \(\sup_i\sum_{j\ne i}a/|p_i-p_j|\le C c\). The charge bound applies, (2) gives \(\|F\|_2^2=O(c^2/m)\), and the trial probability has uniformly bounded Newtonian energy \(\le C(1+c^{-1})\). The arrays remain in a single fixed slightly enlarged cube and their capacities stay bounded below. Relative capacity in a fixed containing ball is at least the Newtonian capacity and also stays bounded below.

The invisibility asserted here is specifically convergence in angular \(L^2\). In both examples the coherent forward amplitude can persist. For instance in the fixed cube with \(c\) sufficiently small, the Neumann series gives \(b_i(\theta)=I(p_i)+O(ka+c)\) in \(L^2\), uniformly in \(i\), using \(S_0(1)=1\). Demodulating the densities at direction \(d\) then yields \(F(d)=4\pi M a+O(Ma(ka+c))\), bounded away from zero.

**What worked.** The grain size, spacing and wavelength satisfy \(a\ll1/k\ll\ell\), while the region stays fixed and \(Ma\) stays positive. **Where it stops.** These genuine perforated examples do not give a transparent positive Helmholtz potential or disprove the implication for one fixed enclosure and one fixed positive frequency. They demonstrate the need to track those parameters in any general \(L^2\)-based capacity certificate.
