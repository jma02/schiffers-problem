# One-wave tests from positive charges on a thin network in three dimensions

Let \(N(x)=1/(4\pi|x|)\), \(J_k(x)=k/[4\pi(1+k|x|)]\), and let \(p_K=N*\mu_K\) be the unit equilibrium potential of a bounded sound-soft solid \(K\). The [truncated-potential uniqueness test](soft-capacitary-clouds.md) uses \(h_K=\|J_k*\mu_K\|_\infty\). This note derives geometric upper bounds on \(h_K\) without evaluating the physical surface charge. They allow the curvature, branching, spatial orientation and diameter of the true configuration to be unknown.

## Experiment 1. A variational test using an arbitrary positive reference charge

For any positive finite compactly supported measure \(\lambda\), define \(m=\inf_K (N*\lambda)\), allowing a capacitary essential infimum. If \(m>0\), then
\[
            h_K\;\le\;\frac{\|J_k*\lambda\|_\infty}{m}.
\]
Indeed \(N*\lambda/m\) is a positive superharmonic majorant of one on the conductor. The domination principle for the equilibrium potential gives \(p_K\le N*\lambda/m\). For continuous data on a regular solid this follows by the minimum principle in its exterior and the value one inside. Polar exceptional sets do not affect the same conclusion by the equilibrium comparison principle. The radial calculation
\[
 \rho_k(x)=-\Delta J_k(x)=\frac{2k^2}{4\pi|x|(1+k|x|)^3}\ge0,\qquad
 \int_{\mathbb R^3}\rho_k=1
\]
has no atom at the origin since \(J_k\) is bounded there. Newton representation gives \(J_k=N*\rho_k\). Convolution of the preceding potential inequality with this probability density gives the bound. Conversely \(\lambda=\mu_K\) has \(m=1\) and attains equality. Thus minimizing the right side over all such positive charges recovers \(h_K\) exactly. A charge supported on a curve may be used even though the curve itself has zero Newtonian capacity.

**What worked.** The denominator tests the majorant only on the known enclosure of the true material, while its numerator is a bounded-kernel integral even on a line charge. **Limit.** Failure to find a small quotient for a proposed charge is not a uniqueness obstruction.

## Experiment 2. Curved or branching networks of arbitrarily large electrical length

Let \(\gamma:[0,L]\to\mathbb R^3\) be a unit-speed rectifiable traversal and let \(\lambda\) be its arclength measure counted with its traversal multiplicity. Suppose \(\lambda(B(x,r))\le A r\) for every \(x,r\). Let \(K\) be any admissible true solid in the \(b\)-neighborhood of the traversal image. The physical arclength \(L\) may be arbitrarily large. For every direction,
\[
  h_K\le
  \frac{A\log(1+kL/A)}{\log(1+L/(2b))}.
\]
To get the denominator, choose a nearest path parameter to a point of \(K\). On one side this leaves at least \(L/2\) of traversal; at parameter displacement \(s\), the distance to the test point is at most \(b+s\). Integrate \((b+s)^{-1}\) there. For the numerator use the layer-cake representation and
\[
 4\pi(J_k*\lambda)(x)
 \le \int_0^\infty\frac{k^2\min(Ar,L)}{(1+kr)^2}\,dr
 =A\log(1+kL/A).
\]
A finite connected embedded network has a closed traversal after doubling its edges. Use its traversed length and the corresponding upper local length bound. Loops, folds, multiple noncoplanar branches and unknown subsets of the carrier are allowed. If the displayed ratio is at most the threshold in the intrinsic test, every such true obstacle is identified against **all sound-soft rivals**. With \(A\) fixed, a sufficiently large fixed power of \(1+kL\) in the denominator of the allowable physical thickness \(b\) suffices even as \(L\to\infty\).

**What worked.** The lower estimate needs only distance bounded by traversed length. No curvature or reach bound enters the proof, and the filled configuration need not be connected. **Limit.** A path that folds many times through the same ball increases \(A\); total path length alone does not control this estimate.

## Experiment 3. Sparse carriers of dimension below one

Scale coordinates so \(k=1\). Suppose a compact carrier \(\Gamma\) of diameter at least one supports a positive measure \(\lambda\) with the following two scale estimates for some \(0<d<1\):
\[
 \lambda(B(x,r))\le A r^d\quad(x\in\mathbb R^3,\ r>0),\qquad
 \lambda(B(y,r))\ge a r^d\quad(y\in\Gamma,\ 0<r\le1).
\]
Then a sufficiently small fixed electrical thickness \(b>0\), depending only on \(a,A,d\), gives all-rival sound-soft uniqueness for every true configuration in the \(b\)-neighborhood of \(\Gamma\), **independently of its diameter**. Indeed for \(b\le1\) each point there sees at least \(a b^d\) of mass within distance \(2b\). On the other hand \(4\pi\|J_1*\lambda\|_\infty\le A\int_0^\infty r^d/(1+r)^2\,dr\), finite and bounded independently of total mass. The potential quotient is at most \(2(A/a)b^{1-d}\int_0^\infty r^d/(1+r)^2\,dr\). Choose \(b\) to meet the intrinsic threshold. Dilated self-similar separated Cantor sets carrying their correspondingly scaled regular Hausdorff measures give examples with diameter tending to infinity.

**What worked.** Sublinear mass growth makes the large-distance part of the bounded potential summable even with no upper length scale. **Limit.** A connected continuum of positive diameter cannot satisfy both scale hypotheses with \(d<1\). For a genuine connected wire the logarithm of length in Experiment 2 must be dealt with separately.
