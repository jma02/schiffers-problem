# A signed forward measurement for widely separated nested sound-soft obstacles

At fixed \(k>0\) in three dimensions consider finitely many balls \(B_{R_j}(c_j)\) with pairwise disjoint triple-radius balls. The inner and outer solid each lie in their union, and \(K_j\subset D_j\subset B_{R_j}(c_j)\) in each ball. They can be arbitrary admissible \(C^2\) clusters there, including empty clusters and arbitrarily many material components. Define
\[
 x=k\max R_j,\qquad
 \sigma=\max_j\sum_{i\ne j}\frac{2R_i}{(1-3x)(|c_i-c_j|-3R_j)},\qquad
 C_0=(1/3+x)/(1-3x),
\]
\[
 e=x\left(6+\frac{1+3x}{1-3x}\right)+\frac32(1+C_0)\frac{\sigma}{1-\sigma}.
\]
Assume \(0<x<1/3,\ \sigma<1,\ e<1/\sqrt2\). Write \(m(e)=(1-e)^2\) up to \(e=1/2\), and \(m(e)=1/2-e^2\) thereafter. Then for **each individual** incident direction \(d\), with **one forward observation**,
\[
 4\pi\Re(F_K(d,d)-F_D(d,d))
 \ge m(e)\sum_j\left[\operatorname{cap}(D_j)-\operatorname{cap}(K_j)\right].
\]
Here \(\operatorname{cap}(B_R)=4\pi R\). There is no bound on total capacitary radius, total diameter, component count, curvature, or separation of the two walls *inside any cluster*. The separation condition estimates wave interaction *between* clusters. A prescribed off-forward observation also works with the same bound up to a known phase rotation whenever all \(k(d-\omega)\cdot c_j\) coincide modulo \(2\pi\).

## Proof from exact exterior fields

For an isolated cluster \(J_i\) equal to either \(K_i\) or \(D_i\), let \(S_i g\) be its outgoing Dirichlet lift; use zero when the cluster is empty. The [one-angle capacity proof](one-angle-ordered-capacity-gap.md) gives
\[
 |S_i g(y)|\le \frac{p_i(y)+b_i(y)}{1-3x}\|g\|_\infty,\quad
 b_i\le \min(p_i,x),\quad p_i(y)\le R_i/|y-c_i|\quad (|y-c_i|\ge R_i).
\]
Thus the map consisting of the other clusters' outgoing traces on all walls has norm at most \(\sigma\) in the maximum of the continuous trace norms. The exact physical field in a fixed configuration \(J\) is \(I+\sum_i S_i g_i\), where \(g_j=-I|_{\partial J_j}-\sum_{i\ne j}S_i g_i|_{\partial J_j}\). Solvability by contraction gives \(\max\|g_i\|\le1/(1-\sigma)\). It also gives \(\|g_j+I\|\le\sigma/(1-\sigma)\). The sum solves the exact boundary conditions and radiation condition. At every point of the reporting sphere of radius \(3R_j\), the contribution of all other clusters is at most \(\sigma/(1-\sigma)\), while the change to its own isolated outgoing field is at most \(C_0\sigma/(1-\sigma)\). This comparison controls all repeated scattering.

Let \(h_j=1-p_j\) be the isolated cluster's static total field and write \(\widetilde U=e^{-ikd\cdot c_j}U_J\) locally. The isolated field already belongs to \(h_j\{|z-1|\le E(x)\}\) on this reporting sphere by the single-ball proof. Since \(h_j\ge2/3\), the full \(\widetilde U\) belongs there to \(h_j\{|z-1|\le e\}\). Within \(B_{3R_j}\setminus J_j\), propagate by the subcritical maximum principle, and compare the positive Helmholtz lift with \(h_j\). The identical construction applies to the physical field for incidence \(-\omega\) in the outer configuration. Consequently the integrand on each outer wall in the exact nested difference identity has phase \(e^{ik(d-\omega)\cdot c_j}\) times a product of two disk factors and positive weights. Their weights are bounded below by the isolated static factors \(h_{K_j}\partial_\nu h_{D_j}\). At \(\omega=d\) the center phases all equal one, regardless of arrangement or \(k|c_j-c_i|\). Integrate the disk lower bound and use \(\int_{\partial D_j}h_{K_j}\partial_\nu h_{D_j}=\operatorname{cap}(D_j)-\operatorname{cap}(K_j)\). Shared walls have zero contributions. At a general observation angle, if all center phases are within angle \(\gamma\) of a known common phase and \(\gamma+2\arcsin e<\pi/2\), a lower factor \((1-e)^2\cos(\gamma+2\arcsin e)>0\) suffices.

The sum of isolated capacity increments is at least the whole-cluster capacity increment. Indeed adding other clusters decreases each exterior static total field. On \(\partial D_j\) it also decreases the outward conormal of the static total field relative to its isolated value, by normal differentiation of two ordered functions vanishing there. The same reciprocal integration for the whole configuration gives the claim.

## Example at unbounded electrical size

Fix \(kR=1/50\), take \(R_j=R\), and \(c_j=200Rj^2 e_1\) for \(j=1,\ldots,N\). Arbitrary subcollections and any finite \(N\) are allowed. Since \(|i^2-j^2|\ge |i-j|^2\), \(\sigma\le2\pi^2/[3(1-3/50)197]<.036\). Substitution gives \(e<.221\), hence \(m(e)>.60\). If every inner cluster is a ball of radius \(R/2\) and every outer cluster a ball of radius \(R\), the lower bound for the capacity-normalized forward gap grows linearly with \(N\). Whole-cluster capacity grows too: the sum of isolated outer equilibrium measures, divided by \(1+\sum_{i\ne j}R_i/(|c_i-c_j|-R_j)\) with the sum maximized over \(j\), is an admissible positive trial measure for the union since its Newton potential is at most one everywhere. The diameter grows quadratically in \(N\). More generally the gap applies to individually nonsymmetric \(K_j,D_j\).

**What worked.** Local phase comparisons retain the full local capacity change. Reciprocity cancels every center's plane-wave phase exactly at the physical forward angle. Bounding the interaction by a row sum leaves a single receiver and constants independent of the number of clusters.

**Where the argument stops.** A dense cloud can violate the interaction bound, and separated phases can cancel off-forward. A component crossing between distant balls falls outside the geometric hypotheses. The construction proves quantitative discrimination for ordered pairs, with no conclusion here for incomparable pairs.
