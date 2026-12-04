# The endpoint Hausdorff gauge for deterministic thin direction scans

Fix a regular arc in a real algebraic curve of unit incident directions, any countable library of admissible sound-soft obstacles, and any countable set of positive frequencies. At each listed obstacle and frequency the competitors are all admissible sound-soft obstacles. Write
\[
             h_*(r)=\frac{\log\log(1/r)}{\log(1/r)}
\]
for sufficiently small \(r\). For **any** Hausdorff gauge \(g\) such that \(\liminf_{r\downarrow0}g(r)/h_*(r)=0\), the given arc contains a predetermined compact logarithmically polar set \(E\) with the following properties.

* \(\mathcal H^g(E)=0\).
* The subset of \(E\) consisting of directions whose one individual traveling wave identifies every listed obstacle at every listed frequency has **infinite** \(\mathcal H^{h_*}\) measure. This is a deterministic assertion about a set of directions. Each experiment still uses just its selected one incident wave.
* The construction of \(E\) depends only on the gauge and arc. The full uniformity over a given countable family comes from the existing fixed-truth exceptional-set theorem.

The scale \(h_*\) is exact for the integrated-concentration method. Every set of positive mass for an allowed measure in that theorem has infinite \(\mathcal H^{h_*}\) measure. In particular no test set of finite \(\mathcal H^{h_*}\) measure can support such a measure. This sharpness concerns this criterion for allowed test sets. It supplies no counterexample to uniqueness at an individual direction.

## Upper restriction on all test measures

We use the deterministic compact-set exclusion in [One sound-soft illumination drawn from a polar set on an algebraic curve](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/thin-algebraic-incidence-sets.md). It says that the bad directions of a fixed obstacle and frequency in a compact regular coordinate chart are covered by countably many compact sets \(K\). Every finite positive Borel measure satisfying the following concentration bound gives zero mass to each \(K\):
\[
    L_\mu(T)=\sup_z\int_1^T\mu(B(z,e^{-t}))\,dt=o(\log T).
\]
For \(T>2\), monotonicity in the radius yields \((T/2)\sup_z\mu(B(z,e^{-T}))\le L_\mu(T)\). Consequently the ball masses are uniformly \(o(h_*(r))\). If a Borel set \(A\) has positive mass then any sufficiently fine countable diameter cover of \(A\) by sets \(A_i\) satisfies
\(\mu(A)\le \delta\sum_i h_*(\operatorname{diam}A_i)\) for arbitrary fixed \(\delta>0\), once the allowed diameters are sufficiently small. Each nonempty piece lies in a ball of its diameter, with isolated diameter-zero points having zero mass; changing the radius by a fixed factor is harmless for \(h_*\). Thus \(\mathcal H^{h_*}(A)=\infty\).

## A deterministic construction reaching all thinner gauges

Use arclength on a compact subarc and fit an initial closed interval strictly inside it. The Hausdorff cover below uses *actual arclength diameters*, so even a gauge \(g\) without doubling is allowed. The physical Euclidean chord diameter is bounded above by the arclength diameter. On this compact regular subarc the two metrics are locally bi-Lipschitz; constant changes of radius preserve the concentration bound and the endpoint gauge.

At step \(j\) keep the two closed endpoint intervals of length \(e^{-L_j}\) in each interval from the preceding step. Index the construction after a fixed sufficiently large starting integer. Its interval counts are a fixed factor times \(2^j\). At ordinary steps set \(L_j-L_{j-1}=2^j/j\). Choose exceptional steps \(j_m\) as follows. Take \(T_m\) as large as needed, tending to infinity, with
\[
             g(e^{-T_m})\le m^{-3}\frac{\log T_m}{T_m}.
\]
Choose \(j_m\) as the least integer with \(2^{j_m}\ge mT_m/\log T_m\). By taking the \(T_m\)'s sufficiently large we impose \(j_m\ge 2j_{m-1}\), \(j_m\ge m^2\), and ensure that the contributions to \(L_{j_m-1}\) from all previous exceptional steps are \(<T_m/4\). The ordinary increments up to that level sum to \(O(2^{j_m}/j_m)=O(m T_m/(\log T_m)^2)<T_m/4\). At the exceptional step set \(L_{j_m}=T_m\). Then \(L_{j_m}-L_{j_m-1}>T_m/2\), in particular at least \(2^{j_m}/j_m\) for \(T_m\) sufficiently large. This constructs two disjoint well-separated children at every step. One has \(c2^j/j\le L_j\le C2^j j\): the lower bound follows from the increments, and an exceptional value has \(T_m\le C2^{j_m}j_m/m\); summing ordinary increments after the last exceptional value gives the upper bound. Hence \(\log L_j\asymp j\).

Let \(\mu\) be the Borel measure that gives equal mass to each interval at each level, normalized to total mass one. For \(L_{j-1}\le t\le L_j\) a ball of radius \(e^{-t}\) meets at most a fixed number of level-\((j-1)\) intervals, since their gaps dominate their lengths. Therefore \(\sup_z\mu(B(z,e^{-t}))\le C2^{-j}\). Up to level \(J\) its integrated concentration is bounded by
\[
 C\sum_{j\le J}2^{-j}(L_j-L_{j-1})
          \le C\log(J+2)+C\sum_{j_m\le J}j_m/m=o(J).
\]
Indeed the finitely many early spikes cost \(O(1)\); after any fixed \(m_0\) the cost is at most \(C J/m_0\) by the imposed doubling of the indices. For \(L_{J-1}\le T\le L_J\), \(\log T\asymp J\), giving the required \(o(\log T)\) bound. At an exceptional level the explicit interval cover costs
\[
          C2^{j_m}g(e^{-T_m})\le C/m^2.
\]
Its mesh tends to zero, proving \(\mathcal H^g(E)=0\).

Finally \(E\) is logarithmically polar. For every unit positive Borel measure supported on \(E\), the sum of squared masses over the level-\(j\) intervals is at least \(c2^{-j}\). Pairs falling in the same interval have arclength distance at most \(e^{-L_j}\). Layer cake therefore bounds the logarithmic energy below, up to a bounded constant, by \(c\sum_j (L_j-L_{j-1})2^{-j}\), which diverges by the lower bound on *every* increment. For the constructed measure, the countable union of all the compact obstructions in the stated library has mass zero. Its Borel complement in \(E\) has positive mass and consequently infinite endpoint measure by the first argument. Every point of that complement gives the asserted exact individual-wave identifications.

**Experiment outcome.** The earlier algebraic-scan theorem already covers arbitrary rivals on affine circles, Laurent-polynomial scans, and nonplanar rational scans. Its example treats the gauges \((\log\log(1/r))^\beta/\log(1/r)\) for \(\beta<1\). Sparse levels adapted to the prescribed \(g\) give the full liminf classification, including \(g=h_*/\log\log\log\log(1/r)\) at sufficiently small radii. The reverse ball estimate proves a matching endpoint obstruction for the test-measure method. The argument does not identify a particular exceptional incidence or analyze a nonalgebraic direction curve.
