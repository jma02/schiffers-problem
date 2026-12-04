# A frequency gap for every complete cut of the dipole cells

Let \(B\) be the unit disk, \(t=j_{1,2}\), \(a=j_{1,1}/t\), and \(\mu=t^2\). The horizontal diameter and the circle \(r=a\) divide \(B\) into four cells. Impose Dirichlet data on the outer circle and on an arbitrary collection of complete cell interfaces that disconnects the four-cell adjacency graph. Write \(N(s)\) for the number of eigenvalues at most \(s^2\), with multiplicity. Then

\[
N(t+8\times10^{-7})\le8.
\]

If a cut isolates just one of the four cells, its remaining three cells together have at most six modes through this frequency. These bounds also hold with additional nonnegative capacitary penalties on any part of the form domain. They give a numerical margin for the disconnected branch of the [dipole endpoint proof](disk-dipole-endpoint.md).

## Experiment 1. A trace estimate for the three-cell remainder

Reflect the missing half-cell to the upper half-plane. Relax the remaining three-cell Dirichlet problem by separating the entire lower unit half-disk from the other upper half-cell and allowing free traces on all straight boundaries. The two angular spectra now use cosine harmonics of nonnegative integer order. On the lower half-disk the first five eigenvalues are strictly below \(\mu\), and the sixth equals \(\mu\). The latter comes from radial index 2 and angular order 1. On the upper piece exactly one eigenvalue lies below \(\mu\), and the next equals \(\mu\), again with angular order 1. On both pieces the equality mode is \(J_1(tr)\cos\theta\).

Every further mode of the enlarged problem is at least \(\mu+1\). The disk count through 7.1 is 10, and \(7.1^2>\mu+1\). The disk count through 4 is three, and \(16/a^2>\mu+1\). These counts, together with the explicit angular orders at \(t\) and \(at\), cover the full and inner half-disks. On the half-annulus the order-one ground radial function is \(J_1(tr)\) since its radial endpoints are consecutive zeros. Increasing the angular order to at least two adds at least \(3/r^2\ge3\) to the radial potential. Under conjugation \(v\mapsto\sqrt r\,v\) the radial order-zero form on \((a,1)\) is the Dirichlet interval form plus potential \(-1/(4r^2)\). Its second eigenvalue is therefore at least \(4\pi^2/(1-a)^2-1/(4a^2)>\mu+1\). Higher angular orders have still larger second radial eigenvalues.

Suppose the actual three-cell remainder admits seven linearly independent trial directions spanning a space of Rayleigh quotient at most \(\mu+\delta\), where \(0\le\delta\le(t+8\times10^{-7})^2-\mu\). Pick \(u\) in their span with unit \(L^2\) norm and orthogonal to the six strict lower modes of the relaxation. In the relaxed spectral expansion write \(u=w+e\), where \(w\) has coefficients \(c,d\) on the displayed equality modes of the lower, upper piece respectively. The gap above yields

\[
\|e\|_2^2\le\delta,\qquad
\|\nabla e\|_2^2\le\mu\|e\|_2^2+\delta\le(\mu+1)\delta .
\]

On the positive horizontal radius take \(I=[0.2,0.3]\) and \(O=[0.7,0.8]\). On each interval \(|J_1(tx)|>0.2\). The checker proves this with 16 midpoint balls per interval and the integral bound \(|J_1'|\le1\). Rectangles of inward normal height \(h=0.05\) on these intervals lie inside the respective pieces. The one-dimensional fundamental theorem and Cauchy–Schwarz give the squared \(L^2\) trace bound

\[
\|e\|_{L^2(\text{face})}^2
\le (2/h)\|e\|_{L^2(\text{rectangle})}^2
+2h\|\nabla e\|_{L^2(\text{rectangle})}^2 .
\]

On the interval facing the removed upper half-cell, the actual lower trace of \(u\) vanishes. On the other interval the actual upper and lower traces coincide. Each interval has integral of \(J_1(tx)^2\) greater than \(0.004\). Since \(2/h+2h(\mu+1)<46\), the first condition gives \(0.004|c|^2\le46\delta\). The second gives \(0.004|c-d|^2\le2\cdot46\delta\), using the two disjoint normal rectangles. Consequently

\[
|c|^2+|d|^2\le \frac{46}{0.004}
\left(1+(1+\sqrt2)^2\right)\delta <80000\delta .
\]

Each unnormalized equality mode has squared norm at most \(\pi/4<1\), using \(|J_1|\le1\), angular integration and \(r\le1\). Orthogonality then gives \(1=\|w\|_2^2+\|e\|_2^2\le80001\delta\). At the specified upper frequency the right side is below \(0.899\), which proves the claimed contradiction.

## Experiment 2. All complete disconnecting cuts

The isolated half-cell has a single ground state through the increased frequency. For the inner half-disk this follows from the disk count through 4 under scaling. For the outer half-annulus its Dirichlet angular harmonics start at order one, and the annular estimates above apply. Thus its count plus that of the three-cell remainder is at most seven. The full diameter cut gives two Dirichlet half-disks with four modes each. The full circular cut gives three modes each on the inner disk and the full annulus. The same numerical gaps above control both counts. These cases exhaust minimal disconnecting cuts since the graph, with the two parallel outer straight arms merged, is a four-cycle. Extra imposed interfaces or nonnegative penalties decrease the count.

**Reproduction.** Run `python -B scratchpad2/dipole_cut_gap_check.py` with Python-FLINT 0.9.0. At 160-bit precision the upper end of \(80001\delta\) was below \(0.898007\). The script certifies the disk counts, annular comparison, rectangles and Bessel margins. [Arb checker](dipole_cut_gap_check.py)

**What worked.** Two diameter traces quantitatively exclude all relaxed threshold combinations in the three-cell remainder. The entire graph-disconnection case therefore admits a margin eighty times \(10^{-8}\).

**What remains.** At a positive excess above \(t\), the protected function is only close to a dipole. Obstructions can carry small energy away from its zero set, and surviving interfaces may transmit an arbitrarily small trace. The complete-cut estimate alone does not certify the same increment for arbitrary matching chambers. The current unrestricted increment follows by compactness. [Unrestricted endpoint argument](disk-dipole-endpoint.md)

## Experiment 3. A gain of 0.019 for the ninth mode of every complete cut

The stronger six-mode count for a three-cell remainder is unnecessary when the target is the ninth eigenvalue of the entire cut. For this purpose seven remainder modes suffice. The relaxed next-mode gap above the two equality modes is at least 3. Indeed the full disk count through 7.58 is 10, the inner disk count through 4 is three with \(16/a^2>\mu+3\), and the annular angular and second-radial estimates of Experiment 1 are at least \(\mu+3\).

Suppose the three-cell remainder has eight trial dimensions with Rayleigh quotients \(\le\mu+\delta\). Now impose orthogonality to the six relaxed lower modes **and** to the upper half-cell threshold mode. The remaining unit vector has expansion \(u=cJ_1(tr)\cos\theta+e\), with the displayed mode only on the full lower half-disk. Thus \(\|e\|_2^2\le\delta/3\) and \(\|\nabla e\|_2^2\le(1+\mu/3)\delta\).

On the diameter take the inner pair of intervals \(I=\{|x|\le0.48\}\) and the outer pair \(O=\{0.55\le|x|\le0.90\}\). Rectangles of height \(h=0.2\) on either normal side stay in their intended pieces. Let \(M_I,M_O\) be the integrals of \(J_1(tx)^2\) on these intervals. In the interval facing the removed half-cell, the lower trace of \(u\) is zero. In the other interval, the lower and upper traces are equal. Since the upper threshold coefficient has been set to zero, both conditions constrain the same \(c\). Weight the squared difference condition by \(1/2\) so that the contributing lower and upper trace squares have coefficients at most one. On any one-sided rectangle, averaging the squared trace along its normal lines gives
\[
 \|\operatorname{Tr} e\|_2^2
 \le h^{-1}\|e\|_2^2+2\|e\|_2\|\nabla e\|_2.
\]
The rectangles are disjoint within the relaxed pieces. With Cauchy–Schwarz on their sum,
\[
 |c|^2 M\le
 \left[\frac1{3h}+2\sqrt{(1+\mu/3)/3}\right]\delta,\qquad
 M=\min(M_I+M_O/2,M_O+M_I/2).
\]
The squared norm of the lower-half-disk equality mode is exactly \(N_*=\pi J_0(t)^2/4\). Thus
\[
 1\le\delta\left[\frac13+\frac{N_*}{M}
 \left(\frac1{3h}+2\sqrt{(1+\mu/3)/3}\right)\right].
\]
The checker encloses each \(M_I,M_O\) with 1500 midpoint derivative boxes. At \(\delta=(t+0.019)^2-t^2\) the right side is below \(0.958\). This excludes eight dimensions on the remainder. The isolated half-cell still has only its ground mode through this frequency. The diameter and circular complete cuts retain the counts of eight and six, since \(\delta<3\). Therefore **every complete disconnecting cut has at most eight modes through \(j_{1,2}+0.019\)**. The earlier \(8\times10^{-7}\) result also controls the seventh remainder mode, a different eigenvalue.

**What worked.** The extra orthogonality available when targeting the ninth overall eigenvalue lets both diameter conditions estimate a single coefficient. The exact half-disk normalization and the integrated traces increase the complete-cut margin by over four orders of magnitude. [160-bit Arb checker](dipole_cut_gap_check.py)
