# Independent point-source check of the corrugated 15-disk ring

Fifteen disks of radius $0.8\sin(\pi/15)$ have centers $e^{2\pi i j/15}$. The incident field is $e^{ikd\cdot x}$ with unit amplitude, $k=11.8105891266834$ and direction angle $0.38\pi/15$. The proposed insertion is the filled polar graph
\[
 r(\theta)=\frac{j_{1,1}}{k}\left(1-0.00069484176068195+0.01\cos(15\theta)\right).
\]
The native obstacle consists only of the 15 disks. The augmented obstacle also contains the insertion. The calculation solves the two scattering problems independently.

The [comparison figure](corrugated-ring-comparison.pdf) shows the geometry, the original wave's magnitude on the proposed boundary, and the change in radiation at each observation angle. Both radiation curves use the original far field's angular RMS as their common scale.

The [point-source solver](counterexample_ring_point_source_audit.py) represents each scattered field by outgoing $H_0^{(1)}(k|x-y|)$ sources interior to the solids. A discrete Fourier transform in the rotational copies reduces the collocation equations to 15 complex least-squares systems. Each disk has twice as many boundary collocation points as sources. The insert has three times as many. All kernels are evaluated directly at the source and target positions. No multipole translations from the [original solver](counterexample_ring_doublet.py) enter this calculation. To regenerate the figure, pass `--figure scratchpad/corrugated-ring-comparison.pdf` to the point-source solver.

| Sources per disk | Sources in insert | Native maximum on insert | Native angular RMS on insert | Relative far-field $L^2$ difference | Augmented insert residual | Augmented disk residual |
|---:|---:|---:|---:|---:|---:|---:|
| 104 | 510 | 135.5160337 | 72.54438149 | $1.4886927\times10^{-7}$ | $1.16\times10^{-11}$ | $6.74\times10^{-12}$ |
| 116 | 540 | 135.5160340 | 72.54438162 | $1.4889897\times10^{-7}$ | $7.93\times10^{-12}$ | $6.02\times10^{-12}$ |

Native disk residuals were $7.91\times10^{-12}$ and $5.38\times10^{-12}$ or smaller. The angular RMS uses uniform sampling in polar angle. The native peak was refined by scalar maximization near the largest sampled value, at $\theta=3.1416082$ radians. Residuals are maxima over fresh off-grid wall samples. The far-field number is $\|F_{\rm aug}-F_{\rm native}\|_2/\|F_{\rm native}\|_2$ on 3072 directions. The constant common to the far fields of the point sources cancels exactly. Only about three significant figures are warranted for this small computed difference. None of the sampled residuals is an a posteriori enclosure for the continuum solution.

To reproduce with NumPy and SciPy, run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_ring_point_source_audit.py
```

## An elementary exact exclusion

Let $K$ be any smooth connected central insertion invariant under the rotation $g$ by $2\pi/15$, and contained in $B_R(0)$. The ring and $K$ are disjoint and their joint exterior is connected. If the two far fields agreed, the native total would vanish on $\partial K$ by exterior uniqueness and continuation. Rotation supplies the same conclusion for all 15 rotated incidences. Their native totals are independent on $K^\circ$. Indeed a relation would continue throughout the original ring exterior, making a finite sum of the distinct incident exponentials decay at infinity. Spatial averaging of its squared modulus then gives zero for the sum of squared coefficients.

The discrete rotation projection of these totals with character $e^{2\pi i7/15}$ is therefore a nonzero Dirichlet eigenfunction on $K$ at $k^2$. Extend it by zero into $B_R$. Its angular Fourier indices are all congruent to $7$ modulo $15$, up to reversing character convention. In particular every nonzero harmonic has absolute order at least seven. Polar integration gives
\[
 k^2\int_{B_R}|v|^2=\int_{B_R}|\nabla v|^2
     \ \ge\ R^{-2}\int_{B_R}|\partial_\theta v|^2
     \ \ge\ 49R^{-2}\int_{B_R}|v|^2.
\]
Consequently **every such insertion with $kR<7$ changes the far field**. The corrugated insertion has $kR<4.04$, using only $j_{1,1}<4$. For this last bound the power series for $J_1(4)/2$ has negative partial sum through index four, $1-2+4/3-4/9+4/45=-1/45$, and the remaining alternating tail is negative. Thus the exact exclusion is independent of both numerical scattering solvers and of the tuned mean radius precision.

Even an ordinary square eigenvalue count suffices for this insertion. The bounding square $(-R,R)^2$ has eigenvalues $(\pi/2R)^2(p^2+q^2)$, $p,q\ge1$. With $kR<4.04$ there are only three at or below $k^2$, since $(2kR/\pi)^2<8$. Domain monotonicity allows at most three on $K$, whereas the putative equality would give fifteen. The more general angular bound applies up to $kR<7$ without a square count.
