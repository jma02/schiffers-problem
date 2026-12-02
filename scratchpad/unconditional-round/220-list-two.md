# Two candidates through native electrical radius 2.365

Consider planar bounded sound-soft obstacles with connected exteriors and one-sided \(C^{1,\mathrm{Dini}}\) walls. If the true obstacle lies in a closed disk of radius \(2.365/k\), the full complex far field of one prescribed traveling plane wave has **at most two matching obstacles** in this class. The rival size, location and component count are unrestricted.

Scale to \(k=1\), put the native disk center at the origin and rotate the incident direction to the positive horizontal axis. At native radius \(a=473/200=2.365\), every matching obstacle lies in the same [seven-face polygon](214-list-two.md) that gave the radius-2.36 certificate. Its Dirichlet count through one is exactly five, with three even and two odd modes. Three candidates would give two disjoint bounded comparison chambers of a single field in the polygon, forcing six modes by their ground states and two independent physical quadratures apiece.

## Choosing the energy on difficult contacts

Near the first disk resonance \(s_0=Y_0(a)/J_0(a)\) is large. The optical identity can be added to the native real-phase trace energy with a fitted multiplier \(\lambda\). Positive angular orders have a positive two-by-two quadratic coefficient matrix
\[
 M_n=\begin{pmatrix}
 \lambda-(1+\eta)s_n & -\eta\\ -\eta & \lambda-(1-\eta)s_n
 \end{pmatrix},\qquad s_n=Y_n(a)/J_n(a).
\]
The monopole terms remain in the homogeneous form on \(1,\Re b_0,\Im b_0\). Completing the squares in all positive orders and imposing the three zero wall readings gives the [conditional monopole test](208-conditional-monopole.md). It admits multipliers for which \(M_0\) is indefinite. All-order endpoint positivity at both ends of a curvature interval excludes that whole interval by concavity.

The [new multipliers](220-weights.json) are encoded as \((32\lambda,256\eta,16\kappa)\), where the phase angle is \(\pi\kappa/16\). They were selected by maximizing the least eigenvalue of the finite form at sampled points. For example, near the forward axial point \((255/32,0)\) a useful row is \((942,134,112)\), giving \(\lambda=29.4375\). Near \((4.1,4.2875)\) on the first upper oblique face another row is \((809,70,122)\). Each verifier stage checks the finite matrices and the infinite tail independently of the floating-point selection. The conditional test uses order 16 or 24. The higher order uses the same outward recurrence and independent angular tail majorants as the [fitted-polygon proof](208-conditional-monopole.md). Additional rows use the [interval bank construction](216-shared-supports.py).

The [driver](220-list-two.py) inherits the exact rational caps, the far guard, all active-face cone inequalities and both strip partitions from the radius-2.36 verifier. It tests every contact outside the polygon on the full radial interval from \(5/2\) through 32. The lower oblique contacts follow by reflecting the whole measurement configuration, so the native shape may be asymmetric.

For nine strips the driver also uses a preliminary rectangular enclosure. Its right, upper and lower caps are \(x<10.5\) and \(|y|<7\). The rear cap \(-x<32\) follows from the far guard. At the first dilation of this rectangle the right and upper support checks close at depths five and three. Reflection gives the lower support. This preliminary stage reduces the area of the long strips that must be checked with the trained energies.

All 47 face and strip conditions closed. On the oblique face of normal \((1/4,1)\), the condition for \(6\le x\le7\) uses eight intervals of width \(1/8\). Each internal cut is relaxed by \(2^{-20}\), and all eight close at depth eight on 134,556 polar boxes. This gives 54 separately evaluated regions totaling **1,058,794 polar boxes** over the successive levels. The forward face contributes 430,260, the first upper oblique face 573,901, and the remaining five faces 19,880, 15,701, 6,873, 5,483 and 6,696 in table order. The preliminary right and upper supports use 65,347 and 18,540 boxes, bringing the full support total to **1,142,681**. The far guard separately closes on 65,536 cells; the parity count at mesh \(1/16\) gives upper counts \((3,2)\) on 14,246 upper-half cells.

The [stronger two-disk bound](221-two-disks.md) forces any rival to have minimum enclosing radius strictly above \(3.805/k\) throughout this range. As an independent check at the exact native endpoint \(2.365/k\) and rival radius \(3.80/k\), the [disk-union comparison](199-rival-radius.md) passes on 20 center-separation intervals at mesh \(1/8\) and 20 refined intervals at mesh \(1/14\), running through separation \(1233/200\). The native disk is still smaller than \(19/8\), so the [four accessible wall points](218-wall-directions.md) and [opposite supports](219-opposite-supports.md) follow from the same polygon and their original spectral checks.

## An outward polygon that admits a sixth mode

One potential stretch toward \(a=2.37\) moves the seven caps of the [radius-2.35 polygon](206-native.md), in their stated order, by \((13/32,1/8,5/32,5/32,7/32,1/16,-1/4)\). An inscribed trial space proves that this polygon already has six modes strictly below \(99/100\). The verifier uses 8,064 oriented inscribed triangles and integer row bounds after rounding the selected trial functions. Its largest numerical trial quotient is approximately \(0.989482\). This prevents the five-mode count on this particular enlargement from proving a two-candidate result. The obstruction does not decide the radius \(2.37\) question.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/220-list-two.py --jobs 12
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/220-list-two.py --stretch-limitation
python3 -IB scratchpad/unconditional-round/199-disk-union.py --native 2.365 --rival 3.80 --step 1/4 --refine-h 1/14
~~~
