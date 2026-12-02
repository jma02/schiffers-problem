# Two candidates through native radius 2.36

Suppose a planar bounded sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) boundary lies in a closed disk of radius \(2.36/k\). The exact full complex far field of one prescribed traveling plane wave has at most two matching obstacles in this class, with unrestricted rival size, location and component count.

In the scaled coordinates \(k=1\), center the native disk at zero and rotate the incident direction to the positive horizontal axis. Use the open polygon \(P\) given by the following supports \(v\cdot X<b\) and their reflections across the incidence axis.

| \(v\) | \(b\) |
|---|---:|
| \((1,0)\) | \(255/32\) |
| \((1/4,1)\) | \(85/16\) |
| \((-3/16,1)\) | \(77/16\) |
| \((1/8,1)\) | \(5\) |
| \((-3/8,1)\) | \(161/32\) |
| \((-1,1)\) | \(231/32\) |
| \((-3/2,1)\) | \(153/16\) |

The uniform far guard at \(kR=2.4048255\) puts every rival inside radius 32. If a matching obstacle met the complement of \(P\), choose a point maximizing \(\max_{(v,b)} v\cdot X/b\) on that obstacle. At each maximizing facet it would be a support contact with the native complex pressure, tangential derivative and supporting curvature conditions. For an active facet every other \((w,c)\) gives \((bw-cv)\cdot X\le0\). The [verifier](214-list-two.py) excludes every such contact on \(5/2\le|X|\le32\). Each support lies strictly outside radius \(5/2\). It uses native radius \(59/25\), checks all angular orders and the entire interval of curvature parameters, and relaxes the closed cone edges strictly by \(2^{-20}\). This is the same one-wave contact argument used for the [preceding two-candidate enclosure](212-list-two.md), with the supports adjusted on both ends of the incidence axis.

All 47 support checks closed, covering 833,941 polar boxes over the successive subdivision levels. The forward face uses 28 overlapping vertical-coordinate strips on its nonnegative half, with the other half obtained by reflection. The face of normal \((1/4,1)\) uses 14 horizontal-coordinate strips with finite cuts at \(2,3,3.5,4,4.5,5,5.5,6,7,8,10,12,16\), including the two unbounded end strips. Both forward and oblique strip bounds are relaxed by \(2^{-20}\). These families cover 392,472 and 406,448 boxes, respectively, up to level ten. In the remaining five upper cones the counts are 9,818, 8,537, 5,801, 4,570 and 6,295, in the order of the table. Reflecting the measurement configuration gives the lower-face bounds without requiring symmetry of the native obstacle.

On this polygon the integer parity calculation at mesh \(1/16\) gives upper bounds of three even and two odd eigenvalues through one, using 14,246 upper-half cut cells. An independent replay at \(1/20\) gives the same counts on 22,227 upper-half cells. Any three candidates would place two disjoint witness chambers of a single physical field inside \(P\), contributing six Dirichlet modes through one. The count rules this out. The argument also extends to \(2.36\) the nested and crossing component restrictions that require the five-mode enclosure and the native disk to lie below its dipole threshold. [Chamber placement and count](212-list-two.md) · [Component and crossing proof](201-last-component.md)

The polygon actually has all five modes through one. Every new cap is at least \(153/157\) times the corresponding unmodified \(2.35\) cap. A copy of the latter polygon scaled by that factor fits in \(P\). Scaling its [five-dimensional trial space](207-inner-modes.md) gives a maximum Rayleigh quotient strictly below \((173/200)(157/153)^2<0.912\), by the quadratic scaling of Dirichlet eigenvalues. Hence a finer spectral count on \(P\) alone cannot exclude the last rival.

A distinct rival has minimum enclosing radius strictly greater than \(3.80/k\), allowing its own center. The [two-disk verifier](199-disk-union.py) finds at most two Dirichlet modes through one in the union of disks of scaled radii \(2.36\) and \(3.80\) across all center separations from zero through \(154/25\). It accepts 20 intervals on the mesh \(1/8\) and 20 refined intervals of width \(1/16\) on the mesh \(1/14\). The refined intervals cover \([11/4,4]\). An unequal pair with intersecting enclosing disks needs a three-mode chamber in their union, while disjoint enclosing disks already exclude equality by gluing. [Independent center argument](199-rival-radius.md)

## Why the rear supports matter

An outward-only modification of the earlier \(2.35\) polygon passes a coarse contact screen at \(2.36\) but already contains six modes strictly below \(999/1000\). Starting with the seven [radius-\(2.35\) supports](206-native.md) in their displayed order, add \((1/4,0,1/16,1/16,1/8,0,0)\) to the caps and reflect. The verifier constructs six linearly independent piecewise affine Dirichlet trial functions on 8,064 inscribed triangles using the [integer trial-space method](207-inner-modes.md). Exact bounds on every row of their stiffness-minus-\((999/1000)\)-mass matrix give negative definiteness. Consequently the five-mode argument cannot succeed on that particular polygon, even with arbitrarily fine spectral discretization.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/214-list-two.py --jobs 12
python3 -IB scratchpad/unconditional-round/199-disk-union.py --native 2.36 --rival 3.80 --step 1/4 --refine-h 1/14
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/214-list-two.py --outward-polygon
~~~
