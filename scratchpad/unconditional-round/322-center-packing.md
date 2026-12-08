# At most three matching solids in independently placed disks of radius \(3.45/k\)

Fix one traveling plane wave at wavenumber \(k>0\) in the plane and its full complex sound-soft far field. **At most three distinct compact regular closed matching solids with connected exterior fit in disks of radius \(3.45/k\), even when every solid chooses its own center.** The count concerns this size-restricted part of the matching family. It allows arbitrary component count and variational Dirichlet walls.

Moreover, in units \(k=1\), *any* choices of containing radius-\(3.45\) disks for two different matching solids must have center separation
\[
                         4.60<d<6.50.                                  \tag{1}
\]
For three candidates this applies to all three sides of their center triangle. At radius \(3.375\) a separate count of modes on an entire triple union excludes three candidates. At \(3.349\) the permitted center separations are narrower still. Here a two-disk calculation suffices to exclude four candidates. [Equal-disk spectral test](322-equal-certificate.md) · [Triple-union proof](322-three-disks.md)

## Why each pair needs three modes

For two distinct matching solids choose an open ball of one solid in the other's fluid. This is possible after labeling by regular closedness. On the native side there is a component \(C\) of the complex-nonzero set through a nonzero point of that ball. The projection to the unbounded joint exterior, divided locally by the nonvanishing native field, is a binary Sobolev indicator constant on \(C\). It vanishes on the chosen material ball. Thus \(C\) misses the unbounded joint exterior. The complement of the two closed containing disks is connected and belongs to that joint exterior. Hence \(C\) lies in the interior of their union. Its two independent real physical quadratures are Dirichlet eigenfunctions at one; its positive ground state has strictly smaller eigenvalue. Their zero extensions require at least three union modes at or below one. This reasoning needs no regularity of \(C\). [Variational chamber and comparison](312-rough-recovery.md) · [Construction for a pair](321-critical-disks.md)

If the disks are disjoint or tangent, each open disk has at most one Dirichlet mode through one since \(3.45<j_{1,1}\), and a tangent point has zero planar \(H^1\) capacity. For overlapping disks rotate their centers to a horizontal line. On each of finitely many intervals of \(d\), sweep the moving disk over that full interval with the other disk fixed. The previous outward-rounded strip construction encloses this union in a reflection-symmetric region of grid squares with certified area and first moments. Apply the cell-mean comparison in the even and odd sectors about the line of centers. The seam is free for the even sector and carries twice the reflected edge weight for the odd sector. This uses symmetry of the enclosing region and places no restriction on the incident direction.

The verifier checks the eighteen intervals of width \(1/4\) from 0 through \(4.5\), at mesh \(1/6\); one interval from \(4.5\) through \(4.6\) and four from \(6.5\) through \(6.9\) at mesh \(1/8\). Every interval has total upper count at most two, including the endpoints. The disjoint case handles all larger separations, proving (1). [Exact checker](322-center-packing.py) · [Swept-disk moments](199-disk-union.py) · [Reflection sector count](205-symmetric-count.md)

## Why four centers do not fit

For four distinct points in the plane with minimum distance \(s\) and diameter \(D\), one has \(D^2\ge2s^2\). If their convex hull is a quadrilateral, some interior angle is at least a right angle, and the law of cosines applied to its adjacent edges proves the claim. If a point belongs to the triangle of the other three, two rays from it to triangle vertices make an angle at least \(120^\circ\) (at least \(180^\circ\) on an edge). Their endpoints are at distance at least \(\sqrt3\,s\). For four collinear points, \(D\ge3s\). In contrast, (1) would give \(D^2<6.50^2<2(4.60)^2<2s^2\). This excludes four matching solids in the stated class.

Run from the repository root:

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/322-center-packing.py
~~~
