# The first three-mode union of two equal disks

Work at unit wavenumber. Let \(O(r,d)\) be the interior of the union of the closed disks of radius \(r\) centered at \((\pm d/2,0)\), and put
\[
 r_*=\inf\{r>0:\lambda_3^D(O(r,d))\le1\ \text{for some }0\le d\le2r\}.
\]
The certified bracket is **\(3.345<r_*<3.349\)**. At every critical separation the threshold eigenvalue is simple and even in both coordinate axes. It is the second eigenvalue of the first-quadrant problem with Neumann conditions on the two axes and a Dirichlet condition on the circle. Both the full-domain ground state and the first mode odd under \(x\mapsto-x\) lie strictly below one. In the notation here the \(x\)-axis joins the centers.

Consequently one prescribed plane wave distinguishes any two planar regular closed sound-soft solids with connected exterior that each fit in a disk of radius \(3.345/k\). The disk centers can differ. For a distinct pair, a discrepancy chamber would contribute its ground state and two independent quadratures at \(k^2\), all in the common disk union. This improves the earlier explicit independently centered radius \(3.34/k\). A single radius bound on just the native obstacle has a different quantifier. [Two-disk chamber comparison](199-rival-radius.md) · [Variational discrepancy for rough walls](312-rough-recovery.md)

The cell count also restricts the separation at the fixed upper radius, a statement useful for more than two disks. If \(O(3.349,d)\) admits three modes through one, then
\[
                  1379/256<d<1457/256.
\]
The same necessary condition applies to disks of **any independently chosen radii at most \(3.349\)**, by enlarging each about its own center. If the enlarged disks are disjoint, their individual second eigenvalues exceed one and their union cannot have three modes. At a critical separation the exterior angle at either intersection of the two circles is strictly between \(60^\circ\) and \(75^\circ\). All statements concern the enclosing disks. [Checker](322-equal-disks.py)

## Reduction to the two even axes

Use the dimensionless separation \(t=d/(2r)\). For \(0<t<1\) the union is Lipschitz and the Dirichlet eigenvalues depend continuously on \(t\). For example, compactly supported smooth tests transfer to nearby unions, and bounded-energy trials on convergent unions, extended by zero to a fixed disk, have strongly \(L^2\)-convergent subsequences supported in the limiting closed union. Lipschitz traces identify their Dirichlet space. The same reasoning at tangency \(t=1\) uses that the contact point has zero planar \(H^1\) capacity. At \(t=0\) the limit is the disk. Scaling gives \(r_*=\min_{0\le t\le1}\sqrt{\lambda_3(O(1,2t))}\), so the minimum is attained and at its optimizing separation \(\lambda_3=1\). For \(t=0,1\) the threshold radius is \(j_{1,1}>3.349\).

At radius \(3.349\), 54 separation intervals of length at most \(1/8\) cover \([0,6.698]\). Check each with the previous rational swept-disk upper count at mesh \(1/6\), split by reflection across the line of centers. Forty-five intervals admit at most two modes in total. On the nine remaining intervals, which tile \([5,49/8]\), the even count is at most three and the odd count is zero. These bounds hold also at smaller radii on the same intervals. [Swept disk cover](199-rival-radius.md) · [Reflection seam proof](206-native.md)

On the right half-plane \(O(r,d)\) coincides with the right-hand disk intersected with that half-plane, because there the right center is nearer. Functions odd under reflection in the perpendicular bisector \(x=0\) must have Dirichlet trace on that line. The second eigenvalue in this parity is at least \(j_{1,1}^2/r^2>1\), by comparison to the entire right disk. Its first eigenvalue is strictly below one throughout the active band for \(r\ge3.34\). The right half contains a disk of radius \(r/2+d/4>2.41>j_{0,1}\) tangent to \(x=0\) and to the rightmost point of the outer circle. Extend the positive ground state of this interior disk by zero to the right half and then oddly across \(x=0\). The positive ground state of the full connected union lies in the sector even in both axes and also lies strictly below one. It follows that a third mode at the first radius can only be the second double-even mode. The total upper count of three proves simplicity and excludes a fourth mode at threshold.

## Quarter-domain counts and strict upper witness

For \(0\le l\le d\le u\), sweep just the right disk center between \(l/2\) and \(u/2\), intersecting with the positive quadrant. In a substrip \(y\in[v,w]\) use the inward horizontal coordinate zero as the floor and the outward disk reach \(\sqrt{r^2-v^2}\). The outward interval for \(x\) is
\[
       [\max(0,l/2-\sqrt{r^2-v^2}),\ u/2+\sqrt{r^2-v^2}]
\]
whenever \(v<r\). Accumulate the area and two first moments on each occupied grid square with the existing exact tick arithmetic. Reflect the quadrant evenly in both axes. The difference of two adjacent reflected cell averages across an axis is zero, so no across-axis difference term is charged there. Every other interface uses the downward-rounded reciprocal of the two one-sided first moments. Mass and energy are four times their values in one quadrant. The same square-mean Poincaré estimate and shifted integer inertia bound as for the half-domain give an upper count for this double-even sector. [Cut-cell inequality](178-cut-cells.md) · [Quarter-domain implementation](322-equal-disks.py)

At \(r=3.345\) the nine active separation boxes close on 66 subintervals. Mesh denominators \(10,16,22,32,42,52\) certify respectively \(2,4,7,11,18,24\) terminal intervals. Each has at most one double-even mode through one. With at most one bisector-odd mode and no centerline-odd modes, the entire union has at most two. The coarse exclusions cover every other separation. Compact attainment of the critical radius makes the lower bound strict.

For the separation restriction, 19 intervals of width \(1/32\), at mesh \(1/22\), 22 intervals of width \(1/128\) at mesh \(1/28\), and 14 intervals of width \(1/256\) at mesh \(1/36\) tile \([5,1379/256]\cup[1457/256,49/8]\). At the upper radius each interval admits at most one double-even mode. The endpoints belong to the excluded intervals. For the exterior angle \(\gamma\), the two circular normals give \(\cos\gamma=d^2/(2r^2)-1\). The certified endpoint bounds place this strictly between \(13/50>\cos75^\circ\) and \(1/2\).

At \(r=3.349,\ d=5.53\), inscribe 160 angular sectors and 112 radial layers in the positive quadrant of the right disk. The coordinate axes carry natural boundary conditions. Each rim vertex is rounded radially inward, and convexity places every triangle inside the disk. Selecting two piecewise affine trials gives Rayleigh quotients about \(0.40635604,\ 0.99979818\). Their complete span has quotient strictly below one, verified after rounding the nodal values to integers by exact negative definiteness on all 35,680 triangles. Even reflection gives two trials on the full union. The strict bisector-odd trial above supplies the third. Since all three are strictly below one, scaling both disks and their separation slightly downward proves \(r_*<3.349\). [Integer trial proof](207-inner-modes.md)

Run the verifier from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/322-equal-disks.py --jobs 9
~~~
