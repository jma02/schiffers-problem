# How large must an independently centered rival be?

If the true planar obstacle fits in a closed disk of radius \(2.37/k\), any distinct matching obstacle has minimum enclosing radius **strictly greater than \(3.805/k\)**. At true radius \(2.365/k\) the rival radius must exceed **\(3.808/k\)**. Its disk center can be chosen freely. The earlier bound was \(3.80/k\). At rival radius \(3.815/k\) an explicit union of two disks already has three modes strictly below \(k^2\), even with the smaller true disk radius \(2.36/k\). The bounds 3.808 and 3.815 bracket how far this specific comparison can reach.

## The upper count

Set \(k=1\). For an unequal pair whose enclosing disks overlap, their union must accommodate three independent Dirichlet trial functions through one. These consist of the two real quadratures of the same traveling-wave total field in a connected discrepancy chamber, together with its lower ground state. If the disks are disjoint, the fields glue to an entire traveling-wave total and cannot satisfy a soft wall. It suffices to check center separations from zero through the sum of the radii. [Chamber placement and the disjoint case](199-rival-radius.md)

Keep the larger disk stationary, and move the smaller center along the positive horizontal axis. Over a closed interval of separations, the fixed disk together with the swept smaller disk contains every relevant union. The verifier covers all separations in steps at most \(1/4\), refines only inconclusive intervals, and uses upward-rounded disk chords. For the finest grids it splits the functions into even and odd parts under reflection across the line of centers. This symmetry belongs to the union of the two disks, independently of the shapes or the incident direction. The sweep for \(2.37,3.805\) closes 16 intervals at spacing \(1/8\), 17 at \(1/14\) and 38 at \(1/22\). At \(2.365,3.808\) the corresponding counts of accepted intervals are 15, 14, 38 and 28, with final spacing \(1/32\). Each terminal interval has at most two modes, counted with multiplicity. [Outward disk cover](199-disk-union.py) · [Parity count](206-independent-disks.py) · [New verifier](221-two-disks.py)

## Three modes at the nearby radius

Take the large disk of radius \(3.815\) about the origin and the radius-\(2.36\) disk about \((3.45,0)\). The point \((2,0)\) belongs to both. Send 192 rays from this point and divide the plane into sectors between successive rays. Assign a disk to each sector, and put each rim vertex no farther along its ray than the boundary of either neighboring sector's assigned disk. The three vertices of every sector triangle belong to its assigned disk. Convexity puts the whole triangle in the disk union, including the sectors at the two inward corners. Forty homothetic rings subdivide this inscribed region into 15,168 triangles.

The verifier selects three piecewise affine Dirichlet functions and uses integer arithmetic to prove that their stiffness matrix minus \(0.9999\) times their mass matrix is negative definite. Their entire span has Rayleigh quotient strictly below \(0.9999\). Thus counting eigenvalues of this disk union, even exactly, permits the three modes required by the comparison. The construction gives a limitation on the proof method. The existence of matching obstacles inside these disks remains open. [Integer trial-space proof](207-inner-modes.md)

~~~sh
python3 -IB scratchpad/unconditional-round/221-two-disks.py --jobs 5
python3 -IB scratchpad/unconditional-round/221-two-disks.py --sharper-rival --jobs 5
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/221-two-disks.py --obstruction
~~~
