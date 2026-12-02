# One plane wave identifies a planar obstacle through \(kR=2.30\)

Let a bounded planar sound-soft obstacle with one-sided Lipschitz boundary and connected exterior fit in a closed disk of radius \(R\), with \(kR\le 23/10\). The exact complex far field for **one prescribed incident plane wave**, observed in all directions, identifies this obstacle among all bounded obstacles of the same class. The disk center can be unknown. A rival can have arbitrary size, location and number of components. [Corollary 8](../../finite_list_short.pdf#page=20) · [Enclosure diagram](../../finite_list_short.pdf#page=21) · [Contacts at Lipschitz walls](300-lipschitz-contacts.md)

## Why the bound increased

Scale lengths by \(k\) and point the incident wave along the positive horizontal axis. The true obstacle fits in a disk of radius 2.30. Energy estimates at a possible wall contact put every matching rival inside a fixed preliminary polygon and between the lines \(x=-37763/8192\) and \(x=50063/8192\). This allows a rival more room downstream than the enclosure at 2.295. To recover a two-mode count, we tighten the enclosure upstream. [Preliminary polygon](276-envelope.md) · [Axial bounds](288-axial-caps.md) · [Previous bound](291-native-radius.md)

The upper comparison curve \(T\) consists of 108 concave quadratic panels joined with matching tangents. If a rival reaches it, \(y-T(x)\) attains a nonnegative maximum on the rival, strictly between the two end lines. The tangent at this first contact separates the true disk from the exterior side of the translated curve. The native field must vanish along the rival wall there. At a regular point it also satisfies the tangential derivative and inward curvature conditions. At a critical point both pressure gradients are zero, which supplies the endpoint of the same test even at a corner. Neither condition can hold anywhere on the upper comparison. Reflecting the experiment in the incident axis gives the lower bound as well. Where \(T(x)<0\), the two bounds exclude that whole vertical slice. The resulting polygon begins at \(x\approx-4.38983\). [Curve and exact cap geometry](296-fitted-curve.md) · [Lipschitz regularity](300-lipschitz-contacts.md)

The contact calculation uses both phases of the field, allows every complex angular mean and bounds the infinite series above angular order 24. In one difficult panel the high angular modes contribute very differently to pressure, gradient and curvature. Bounding the three derivative orders separately keeps enough precision even at zero vertical offset. [Tail inequality and verification](301-forward-tail.md)

The polygon has at most two even and zero odd Dirichlet eigenvalues through \(4097/4096>1\). This is an upper bound on the mode count of all its open subsets, obtained from 29,829 squares in the upper half of the grid with exact boundary areas and moments. Two distinct matching obstacles would create a bounded chamber where both independent pressure phases are Dirichlet eigenfunctions at one. The positive ground state of that chamber lies strictly below one. Extending all three functions by zero into the polygon contradicts its mode count. [Grid comparison](178-cut-cells.md) · [Chamber proof](../../finite_list_short.pdf#page=21)

## Reproducing the bound

The table of 205 pieces with disjoint interiors covers the entire axial interval. Adjacent pieces share their endpoint. The physical verifier records 39,261 accepted spatial rectangles, 244,000 curvature intervals and 64,328,611 projective subdivisions. Its default replay rebuilds the energy inequalities at \(23/10\) and checks the rational endpoints, offsets and work counts for every piece. The first command checks the spectrum. The second checks the partition and totals. The third redoes the physical interval calculations. [Manifest](296-fitted-replay.tsv) · [Spectral verifier](296-fitted-curve.py) · [Physical verifier](296-fitted-walls.py)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/296-fitted-curve.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/296-fitted-walls.py --audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/296-fitted-walls.py --jobs 8
~~~

A separate reconstruction checked the geometry and all 205 pieces of the physical manifest. The replay used the same outward interval kernels and reproduced every recorded endpoint, offset and work count. [Independent audit](299-independent-audit.md)

## Distance to arbitrary-size uniqueness

Every physical exclusion at 2.30 has a strict margin. Because the energy inequalities and their tail bounds vary continuously with the native radius below the first disk resonance, the same enclosure works through \(2.30+\delta\) for some \(\delta>0\). The argument gives no numerical value for \(\delta\). To report a larger explicit endpoint one must control those margins throughout the chain, including the preliminary polygon and both axial supports. The spectral margin alone applies only to the fixed polygon. [Persistence proof](302-right-openness.md) At \(kR\le 2.367\), a separate theorem bounds the smooth candidate list by two, and the finite-list theorem holds at arbitrary size for the Dini class in the paper. Ruling out a second candidate with no size hypothesis remains open. [Two-candidate bound](231-list-two.md) · [General finite-list theorem](../../finite_list_short.pdf)

For the next explicit bound, a fixed energy row used on panel 46 ceases to be positive definite between 2.300824 and 2.300825. At 2.305 four rows fail this prerequisite, all on panels 46–48. After removing those rows, all 12 quarters on those three panels passed at 2.305 for offsets at least 1/8 above the fixed curve inside the preliminary polygon. Both attempts to cover the entire offset range down to zero left gaps in every quarter. Confinement to the preliminary polygon at 2.305 also remains to be established. [Exact positivity check](303-multiplier-limit.py) · [Partial contact check at 2.305](303-shoulder.py)

A subsequent choice of multipliers closes all twelve quarters of these three panels down to zero offset at 2.305. The axial supports, the preliminary enclosure and the other panels are separate requirements for a uniqueness result there. [Full central contact calculation at 2.305](308-shoulder.md)
