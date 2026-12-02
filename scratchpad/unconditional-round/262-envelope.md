# A universal three-mode enclosure through native radius 2.27

Suppose the true sound-soft obstacle is contained in a disk of radius \(2.27/k\). In the coordinates centered on this disk, with the incident traveling plane wave oriented along the positive horizontal axis and lengths scaled by \(k\), every admissible obstacle with the same complex one-wave far field lies strictly inside
\[
                     W=(69/64)Q .
\]
Here \(Q\) is the eighteen-face upper/axial preliminary polygon from 245 together with its reflections. The comparison class allows bounded planar solids with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls. The rival may have arbitrary size and location. The same fixed polygon has at most two even Dirichlet modes and at most one odd mode through the measurement frequency. [Polygon and dilation argument](245-translated-enclosure.md) · [Three-mode spectral check](253-three-modes.md)

At a contact with the least dilate of \(W\) containing a rival, its active face normal \(v\) is a supporting normal and its position belongs to that face's closed cone. If the dilation factor is at least one, the point is on or beyond the corresponding supporting line of \(W\). The radial bound and coarse support cuts already hold through 2.27; the reporting radius in every new native energy test is \(227/100\). The 164 pieces cover all upper and axial contact cones. Reflection supplies the lower cones. Each supporting line is farther than 2.5 from the disk center, hence strictly separates the native disk. [Coarse supports and face cones](245-translated-enclosure.md)

## Completing the 164 physical tests

A diagnostic replay of the existing individual support tests through polar refinement level seven closed 89 pieces and left 75 unresolved, on faces 1, 5, 6, 14 and 17. For the final proof we stop the ordinary and phase-square tests one level earlier. Of the 164 pieces, 45 close at this stage. The other 119 pieces leave 38,463 polar cells at level six, before the conditional monopole test in the older program would start. Their enclosing Cartesian rectangles are calculated directly from their outward polar coordinate bounds. [Verifier](262-envelope.py)

For each upper face take \(v=(u,1)\), \(\tau=(1,-u)\) and coordinates \((x,e)=(x,ux+y)\). The Cartesian cells can be tested by treating \(Y(x)=-ux\) as an affine graph. On the forward axial face take coordinates \((x,y)\), \(v=(1,0)\) and \(\tau=(0,1)\). The left axial face has already closed in the polar check. Axial tests may take \(y\ge0\) by reflection of the complete field, with unrestricted sine and cosine coefficients. The checker clips to the active supporting half-plane, partitions the first coordinate into strips of width \(1/8\), and rounds the remaining rectangle endpoints outward to multiples of \(1/1024\). It takes a single enclosing coordinate rectangle for each nonempty strip and each of the original 164 pieces. This produces 312 initial Cartesian rectangles and covers every remaining admissible contact. The projective completion accepted 3,034 spatial tiles and 72,624 curvature intervals. On accepted spatial tiles the curvature searches visited 2,607,278 projective chart nodes, including intermediate refinements. [All 164 piece counts](262-replay.tsv)

Throughout each such rectangle the three complex readings are
\[
                U=U_\tau=0,\qquad
                (1-\rho)U_{\tau\tau}-\rho U_v=0,\qquad 0\le\rho\le1.
\]
The normalized optical/phase rows share the same unrestricted physical monopole. The checker uses order 24, the all-orders fourth-moment tail bound, and the affine graph's four outward interpolation corners. At both curvature endpoints and every spatial corner of a certified cell, one energy row per projective chart box gives strict positive lower bound \(2^{-12}\) on the normalized homogeneous form. The fixed wall multipliers, concavity in the jet readings and in the curvature transfer, and the chart Bernstein coefficients extend this to all locations, curvatures and common monopoles. The axial case uses the corresponding forward Cartesian readings. [Cartesian and projective bounds](250-forward-projective.md) · [Curved jet normalization](254-rear-projective.md) · [Face-specific energy multipliers](262-rows.json)

## Spectral consequences

The same \(1/12\)-mesh count as in 253 gives at most two even modes and one odd mode on 5,243 upper cells. Every bounded discrepancy chamber carrying both quadratures would therefore have, in physical units,
\[
               \lambda_1<k^2=\lambda_2=\lambda_3<\lambda_4.
\]
The centered reflection-symmetry criterion of 253 now gives uniqueness through native radius 2.27 for that measured symmetry class. For unrestricted measurements, three modes still allow one discrepancy chamber with a double second eigenvalue. [Chamber and reflection arguments](253-three-modes.md)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/262-envelope.py --individual --jobs 8
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/262-envelope.py --jobs 8
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/253-three-modes.py --spectrum
```
