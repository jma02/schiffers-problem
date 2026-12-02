# How far a two-mode enclosure can extend along the incident axis

Work in the scaled plane, where the wavenumber is one. Let \(T\) be the corrected comparison curve used in the proof at radius 2.27. Extend its final quadratic pieces according to their defining formula to the entire axial projection of \(W=(69/64)Q\). Take the upper tangent lines at all breakpoints, all intervening multiples of \(1/8\), and both endpoints. Intersect their lower half-planes with the reflected half-planes and the two vertical caps. Write \(P\) for the resulting open polygon. Concavity on every interval and matching one-sided slopes place the entire region between the two curves in \(P\). [Definition of the curve](271-inward-curve.py) · [Exact geometry and spectral verifier](277-spectral-wings.py)

The following three domains admit at most two linearly independent modes through energy one, counting multiplicity. For the unbounded example, the precise conclusion is that any linear subspace of the Dirichlet form domain on which every function satisfies the energy inequality has dimension at most two.

| Comparison domain | Upper-half grid cells used | Upper bound, even and odd |
| --- | ---: | --- |
| Polygon \(P\) with the full axial extent of \(W\) | 30,580 | 2 and 0 |
| Enlarged middle and forward portions described below | 31,018 | 2 and 0 |
| \(P\) together with the infinite strip \(\lvert y\rvert<47/32\) | 50,754 in the bounded core | 2 and 0 |

For the second row, round the right axial endpoint up to the next \(1/32\), recompute the tangents, and retain the whole polygon. On \(3/2<x<3\) also include the cross sections after raising the upper tangents by \(1/64\) and reflecting the result. From \(x=19/4\) to the right endpoint also include the rectangle of half-height \(19/8\). At internal joining lines use the interior of the closure of this union. Both enlargements start and end on grid lines, so the added cell moments are exact. [Polygonal square-average comparison](178-cut-cells.md)

For the infinite strip, cut the domain at \(x=\pm12\) and allow Neumann data at both cuts. On either outer half-strip the transverse Dirichlet inequality gives
\[
 \int |\nabla u|^2 \ge \left(\frac{16\pi}{47}\right)^2 \int |u|^2,\qquad
 \left(\frac{16\pi}{47}\right)^2>1.
\]
Thus restriction to the bounded core is injective on any subspace with energy at most its squared mass. Subtracting the positive exterior contribution shows that every function in the restricted subspace still satisfies the same inequality. The core uses the rational square-average bound with mesh \(1/32\). Omit the outward horizontal edge of each full square at a Neumann cut. Its unrounded weight is exactly twice the matrix scale because its tent integral is \(1/2\). All other edges, including the parity condition on the centerline, retain their original weights. The verified matrix counts on the core give the last row of the table. [Neumann cut justification](199-rival-radius.md) · [Computation](277-spectral-wings.py)

A chamber witnessing nonuniqueness needs three modes through one. The infinite-strip calculation shows that a matching wall could extend arbitrarily far along the incident axis without defeating this spectral argument, provided both solids stay in the stated domain and their discrepancy chamber lies there. The finite-width transverse and central enclosures still require physical wall estimates. In particular these counts alone supply no increased one-wave radius.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt \
  python -IB scratchpad/unconditional-round/277-spectral-wings.py
```
