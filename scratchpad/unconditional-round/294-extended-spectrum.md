# Spectral room on the longer axial slab at \(kR=2.30\)

The forward and rear axial supports can move all the way to their certified positions at \(2.30\) while the comparison polygon still has at most two Dirichlet modes through one. Here the incident wave is \(e^{ix}\) and lengths are in units of \(1/k\). The remaining question at this radius is whether the pressure excludes contact with the upper and lower walls. [Axial supports](288-axial-caps.md) · [Earlier comparison at \(2.29\)](287-native-radius.md)

Use the upper curve of the \(2.29\) proof on its original interval, continued by the same formula through \(x=49679/8192\). Take the tangents at its original panel endpoints, the new endpoint and all eighth-integer abscissas between the first and last endpoints. Keep the lower reflected lines and intersect with the preliminary polygon \(W\). For the \(2.30\) calculation put the vertical caps at \(-37763/8192\) and \(50063/8192\). Beyond the last tangency point the tangent inequalities still apply. The lift in the table increases the ordinate intercept of each upper tangent by the stated amount before reflection.

| Axial slab | Lift | Mesh width | Upper cells | Lower bound on the first odd eigenvalue |
|---|---:|---:|---:|---:|
| \(2.295\) | \(0\) | \(1/48\) | 68,252 | \(>1\) |
| \(2.30\) | \(0\) | \(1/64\) | 121,489 | \(>32769/32768\) |
| \(2.30\) | \(1/32768\) | \(1/64\) | 121,490 | \(>1\) |

The even count through one is at most two because each of these symmetric polygons lies in \(W\). To check the odd count, take exact rational areas and first moments of the upper grid cells. The square-average inequality transfers the Dirichlet count to the odd grid matrix at an enlarged threshold. Multiplying the shifted integer matrix by a proposed positive integer vector gives strictly positive values in every row. Its off-diagonal entries are nonpositive, so scaling by this vector gives a strictly diagonally dominant matrix with positive diagonal. This proves the claimed bound. The verifier checks the integer inequalities after obtaining the trial vector from a floating-point solve. [Even count on \(W\)](276-envelope.md) · [Square-average inequality](178-cut-cells.md) · [Integer verifier](294-extended-spectrum.py)

At \(2.295\) the \(1/32\) calculation on the unlifted continuation allowed one odd mode. The first row above removes that ambiguity. At \(2.30\) the last row leaves a small uniform allowance for changes to the wall. A uniqueness proof still requires an enclosure of every matching obstacle in a single region with the stated count, or a choice of such a region justified by the measured data.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/294-extended-spectrum.py
```
