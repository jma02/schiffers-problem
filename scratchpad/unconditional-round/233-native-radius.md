# One prescribed traveling wave at native electrical radius 2.221

The complete complex far field of a prescribed traveling wave uniquely determines a bounded planar sound-soft obstacle contained in a closed disk of radius \(2221/(1000k)\). The exterior is connected and the walls are one-sided \(C^{1,\mathrm{Dini}}\). Matching rivals may have arbitrary size, location and component count under these regularity and exterior hypotheses.

Normalize the wavenumber to one and retain the preliminary polygons \(P,Q\), axial trim and reference spline \(S\) of the [2.22 proof](223-curved-refinement.md). Set \(d=(x-19/4)_+\) and \(e=(x-43/8)_+\). The upper comparison curve and its downward reflection use

\[
 Y(x)=S(x)-d^2/16-e^2/8.
\]

Both new knots are boundaries of the abscissa partition. The height and slope are continuous, and each open piece is a rational quadratic. On the last eight inner panels the added terms increase \(-Y''\) by \(1/8\) or \(3/8\). Every tangent at a possible supporting contact stays more than \(5/2\) from the native center. The verifier checks that separation on the full panel and reconstructs the height and slope at every endpoint from the panel midpoint. In particular the graph and its reflection enclose the native disk.

The inherited farthest-point and outer cap tests use the reporting radii 2.30 and 2.27. Both include the closed disk of radius 2.221. At the new reporting radius, the simultaneous polygon-face argument first places the rival strictly inside \(Q\). Rows 2, 4, 5, 6, 7 and 9 test the enlarged cap directly. The other faces test the stronger cap of \(P\) on the identical closed contact cones. The complementary axial test then gives \(x<719/128\). At a maximizing point of \(y-Y(x)\), each real quadrature satisfies the same normal and second-order conditions as in the [curved-contact argument](216-curved-graph.md). The new rational geometry supplies the normal and one-sided curvature floor. The principal graph test covers the contact region in \(P\), and the complementary test covers its full remaining portion in \(Q\) up to the restored right cap. All trace weights and infinite tails are recomputed at \(2221/1000\).

Since \(Y\le S\), the same rational polygon made from the tangents of \(S\) contains this curved enclosure. The exact cut-cell computation at mesh \(1/24\) again bounds the even and odd counts through one by two and zero on 16,904 upper cells. The discrepancy chamber of any distinct rival would give three modes through one, which is incompatible with this count. [Parity and discrepancy argument](205-symmetric-count.md)

The complete replay closed all 364 supporting pieces and 2,110,868 polar boxes. The farthest-point bounds and both coarse polygon certificates also passed. The [per-piece output](233-replay.tsv) gives each terminal depth and cumulative box count. Inner and complementary checks at abscissas up to 19/4 use exactly the reference spline. Beyond that knot all sixteen affected checks were run with the two new curvature terms.

| Spatial stage | Pieces | Polar boxes | Maximum depth |
| --- | ---: | ---: | ---: |
| Preliminary faces | 164 | 1,066,215 | 11 |
| Axial trim | 1 | 91 | 5 |
| Principal graph | 99 | 968,050 | 12 |
| Complementary graph | 100 | 76,512 | 7 |

The [verifier](233-native-radius.py) has independent switches `--coarse`, `--row`, `--trim`, `--panel`, `--band`, `--geometry` and `--spectrum`. The no-argument path checks every stage serially. The following command runs the full support checks in parallel.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/233-native-radius.py --workers 32
```

Panel 20 has a second complete replay. Dividing its abscissa range into 16 equal closed intervals and rebuilding the Taylor formula and curvature floor on each interval closes the panel in 11,960 boxes through depth 9. The unsplit entry in the table uses 93,712 boxes through depth 12. The finer partition checks both ends of every subinterval. Run `--panel 20 --subdivide` to reproduce this alternative.
