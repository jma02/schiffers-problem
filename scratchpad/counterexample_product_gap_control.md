# Fixed mixed oval with two deformed sound-soft sectors

At the mixed oval's dipole frequency \(k=3.83170597027\), changing the inner sector faces and the angular apertures between the two protected bands reduced the complex trace on the prospective insert. The more accurately resolved record has wall RMS about 0.0175, with a unit incident plane wave and guard RMS 1.51. Its rotated common chamber excludes exact silence. The companion geometry has a numerically resonant corrugated annulus and still gives a nonzero wall trace.

Both native scattering problems contain exactly the two macroscopic sound-soft solids of `sheet_layout(1.771267921197018,21)`, deformed as specified below. The fixed insert is the central component of the mixed oval with coefficient 10000. The guard is the circle of radius \(1.84/k\). Rank is the smaller singular value divided by the larger singular value for the two real quadratures on that guard. RMS values use uniform angular measure. The field is the incident plane wave plus its outgoing combined-layer solution.

| Geometry | Nodes per sector | Wall RMS | Guard RMS | Rank | Wall/guard |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original gates, angular incidence search | 1200 | 0.1912 | 0.8160 | 0.2731 | 0.2343 |
| Six radial harmonics, balanced mesh | 1350 | 0.01756 | 1.5065 | 0.2835 | 0.01166 |
| Same, balanced mesh | 1900 | 0.01745 | 1.5064 | 0.2835 | 0.01158 |
| Same, uniform parameter mesh | 1820 | 0.01770 | 1.5072 | 0.2830 | 0.01174 |
| Same, uniform parameter mesh | 2210 | 0.01723 | 1.5055 | 0.2831 | 0.01144 |
| Corrugated annulus, balanced mesh | 960 | 0.01508 | 1.4544 | 0.3027 | 0.01037 |
| Same, balanced mesh | 1460 | 0.01665 | 1.5232 | 0.2794 | 0.01093 |
| Same, balanced mesh | 1980 | 0.01135 | 1.4926 | 0.2830 | 0.00760 |

The final row's mesh variation allows only an order-of-magnitude claim for this geometry. The geometries and the incidence angle for each group of holdouts are fixed. Optimization used distinct collocation and observation grids from the holdouts. The original gate row uses the best qualifying incidence among a coarse fixed grid.

## Geometric constraints

The inter-band angular adjustment is supported strictly between radii 2.085 and 3.61. Changes of the inner faces stop at radius 1.858. Thus the product shield on `[1.86, 2.085]` and `[3.61, 4.04]` and the outlets at radius 18 remain in their original positions. Along each final angle the radial map has the form \(r+C(r)d(\theta)\). For the first record, \(C'\geq-1/[0.9(1.858-1.771267921197018)]\) and the saturation limits \(d\) to the interval \([-0.36,0.071]\). This gives a strictly increasing radial map. The corrugated record has \(d=1.8311479817630942-1.771267921197018+0.010\cos(10\theta)\), with \(C'\geq-1/[0.975(1.858-1.771267921197018)]\). The neighboring side angles stay separated for both saved records.

In the corrugated geometry the long sector has a smooth face lying exactly on \(r=R+0.010\cos(10\theta)\) on an open arc longer than a semicircle. Its rotated copies cover the full graph for each of the rotation groups of orders 2, 5 and 10. No point of either sector lies inside this graph. All three corresponding center chambers share the same boundary, as does the chamber after all ten reflections are included. An annular Fourier–Bessel calculation enforcing the mixed oval and the corrugated boundary at fixed \(k\) gives mean radius \(R=1.831147981763094\) at sideband cutoffs 3, 5 and 7. This verifies numerical annular resonance to the precision of this computation. Matching both traces of an actual native solution also imposes its Cauchy data. The positive native trace and the separate rotated-patch obstruction motivate ending this search.

## Reproduction

`counterexample_product_gap_control_unfiltered.json` stores the six-harmonic geometry and `counterexample_product_gap_control_annular.json` the corrugated geometry. Each corresponding Python module exports `native_boundaries(record,n,offset,balanced)` for independent scattering solves. `record["x"][-1]` is the physical incidence angle in radians. Run these commands from the repository root with NumPy and SciPy installed.

```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_product_gap_control.py --degree 6 --input scratchpad/counterexample_product_gap_control_unfiltered.json --verify --nodes 1350 1900
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_product_gap_control_resonance.py --input scratchpad/counterexample_product_gap_control_annular.json --verify --nodes 960 1460 1980
```
