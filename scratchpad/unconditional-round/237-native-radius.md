# A fitted comparison at native electrical radius 2.225

The complete complex far field for one prescribed traveling plane wave determines a bounded planar sound-soft obstacle in a closed disk of radius \(89/(40k)\). The obstacle and each matching rival have connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls. Rivals may have arbitrary size, location and component count. The incident wave direction supplies the horizontal axis. Scale the wavenumber to one and place the native disk at the origin.

## The preliminary enclosure

Take the reference polygon \(P\) and its concentric enlargement \(Q=(65/64)P\) from the [2.22 certificate](223-curved-refinement.md). The coarse farthest-point and outer supports at 2.30 and 2.27 cover the native disk by geometric inclusion. At radius \(89/40\), all eighteen preliminary rows now test the enlarged caps of \(Q\) directly on their closed contact cones. A common dilation leaves these cones invariant. The 164 pieces use the existing closed strip cover, including the padded interior subdivisions and the positive-axis reflection. Excluding every maximizing cone places every rival strictly inside \(Q\). [Gauge argument and cone geometry](204-face-cones.md)

The right cap of \(P\) is \(h=719/128\). The upper graph now extends through \(h\) to the right cap \((65/64)h\) of \(Q\). The last complementary panel checks the entire vertical contact range for \(h\le x\le(65/64)h\). This gives direct coverage of every abscissa in \(Q\). The [2.221 proof](233-native-radius.md) used an independent axial exclusion to end its graph at \(h\).

## The curved support and count

Integrate the 65 rational second derivatives in the [coefficient table](237-spline.json) from its recorded initial height and slope, all in units of \(1/32768\). The knot list and quadratic continuations at the ends are as in the 2.22 certificate. Call this spline \(S\). Set \(\ell=179/32\). With \(t_+=\max(t,0)\), use the upper graph

\[
 Y(x)=S(x)-\frac{(x-19/4)_+^2}{16}-\frac{(x-43/8)_+^2}{8}-\frac{(x-\ell)_+^2}{2}.
\]

The lower graph is its reflection. The verifier checks the exact height and slope identities at every panel endpoint, nonpositive second derivative on each panel, positive height throughout the abscissa range, and strict separation of every tangent from the disk of radius 5/2. At a possible upper contact, the [curved-contact argument](216-curved-graph.md) gives the first- and second-order wall constraints and the lower curvature bound \(-Y''/(1+(Y')^2)\). Every closed subpanel uses its own exact midpoint Taylor formula and its own outward slope range in that bound. The two one-sided checks overlap at each knot. The 99 principal panels cover contacts in \(P\). The 101 complementary panels cover the remainder of \(Q\), including the complete vertical range in the two outer axial strips.

The ordinary trace calculation uses cutoff order 16. The free-monopole calculation uses order 24 and the [phase choices](237-weights.json). Three integers \((L,E,K)\) encode \((\lambda,\eta,k)=(L/128,E/1024,K/64)\); the physical rotations use angle \(k\pi/16\). These multipliers were selected numerically. Each accepted inequality independently encloses all finite Bessel terms and the infinite angular tails. The curvature interval extends through its limiting endpoint, and the monopole ranges over the full complex plane. [Free-monopole form](208-conditional-monopole.md)

For the spectral comparison, form \(Z\) by replacing \(\ell\) with \(h\) in the last term of \(Y\). Since \(\ell<h\), the physical graph satisfies \(Y\le Z\). At every quarter-integer \(t\) from \(-5\) through \(6\), take the tangent to \(Z\) and its downward reflection. Concavity of \(Z\) places the curved enclosure in the intersection of these half-planes with \(Q\). The exact mesh-\(1/24\) cut-cell calculation bounds the even and odd counts through one by two and zero on 16,817 upper cells. Distinct rivals give a discrepancy chamber with two independent real quadratures at one and a strictly lower ground state. Their three trial functions contradict this bound. The closed-disk trace limit gives the claimed endpoint, and inclusion gives all smaller radii. [Parity and discrepancy-chamber count](205-symmetric-count.md)

## Replay

The [complete per-piece replay](237-replay.tsv) contains 1,376 terminal exclusions and 2,600,756 tested polar boxes. Upper panel 19 was divided into 40 intervals, and panels 88 and 90 each into 32. The final principal panel uses eight intervals. Moving the last quadratic onset from \(h\) to \(\ell\) affects exactly that panel and the last two complementary panels. All 17 associated subpieces use the resulting physical curve.

| Stage | Pieces | Polar boxes | Maximum depth |
| --- | ---: | ---: | ---: |
| Enlarged preliminary caps | 164 | 672,231 | 9 |
| Principal graph | 1,104 | 1,804,865 | 13 |
| Complementary graph | 108 | 123,660 | 9 |

Run the [verifier](237-native-radius.py) from the repository root. The default covers every stage. `--workers 32` parallelizes independent spatial pieces. The `--coarse`, `--geometry` and `--spectrum` switches isolate those stages. `--piece row 14 1 2`, `--piece panel 19 39` and `--piece band 100 7` illustrate selection of one preliminary, principal or complementary subpiece. A shorter selector runs every piece matching it.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/237-native-radius.py --workers 32
```

## Independent intermediate endpoint

The option `--intermediate` verifies \(kR\le2223/1000\) independently using the 2.221 spline base and the new final quadratic beyond \(h\). Its supporting-line tests for \(Q\) and the first 100 complementary panels use the larger reporting radius \(89/40\). The 99 principal panels and the final right complementary panel use \(2223/1000\). Thus every check includes the intermediate closed native disk. Five rear and central panels use the separate [intermediate phase choices](237-intermediate-weights.json). The curved region lies below the reference tangents of the 2.22 spline, which again give the exact even and odd counts \([2,0]\) on 16,904 upper cells.

The [intermediate run](237-intermediate.tsv) covered 892 pieces. Its 164 preliminary pieces closed on 672,231 boxes through depth 9, its 620 principal pieces on 1,408,433 through depth 12, and its 108 complementary pieces on 114,494 through depth 8. All 2,195,158 boxes closed.

## A spectral obstruction for one trial at 2.23

A second optimization at \(kR=2.23\) produced a [different rational spline](237-230-trial.json) with the three one-sided quadratic corrections starting at \(19/4\), \(43/8\) and \(h\). The corresponding curved region inside \(Q\) contains a three-dimensional trial space on which the Dirichlet energy is strictly less than the squared \(L^2\) norm. Every outer enclosure containing this trial region therefore has at least three modes below one. This obstruction applies to this particular choice of comparison curve.

On the upper half-plane, retain the mesh-\(1/48\) squares below the curve and the polygon caps at both horizontal endpoints. Concavity puts each entire square inside the comparison region. Use bilinear nodal functions whose full supports lie in the retained squares, with lower supports along the horizontal axis supplied by reflection. The even trial space uses two vectors. The odd trial vanishes on the axis. Both families extend by zero outside their mesh supports. On a square with side \(1/48\), the exact local stiffness is \(K_6/6\) and mass is \(M_{36}/(36\cdot48^2)\), with the integer tensors given in the [trial verifier](237-trial-obstruction.py). A numerical eigensolver proposes coefficient vectors. The program rounds them to integers, bounds the accumulation in its integer matrix products, and checks the energy-minus-mass Gram matrices exactly. The even two-by-two Gram matrix is negative definite and the odd diagonal is negative. The parity spaces are orthogonal in both forms. The trial uses 66,450 upper squares; its odd Rayleigh quotient is approximately 0.99747. Run the verifier with the same environment as above, substituting `237-trial-obstruction.py` for the main script.
