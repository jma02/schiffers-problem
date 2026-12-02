# Local vertical offsets for the unshifted forward spline at 2.27

For the original comparison spline \(Y\), the sampled contact model at native radius \(227/100\) exhibits two regions where lifting a horizontal strip improves the common-monopole margin. The main interior region is near \(x=2.1\). The other begins immediately left of the last curvature break at \(179/32\) and reappears beyond the original right cap \(x_R=46735/8192\).

| Contact abscissa | Fixed local curvature fraction | Sampled zero crossing in \(e=y-Y(x)\) |
| ---: | ---: | ---: |
| 1.75 | Floor | 0.01318–0.01465 |
| 1.875 | Floor | 0.02197–0.02441 |
| 2.125 | Floor | 0.03418–0.03760 |
| 2.25 | Floor | 0.02734–0.03076 |
| 2.375 | 0.07 above floor on unit-normalized interval | 0.01709–0.01953 |
| 2.515625 | 0.07 above floor on unit-normalized interval | 0.00488–0.00732 |
| 5.59375, left side | Floor | 0.03418–0.03662 |
| \(x_R+1/32\) | Floor | 0.04395–0.04639 |
| \(x_R+1/16\) | Floor | 0.09668–0.10107 |
| \(x_R+3/32\) | Floor | 0.14600–0.15234 |
| \(x_R+1/8\) | Floor | 0.19092–0.19922 |

At \(x=1.625,2.75,2.875,x_R\) the optimized zero-offset sample was positive. The initial scan used endpoints and midpoints on all 41 forward panels plus four equal extensions and five curvature fractions at seven offsets. It evaluated projective directions on the three normalized square charts. At selected locally limiting sites a second search minimized the maximum quadratic form over the chart variables, then added phase/optical multipliers optimized for the adverse direction. The contact symbol used 16 angular orders in these diagnostics. Each row of the table refers to a fixed one-sided curvature and abscissa. A sampled negative value describes the multiplier search and supplies no obstruction to a physical scattering field or a more complete comparison. [Detailed numerical values](266-nominal-lifts.tsv)

For the separate interval checks, use 24 angular orders, the full high-order tail and all admissible contact curvatures. All three selected panels closed over their entire vertical range in \((69/64)Q\). The interval \([2,17/8]\) at \(e\ge1/16\) used 84 Cartesian rectangles and 426 curvature leaves. The interval \([11/2,179/32]\) at \(e\ge1/16\) used 315 rectangles and 2,763 curvature leaves. The final extension \([x_R+3/32,x_R+1/8]\) at \(e\ge7/32\) used 182 rectangles and 1,369 curvature leaves. [Complete regional replay](266-lift-replay.tsv)

The verifier continues the unmodified spline through \(x_R+1/8\), splitting that extra range into four intervals of width \(1/32\). The supplied rows are exact encodings of native phase/optical multipliers. The geometry on each tested panel uses a constant lower offset and retains the true upper extent of \((69/64)Q\). A variable lift would introduce its own slope and curvature terms. [Regional verifier](266-local-lifts.py) · [Rational phase rows](266-lift-rows.json)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/266-local-lifts.py --jobs 3
```
