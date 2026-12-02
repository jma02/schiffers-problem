# Forward contacts on the 2.295 fitted curve

Let \(Y\) be the rational piecewise quadratic curve in 291, at native radius \(459/200\) and wavenumber one. The forward contact test covers the closed interval \([1/2,49679/8192]\), panels 52 through 105. At each abscissa it includes every vertical offset from the graph up to the ceiling of \(W=(69/64)Q\). The same bounds apply to the reflected comparison below the incident axis. [Exact curve](291-fitted-curve.py) · [Forward verifier](292-fitted-walls.py)

At an upper supporting contact, write \(\tau=(1,Y')\) and \(v=(-Y',1)\). The wall gives three complex readings, \(U=U_\tau=0\) and \((1-\rho)U_{\tau\tau}-\rho U_v=0\). The projective interval test considers every common complex monopole and every admissible \(\rho\) through one. It uses angular orders through 24 and bounds the remaining energy tail outward. Each fitted row has the dyadic encoding \((256\lambda,2048\eta,128k)\). The 287 seven-ridge, depth-ten verifier accepts each piece with its own panel's frozen 292 rows. [Contact conditions and projective test](250-forward-projective.md) · [Interval implementation](287-fitted-walls.py) · [Forward rows](292-fitted-rows.json)

All 54 forward panels pass in 94 consecutive closed pieces. The interval proof used 13,634 accepted spatial rectangles, 94,156 curvature leaves and 17,806,577 projective chart nodes on accepted spatial rectangles. Panels 55, 56, 58, 60, 62, 69, 73, 75, 96, 99 and 103 use four equal quarters. Panel 105 uses eight equal pieces. The other 42 panels each pass as a whole. [Exact per-piece record](292-fitted-replay.tsv)

The extended terminal panel \([49295/8192,49679/8192]\) alone uses 1,806 accepted spatial rectangles, 11,956 curvature leaves and 1,577,601 projective chart nodes. These counts apply to the final 291 fitted graph. The separate [earlier continuation test](292-forward-tip.md) uses the extrapolated 287 graph.

The audit reconstructs every exact abscissa endpoint, verifies that consecutive pieces meet, checks panel concavity and rounds each polygon ceiling outward to a multiple of \(1/1024\). The default physical replay compares the bounds and all three counts with each manifest entry. Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/292-fitted-walls.py --audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/292-fitted-walls.py --jobs 6
```
