# Full signed contact strip at native radius 2.235

At native radius \(447/200\), take the same fitted spline \(Y\), axial interval \([x_L,x_R]\), sine functional \(L\) and offset \(d=1/16\) as in the 2.23 signed comparison. The signed test excludes upper supporting contacts with
\[
 L\le 0,\qquad x_L\le x\le x_R,\qquad
 Y(x)-d\le y\le Y(x)+d.
\]
Reflection gives the corresponding lower exclusion when \(L\ge0\). All bounds use the native trace data at \(447/200\). [Functional, supporting equations and proof](242-odd-sign.md)

The spatial cover uses four closed quarters of each of the 101 original panels. It retains both strip edges and the original axial endpoints. Each quarter checks all admissible curvatures up to the singular endpoint. Panels 66 through 100 add seven rational phase/optical choices to the 2.23 bank. The functional and spline coefficients are identical throughout. The frequency-domain Hankel tail, free complex monopole and signed energy inequalities use the same interval enclosures as the 2.23 verifier. [Larger-radius pilot](248-signed-pilot.md) · [Full verifier and extra phase choices](249-signed-strip.py)

The result supplies the sign-conditioned stage at 2.235. A global one-wave uniqueness theorem at this radius also requires unconditional containment in the axial strip and below the two raised graphs. Those physical guard estimates depend on the native radius. [Preliminary guards at 2.23](245-translated-enclosure.md)

All 404 quarters closed on 521,268 polar boxes with maximum spatial depth 9. The most expensive quarter was the final quarter of panel 100 with 7,400 boxes. [Complete per-quarter replay](249-signed-replay.tsv)

Run from the repository root. The optional single-quarter selector is `--piece 100 3`.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/249-signed-strip.py --workers 16
```
