# Unsigned forward raised graph at native radius 2.235

Set \(a=447/200\), \(d=1/16\), and let \(Y\) be the physical spline used in the signed-strip proof. Within the preliminary polygon \(W=(33/32)Q\), consider the closed range of abscissas \(5/4\le x\le 46735/8192\) covered by panels 60–100 of the original axial strip. This forward calculation excludes supporting contacts at height \(y\ge Y(x)+d\), with unrestricted measured sine coefficients and complex monopole. Reflection gives the corresponding lower exclusion. [Physical definitions and support argument](245-translated-enclosure.md) · [Signed strip at the same radius](249-signed-strip.md)

The 347 jobs retain the full original partition. Inside \(Q\) there are 157 principal pieces and 32 fine pieces on the rightmost panel. The exterior of \(Q\) inside \(W\) adds 158 fringe pieces, including all 41 panel indices. The two regions overlap on their shared boundary. The exterior tests and the inside tests on panels 96–100 use the polar-variable normal and the full curvature interval from the previous proof. All native Bessel data and positive-order tail estimates are reevaluated at \(447/200\). [Polar graph verifier](245-translated-enclosure.py)

On the principal quarters of panels 60–95, the Cartesian comparison uses physical abscissa \(x\) and offset \(e=y-Y(x)\). For a closed quarter \([l,r]\), the cap \(ux+vy\le h\) with \(v>0\) and concavity of \(Y\) imply
\[
 e\le\max_{z\in\{l,r\}}(h-uz)/v-\min(Y(l),Y(r)).
\]
Take the minimum of these upper bounds over all nonaxial upper caps of \(Q\) and round upward to the next multiple of \(1/8192\). The test covers the full rectangle between that height and \(d\), splitting along its longest side when needed. The physical spline is quadratic on each quarter. Its first and second derivatives control the corner interpolation remainders. On each accepted spatial rectangle the certificate covers the admissible curvature interval through the singular endpoint, including all angular orders after the tail estimate. The extra phase rows have encoding \((128\lambda,1024\eta,64k)\), with phase angle \(k\pi/16\). [Cartesian interpolation and energy test](251-cartesian-lift.py) · [Forward specialization](256-cartesian.py) · [Phase rows](256-phase-rows.json)

All 347 pieces closed. The 203 polar jobs tested 197,874 boxes through depth 10. The 144 Cartesian jobs accepted 2,902 spatial rectangles through spatial depth 8 and 43,164 curvature leaves. The per-piece manifest records the two spatial counts under their respective methods. [Full replay](256-replay.tsv)

Run the complete forward test from the repository root. The option `--piece graph 91 3` isolates the quarter ending at \(x=19/4\). This stage assumes the preliminary enclosure \(W\) and the original axial caps.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/256-forward-lift.py --workers 18
```
