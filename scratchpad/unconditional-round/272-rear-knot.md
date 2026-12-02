# The shifted rear knot at native radius 2.27 with zero area cost

Let \(G(x)=Y(x-1/8)\) be the exact shifted spline of 265. At unit wavenumber and native radius \(227/100\), the projective physical test excludes every upper maximizing contact in
\[
          -85/32\le x\le-9/4,\qquad y\ge G(x),\qquad (x,y)\in(69/64)Q .
\]
The reflected comparison holds on the lower side. This covers the five complete shifted panels 18–22, including the weak-curvature left limit at \(x=-19/8\). The comparison curve needs **zero change in height, slope, curvature or area** over this interval. The universal enclosing polygon is already certified at the same radius. [Translated spline](265-shifted-roof.py) · [Universal enclosure](262-envelope.md)

The physical calculation uses the two complex quadratures, one unrestricted common monopole, all angular orders and the complete admissible curvature interval at each position. Panels 18–20 use the 268 checker and its native-energy rows at reporting radius 2.27. On panel 21 we add six further dyadic phase/optical triples, selected by optimizing the rows at successive weak directions in the common homogeneous monopole coordinates. Panel 22 uses these six triples together with both local 268 banks. The interval proof follows the zero-offset search for \(G\), with the exact exterior-polygon mask and the projective lower margin \(2^{-12}\). The kink's two different one-sided curvature bounds are tested on their respective panels. [Physical and arithmetic details](268-shifted-left.md) · [New energy triples](272-knot-rows.json)

Panels 18–20 each close in a single call. Panels 21 and 22 each use four equal abscissa subintervals; all heights up to the polygon caps are included. Their eleven combined tasks accept 805 spatial leaves, including polygon-exterior discards, and 3,882 curvature intervals with 1,103,113 visited projective chart nodes. The callable API is `verify((i,j,n))`, with \((j,n)=(0,1)\) for \(18\le i\le20\) and \(n=4,\ 0\le j<4\) for \(i=21,22\). [Verifier](272-rear-knot.py) · [Replay](272-knot-replay.tsv)

## An area-neutral quadratic trial

For a compact comparison, take \(w=17/64\), \(H=1/100\) and \(B(t)=1-t^2/2\) for \(|t|\le1\), \(B(t)=(2-|t|)^2/2\) for \(1\le |t|\le2\), and zero beyond. The correction
\[
 H\big[B((x+75/32)/w)-B((x+2)/w)\big]
\]
has zero integral and is supported on \([-23/8,-47/32]\). At \(x=-19/8\) its height, slope and second derivative are respectively \(237/28900,-128/7225,-2048/7225\). Exact rational piecewise integration and differentiation verify both \(C^1\) joints and concavity of the complete perturbed roof, whose maximum second derivative on the support is \(-872693/236748800<0\).

This trial weakens the right shoulder near \(x=-29/16\). There the left curvature floor is about \(0.01778476\); at the perturbed graph, the separate order-24 numerical 187-row bank from 258 gives a common-monopole direction with maximum normalized form about \(-0.6789\). This is a diagnostic for that finite bank. The interval proof above uses the unmodified roof. [Bump geometry and shoulder calculation](272-neutral-bump.py)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/272-rear-knot.py --jobs 4
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/272-neutral-bump.py
```
