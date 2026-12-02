# Closing the rear wall at native radius 2.28

Suppose the true planar sound-soft obstacle lies in the disk of scaled radius \(57/25\). For every matching rival in \(W=(69/64)Q\), a maximizer of height above the following upper comparison curve cannot have nonnegative offset and horizontal coordinate in \([-37635/8192,1/2]\). The preliminary enclosure supplies \(W\) for every rival at this radius. [Outer enclosure](276-envelope.md)

Start with the curve from the \(2.27\) proof. On the three successive intervals with endpoints
\[
 -5/2,\qquad -19/8,\qquad -2,\qquad -13/8
\]
add the second derivatives \(-3/32,\ 5/96,\ -1/48\). Start the added height and slope at zero and integrate. Both return exactly to zero at the last endpoint. The correction is everywhere inward, and its greatest depth is \(21/10240\), about \(0.00205\). All 52 rear panels remain concave, the one-sided slopes agree at their joins, and every tangent separates the native disk. [Exact geometry](280-rear-curve.py)

The small displacement changes which wall curvatures are possible. Immediately to the left of \(x=-19/8\), the smallest allowed normalized curvature at that knot rises from about \(0.0568\) to \(0.1067\). Both one-sided curvatures at every knot are included separately. For every allowed position, vertical offset, normalized curvature and common complex angular mean, at least one necessary native energy inequality is violated. The verification retains angular orders through 24 and includes the infinite-order tails. Reflection about the incident axis yields the lower comparison. [Outward wall verifier](280-rear-roof.py) · [Multiplier rows](280-rear-rows.json) · [Quadratic interpolation and infinite tails](244-paired-graph.md)

The 88 closed subintervals cover all 52 panels, including 48 quarter panels from indices 17 through 28. The full replay used 6,582 spatial cells, 32,025 curvature intervals and 8,034,039 projective nodes on accepted spatial cells. This establishes the rear portion needed for a joined enclosure at 2.28. [Full interval record](280-rear-replay.tsv)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt \
  python -IB scratchpad/unconditional-round/280-rear-roof.py --jobs 12
~~~
