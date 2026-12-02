# A two-mode comparison curve for the full axial slab at native radius 2.285

Scale the wave number to one. If the true obstacle fits in a disk of radius \(457/200\), every matching obstacle lies in the preliminary polygon \(W=(69/64)Q\) and between the two vertical supports
\[
       -37635/8192<x<49295/8192.
\]
These bounds follow by inclusion from the preliminary enclosure through \(2.30\) and the axial inequalities through \(2.29\). [Preliminary enclosure](276-envelope.md) · [Axial inequalities](278-axial-caps.md)

On that slab start from the joined rear and forward curve used at \(2.28\). Add a spline with zero initial height and slope, whose 33 piecewise constant second derivatives are multiples of \(1/8192\). Its greatest downward displacement is about \(0.03363\) near \(x=-1.49\); its greatest upward displacement is about \(0.03061\) near \(x=2.07\). This exchanges height between the central and forward parts of the comparison. The verifier checks concavity, continuity of height and slope at every junction, and strict separation of the entire native disk from every possible supporting tangent. [Rational coefficients and verifier](285-fitted-curve.py)

Intersect \(W\) and the axial slab with the upper tangent half-planes at every knot and every interior multiple of \(1/8\), together with the reflected lower half-planes. This polygon has at most two even modes and zero odd modes through one. The exact square-average calculation uses 30,315 upper cells of side \(1/32\). The result is a spectral comparison for this particular curve. A one-wave uniqueness theorem at \(2.285\) also requires certified exclusion of every exposed wall contact above the graph on all 105 panels. [Wall-contact checker](285-fitted-walls.py) · [Common angular-mean tests](254-rear-projective.md)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt \
  python -IB scratchpad/unconditional-round/285-fitted-curve.py
~~~
