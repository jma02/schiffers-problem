# Spectral room for the joined comparison at 2.28

Join the 280 rear curve to the 279 forward curve at \(x=1/2\), and call the result \(Z\). Use the original left cap \(-37635/8192\), the certified right cap \(48527/8192=x_R+7/32\), and all the half-planes of \(W=(69/64)Q\). Add the upper tangents of \(Z\) at each panel edge and each intervening multiple of \(1/8\), together with their reflections across the incident axis. The resulting polygon \(P\) contains the closed native disk of radius \(57/25\) and bounds the entire clipped region \(|y|<Z(x)\). Its third Dirichlet eigenvalue satisfies
\[
                         \lambda_3(P)>2009/2000.
\]
The two partial curves agree in height and slope at the join. Exact endpoint identities verify that the joined curve is continuously differentiable and concave throughout the truncated slab. The right endpoint bisects panel 103 of the forward curve. [Forward curve](279-forward-curve.py) · [Rear curve](280-rear-curve.py) · [Axial limits](278-axial-caps.md)

Two enlargements retain a count of at most two Dirichlet eigenvalues through one.

- The Euclidean \(3/400\)-neighborhood of \(P\) fits inside \((1+(3/400)/(17/5))P\), with dilation about the native center. All support rows satisfy \(c^2>(17/5)^2(u^2+v^2)\), \(c>0\), so \(P\) contains the disk of radius \(17/5\). Convexity gives the neighborhood inclusion, and the squared dilation is strictly below \(2009/2000\).
- Keeping the axial and \(W\) caps fixed, the entire vertically enlarged region \(|y|<Z(x)+1/128\) fits inside the polygon obtained by lifting each tangent outward by \(1/128\) in the vertical coordinate. This gives additional room on every panel, including the join and both ends. A physical contact check on that comparison tests the same slope and curvature with original offset at least \(1/128\).

The rational cut-cell form at spacing \(1/32\) gives parity-count upper bounds \([2,0]\) through \(2009/2000\) on 30,104 upper cells for \(P\). For the vertically enlarged curve, the count through one is \([2,0]\) on 30,185 upper cells. These counts provide spectral room independently of the wall-contact checks for a given reporting radius. [Exact geometry and inertia](281-joined-spectrum.py) · [Cut-cell variational argument](205-symmetric-count.md)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/281-joined-spectrum.py
~~~
