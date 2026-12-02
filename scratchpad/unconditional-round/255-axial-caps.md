# Both original axial caps through native radius 2.235

Orient the incident plane in the positive horizontal direction, center the native disk at the origin and scale \(k=1\). If the native lies in \(\overline B_{447/200}\), every solid giving the same complex far field lies strictly in the slab
\[
                  -37635/8192 < x < 46735/8192.
\]
The statement includes all rightmost and leftmost contacts, on or off the incident axis and outside the face cones of the earlier polygon. The outer enclosure used here is \(W=(69/64)Q\), already certified at the larger native radius \(9/4\). The competing solid may be disconnected and its size is unrestricted. This certifies the two original axial caps needed for a comparison-graph proof at 2.235. [Wider guard](253-three-modes.md) · [Original caps at 2.23](245-translated-enclosure.md)

In particular \(23/4-x_R=369/8192>0\). Any putative supporting point further restricted to \(x\ge23/4\) is excluded by the right cap alone. This applies to the corresponding face substrip when checking the tighter \((33/32)Q\) guard, because the present axial proof uses only \((69/64)Q\).

## Geometry and the sign on the rear cap

Let \(\sigma=-1,+1\), let \(c_-=37635/8192\), \(c_+=46735/8192\), and put \(t=\sigma x\). A violating solid has a maximizing point with \(c_\sigma\le t<(69/64)c_\sigma\). Its outward half-plane misses the native disk. The native field is therefore the field of the rival near the contact from its exterior side and the standard wall equations apply there. Reflection of the entire experiment across the incidence axis preserves the prescribed plane and covers both signs of the ordinate. Work with \(y\ge0\). Any upper face \(u x+v y<h\) of \(W\) with \(v>0\) and \(u\sigma\ge0\) gives \(y<(h-u\sigma c_\sigma)/v\). The smallest exact bounds of this type are \(600795/524288\) at the rear and \(717405/262144\) at the front. [Supporting contacts](172-walls.md)

The verifier covers each resulting range by closed Cartesian rectangles. It discards a rectangle \([l,r]\times[b,d]\) only if a face of \(W\) with \(v\ge0\) satisfies
\[
             \min( u\sigma l,u\sigma r)+vb\ \ge\ h.
\]
The strict physical containment in \(W\) justifies the equality case. This test also applies to each recursively bisected rectangle. It leaves 27 rear and 87 forward initial regions, covering the two axial strips without a cone assumption.

On the right, use the four native jets \((U,U_y,U_{yy},U_x)\). At the left, writing \(t=-x>0\) changes the incident term to \(e^{-it}\). The normal derivative is now \(U_t=-U_x\). For a physical harmonic \(H_n^{(1)}(r)\cos n\theta\) at \((-t,y)\), its coefficient in the half-plane \((t,y)\) is multiplied by \((-1)^n\). For a sine harmonic the factor is \((-1)^{n+1}\). These factors apply to every row \((U,U_y,U_{yy},U_t)\), including derivatives, since the reflected function is differentiated in the \((t,y)\) coordinates. The incident jets in these coordinates are the complex conjugates of the right-facing incident jets. The physical outgoing coefficients and their native energy inequalities keep the original traveling-wave normalization. In particular the reflected monopole retains its original sign. As a separate numerical audit, 80 interval entries at both faces, for orders \(0,1,2,3,7\), enclosed independent Cartesian derivatives evaluated at 55 decimal digits.

The first two jet rows vanish at a contact, and so does \((1-\rho)U_{yy}-\rho U_t\) for an admissible \(\rho\in[0,1]\). For each space-curvature box the [projective monopole test](250-forward-projective.md) checks a family of native multipliers sharing the same physical monopole. Bernstein subdivision covers its full real projective plane with margin \(2^{-12}\). The order-24 finite jets use bilinear spatial interpolation and the higher orders have an explicit native energy tail. The verifier tests every curvature, including the flat and singular endpoints. The numerical choices of phase and optical multiplier differ by face and forward ordinate band. [Axial interval verifier](255-axial-caps.py)

## Replay

All 114 initial regions closed. The projective-node counts cover accepted spatial tiles.

| Side | Initial regions | Accepted contact tiles | Tiles outside \(W\) | Terminal curvature intervals | Projective chart nodes | Maximum spatial depth |
|---|---:|---:|---:|---:|---:|---:|
| Left | 27 | 2,173 | 50 | 24,870 | 1,787,669 | 7 |
| Right | 87 | 2,984 | 15 | 79,756 | 3,354,816 | 6 |
| Total | 114 | 5,157 | 65 | 104,626 | 5,142,485 | 7 |

The replay stores the side, ordinate band, axial subinterval, accepted tiles, geometrically excluded tiles, terminal curvature intervals, projective nodes and maximum spatial depth for each region. [Full replay counts](255-replay.tsv)

Run from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/255-axial-caps.py --jobs 7
~~~
