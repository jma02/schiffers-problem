# Space for a forward curve at native radius 2.27

At 2.26 the upper comparison curve is \(Z(x)=Y(x-1/8)\) on the extended slab \([x_L,x_R+1/8]\). Two smooth changes of this curve leave room for at most two Dirichlet eigenvalues through one. They illustrate exactly how much height can be added around the forward contacts and the tip while reducing the height over a different interval. The result concerns the comparison domains. Containing every rival in one of them at 2.27 is a separate physical condition. [2.26 theorem](265-native-radius.md) · [Contact estimates at 2.27](266-local-lifts.md)

Define the peak-normalized quadratic spline \(B_{c,h}(x)\) in terms of \(t=|x-c|/h\). It equals \(1-4t^2/3\) through \(t=1/2\), then \(2(3/2-t)^2/3\) through \(t=3/2\), then zero. For \(a=1/64\) and \(a=1/32\) define
\[
 Z_a(x)=Z(x)+a\bigl(B_{2,1}(x)-B_{-3/8,5/4}(x)\bigr)+(x-7/2)_+^2/128.
\]
Use its reflection for the lower boundary. Endpoint values and slopes match exactly across every knot, and each intervening quadratic is concave. Taking tangents at the rational nodes of the verifier, their reflections and the two axial caps gives a polygon containing the curved region. All its defining half-planes strictly contain the disk of radius 2.27. The mesh-\(1/32\) cut-cell calculation gives the following upper bounds.

| Amplitude | Upper cells | Even modes through one | Odd modes through one |
| --- | ---: | ---: | ---: |
| \(1/64\) | 29,946 | 2 | 0 |
| \(1/32\) | 29,941 | 2 | 0 |

The candidate at amplitude \(1/32\) adds exactly \(1/32\) at \(x=2\). It shows that such a change in the central forward wall and a wider tip can coexist with the two-mode count. A global 2.27 proof still needs to cover every wall contact using one chosen comparison. [Exact geometry and spectral verifier](273-spectral-room.py)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/273-spectral-room.py
```
