# The preliminary polygon at native radius 2.3005

Take wavenumber one, center the native disk at the origin and orient the incident wave as \(e^{ix}\). Suppose each matching obstacle satisfies the radius-32 bound and the coarse supports used by 276. At native radius \(4601/2000\), the face tests exclude a contact on or beyond each of the 18 axial and upper supporting lines of \(W=(69/64)Q\), within its closed face cone. Reflection across the incident axis handles the lower cones. The maximal required dilation argument then places the obstacle strictly inside \(W\). The separate coarse-support calculations supply the assumptions for this implication. [Face cones and dilation](262-envelope.md) · [Coarse-support verifier](307-coarse-supports.py)

## The polar screen at the new radius

The ordinary and phase-square energy tests were rerun up to polar level six at \(a=4601/2000\). Fifteen of the 164 strips closed at this stage. The other 149 left 126,883 polar cells whose clipped, outward Cartesian enclosures give 589 rectangles. The 2.30 screen left 124,653 cells. Only 24 strips produced exactly the same list of Cartesian rectangles at both radii. [Complete polar results](306-polar.jsonl) · [2.30 calculation](276-envelope.md)

Each Cartesian rectangle uses the coordinates \((x,e)=(x,u x+y)\) on an oblique face of normal \((u,1)\), and \((|x|,y)\) on an axial face. For each face separately, split the rectangles along the \(1/8\) Cartesian grid in these coordinates and take the coordinate hull of all portions in a given grid square. This leaves 395 rectangles. The audit independently sweeps the rational horizontal endpoints of the resulting rectangles and verifies that their vertical sections cover every original rectangle, including its edges. [Verifier](306-envelope.py)

## The directional tail and the Cartesian certificate

In an oblique face box \([l,r]\times[b,t]\), the physical vertical coordinate lies in \([b-\max(ul,ur), t-\min(ul,ur)]\). On an axial face the second coordinate already is the physical height. Let \(d^2\) be the sum of the squared distances of the two resulting Cartesian intervals from zero. All endpoints are rational. The lower radial anchor \(R=\lfloor64\sqrt{d^2}\rfloor/64\) is obtained by integer square root and satisfies \(2<a<R<24\) throughout the proof. Axial reflection changes the signs of finite angular columns as in 276 and preserves their derivative moduli.

Use the affine-face wall readings \(U,U_\tau,U_{\tau\tau},U_v\). The four tail norm bounds are \(\sqrt{T_{2,0}}, L\sqrt{T_{2,2}}, L^2\sqrt{T_{2,4}}, L\sqrt{T_{2,2}}\), where \(L=\sqrt{1+u^2}\) on oblique faces and \(L=1\) on axial faces. The table uses native radius \(4601/2000\) and radial anchor \(R\). The finite Hankel columns through order 24, the optical and quadrature multipliers and the reflected axial symbols use the 276 construction at the same native radius. Each accepted test covers every supporting curvature \(0\le\rho\le1\) and every common complex monopole. [Directional Hankel inequality](301-forward-tail.md) · [Cartesian count record](306-cartesian.tsv)

Run both the polar and Cartesian certificates from the repository root. The audit checks the saved counts, partition and covering geometry. The second command recomputes the polar rectangles and every projective result.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/306-envelope.py --audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/306-envelope.py --jobs 8
```
