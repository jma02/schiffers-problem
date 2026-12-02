# Left and central contacts at native radius 2.27

Scale the wavenumber to one, center the native disk at the origin and take the incident wave to be \(e^{ix}\). Write \(Z(x)=Y(x-1/8)\) for the translated 265 roof. Set \(W=(69/64)Q\). At native radius \(a=227/100\), the field of the native obstacle excludes every exposed upper supporting contact of a matching rival at height \(Z(x)+e\), \(e\ge0\), inside \(W\), with the tangent and the one-sided curvature bound of \(Z\), for
\[
     x\in[-37635/8192,-21/8]\ \cup\ [-9/4,3/2].
\]
The statement holds for every smaller native disk by inclusion. Reflection of the experiment across the incident axis gives the corresponding lower-wall test. The preliminary enclosure and the axial bounds are available at the same native radius. [Shifted roof](265-shifted-roof.py) · [Preliminary enclosure](262-envelope.md) · [Axial slab](264-axial-caps.md)

On each closed panel the contact test differentiates along \(\tau=(1,Z')\) and uses the outward normal \(v=(-Z',1)\). At a maximizing contact of \(y-Z(x)\), the native field satisfies \(U=U_\tau=0\) and \(U_{\tau\tau}=sU_v\) with \(s\ge -Z''/(1+(Z')^2)\). A knot permits the one-sided second derivative from the panel under test. The verifier includes the limiting compactified endpoint \(\rho=1\) for \(\rho=s/(1+s)\). It checks each panel's supporting line strictly separates the closed native disk. These same local conditions apply to a concave comparison that agrees with \(Z\) on the stated intervals. In particular they apply at the join \(x=3/2\) of the inward comparison curve. [Contact derivation](216-curved-graph.md) · [Inward comparison geometry](271-inward-curve.py)

For an abscissa piece \([l,r]\), the height search starts at zero offset and continues through a rational upper bound for the top of \(W\). On cells with bottom offset \(b\), a face \((u,v,c)\) with \(v>0\) can certify the whole cell lies outside \(W\) if
\[
     \min\{ul+vZ(l),ur+vZ(r)\}+vb>(69/64)c .
\]
This uses concavity of \(ux+vZ(x)\). The inherited projective contact test uses outward intervals for the native energy, the full angular tail, the four-corner interpolation of the jet symbols, and the entire real projective plane of the common complex monopole. The checks at 2.27 use additional dyadic phase choices on 26 panels. The saved integers represent the three inputs to the 216 multiplier constructor in eighths. [Verifier](274-left-center.py) · [Additional phase choices](274-trained-rows.json) · [Common-monopole test](250-forward-projective.py)

| Shifted panels | Closed pieces | Spatial leaves | Curvature intervals | Projective nodes |
|---|---:|---:|---:|---:|
| 0–18 | 19 | 1,404 | 5,281 | 1,060,041 |
| 23–61 | 42 | 3,796 | 17,931 | 4,790,582 |
| Total | 61 | 5,200 | 23,212 | 5,850,623 |

Panel 23 is partitioned into four equal closed abscissa intervals. Each other panel is tested as a whole. A spatial leaf count includes cells discarded outside \(W\). The partition audit checks exact abscissae and upward-rounded offset limits. A proof for the complete comparison additionally requires the contact bands between \(-21/8\) and \(-9/4\) and to the right of \(3/2\). [Replay record](274-left-center.tsv)

From the repository root, run

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/274-left-center.py --audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/274-left-center.py --jobs 12
```
