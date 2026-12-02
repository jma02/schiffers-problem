# Left-hand contact guards for the translated roof at native radius 2.26

Let \(Y\) be the original 237 roof and \(G(x)=Y(x-1/8)\). At native radius \(a=113/50\) and unit wavenumber, an upper contact maximizing \(y-G(x)\) with \(y\ge G(x)\) is excluded throughout
\[
 (x,y)\in(69/64)Q,\qquad -37635/8192\le x\le-9/8 .
\]
The calculation is unsigned and includes every admissible curvature, including the limiting endpoint \(\rho=1\). Reflection gives the lower comparison. The enclosing polygon applies to all matching solids by the 2.27 physical support bound. [Universal enclosure](262-envelope.md) · [Translated spline geometry](265-shifted-roof.py)

These are the first 33 complete panels, numbered 0 through 32, of the translated roof. The original 265 rows certify 28 of them. For panels 0, 1, 2, 19 and 21 the verifier combines the 265 energy triples with the 254 and 258 families; panels 19 and 21 also use their listed additional phase multipliers. Across each curvature interval the proof tries five numerical Gram regularizations and accepts only a subsequent outward check. The whole family uses the same unrestricted physical monopole at a given position and curvature. [Five-panel verifier](268-shifted-left.py) · [Additional multipliers](268-extra-rows.json) · [Projective bounds](254-rear-projective.md)

There is an exact spatial mask on each of the five panels. In the coordinates \((x,e)=(x,y-G(x))\) let the current box be \([l,r]\times[b,t]\). For an upper cap \(ux+vy\le (69/64)c\), with \(v>0\), its minimum left-hand side on this box is
\[
             \min\{ul+vG(l),ur+vG(r)\}+vb.
\]
Indeed \(u x+vG(x)\) is concave. A minimum strictly above the cap discards the entire box. Every other box is tested by the translated graph's four-corner jet interpolation with the full geometric lower curvature bound and the projective chart margin \(2^{-12}\). The uppermost part of the early panels' rectangular search domains extends beyond the polygon.

The five supplementary checks used 331 spatial leaves, including discarded polygon-exterior leaves, and 1,176 accepted curvature intervals. The complete 33-panel replay used 8,551 spatial leaves and 51,789 curvature intervals. The last column identifies the verifier for every panel. [Replay counts](268-left-replay.tsv)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/268-shifted-left.py --jobs 4
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/268-shifted-left.py --all-left --jobs 4
```
