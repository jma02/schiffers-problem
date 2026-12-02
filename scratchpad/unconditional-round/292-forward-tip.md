# The additional forward strip at native radius 459/200

Continue the 287 comparison past its old right cap \(x=49295/8192\) to the 288 cap \(x=49679/8192\). Past its last knot, the 287 correction continues with its accumulated height and slope and zero additional second derivative. On the new interval the resulting 287 graph is a single concave quadratic with second derivative \(-230331/32768\). Its exact values and slopes at both ends are checked against the midpoint quadratic. At native radius \(459/200=2.295\), the interval test excludes every contact above this continuation inside \(W=(69/64)Q\). Reflection gives the lower comparison. [Verifier](292-forward-tip.py)

The twelve consecutive pieces require 767 spatial rectangles, 5,529 curvature leaves and 928,946 projective nodes. The proof uses the order-24 energy test and one common complex monopole, with outward tail control. Each row is encoded as \((256\lambda,2048\eta,128k)\), in the 287 convention. The physical result is specific to the forward strip and the stated 287 geometry. [Multiplier rows](292-forward-tip-rows.json) · [Replay manifest](292-forward-tip-replay.tsv)

In nominal tests on the original cap extension, the lowest sampled projective score occurred at the new right cap, zero offset and the curvature floor. It was approximately 0.0839. Keeping the old endpoint and tangent and adding a second derivative of \(-2\) or \(-4\) on the extension raised that score to 0.3270 or 0.5267. The complete proof above uses the unaltered continuation.

Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/292-forward-tip.py --audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/292-forward-tip.py --jobs 12
```
