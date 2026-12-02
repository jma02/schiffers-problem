# Five rear wall panels at native radius 2.285

Let \(Y\) be the rear comparison curve from 280. For a true obstacle contained in a disk of scaled radius \(457/200=2.285\), every rival matching its complex one-wave far field lies in \(W=(69/64)Q\). A maximizer of height above \(Y\) with offset at least \(1/128\) cannot lie on any of the five rear panels listed below. The proof covers each closed panel with its own one-sided curvature at the endpoints. Reflection in the incident axis gives the corresponding lower-wall result. This establishes the rear comparison on \([-85/32,-9/4]\). [Rear curve](280-rear-curve.md) · [Universal preliminary enclosure](276-envelope.md)

| Panel | Left endpoint | Right endpoint |
|---|---:|---:|
| 18 | \(-85/32\) | \(-21/8\) |
| 19 | \(-21/8\) | \(-5/2\) |
| 20 | \(-5/2\) | \(-97/40\) |
| 21 | \(-97/40\) | \(-19/8\) |
| 22 | \(-19/8\) | \(-9/4\) |

At each possible contact, put \(\tau=(1,Y')\) and \(v=(-Y',1)\). The verifier tests \(U=U_\tau=0\) and \((1-\rho)U_{\tau\tau}-\rho U_v=0\) through the entire curvature range allowed by that panel, with a common physical complex monopole. The reporting radius is exactly \(457/200\). Everywhere the search includes all vertical offsets from the raised graph to the boundary of \(W\). The height shift preserves the graph slope and curvature, so the result also excludes offsets at least \(1/64\) above \(Y\). [Interval verifier](286-lifted-rear.py) · [Cartesian and projective wall test](250-forward-projective.md)

The old multiplier rows left two of the four quarters of panel 21 unresolved at the smaller lift. We added seven dyadic phase rows to this panel. Each proposed dual is held fixed across the two curvature endpoints. The outward projective check can subdivide the common-monopole charts to depth ten. Panels 18, 19, 20 and 22 retained their original rows. [Seven additional multipliers](286-rear-rows.json)

All 20 quarters passed at the smaller lift, with 1,454 spatial tiles, 9,145 accepted curvature intervals and 2,560,073 projective nodes on accepted spatial tiles. On the final quarter \([-191/80,-19/8]\), the smaller lift passed with 45 spatial tiles and 280 curvature intervals. A separate run at \(1/64\) passed on the same closed quarter with 39 spatial tiles and 259 curvature intervals. [Per-quarter bounds and counts](286-rear-replay.tsv)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/286-lifted-rear.py --audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/286-lifted-rear.py --jobs 4
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/286-lifted-rear.py --panels 21 --part 3 --denominator 64
~~~
