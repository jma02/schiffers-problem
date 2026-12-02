# Local tests of the signed upper support through 2.24

The same physical spline, vertical offset \(-1/16\) and seven-harmonic sine functional used at 2.23 excluded all admissible contact curvatures in ten selected spatial boxes at native radii 2.235 and 2.24. Seven distinct abscissas occur, with both one-sided curvatures at three knots. The tests cover only the indicated small spatial boxes on the lower edge of the upper contact strip. [Global signed strip at 2.23](242-odd-sign.md)

| Native radius | Original phase bank | After local phase refinement | Smallest sampled signed energy with original choices |
| ---: | ---: | ---: | ---: |
| 2.230 | 10/10 | 10/10 | 0.767727 |
| 2.235 | 10/10 | 10/10 | 0.373481 |
| 2.240 | 8/10 | 10/10 | −0.168760 |

At 2.24 the original phases missed the right side of \(x=23/8\) and the interior point \(x=17/5\). At each site, the smallest signed-energy score among twelve sampled curvatures occurred at the curvature floor. A grid of 5,130 phase/optical triples increased the respective scores from −0.023548 and −0.168760 to 1.119590 and 0.561645. In the integer encoding of the 2.23 verifier, \((192,80,138)\) and \((192,80,130)\) respectively provided the best floor witnesses. Combining the best three rows at each sampled curvature and running the outward continuum test closed each entire curvature interval. All geometric quantities and the fourteen real weights of the functional stayed fixed.

The numerical scores are Schur-complement minima of the sampled finite-order energy subject to the contact rows and the signed half-space. For each radius the separate interval test includes the full Hankel tail and checks the complete curvature interval at each chosen box. Its physical radial width is \(29.5/2^{20}\). Exact radial comparisons and enclosed angular tests place the named contact in the box. Run the pilot from the repository root. [Pilot and interval tests](248-signed-pilot.py)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/248-signed-pilot.py
```
