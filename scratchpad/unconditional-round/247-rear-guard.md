# Closing the unsigned rear guard at 2.23

At native electrical radius \(223/100\), an upper maximizer on the lifted fitted graph is excluded throughout the five remaining rear subpanels of the original preliminary polygon \(Q\). The report uses the ordinary physical traveling incident wave and holds for either sign of every measured sine coefficient. It covers
\[
              -321/128\le x\le-5/2,\qquad y\ge Y(x)+1/16,
              \qquad (x,y)\in Q,
\]
where \(Y\) is the fitted 2.225 spline including its right-end corrections. Here a maximizer means a maximum of the vertical excess, with the tangent and supporting-curvature conditions of the [curved graph argument](216-curved-graph.md). The fringe outside \(Q\) is covered by the separate [translated enclosure proof](245-translated-enclosure.py).

The five closed intervals are pieces 27 through 31 of the uniform 32-way subdivision of panel 20, whose endpoints are \(-51/20,-5/2\). The [verifier](247-rear-guard.py) sets the same cut positions and masks as the unsigned fine-panel driver. Its only new input to the physical check is a table of 25 native phase and optical multiplier triples. The last endpoint uses the panel's own second derivative from the left. The physical normal bound is checked over each full subpanel. The ordinary scalar test and the free-monopole energy completion both include the certified infinite tails. The latter encloses orders through 24, with independent tests at the endpoints of every accepted curvature interval. [Monopole completion](208-conditional-monopole.md)

| Fine piece | Polar boxes tested | Last depth |
| --- | ---: | ---: |
| 27 | 396 | 9 |
| 28 | 422 | 9 |
| 29 | 438 | 9 |
| 30 | 458 | 9 |
| 31 | 490 | 9 |

All 2,204 boxes were accounted for and every final unresolved count was zero. The proof supplies all five missing unsigned rear pieces for the translated comparison.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/247-rear-guard.py
```
