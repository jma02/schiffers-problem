# Ordered real-energy bounds beyond electrical radius 2.15

The prescribed traveling plane wave identifies every admissible planar sound-soft obstacle that fits in a closed disk of radius $217/(100k)$, against all admissible rivals. The true and competing obstacles have connected exterior and one-sided $C^{1,\mathrm{Dini}}$ walls. The number and size of the rival components are unrestricted. [Combined replay](182-refined.py) · [Real energy and support-curvature proof](182-real-jets.md)

Scale to $k=1$ and orient the incident direction along the first coordinate. After proving each support bound $v\cdot x<c$, add it and its reflection in the incidence axis to the list of guards. At the next step discard a closed polar box only when the box lies entirely outside a previous guard, cannot reach the new level, or has an interval proof excluding all wall curvatures. Bounds at later steps may therefore be sharper than the bounds for the same normal in isolation. Every listed support threshold lies strictly outside the native enclosing disk. The full polygon contains both putative obstacles. A distinct matching rival would give a bounded connected discrepancy with two independent eigenfunctions at one and a strictly lower ground state. Zero extension would force at least three polygon eigenvalues at or below one. [Local real-ellipsoid tests](182-real-jets.py) · [Weighted grid and spectral argument](178-cut-cells.md)

## Electrical radius 2.16

The scattered pressure has modulus below $99190/100000$ for $r\ge32$. The following eight support bounds hold in order. Every entry uses all earlier guards. The final polygon has at most two Dirichlet eigenvalues at or below one on 3,798 cut cells of width $1/8$. [Far-field bound](172-jet-cert.py) · [Spectral checker](178-cut-cells.py)

| Step | Normal | Strict upper support | Final depth | Final boxes | All boxes |
|---:|:---|---:|---:|---:|---:|
| 1 | (1, 0) | 343/64 | 8 | 42,292 | 220,664 |
| 2 | (-1, 0) | 69/16 | 8 | 3,709 | 79,720 |
| 3 | (-5/16, 1) | 29/8 | 9 | 1,234 | 79,329 |
| 4 | (5/16, 1) | 519/128 | 9 | 898 | 121,144 |
| 5 | (-3/8, 1) | 471/128 | 7 | 8 | 1,282 |
| 6 | (-1/2, 1) | 495/128 | 6 | 64 | 1,137 |
| 7 | (3/16, 1) | 61/16 | 7 | 19 | 1,131 |
| 8 | (3/32, 1) | 59/16 | 7 | 0 | 654 |

Run the complete certificate for this radius from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/182-refined.py 2.16
~~~

## Electrical radius 2.165

The same uniqueness conclusion holds for $kR\le 433/200$. The scalar far bound is $99692/100000$ for $r\ge32$. Directly imposing $x<689/128$ at the first step gives a 12-family polygon with spectral index at most two on 8,468 cut cells of spacing $1/12$. This sharper front check reaches depth 9, with 11,700 boxes at the final depth and 196,279 total boxes. All later checks in the middle column use this bound. The higher limit on curvature subdivision and additional optical multipliers on the front row preserve their distance from the lowest-order positivity threshold as the disk grows. The verifier checks every selected row independently for positivity.

A second replay first imposes $x<11/2$. Each subsequent support test covers this expanded range by the two overlapping conditions $x<689/128$ and $x>43/8$. The latter condition is checked together with $x<11/2$ and all preceding bounds. The added-strip column records its independent verification. The table gives the alternate, wider front in the first row.

Each verification entry gives the last depth, number of boxes at the last depth, and total number of tested boxes. Zero boxes at depth zero mean that the previous guards already exclude the full search region. The wider polygon has at most two Dirichlet eigenvalues at or below one on 15,114 cut cells of spacing $1/16$.

| Step | Normal | Strict upper support | Full or inner test | Added strip |
|---:|:---|---:|---:|---:|
| 1 | (1, 0) | 11/2 | 7 / 16,712 / 125,557 | — |
| 2 | (-1, 0) | 277/64 | 8 / 5,385 / 80,924 | 0 / 0 / 0 |
| 3 | (-5/16, 1) | 233/64 | 10 / 105 / 99,435 | 6 / 85 / 1,017 |
| 4 | (5/16, 1) | 65/16 | 9 / 16,754 / 178,141 | 9 / 3,466 / 18,743 |
| 5 | (-3/8, 1) | 473/128 | 7 / 30 / 1,394 | 0 / 0 / 0 |
| 6 | (-1/2, 1) | 497/128 | 7 / 0 / 1,230 | 0 / 0 / 0 |
| 7 | (3/16, 1) | 489/128 | 7 / 71 / 1,250 | 1 / 0 / 1 |
| 8 | (3/32, 1) | 473/128 | 7 / 0 / 697 | 0 / 0 / 0 |
| 9 | (-1/4, 1) | 115/32 | 9 / 225 / 4,279 | 0 / 0 / 0 |
| 10 | (-9/32, 1) | 231/64 | 7 / 0 / 684 | 0 / 0 / 0 |
| 11 | (-11/32, 1) | 117/32 | 7 / 11 / 765 | 0 / 0 / 0 |
| 12 | (-9/16, 1) | 513/128 | 6 / 5 / 660 | 0 / 0 / 0 |

Run the direct 2.165 certificate from the repository root. Adding `--wide-front` replays the wider polygon and its added-strip checks.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/182-refined.py 2.165
~~~

## Electrical radius 2.17

The complete support polygon has at most two Dirichlet eigenvalues at or below one on 9,894 cut cells of spacing $1/13$. Its last additional support normal is $(-1/16,1)$, with upper edge $229/64$ and a reflected lower edge. The ordered enclosure uses the separate-phase energy rows and the independent outermost-contact estimate at $kr=32$. The discrepancy argument therefore gives uniqueness at $kR\le217/100$. The combined command invokes the separate full verification for this endpoint. [Full 2.17 enclosure and spectral replay](187-sliver-radius.py) · [Outermost-contact guard](184-far-guard.py)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/182-refined.py 2.17
~~~

### A second 2.17 polygon

A second replay uses 17 stages with 15 distinct representative normals. In stage 4 the wider bound $5x/16+|y|<131/32$ is established first, reaching depth 10 with 1,095 final boxes. On its intersection with the tested half-plane, the grouped quadratic witness then proves $5x/16+|y|<521/128$. The other steps use the preceding strong guards. Stages 14 and 15 strengthen the supports in two earlier directions. The final polygon has at most two Dirichlet eigenvalues at or below one on 15,134 cut cells of spacing $1/16$.

| Stage | Normal | Strict upper support | Final depth | Final boxes | All boxes |
|---:|:---|---:|---:|---:|---:|
| 1 | (1, 0) | 359/64 | 10 | 10,158 | 253,621 |
| 2 | (-1, 0) | 277/64 | 9 | 2,134 | 91,972 |
| 3 | (-5/16, 1) | 117/32 | 12 | 1,422 | 328,840 |
| 4 | (5/16, 1) | 521/128 | 10 | 55,136 | 207,499 |
| 5 | (-3/8, 1) | 237/64 | 11 | 536 | 11,157 |
| 6 | (-1/2, 1) | 249/64 | 10 | 164 | 3,547 |
| 7 | (3/16, 1) | 245/64 | 9 | 555 | 2,290 |
| 8 | (3/32, 1) | 473/128 | 9 | 19 | 1,816 |
| 9 | (-1/4, 1) | 461/128 | 12 | 412 | 46,301 |
| 10 | (-9/32, 1) | 231/64 | 9 | 0 | 3,161 |
| 11 | (-11/32, 1) | 467/128 | 11 | 532 | 9,973 |
| 12 | (-9/16, 1) | 513/128 | 8 | 0 | 1,161 |
| 13 | (1/4, 1) | 503/128 | 10 | 0 | 2,654 |
| 14 | (-5/16, 1) | 465/128 | 8 | 0 | 639 |
| 15 | (3/16, 1) | 489/128 | 8 | 0 | 598 |
| 16 | (-5/8, 1) | 265/64 | 7 | 25 | 929 |
| 17 | (-11/16, 1) | 137/32 | 8 | 0 | 1,007 |

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/182-refined.py 2.17 --seventeen-stages
~~~

## Four-sided list bound at electrical radius 2.17

At $kR\le217/100$ every matching rival lies inside $kr<32$ by the independent outermost-contact guard. Three support families then give the trapezoid $x<359/64$, $-x<277/64$, $-5x/16+|y|<117/32$. Each support uses the preceding guards. The trapezoid has at most three Dirichlet eigenvalues at or below one, checked on 1,314 cut cells of spacing $1/4$. A list of $L$ matching obstacles requires at least $3\lceil\log_2 L\rceil$ such modes, so $L\le2$. [Outermost-contact guard](184-far-guard.py) · [Finite-list theorem](../../finite_list_short.tex)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/182-refined.py 2.17 --first-three
~~~
