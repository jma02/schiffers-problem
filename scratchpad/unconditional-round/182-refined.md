# Ordered real-energy bounds beyond electrical radius 2.15

The prescribed traveling plane wave identifies every admissible planar sound-soft obstacle that fits in a closed disk of radius $433/(200k)$, against all admissible rivals. The true and competing obstacles have connected exterior and one-sided $C^{1,\mathrm{Dini}}$ walls. The number and size of the rival components are unrestricted. [Combined replay](182-refined.py) · [Real energy and support-curvature proof](182-real-jets.md)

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

The same uniqueness conclusion holds for $kR\le 433/200$. The scalar far bound is $99692/100000$ for $r\ge32$. The front cap is now $x<11/2$. For each subsequent support test, cover this range by the two overlapping conditions $x<689/128$ and $x>43/8$. The latter condition is checked together with $x<11/2$ and all preceding bounds. Their overlap ensures that the seams are included. The outward front bound uses the same real ellipsoid and a higher limit on curvature subdivision. Its additional multipliers shift the optical parameter to retain its distance from the lowest-order positivity threshold as the disk grows. Each selected row is checked for positivity independently.

Each verification entry gives the last depth, number of boxes at the last depth, and total number of tested boxes. Zero boxes at depth zero mean that the previous guards already exclude the full search region. The polygon has at most two Dirichlet eigenvalues at or below one on 15,114 cut cells of spacing $1/16$.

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

Run the combined 2.165 certificate from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/182-refined.py 2.165
~~~
