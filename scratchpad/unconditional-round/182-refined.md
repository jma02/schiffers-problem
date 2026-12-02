# Ordered real-energy bounds beyond electrical radius 2.15

The prescribed traveling plane wave identifies every admissible planar sound-soft obstacle that fits in a closed disk of radius $54/(25k)$, against all admissible rivals. The true and competing obstacles have connected exterior and one-sided $C^{1,\mathrm{Dini}}$ walls. The number and size of the rival components are unrestricted. [Combined replay](182-refined.py) · [Real energy and support-curvature proof](182-real-jets.md)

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
