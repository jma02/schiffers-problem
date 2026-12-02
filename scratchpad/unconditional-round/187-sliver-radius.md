# One prescribed plane wave identifies a planar obstacle through $kR=2.17$

Let a bounded planar sound-soft obstacle with connected exterior and one-sided $C^{1,\mathrm{Dini}}$ boundary fit in a closed disk of radius $217/(100k)$. Its full complex far field for one prescribed traveling plane wave at wavenumber $k>0$ identifies it among all obstacles in this class. The disk hypothesis applies to the native obstacle alone. The competing obstacle may have arbitrary size, position and number of components. [Computational certificate](187-sliver-radius.py) · [Discrepancy construction](../angular-obstruction.md)

## Support inequalities

Normalize $k=1$, center the disk at zero and take $e^{ix_1}$ as incident wave. If a matching rival meets or extends beyond $v\cdot X=b$, select a point maximizing $v\cdot X$ on its closure. Each proposed line in the table lies beyond the disk of radius $5/2$. The open half-plane beyond the supporting line lies in the unbounded common exterior. The native analytic total field $U$ therefore agrees with the rival's field on the exterior side of its wall near the contact. For a unit outward normal $n$ and a unit tangent $t$, the contact satisfies $U=U_t=0$ and $U_{tt}=sU_n$ with $s\ge0$. At a zero of the gradient the second tangential derivative vanishes. [Supporting-point argument](172-walls.md)

The farthest-point argument excludes rival walls at $|X|\ge32$ uniformly up to $kR=23/10$. Its forward and backward lower margins round to $0.035197$ and $0.383114$. On $5/2\le |X|\le32$, the verifier bounds the real and imaginary field readings and their derivatives over closed polar boxes using the native disk energy. Each row below proves $v\cdot X<b$ for the entire rival using every preceding row as a strict guard. Reflection of the experiment across the incidence axis proves the corresponding lower row for $v_2=1$. The repeated normal at step 13 tightens step 2. [Far guard](184-far-guard.md) · [Real trace energy](180-quadrature-budget.md) · [Interval test](182-real-jets.md)

| Step | Normal $v$ | Upper bound $b$ | Last depth | Boxes at last depth | Total boxes |
|---:|:---|---:|---:|---:|---:|
| 0 | (1, 0) | 359/64 | 10 | 10,158 | 253,621 |
| 1 | (-1, 0) | 277/64 | 9 | 2,134 | 91,972 |
| 2 | (-5/16, 1) | 117/32 | 12 | 1,422 | 328,840 |
| 3 | (5/16, 1) | 131/32 | 10 | 1,095 | 157,929 |
| 4 | (-3/8, 1) | 237/64 | 11 | 536 | 11,157 |
| 5 | (-1/2, 1) | 249/64 | 10 | 164 | 3,547 |
| 6 | (3/16, 1) | 245/64 | 11 | 208 | 14,229 |
| 7 | (3/32, 1) | 473/128 | 9 | 19 | 1,821 |
| 8 | (-1/4, 1) | 461/128 | 12 | 412 | 46,301 |
| 9 | (-9/32, 1) | 231/64 | 9 | 0 | 3,161 |
| 10 | (-11/32, 1) | 467/128 | 11 | 532 | 9,973 |
| 11 | (-9/16, 1) | 513/128 | 8 | 0 | 1,161 |
| 12 | (1/4, 1) | 505/128 | 9 | 0 | 1,406 |
| 13 | (-5/16, 1) | 465/128 | 8 | 0 | 639 |
| 14 | (-5/8, 1) | 265/64 | 7 | 25 | 929 |
| 15 | (-11/16, 1) | 137/32 | 8 | 0 | 1,007 |
| 16 | (-3/4, 1) | 567/128 | 8 | 0 | 1,084 |
| 17 | (-1, 1) | 657/128 | 9 | 4 | 2,197 |
| 18 | (-1/16, 1) | 229/64 | 8 | 251 | 1,367 |

Step 6 uses square completion after adding the contact functional to the energy. Steps 3, 12 and 18 use the adaptive choice of phase multipliers. The remaining steps use the expanded set of multipliers. Every step terminates with zero unresolved boxes. A zero in the penultimate column means that the support geometry excludes every child box at the indicated depth. [Implementation and coefficient bounds](182-real-jets.py)

## Dirichlet count and identification

Intersect the certified half-planes to obtain an open polygon $P$ containing both obstacles. At mesh spacing $1/13$, the weighted Dirichlet count uses 9,894 cut cells and gives at most two eigenvalues of $P$ at or below one. It integrates cut-cell moments exactly and verifies the inertia of the shifted matrix with a rigorous residual bound. If the two obstacles differed, a bounded discrepancy chamber in $P$ would support two independent real eigenfunctions at one, coming from the real and imaginary total field of the obstacle whose exterior contains that chamber. The simple ground state on the connected chamber would give a third independent trial function with Rayleigh quotient below one. Their zero extensions contradict the verified count on $P$. [Cut-cell argument](179-radius.md) · [Spectral verifier](178-cut-cells.py) · [Chamber eigenfunctions](../angular-obstruction.md)

Run from the repository root. The optional `--row i` replays one numbered annular test with its preceding guards.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --with-requirements requirements.txt python -IB scratchpad/unconditional-round/187-sliver-radius.py
```
