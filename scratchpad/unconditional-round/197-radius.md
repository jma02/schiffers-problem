# One-wave native disk identification through 2.172

If a planar sound-soft obstacle with connected exterior and one-sided $C^{1,\mathrm{Dini}}$ walls fits in a closed disk of radius $543/(250k)$, its complex far field for one prescribed traveling plane wave at wavenumber $k>0$ identifies it among all obstacles in this class. A rival can have arbitrary size, location and number of components. The native electrical radius is evaluated at the exact rational $543/250=2.172$. [Reproduce the bound](197-radius.py)

## The revised supporting polygon

Normalize the wavenumber to one, place the disk center at the origin and use the incident plane $e^{ix}$. Each row establishes $v\cdot X<b$ for the entire rival, together with its reflected inequality when the second component of $v$ is nonzero. The farthest-point check first excludes rival material outside $r<32$ uniformly through native radius $2.30$. All annular support checks in this table use the squared real-energy test and terminate with zero unresolved boxes. Rows 0 through 18 use every preceding support. Row 19 tightens the forward axial bound using only rows 0 through 3. Rows 20 and 21 again use every preceding support. [Uniform farthest-point guard](184-far-guard.md) · [Quadratic interval test](182-real-jets.md)

| Row | Normal $v$ | Edge $b$ | Last depth | Last boxes | Total boxes |
|---:|:---|---:|---:|---:|---:|
| 0 | (1, 0) | 359/64 | 7 | 15,374 | 177,843 |
| 1 | (-1, 0) | 277/64 | 9 | 783 | 109,475 |
| 2 | (-5/16, 1) | 117/32 | 12 | 8,134 | 273,526 |
| 3 | (5/16, 1) | 131/32 | 12 | 80 | 316,407 |
| 4 | (-3/8, 1) | 475/128 | 8 | 75 | 2,036 |
| 5 | (-1/2, 1) | 499/128 | 8 | 1 | 1,820 |
| 6 | (3/16, 1) | 123/32 | 9 | 2 | 2,178 |
| 7 | (3/32, 1) | 475/128 | 8 | 4 | 1,437 |
| 8 | (-1/4, 1) | 461/128 | 11 | 374 | 26,959 |
| 9 | (-9/32, 1) | 231/64 | 11 | 25 | 4,044 |
| 10 | (-11/32, 1) | 117/32 | 9 | 5 | 1,701 |
| 11 | (-9/16, 1) | 513/128 | 8 | 31 | 1,520 |
| 12 | (1/4, 1) | 505/128 | 10 | 0 | 2,307 |
| 13 | (-5/16, 1) | 465/128 | 8 | 0 | 816 |
| 14 | (-5/8, 1) | 265/64 | 6 | 42 | 829 |
| 15 | (-11/16, 1) | 137/32 | 7 | 0 | 773 |
| 16 | (-3/4, 1) | 567/128 | 8 | 0 | 805 |
| 17 | (-1, 1) | 657/128 | 8 | 13 | 1,177 |
| 18 | (-1/16, 1) | 459/128 | 9 | 39 | 2,332 |
| 19 | (1, 0) | 11/2 | 8 | 2,675 | 30,014 |
| 20 | (-5/32, 1) | 229/64 | 6 | 23 | 491 |
| 21 | (0, 1) | 463/128 | 9 | 0 | 1,273 |

The 22 successful row runs used exactly the ordered reflected guard lists passed by the public driver. In particular, row 19 used six half-planes from the first four rows, and rows 20 and 21 used the new $x<11/2$ inequality.

At mesh spacing $1/28$ the standard weighted cut-cell count gives at most two Dirichlet eigenvalues at or below one on 45,034 cells. Both solids lie in the polygon. Any connected bounded discrepancy would supply its simple ground state below one and its two independent real pressure quadratures at one, contrary to the verified count. [Cut-cell proof](179-radius.md) · [Supporting-point and discrepancy argument](187-sliver-radius.md)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --with-requirements requirements.txt python -IB scratchpad/unconditional-round/197-radius.py
```

## Intermediate endpoint 2.1701

If a planar sound-soft obstacle with connected exterior and one-sided $C^{1,\mathrm{Dini}}$ walls fits in a closed disk of radius $2.1701/k$, its complex far field for one prescribed traveling plane wave at wavenumber $k>0$ identifies it among all obstacles in this class. The rival can lie anywhere and have any size or number of components. The row tests below use the exact native radius $21701/10000$, the 19 supporting inequalities and their order in the earlier certificate. [Supporting normals and thresholds](187-sliver-radius.md) · [Updated driver](197-radius.py)

The outermost-contact check excludes rival material at $kr\ge32$ uniformly through native radius $2.30/k$. Each row uses every earlier inequality for the whole rival and also the lower reflected inequality for every oblique row. The native quadrature bounds and their high Fourier tails are reevaluated at $21701/10000$. All non-geometric exclusions on the closed annular interval pass. The terminal polar subdivision depths and box counts are as follows. [Forced outermost-contact estimate](184-far-guard.md) · [Interval bounds](182-real-jets.md)

| Row | Last depth | Last boxes | Total boxes |
|---:|---:|---:|---:|
| 0 | 10 | 12,068 | 257,676 |
| 1 | 9 | 2,574 | 92,494 |
| 2 | 13 | 12 | 436,455 |
| 3 | 10 | 1,281 | 159,307 |
| 4 | 12 | 111 | 23,506 |
| 5 | 11 | 140 | 5,471 |
| 6 | 11 | 6,120 | 23,478 |
| 7 | 9 | 21 | 1,139 |
| 8 | 12 | 6,345 | 90,767 |
| 9 | 9 | 625 | 4,671 |
| 10 | 12 | 450 | 20,842 |
| 11 | 8 | 49 | 1,148 |
| 12 | 9 | 0 | 1,410 |
| 13 | 8 | 0 | 639 |
| 14 | 7 | 66 | 868 |
| 15 | 8 | 10 | 1,011 |
| 16 | 8 | 68 | 1,199 |
| 17 | 9 | 188 | 3,314 |
| 18 | 9 | 222 | 1,433 |

The enclosed polygon has at most two Dirichlet eigenvalues at or below one on 9,894 cut cells at mesh spacing $1/13$. A connected bounded discrepancy would have a simple ground state below one and the two independent native pressure quadratures at one. Its zero extension would contradict this count. [Spectral and discrepancy argument](187-sliver-radius.md)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --with-requirements requirements.txt python -IB scratchpad/unconditional-round/197-radius.py 2.1701
```
