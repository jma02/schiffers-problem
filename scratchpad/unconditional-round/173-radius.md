# An unrestricted rival cannot match a planar sound-soft obstacle of electrical radius at most 2.10

Let a bounded admissible planar sound-soft obstacle with connected exterior fit in a closed disk of radius \(21/(10k)\), where \(k>0\). Its complete complex far field for any prescribed traveling plane wave identifies it among all admissible sound-soft obstacles. The reference and rival may both have arbitrarily many components and one-sided \(C^{1,\mathrm{Dini}}\) walls. The size and location of the rival are unrestricted. The [combined numerical certificate](173-radius.py) proves the new endpoint using the [supporting-point curvature test](172-walls.md).

Use scaled coordinates \((x,y)\) with \(k=1\), the native disk centered at zero and incident pressure \(e^{ix}\). The supporting inequalities in order of verification are

\[
 x<\frac{11}{2},\qquad -x<\frac{35}{8},\qquad
 -\frac{5x}{16}+|y|<\frac{111}{32},\qquad
 \frac{5x}{16}+|y|<\frac{127}{32}.
\]

The first three comparisons each exclude a supporting contact in the full corresponding outer half-plane. Once these hold, any supporting contact for the fourth lies inside all four one-sided bounds already established, including both vertical reflections of the third. The verifier discards a polar box only when the full box misses that remaining search region, lies strictly inside the tested supporting bound, or passes the pressure and derivative certificate. Reflection across the incident axis proves the lower oblique bounds because the entire obstacle class is invariant under reflection. The measured field itself may be asymmetric.

At a rival supporting contact away from the native disk, the physical total vanishes on the local wall by exterior agreement. Its tangential derivative vanishes, and its second tangential derivative is a nonnegative real multiple of its outward normal derivative. The Hilbert-space trace ball of the physical outgoing coefficients excludes these three conditions jointly. The real curvature parameter can range over the whole nonnegative ray. The proof remains valid at a critical zero and when the native solid touches the enclosing circle, by the local graph argument and dilation limit, respectively. [Derivation, including the critical-zero case](172-walls.md) · [Interval implementation](172-jet-cert.py)

All four outer half-planes miss \(r<5/2\). For \(r\ge32\), the checker uses the integer interval enclosures of \(J_n(32),Y_n(32)\) for the first 17 angular orders in the scalar scattered-field estimate. Radial monotonicity and the existing all-order geometric bound control the full exterior tail. The resulting upper bound for the scattered modulus is strictly below \(0.94091\). On \(5/2\le r\le32\), order-tail estimates including the fourth angular power use anchors spaced at \(1/8\) from \(5/2\) through four, followed by 5, 6, 8, 12 and 16. These closer anchors matter near the last oblique support. [Fixed-radius Hankel enclosures](164-hankel.py) · [Geometric tails](162-trace.py)

| Tested upper normal | Last subdivision depth | Boxes on that level | Total boxes tested |
|---|---:|---:|---:|
| \((1,0)\) | 7 | 5,516 | 174,151 |
| \((-1,0)\) | 8 | 241,533 | 605,088 |
| \((-5/16,1)\) | 6 | 2,374 | 50,303 |
| \((5/16,1)\) | 8 | 47,846 | 172,087 |

Each final level had zero unresolved boxes. The exact [continuum spectral certificate](163-grid.py) covers the resulting hexagon with 15,090 square cells of side \(1/16\) and proves that it supports at most two Dirichlet eigenvalues at or below one. A distinct candidate would require a nonempty connected discrepancy region inside the hexagon, carrying two independent real pressure quadratures with Dirichlet eigenvalue one. The simple ground state strictly below them would give three eigenvalues at or below one by zero extension to the hexagon. This contradiction proves the stated identification theorem. [Discrepancy construction](../angular-obstruction.md)

From the repository root run

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/173-radius.py
```

The endpoint is sufficient. The argument requires both a certified enclosure of the rival and its independently verified spectral count. The problem for general electrical radius remains open.
