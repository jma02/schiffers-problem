# At most two matching planar obstacles through native radius 2.33/k

Fix one incident traveling plane, its wavenumber \(k>0\) and the full complex far field of a planar sound-soft obstacle. If that obstacle fits in a closed disk of radius \(2.33/k\), at most two obstacles give the specified data. The native and rival solids have connected exteriors and one-sided \(C^{1,\mathrm{Dini}}\) walls. Their component counts, and the locations and sizes of the rivals, are unrestricted. The calculation uses only the native disk prior. [Interval verifier](196-beveled-list.py)

In dimensionless coordinates with the native disk centered at zero and incidence along positive \(x\), every matching solid satisfies
\[
\begin{aligned}
 x&<61/8, &x/4+|y|&<83/16,\\
 -3x/16+|y|&<73/16, &x/8+|y|&<77/16,\\
 -3x/8+|y|&<77/16, &-x+|y|&<57/8,\\
 -3x/2+|y|&<77/8. &&
\end{aligned}
\]
First the radial curvature verifier confines all rival solids to \(r<32\). It covers the native class through \(kR=2.4048255\). On \(5/2\le r\le32\) the native trace bounds test joint pressure, tangential derivative and supporting curvature for each line. Initial axial, horizontal and oblique bounds localize the supporting points for a second sequence of oblique bounds. Three successively steeper rear lines with negative slopes \(-13/16,-1,-3/2\) control the corner. In particular the final line alone forces \(x>-77/12\). The program uses each preceding bound when proving its next line, then counts modes on the seven displayed final supports. Lower oblique bounds follow by incidence-axis reflection of the full measurement problem. [Far guard](184-far-guard.md) · [Supporting curvature and interval method](172-walls.md) · [Previous polygon](186-list-two.md)

At spacing \(1/12\), the exact weighted cut-cell calculation on these seven final supports encloses at most five Dirichlet eigenvalues through one, counting multiplicity, on 15,174 cells. At spacing \(1/16\), a second count gives the same bound on 26,790 cells. Three distinct matching obstacles would give two disjoint bounded physical chambers on a comparison-tree path. The exterior of the polygon is connected and common to all the solids, so its interior contains the witness chambers. Their two independent real quadratures and their strictly lower ground states give six trial modes by zero extension, which the count excludes. The argument leaves open whether a second match can occur. [Cut-cell proof](178-cut-cells.md) · [Witness placement](184-far-guard.md) · [Comparison tree](../../finite_list_short.tex)

Run from the repository root. The default spectral spacing is \(1/12\). Append `--mesh 16` to reproduce the finer calculation.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/196-beveled-list.py
```
