# At most two sound-soft candidates when the native enclosing radius is 2.30/k

Consider bounded planar sound-soft obstacles with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) boundary. Fix one wavenumber and one incident traveling plane. If the true obstacle is contained in a closed disk of radius \(2.30/k\), its complex far field admits at most two distinct matching obstacles. The competitors may be disconnected, with unrestricted size and location. [Verifier](186-list-two.py)

In dimensionless coordinates centered on the native disk, with incidence along the positive \(x\) axis, the radial-extremum theorem puts every matching solid strictly inside \(r=32\). The annular supporting-wall checks give
\[
  -55/8 < x < 57/8,\qquad |y|<37/8,\qquad
  -3x/8+|y|<37/8,\qquad x/4+|y|<39/8 .
\]
The first unconditional oblique bound is \(-3x/8+|y|<39/8\), and the first positive axial bound is \(x<59/8\). These give the horizontal bound, after which the verifier obtains the negative axial guard and the positive-slope bound. Intermediate guards \(-3x/16+|y|<71/16\) and \(x/8+|y|<75/16\) narrow the search for the two final tightened sides. Every oblique or horizontal lower bound follows by reflecting the physical experiment in the incidence axis. The verifier records the exact sequence of guard dependencies. [Radius-32 guard](184-far-guard.md) · [Curvature test](172-walls.md)

The exact cut-cell count on the displayed polygon, with spacing \(1/8\), gives at most five Dirichlet eigenvalues at or below one, counting multiplicity, on 6,670 cells. If there were three distinct matching obstacles, the finite-list binary-tree theorem would produce a witness with two disjoint bounded nonzero chambers. Each gives two independent real pressure eigenfunctions through one and a strictly lower ground state. The exterior of the enclosing polygon is connected and common to all the solids, so the bounded witness chambers lie inside it. Zero extension and min–max would then give at least six eigenvalues at or below one. [Cut-cell estimate](178-cut-cells.md) · [Finite-list chamber proof](../../finite_list_short.tex) · [Enclosure and tree depth](184-far-guard.md)

At \(kR\le2.27\) a shorter proof uses the three independent supports \(-21/4<x<59/8\), \(|y|<37/8\). The rectangle has width \(101/8\) and height \(37/4\). Its separated eigenvalues with labels \((4,1),(3,2),(1,3)\) all exceed one, so again at most five labels qualify. Those three physical wall checks use the real quadrature inequalities and close at refinement depths 5, 9 and 7. [Real quadrature wall test](182-real-jets.md)

Run either verifier from the repository root with NumPy available.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/186-list-two.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/186-list-two.py --rectangle
```
