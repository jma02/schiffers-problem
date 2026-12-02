# One traveling plane identifies any planar sound-soft obstacle contained in a disk of radius 17/(8k)

Fix the frequency \(k>0\) and the direction of illumination. Suppose the true bounded planar sound-soft obstacle has connected exterior, has one-sided \(C^{1,\mathrm{Dini}}\) boundary, and fits inside a closed disk of radius \(17/(8k)\). Its full complex far field for the prescribed plane wave identifies it against all admissible sound-soft rivals, including disconnected rivals of unrestricted size. The preceding certificate gave \(21/(10k)\). [Combined verifier](179-radius.py) · [Preceding enclosure](173-radius.md)

Center the native containing disk at zero and choose units and orientation so the plane is \(e^{ix}\). The supporting-point estimate and its order of application give

\[
 -\frac{71}{16}<x<\frac{89}{16},
 \qquad -\frac{5x}{16}+|y|<\frac{113}{32},
 \qquad  \frac{5x}{16}+|y|<\frac{129}{32}.
\]

Both axial facets and the negative-slope normal are verified over their whole upper half-planes. When checking the positive-slope normal, any possible contact already satisfies those three guards and the vertical reflection of the oblique one. Reflection of the entire scattering experiment across the direction of incidence gives the second oblique lower half-plane in each pair. These comparisons contain the native disk strictly.

If a rival attained an offending support, the native total pressure and its tangential derivative would vanish at that wall point. Its second tangential derivative would equal a nonnegative real multiple of its outward normal derivative. The coefficient-energy estimate excludes these simultaneous conditions, using one Hilbert-space budget for every derivative and the complete nonnegative curvature range. The scalar bound outside \(r=32\) uses the actual order-by-order Hankel values on that circle and gives scattered modulus below \(0.96187\). For \(r\le5/2\) all tested half-planes are empty. On the intermediate annulus the interval verifier obtains the following counts. The usual limiting argument from strict native enclosures preserves the result for a closed disk. [Geometric curvature condition and full jet estimate](172-walls.md) · [Profile and tail verifier](172-jet-cert.py)

| Upper normal | Last subdivision depth | Boxes on last level | Total boxes tested |
|---|---:|---:|---:|
| \((1,0)\) | 8 | 241 | 201,612 |
| \((-1,0)\) | 8 | 302,544 | 753,683 |
| \((-5/16,1)\) | 8 | 1,043 | 82,988 |
| \((5/16,1)\) | 10 | 1 | 359,108 |

Each last level has zero unresolved boxes. To prove the necessary spectral bound, let \(P\) be the displayed open hexagon, \(h=1/8\), and \(m_i\) the mean of a zero-extended \(u\in H^1_0(P)\) on square cell \(i\). For each coordinate direction \(e\), average the identity \(u(x+he)-u(x)=\int_0^h\partial_eu(x+te)\,dt\) over that cell. The length of the admissible integration interval at \(z=x+te\) is a linear triangular hat \(\ell_{i,e}(z)\) on the two adjacent cells, with maximum \(h\). Cauchy–Schwarz restricted to \(P\) gives
\[
 \sum_{i,e}\frac{|m_{i+e}-m_i|^2}{\theta_{i,e}}\le \int_P|\nabla u|^2,
 \qquad \theta_{i,e}=h^{-3}\int_P\ell_{i,e}.
\]
Indeed \(\sum_i\ell_{i,e}(z)=h\) for each \(e\). Terms with zero hat mass have zero difference. The cellwise Neumann Poincaré estimate bounds the mass lost to averaging by \(h^2\|\nabla u\|_2^2/\pi^2\). The weighted integer graph therefore bounds from above the count of Dirichlet eigenvalues of \(P\) at or below one, by the same injectivity and min–max argument as the original square grid. Clipping the hexagon against each boundary cell gives the exact area and first moments needed for the edge weights. The program rounds the reciprocal weights downward, including edges to zero means, and verifies the inertia by integer residuals. On 3,976 cells the upper count is two. An independent fitted triangular-mesh calculation gives the same count for this hexagon. [Weighted square-grid checker](178-cut-cells.py) · [Independent triangular-mesh checker](177-fitted-grid.py)

An unequal rival inside \(P\) would give a bounded connected discrepancy chamber carrying two independent real Dirichlet pressure quadratures at eigenvalue one. Its simple ground state lies strictly below one. Extending these three trial functions by zero would put at least three eigenvalues of \(P\) at or below one. The certified count excludes such a rival. The given sufficient radius leaves the arbitrary-radius problem open. [Discrepancy chamber and independence](../angular-obstruction.md)

Run from the repository root with

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/179-radius.py
```
