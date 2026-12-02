# One prescribed plane identifies every planar obstacle of enclosing radius at most 2.13/k

Let \(k>0\) and prescribe any incident traveling plane wave. If a bounded planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls is contained in a closed disk of radius \(213/(100k)\), its full complex far field identifies it among all obstacles of the same class. The size, position and number of components of the rival are unrestricted. The sufficient radius increases from \(17/(8k)\) to \(2.13/k\). [Standalone verifier](181-radius.py) · [Previous radius and spectral proof](179-radius.md)

## Supporting contacts at the larger radius

Scale to \(k=1\), translate the native disk to the origin, and rotate the incident direction to \(e_1\). If the rival reaches a supporting half-plane disjoint from the entire native disk, its furthest wall point in the outward direction \(v\) is accessible from infinity through the common exterior. There the native analytic field \(U\) vanishes along the local rival wall. With \(\tau=(v_y,-v_x)\) its necessary contact conditions are
\[
          U=U_\tau=0,\qquad U_{\tau\tau}=s U_v,\qquad  s\ge0.
\]
A regular real pressure quadrature gives an analytic wall graph with a local maximum in the outward coordinate. Twice differentiating the zero trace gives the displayed sign. If both gradients vanish, the second-order expansion on the tangent graph gives \(U_{\tau\tau}=0\). These arguments apply even when the rival has several components. [Contact and curvature proof](172-walls.md)

The trace estimates use the filled-disk comparison at \(a=213/100\). This radius is below the first Dirichlet disk resonance, as follows from the positivity of \(J_0\) through \(12/5\) proved in the earlier verifier. The infinite angular-order tail and the rational outward Hankel enclosure give \(|U-e^{ix_1}|<96572/100000\) for \(r\ge32\). For \(r\le5/2\) no point can reach the tested half-planes. Between those radii the verifier uses both vanishing readings and the full nonnegative curvature range in a common Fourier coefficient ball. Each closed polar box passes either the first-derivative test or the joint second-derivative test. Uniformity on strictly contained obstacles extends to contact with the native enclosing circle by dilation and continuity of the exterior field derivatives. [Interval jet verification](172-jet-cert.py) · [Trace and tail estimates](162-trace.py)

The table gives the exact edge thresholds in \(v\cdot X<b\). The first three rows are proved independently. For the last row, the search discards boxes already excluded by the first three bounds and the reflection of the third. Reflecting the entire experiment across the incidence axis proves the lower oblique bounds as well. All four final levels have zero unresolved boxes.

| Normal \(v\) | Edge \(b\) | Last depth | Boxes at last depth | Total boxes |
|---|---:|---:|---:|---:|
| \((1,0)\) | \(89/16\) | 11 | 410 | 225,257 |
| \((-1,0)\) | \(71/16\) | 8 | 360,936 | 818,815 |
| \((-5/16,1)\) | \(113/32\) | 10 | 21,153 | 295,759 |
| \((5/16,1)\) | \(129/32\) | 11 | 86,368 | 1,396,255 |

## The spectrum of the enclosing hexagon

Both candidates are now strictly inside
\[
    -71/16<x_1<89/16,\qquad
    -5x_1/16+|x_2|<113/32,\qquad 5x_1/16+|x_2|<129/32.
\]
The weighted square-grid check at spacing \(1/8\) gives at most two Dirichlet eigenvalues at or below one on 3,976 cut cells. The independent boundary-fitted calculation gives the same upper count on 8,664 triangles with 12,882 interior edges. A distinct matching rival would force a bounded connected discrepancy inside this hexagon. The discrepancy carries two independent real pressure quadratures at eigenvalue one and its simple ground state lies strictly below one. Zero extension would therefore force at least three eigenvalues at or below one in the hexagon. [Weighted grid proof](179-radius.md) · [Fitted triangle proof](177-fitted-grid.md)

The next tested radius \(2.15\) still has unresolved supporting-contact conditions. There is also a limitation beyond numerical resolution. The filled-disk energy comparison here uses \(kR<j_{0,1}\), the first zero of \(J_0\), between 2.4048 and 2.4049. At this zero the disk has a Dirichlet mode at the incident frequency; above it the energy has a negative direction. Continuing to sharpen the hexagon alone therefore cannot give a proof at arbitrary radius. [Two-contact test at 2.15](175-paired-contacts.md) · [Exterior estimate past the first resonance](166-first-mode.md)

Run the full supporting-contact and weighted spectrum checks from the repository root with

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/181-radius.py
~~~

The independent fitted-mesh spectrum check uses only the Python standard library.

~~~sh
python3 -IB scratchpad/unconditional-round/177-fitted-grid.py
~~~
