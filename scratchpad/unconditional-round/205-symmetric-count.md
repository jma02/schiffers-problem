# The third Dirichlet mode of the native-radius 2.18 polygon

For the polygon with the eighteen supporting faces and the final cut $x/8+|y|<479/128$ in the $kR=2.18$ contact certificate, the third Dirichlet eigenvalue is strictly above one. The grid at spacing $1/28$ has 22,524 cells in the upper half. Its even matrix has two negative pivots and its odd matrix has zero, each at a shift strictly beyond the required threshold. Thus a connected discrepancy chamber cannot fit in the verified enclosure. Its two real pressure quadratures and its strictly lower ground state would give three independent modes through one. [Supporting polygon and contact verifier](204-face-cones.py) · [Spectral verifier](205-symmetric-count.py)

Let $P$ be the symmetric polygon in the native-radius $2.172$ certificate with wavenumber normalized to one. Its third Dirichlet eigenvalue satisfies
\[
                    \lambda_3(P)>801/800=1.00125 .
\]
At mesh spacing $1/36$, the exact calculation uses 37,127 upper-half-plane cells. It gives at most two even eigenvalues and zero odd eigenvalues through $801/800$. In particular, the same two-mode exclusion holds at frequency one in $\sqrt{801/800}\,P$. The dilation concerns the enclosure of the rival. Increasing the allowed native radius also requires contact estimates at the new radius. [Original polygon and native contact estimates](197-radius.md)

## The reflection-plane contribution

Extend a Dirichlet trial by zero and take its means on square cells of side $h$. For oriented neighboring cells $i,j$, the cut-cell energy uses $W_{ij}(m_i-m_j)^2$, where $W_{ij}$ rounds the inverse tent integral $1/\theta_{ij}$ down to a multiple of $2^{-24}$. We retain the full rounded weight even for the smallest intersections. Polygon clipping and first moments are rational. For a spectral threshold $L$, the energy-to-mass comparison gives the discrete shift
\[
       t=\frac{Lh^2}{1-Lh^2/(9869/1000)} .
\]
Here $9869/1000<\pi^2$, so the square Poincaré inequality and min–max from the original proof apply at this shift. The polygon and the grid both reflect in $y=0$. Cell means preserve this reflection, so the comparison may be applied on each parity space individually. [Cut-cell comparison and normalization](178-cut-cells.md)

Write $A,m_y$ for the area and first vertical moment of the upper cell at the reflection plane, both in unit-cell coordinates. The two reflected cells have $\theta=2(A-m_y)$. Their means are equal for even functions and opposite for odd functions. After dividing the full energy and mass by two, the seam contributes zero to the even matrix and $2Wm_i^2$ to the odd matrix. Every other edge contributes its ordinary upper-half-plane weight, including edges to a cell with zero intersection area. Thus each matrix has one row per upper cell. Integer elimination with a verified row-sum bound certifies the two inertias. It multiplies by $2^{62}$, rounds the shift upwards, and reserves $2^{24}$ integer units per diagonal for elimination errors. [Integer inertia proof](177-fitted-grid.md)

An independent assembly on the entire plane gives the count two on 45,048 cells of side $1/28$. It clips the polygon in each grid quadrant and computes four edge contributions per cell, rounding weights down to multiples of $2^{-16}$ and using the larger shift $h^2/(1-h^2/9)$. It checks matrix symmetry entry by entry before integer elimination. This full-space calculation applies to arbitrary zero-extended chamber trials. [Full-grid verifier](205-full-count.py)

Run the following from the repository root.

~~~sh
uv run --offline --with-requirements requirements.txt python -IB scratchpad/unconditional-round/205-symmetric-count.py --mesh 36 --threshold 801/800
uv run --offline --with-requirements requirements.txt python -IB scratchpad/unconditional-round/204-face-cones.py --spectrum
uv run --offline --with-requirements requirements.txt python -IB scratchpad/unconditional-round/205-full-count.py
~~~
