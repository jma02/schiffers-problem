# One-plane identification through the electrical radius 2.15 from the two real energies

Fix a frequency and one incident traveling plane wave. A planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls is determined by its full complex far field if it fits inside a closed disk of radius \(43/(20k)\). The rival may have arbitrary size, position and number of components within the same class. The proof below uses the real and imaginary parts of the same physical experiment. [Combined verifier](182-radius.py) · [Trace energies and optical identity](180-quadrature-budget.md)

## Testing an entire interval of curvatures

Scale to \(k=1\), place the enclosing disk at the origin, and take incidence along the first axis. At an accessible supporting contact let \(v\) be the outward normal and \(\tau=(v_y,-v_x)\). For some \(\rho\in[0,1]\) all three complex observations
\[
             U,\qquad U_\tau,\qquad (1-\rho)U_{\tau\tau}-\rho U_v
\]
must vanish. This follows by differentiating a local analytic zero graph of a regular real quadrature or by expanding along the tangent graph when both quadratures are critical. Dividing the observations by the common phase \(e^{ir}\) preserves these zeros. [Supporting-contact lemma](172-walls.md)

For a positive row of the weighted real energy in \(4\) of the trace note, write \(M_j\) for the positive matrix in mode \(j\), \(c_j=-M_j^{-1}L_j/2\) for its center in the coordinates \(e^{i\phi}b_j\), and \(B=\sum_j L_j^t M_j^{-1}L_j/4\). The physical coefficient vector belongs to the real ellipsoid of squared radius \(B\). For three complex weights take the real part of their linear combination of the rephased observations. Write \(m(\rho)\) for this real reading at the center, and \(A(\rho)\) for its real row on deviations. Its value throughout the ellipsoid is at least
\[
        m(\rho)-\sqrt B\,\|A(\rho)M^{-1/2}\|_2.
\]
Both \(m\) and \(A\) are affine in \(\rho\) for a fixed choice of weights. The lower bound is concave. Strict positivity at the two ends of a closed curvature interval therefore excludes the whole interval. The verifier can use a different row and different weights on each interval and polar box. The approximate linear solves only choose the weights. Outward-rounded arithmetic checks both endpoints over each full polar box, including all angular orders. [Interval implementation](182-real-jets.py) · [Multiplier choices](182-weights.json)

In the real angular basis the weights of orders \(n=0,1,\ldots\) are \(w_0=1\) and \(w_n=2\) for \(n>0\). Let \(a_n=(M_n)_{11}\), \(g_n=\eta/a_n\), \(z_n=(M_n^{-1})_{22}\). For either of the even or odd complex radial symbols \(F\) of a combined reading, put \(Z=F e^{-i\phi}\). The contribution to its squared dual norm is
\[
   w_n\left[\frac{(\Re Z)^2}{a_n}
                  +z_n(\Im Z-g_n\Re Z)^2\right].
\]
Indeed its real row in the rotated coordinates is \((\Re Z,-\Im Z)\), and the square completion uses \((M_n^{-1})_{11}-(M_n^{-1})_{12}^2/z_n=1/a_n\). Orthogonality of the sine/cosine rotation gives the sum of the even and odd contributions. In the mean, only the cosine coefficient is driven, and the corresponding factor is \(F_{\rm even}\cos n\theta-F_{\rm odd}\sin n\theta\). [Real-basis normalization](180-quadrature-budget.md)

For \(n>16\), \(s_n=Y_n(a)/J_n(a)<0\). The verifier checks positivity of the finite \(J_n\) enclosures and \(Y_{16}<\min(0,Y_{15})\). The three-term recurrence propagates negativity of \(Y_n\), and the decreasing alternating series for \(J_n\) gives positivity at these orders. Every used multiplier satisfies \(0\le\eta<1,\lambda\ge1\), so the minimum eigenvalue obeys
\[
 \lambda-s_n-\eta\sqrt{s_n^2+1}\ \ge\ (1-\eta)(\lambda-s_n).
\]
Together with \(|L_n|\le(\lambda+1+\eta)|a_j^{\rm inc}|\), this bounds the omitted contributions to the center, budget and squared dual norm by the existing scalar tails multiplied respectively by \((\lambda+1+\eta)/(2(1-\eta))\), \((\lambda+1+\eta)^2/(4(1-\eta))\) and \(1/(1-\eta)\). The center and variance retain the growth factors for the combined jet, up to angular powers two and four. [Scalar tails](162-trace.py) · [Hessian and fourth moment bounds](172-jet-cert.py)

A second interval test adds twice the real contact functional to the quadratic inequality before completing the square. Let $p$ be the incident contribution to the functional and $A_j$ its real coefficient row in the rotated phase coordinates. A necessary condition at a contact is
\[
  2p-\sum_j (L_j/2+A_j^{t})^{t} M_j^{-1}(L_j/2+A_j^{t})\le0 .
\]
The left side is the infimum of the energy plus twice the functional over all coefficients. At a hypothetical contact the functional vanishes, and the physical energy is nonpositive. For fixed weights, the left side is concave in $\rho$. Its two endpoint lower bounds therefore suffice again. Grouping $L_0/2+A_0^t$ before applying $M_0^{-1}$ preserves cancellation when a positive monopole matrix is close to singular. For omitted orders the triangle inequality gives the same scalar variance-tail, mixed center-tail and budget-tail bounds displayed above.

## Support polygon and spectral index

For \(kR=43/20\) the scattered amplitude is less than \(98250/100000\) at \(kr\ge32\). The displayed supporting half-planes lie strictly beyond the radius \(5/2\). Between those radii the following complete polar subdivisions exclude every contact beyond each boundary. The axial bounds use no guards. Each negative slope uses both axial bounds. Each positive slope uses both axial bounds and the two reflections of the slope \(-5/16\). Reflection across the incidence axis gives the lower half-plane for every oblique normal. Boundary contact of the native obstacle with its enclosing circle follows by dilation and exterior-field continuity, as in the preceding certificates. [Native enclosure argument](179-radius.md)

| Normal \(v\) | Bound on \(v\cdot x\) | Last depth | Boxes at last depth | Total boxes |
|---|---:|---:|---:|---:|
| \((1,0)\) | \(43/8\) | 7 | 21,494 | 132,703 |
| \((-1,0)\) | \(69/16\) | 7 | 3,169 | 69,863 |
| \((-5/16,1)\) | \(115/32\) | 8 | 2,949 | 58,880 |
| \((-3/8,1)\) | \(117/32\) | 9 | 195 | 51,257 |
| \((3/16,1)\) | \(247/64\) | 8 | 7,199 | 56,536 |
| \((5/16,1)\) | \(257/64\) | 11 | 5 | 172,166 |

The resulting polygon has at most two Dirichlet eigenvalues at or below one, certified on 8,580 cut cells at spacing \(1/12\). A distinct matching rival would give a bounded connected discrepancy inside this polygon with two independent real eigenfunctions at eigenvalue one. Its simple ground state would lie strictly lower. Their zero extensions and that of the ground state would span a three-dimensional subspace on which every Rayleigh quotient is at most one, contradicting the certified index. The five-family polygon obtained by dropping the \(3/16\) slopes also has index at most two, checked independently on 15,130 cells of spacing \(1/16\). [Weighted spectral estimate](178-cut-cells.md) · [Discrepancy argument](179-radius.md)

Run the combined certificate from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/182-radius.py
~~~
