# One measured coefficient gives uniqueness up to the first disk resonance

Let the native planar sound-soft obstacle lie in a closed disk of electrical radius \(a=kR\). Take its center as the expansion origin, rotate the prescribed traveling plane into the positive horizontal direction, and remove its constant phase at the origin. Denote by \(b_0\) the complex coefficient of \(H_0^{(1)}(kr)\) in the scattered field. It is determined by the measured complex far field. Under the connected-exterior and one-sided \(C^{1,\mathrm{Dini}}\) hypotheses, **every rival giving that same far field equals the native obstacle** if
\[
  0<a<j_{0,1},\qquad |b_0|\le 1/32,\qquad
  \max\{Y_0(a)/J_0(a),0\}\,|b_0|^2\le 1/16 .
\]
At \(a=j_{0,1}\) the conclusion holds when \(b_0=0\). The radius and number of components of the rival are unrestricted. The condition uses one coefficient to certify uniqueness from the entire measured far field.

For example, the centered disk at \(a=12/5\) has \(b_0=-J_0(a)/H_0^{(1)}(a)\). The verifier gives \(|b_0|<0.004913\) and \((Y_0/J_0)|b_0|^2<0.004913\). Both inequalities have strict margin. For centered disks as \(a\uparrow j_{0,1}\), the two quantities tend to zero. The condition also permits arbitrary native shapes with data in the specified coefficient disk. [Interval verifier](209-monopole.py)

## Controlling the same monopole in every wall reading

Normalize \(k=1\). Use the real angular basis and the two phase inequalities with optical flux. For \(z=(x,y)=(\Re(e^{i\phi}b),\Im(e^{i\phi}b))\) in order \(n\), its quadratic matrix and linear coefficient are
\[
 M(s)=\begin{pmatrix}\lambda-(1+\eta)s&-\eta\\-\eta&\lambda-(1-\eta)s\end{pmatrix},\qquad
 L=\binom{\lambda A-(1+\eta)I}{\lambda I+(1-\eta)A},
 \quad s=Y_n(a)/J_n(a).
\]
Here \(A+iI\) is the incident coefficient multiplied by \(e^{i\phi}\). The cosine incident coefficients are \(i^n\), the sine incident coefficients are zero, and the weights are \(w_0=1\), \(w_n=2\) otherwise. The physical sum of \(w_n(z^tM(s)z+L^tz)\) over this basis is at most zero. [Native phase energies and optical identity](180-quadrature-budget.md)

Put \(b=481/200=2.405\) and set \(s_n^*=Y_n(b)/J_n(b)\) for \(n\ge1\). These dominate the physical positive-order ratios for every \(a\le j_{0,1}\). Indeed \(J_n(t)>0\) for \(0<t\le b, n\ge1\) by the first two alternating series terms, and the Wronskian gives \((Y_n/J_n)'=2/(\pi tJ_n^2)>0\). The rational bounds give \(J_0(b)<0\), and \(J_0'=-J_1<0\) on this interval. Set \(s_0^*=0\). Making this replacement in the physical energies increases their sum by at most \((1+\eta)/16\), from the monopole alone. Add \(128(|b_0|^2-1/32^2)\le0\). Thus the sum with the substituted \(M(s_n^*)\) and the additional monopole matrix \(128I\) is bounded above by
\[
                     (1+\eta)/16+128/32^2 .
\]
The same coefficient constraint applies at all supporting positions. Every finite matrix in this estimate is verified positive for the multipliers used. Completing its squares gives the explicit energy ellipsoids in the driver. This comparison uses only the nonresonant positive-order ratios at \(b\).

For \(a=j_{0,1}\) and \(b_0=0\), apply the energy comparison first on a circle of radius \(t\in(a,b)\). For each real phase let \(u\) be the native field extended by zero into the material and \(v_t\) the regular Helmholtz solution with its measured trace on this circle. Green's identity and the first Dirichlet eigenvalue \(a^2/t^2\) give
\[
 \mathcal E_t(u)-\mathcal E_t(v_t)=\mathcal E_t(u-v_t)
 \ge -(1-a^2/t^2)\|u-v_t\|_{L^2(B_t)}^2 .
\]
The norm on the right stays bounded as \(t\downarrow a\). The zeroth mode of \(v_t\) is the regular incident mode because \(b_0=0\). In every positive order, for \(0\le r\le t\) the radial lift factor satisfies
\[
 |J_n(r)/J_n(t)|\le (r/t)^n/(1-b^2/8).
\]
The native traces on these circles have uniformly bounded angular \(L^2\) norm by local \(H^1\) regularity of the zero extension and the radial one-dimensional Sobolev inequality. Parseval then bounds the positive-order lift. The Wronskian identity consequently gives the original phase inequalities up to an error tending to zero. Their monopole energy contribution vanishes. Replacing each positive-order ratio by its larger value at \(b\) lowers the left side, so sending \(t\downarrow a\) proves the required fixed inequalities also at resonance, including disk contact.

## The verified rectangle

The resulting common field satisfies \(|U-e^{ix}|<0.857\) on \(r\ge32\). No matching wall can have its furthest point there. Inside this guard consider a point of the rival maximizing the gauge of the rectangle
\[
                 -33/8<x<41/8,\qquad |y|<53/16 .
\]
If the rival left the rectangle, an active face would separate the native disk from its outer half-plane. At this exposed contact the native field satisfies the zero pressure, tangent derivative and nonnegative supporting curvature conditions. The verifier bounds the entire cone of positions for each active face, including ties and every nonnegative curvature. Reflection in the horizontal axis preserves the incident plane and the two monopole bounds. [Contact and gauge argument](204-face-cones.md) · [Interval wall readings](182-real-jets.md)

| Face | Polar boxes checked | Maximum depth |
|---|---:|---:|
| Right | 20,567 | 5 |
| Left | 14,857 | 4 |
| Upper, covering its reflection | 16,580 | 5 |

All 52,004 boxes closed. The rectangle has width \(37/4\) and height \(53/8\). Its eigenvalues for indices \((3,1)\) and \((1,2)\) exceed \(1.2630\) and \(1.0148\), respectively. Only \((1,1)\) and \((2,1)\) can occur at or below one. A distinct candidate would produce a bounded discrepancy inside this rectangle with two independent real pressure eigenfunctions at one and a ground state strictly below one. Their zero extensions contradict this count. [Discrepancy and min–max](197-radius.md)

## Fourier orders above sixteen

Write \(N=16\) and \(H_m=H_m^{(1)}\). For \(m\ge N\), the positive-order inverse scalar weights are bounded by
\[
  1/(\lambda-s_m^*)\le q_m=
       (b/2)^m/(m!\,|Y_m(b)|).
\]
The verifier checks the initial negative, increasing-magnitude \(Y\) orders. Put \(c_b=\min(1,(2(N-1)/b-1)^{-1})\). The recurrence propagates \(|Y_{m-1}(b)/Y_m(b)|\le c_b\) from the checked initial ratio. At any anchor \(r_*\ge5/2\) use the earlier Nicholson and recurrence bound \(c_*=\operatorname{ratio\_previous}(N,r_*)\). Consecutive values of \(q_m|H_m(r_*)|^j\) for \(j=0,1,2\) have ratio at most
\[
 z_j=\frac{b^2 N^{j-2}}{4(1-bc_b/(2N))}
           \left(2/r_*+c_*/N\right)^j <1 .
\]
This follows by combining \((b/2)/(m+1)\), \((2m/b-c_b)^{-1}\) and \((2m/r_*+c_*)^j\), then bounding each residual inverse power of \(m\) by its value at \(N\). Radial monotonicity permits the same upper sums at every \(r\ge r_*\). The driver sums \(z_j^\ell(1+(N+\ell)/r_*)^p\) for every required \(p\le4\). First-derivative-only readings use \(p\le2\). These bounds use positive angular orders even though the rational comparison radius lies beyond the zero of \(J_0\). [Hankel growth and derivative weights](162-trace.py)

Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/209-monopole.py
```
