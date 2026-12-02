# A common wave excludes opposing axial supports in a strip

Scale the wavenumber to one, center the native disk at the origin, and prescribe the incident plane \(e^{ix}\). Consider a left contact \((-h_L,y_L)\) with outward normal \((-1,0)\) and a right contact \((h_R,y_R)\) with outward normal \((1,0)\). Both are assumed accessible from the common exterior, with the planar sound-soft and one-sided wall hypotheses of the [support equations](172-walls.md). The conclusions also hold when the two normals are independently tilted by at most \(1/1024\) radian from these directions, with \(h_L,h_R\) still denoting the point abscissas in absolute value. The two ordinates and the two nonnegative wall curvatures can vary independently.

* At native radius \(a\le2.36\), such contacts at equal heights \(h_L=h_R=h\ge39/8\) are incompatible when \(|y_L|,|y_R|\le59/1000\). For \(h\ge5\), the ordinate bound increases to \(3/50\). The [outer support at 2.36](214-list-two.md) gives \(h\le231/32\).
* At native radius \(a\le2.27\), such contacts with \(h_L+h_R>631/64\) are incompatible throughout the strip \(|y_L|,|y_R|\le1/32\). This covers the balanced pair of axial faces of the [translated polygon](215-balanced-contacts.md), whose width is \(W=631/64\). Its certified outer supports give \(h_L\le21/4\) and \(h_R\le57/8\). If these two axial slopes balance the minimal dilation, then \(h_L+h_R>W\). Indeed the sum of the two opposite support heights is translation invariant. The native disk cannot supply either active face in this case, since \(W-57/8>2.28\) and \(W-21/4>2.28\).

## A joint four-reading dual bound

Use the outgoing expansion with positive-order terms \(2H_n^{(1)}(r)(b_{n,c}\cos n\theta+b_{n,s}\sin n\theta)\) and monopole \(b_0H_0^{(1)}\). Fix the *same* coefficients for both contacts. The scalar native trace inequality (the sum over two real quadratures) plus \(\lambda\) times the optical identity gives
\[
 \sum_{n,j}w_n\big[t_n|b_{n,j}|^2+2\Re(\ell_{n,j}b_{n,j})\big]\le0,
 \qquad t_n=\lambda-Y_n(a)/J_n(a),\quad
 \ell_{n,c}=(\lambda-i)(-i)^n/2,\quad\ell_{n,s}=0,
\]
where \(w_0=1, w_n=2\) for positive orders. The negative imaginary sign follows from \(\Im(\bar a_j b_j)\) in the trace inequality for the traveling incident wave. All selected multipliers have positive \(t_n\), including the monopole. [Native identities](180-quadrature-budget.md)

For each side \(j=L,R\), use \(U_j=0\) and \((1-\rho_j)U_{yy,j}-\rho_j U_{v_j,j}=0\), with \(0\le\rho_j\le1\). For finite curvature \(s_j\), \(\rho_j=s_j/(1+s_j)\). Degenerate contacts are included by the compactified [wall lemma](172-walls.md). Write \(p,C_n,S_n\) for the four incident readings and the four cosine and sine harmonic readings, respectively, factoring out \(w_n\). For any complex vector \(v\) of length four, add twice the real pairing of the vanishing readings with \(v\) and complete all outgoing squares. A necessary condition for the pair is
\[
 2\Re(v^*p)-\sum_{n\ge0}\frac{w_n}{t_n}
       \left(\left|\ell_{n,c}+v^* C_n\right|^2+\left|v^* S_n\right|^2\right)\le0 .
\]
Here \(S_0=0\). The cosine readings from both walls are added as complex numbers *before* taking the modulus. The incident column is \((e^{ix},0,i\,\mathrm{sign}(x)e^{ix})\) on the three primitive readings \((U,U_{yy},U_v)\). It enters the linear term with its prescribed complex value. The native disk of the stated radius can enclose every smaller one. Contacts in the computed ranges have positive clearance from it, so the usual limiting argument includes a closed native enclosure. [Boundary limiting argument](172-walls.md)

## Certifying products of continuum regions

For fixed \(v,\lambda\), the lower bound is concave in the four-reading symbols, including the incident symbols. At fixed locations it is jointly concave in \((\rho_L,\rho_R)\). A single witness strict at all four endpoints of a curvature rectangle proves strictness throughout. The code bisects the curvature coordinates independently. A regularized Gram solve only supplies candidates for \(v\). Every acceptance uses the signed lower bound above.

Each polar position box is a radial interval times the angle interval \([-D,D]\) about its axial ray, \(D=2\pi/512\). Write \(f_k=H_k^{(1)}(r)e^{ik\theta}\), including signed orders by \(H_{-k}=(-1)^kH_k\). The exact Cartesian symbols are \(\partial_x f_k=(f_{k-1}-f_{k+1})/2\) and \(\partial_{yy}f_k=-(f_{k-2}+2f_k+f_{k+2})/4\). Combining the signed angular exponentials produces the real-basis cosine and sine columns. Bilinear interpolation in radius and angle gives a convex mixture of endpoint columns with a controlled additive error. For a derivative of order \(d=0,1,2\), a radial interval \([l,l+\Delta r]\) has the error bound
\[
 \frac{(\Delta r)^2}{8}M_{n+d+2}(l)+\frac{(2D)^2}{8}(n+d)^2 M_{n+d}(l),\qquad M_k(l)=|H_k^{(1)}(l)|.
\]
This is the one-dimensional linear interpolation remainder applied in each variable. The Cartesian shift coefficients have total absolute weight at most one, as do the second radial derivative coefficients. Nicholson monotonicity bounds the displaced orders. The incident error is bounded by \((\Delta r)^2/8+(2D)^2(l+\Delta r+(l+\Delta r)^2D^2)/8\), from differentiating \(e^{\pm ir\cos\theta}\). The cosine and incident endpoint columns agree across the two angular signs. The sine contribution from one side changes sign as a unit. Bounding the two possible relative sine signs by the triangle inequality *after* combining each side's three readings handles both physical ordinate signs. Concavity then propagates the four radial corner-pair tests over both full polar rectangles.

The finite Hankel values come from rational Bessel enclosures through order 18 and the outward-rounded recurrence up to four orders beyond the cutoff. With \(T_{j,p}(a,r_*)\) the [all-order tail bounds](172-jet-cert.py), any single omitted primitive column has weighted norm bounded by \(g_d\sqrt{T_{2,2d}(a,r_*)}\), with \(g_0=1,g_1=2,g_2=4\). The cosine and sine components are in the same weighted space. The code uses the triangle inequality on the six such columns and the linear-energy column, whose norm is at most \((\lambda+1)\sqrt{T_{0,0}}/2\). It squares the resulting bound once. Corner amplitudes are enclosed as complex balls. The final dual test uses directed interval arithmetic on the complex readings and a pairwise outward sum of the finite modal costs. Floating-point scores only rank witness candidates. [Verifier](217-axial-pair.py)

At 2.27 the cutoff is angular order 36. With exactly axial normals, 663 radial products closed. With both normals independently tilted, the product counts at successive levels were 78, 190, 361, 143, 32 and 1, with 55, 100, 43, 14, 1 and 0 requiring further spatial subdivision. Thus the tilted calculation tested 805 radial products over the full pair of position and normal angle intervals and over both curvature rays.

To enclose a rotation through \(\delta\), the first-derivative shift coefficients change by at most \(|\delta|/2\) each. For a second directional derivative the two outer shift coefficients change by at most \(|\delta|/2\) each and the central coefficient is constant. Thus an extra error \(|\delta|M_{n+d}(l)\) handles a derivative of either order \(d=1,2\). On the incident column both derivative changes are at most \(\delta^2\). The omitted-order estimates are uniform over unit directions.

The equal-height check at 2.36 takes \(r_L,r_R\in[h,h+(3/50)^2/(2h)]\), hence their difference is at most \((3/50)^2/(2h)\). Its grid at angular order 24 only needs the diagonal and the two neighboring radial cells. All 244 admitted products closed at the initial level. Opposing contacts with general directions or larger transverse offsets, and balanced triples of polygon slopes, remain outside these exclusions.

## Separate feasible columns for one excluded pair

At the exact native radius 2.27, choose the axial points \((-17/4,0)\) and \((45/8,0)\). Their width is \(79/8>631/64\). For **each point individually** there exists a finite outgoing column satisfying pressure, tangency and the curvature condition with \(s=1/15\), the exact optical identity and *all* native real-phase inequalities. The continuum proof excludes any common column for the two points, already from the scalar phase sum. This distinguishes the shared-wave constraint from the entire tested family of separate real-phase inequalities.

The [individual-column verifier](217-individual.py) takes only cosine modes through order ten, so the tangential derivative vanishes on the incidence axis. For each point it fixes dyadic values of \(b_2,\ldots,b_{10}\), adds \(t\in[-2^{-20},2^{-20}]\) to \(\Re b_2\), and solves the two complex wall equations for \(b_0,b_1\) with an invertible two-by-two matrix. The optical residual has opposite strict signs at the endpoints, yielding an exact zero by continuity. On the entire parameter interval the upper bounds on \(Q+|C|\) from the [real-phase identity](180-quadrature-budget.md) are respectively \(-0.2639\) and \(-0.5317\). Their normal derivative moduli exceed \(1.99\) and \(0.017\), respectively. Each column is a feasible example for these one-point necessary conditions. Its realization as scattering data of an obstacle is not used.

This one-contact feasibility persists in a neighborhood of each position, normal and curvature. Allow the sine dipole \(b_{1,s}\) to vary as well. On the axis its pressure, normal derivative and second transverse derivative vanish by parity, while its tangential derivative is \(2H_1^{(1)}(h)/h\ne0\) for tangent \(e_y\). The three complex wall readings therefore have an invertible matrix on the three adjustable coefficients at the displayed examples. Its inverse persists under perturbation, as do the two strict optical signs and the uniform strict real-phase bound on the compact parameter interval.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/217-axial-pair.py --order 36 --tilt 1/1024
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/217-axial-pair.py --equal --tilt 1/1024
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/217-individual.py
```
