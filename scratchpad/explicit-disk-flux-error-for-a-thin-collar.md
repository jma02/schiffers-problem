# An explicit total variation bound for the conormal in a thin disk collar

Let \(B=B_1(0)\) and let \(H\) be a closed Jordan solid with piecewise \(C^2\) Lipschitz boundary, with \(\bar B_{1-h}\subset H\subset\bar B\) and \(0<h\le1/8\). For a unit traveling plane wave of any direction, write \(q_H\) for the total conormal pointing from \(H\) into its exterior. Let \(g\) be the exterior conformal map from that exterior onto the exterior unit disk, normalized by a positive derivative at infinity and fixing infinity. Let \(q_B(t)\) denote the physical conormal on the unit disk at the **same frequency and incidence**. Then for \(3.831<k<3.833\),
\[
    \left\|g_*(q_H\,ds)-q_B(t)\,dt\right\|_{\rm TV}
                \le 2\cdot10^6\sqrt h .
\]
The estimate applies whenever the exterior conormal in Green's identity is the indicated integrable wall density, in particular to the piecewise smooth collision hulls whose fields come from the original smooth walls. The normalized flux \(Q\) of the disk sign certificate differs from \(q_B\) by a constant of modulus \(\pi/2\) when one converts the physical flux to \(Q\). Applying this conversion to both measures gives the bound \(4\cdot10^6\sqrt h\). [Disk flux convention](../Schiffer_Ansh/scratchpad/hausdorff-harmonic-signs.md)

## Bounds on the disk series

Write \(H_n^{(1)}=J_n+iY_n\). On this frequency interval the following coarse bounds suffice:
\[
   |H_n^{(1)}(k)|^{-1}\le \min(10,10^5e^{-n})\qquad(n\ge0).
\]
Indeed Nicholson's formula represents the squared modulus by \((8/\pi^2)\int_0^\infty K_0(2k\sinh t)\cosh(2nt)\,dt\). In the positive integral \(K_0(x)=\int_0^\infty e^{-x\cosh v}\,dv\), restrict to \(0\le v\le1\). For \(0\le t\le1/16\) this bounds \(K_0\) below by \(0.4\). For \(1\le t\le1.1\) it bounds \(K_0\) below by \(e^{-17}\), and \(\cosh(2nt)\ge e^{2n}/2\). Both stated inequalities follow. The same positive integral shows that the Hankel modulus decreases with its positive argument for every order. [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Integral for the modified Bessel function](https://dlmf.nist.gov/10.32.E9)

The disk Wronskian gives complex Fourier coefficient magnitudes \(2/(\pi|H_{|n|}^{(1)}(k)|)\) for the physical conormal, including negative orders. Summing these bounds using the constant for \(|n|<12\) and the exponential tail thereafter yields
\[
   \|q_B\|_\infty\le300,\qquad
   \|q_B\|_{L^2(dt)}\le800,\qquad
   |q_B(t)-q_B(s)|\le 2000|e^{it}-e^{is}|.
\]
The last sum has the additional factor \(|n|\), since the chord distance between two \(n\)-th powers on the circle is at most \(|n|\) times the original one.

## Energy inside the enclosing circle

Write \(U_H,U_B\) for the physical totals, extended by zero over their solids. Set \(E=\|\nabla U_H\|_{L^2(B)}^2\), \(m=\|U_H\|_{L^2(B)}^2\), \(A=\|U_H(1,\cdot)\|_{L^2(dt)}\). Radial integration from \(1-h\), where the extension has zero trace, gives
\[
      A^2\le hE/(1-h),\qquad m\le h^2 E/(1-h).
\]
If \(\Lambda\) is the outgoing disk Dirichlet-to-Neumann operator, then \((\partial_r-\Lambda)U_H=q_B\) at radius one in the variational formula against tests vanishing on \(H\). The incident contribution is the same for both scatterers, and the disk total has zero trace. The real part of every diagonal multiplier \(k(H_n^{(1)})'(k)/H_n^{(1)}(k)\) is nonpositive by radial decrease of its modulus. Testing with the total gives
\[
       E-k^2m\le A\|q_B\|_2 .
\]
If a wall touches the enclosing circle, the identity follows by splitting the variational formulation on a larger circle at radius one, using the zero extension as test on the inside. Equivalently, apply the interior identity at radii decreasing to one from above, using the Hankel multipliers at those radii and the continuity of the radial traces. Since \(k^2h^2/(1-h)<1/2\), this proves \(A\le3h\|q_B\|_2\), \(m^{1/2}\le3h^{3/2}\|q_B\|_2\). At every \(r>1\) the outgoing difference \(U_H-U_B\) has Fourier multipliers \(H_{|n|}^{(1)}(kr)/H_{|n|}^{(1)}(k)\) applied to its trace at one, all with modulus at most one. Integrating the resulting circle bounds gives
\[
             \|U_H-U_B\|_{L^1(B_2)}\le20h\|q_B\|_2 .
\]

## Harmonic testing and the averaged angular displacement

For smooth complex angular data \(v\) with \(\|v\|_\infty\le1\) let \(b=P[v]\circ g\), where \(P\) is bounded exterior-disk Poisson extension. The test is bounded by one, has finite Dirichlet energy by conformal invariance, and attains the boundary values \(v\circ g\). Use the radial cutoff \(\chi=1\) through radius \(3/2\), \(\chi=0\) beyond radius two, and \(\chi=1-3u^2+2u^3\) with \(u=2(r-3/2)\) between. It is \(C^{1,1}\), with \(|\chi'|\le3\), \(|\Delta\chi|\le26\). The disk harmonic gradient bound \(|\nabla b|\le4/\rho\) on centers of free radius-\(\rho\) disks follows by differentiating the Poisson kernel at the center. On the cutoff annulus \(\rho=1/2\) works. Hence
\[
       |(\Delta+k^2)(\chi b)|\le 90
\]
in the fluid, since \(b\) is harmonic. Green's identity tested with \(\chi b\) in each exterior gives
\[
 \left|\int_{\partial H} v(g)q_H\,ds-
            \int_0^{2\pi} b(e^{it})q_B(t)\,dt\right|
       \le 90\|U_H-U_B\|_{L^1(B_2)} .
\]
Here \(v(g)\) means evaluation at the angular coordinate of the conformal boundary point. The finite-energy test and zero Dirichlet trace justify both integrations weakly even at contact of the hull and enclosing circle. In particular integrating the gradient of \(b\) against a zero-trace compactly supported test uses its weak harmonicity up to this test space.

Write \(K(t,ds)\) for the probability measure evaluating the exterior Poisson extension at \(g(e^{it})\), using a point mass for points on the conformal circle. Its input and output marginals under \(dt/(2\pi)\) are uniform. Indeed the average of \(P[v]\circ g\) on the enclosing circle is its value at infinity, the uniform average of \(v\). The averaged squared chord displacement has an exact value:
\[
      \frac{1}{2\pi}\int dt\int |e^{it}-e^{is}|^2 K(t,ds)
                     =2(1-c)\le2h,
\]
where \(c=\lim_{z\to\infty}z/g(z)\) is the logarithmic capacity of \(H\), in \([1-h,1]\) by capacity monotonicity. To obtain the identity, the first angular moment of the Poisson measure is \(1/\overline{g(e^{it})}\). The bounded analytic function \(z/g(z)\) on the exterior of the enclosing circle has circle average \(c\), giving the real cross term. The map has a continuous boundary extension since the hull is Jordan. The disk flux chord bound, the uniform output marginal and Cauchy–Schwarz now give
\[
 \left|\int b(e^{it})q_B(t)\,dt-\int v(e^{it})q_B(t)\,dt\right|
              \le 2\pi\cdot2000\sqrt{2h}.
\]
Combining the two estimates gives \(90\cdot20\cdot800 h+2\pi\cdot2000\sqrt{2h}\le2\cdot10^6\sqrt h\). Taking the supremum over smooth data gives the asserted complex measure norm by uniform density.
