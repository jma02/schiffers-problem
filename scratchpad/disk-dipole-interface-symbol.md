# Strict discrete concavity of the trace symbol at the second disk dipole

Set \(b=j_{1,2}\), \(z=j_{1,1}\) and \(p=z/b\). On the circle \(r=p\) in the unit disk, the sum of the interior and exterior Dirichlet-to-Neumann forms at \(b^2\) has, on angular orders \(n\ge2\), dimensionless multiplier
\[
 t_n=\frac{2J_n(b)}
 {\pi J_n(z)[J_n(z)Y_n(b)-Y_n(z)J_n(b)]}.
\]
Indeed the regular solution inside is proportional to \(J_n(br)\), and the solution outside, zero at \(r=1\), is proportional to \(J_n(br)Y_n(b)-Y_n(br)J_n(b)\). Normalize both to one at \(r=p\), subtract their radial derivatives there and multiply by \(p\). The Wronskian yields the displayed expression. The multiplier satisfies
\[
                   t_{n-1}+t_{n+1}-2t_n<0\qquad(n\ge3).
\]

## Order recurrences

Use \(H_n(x)=(\pi/2)Y_n(x)-[\gamma+\log(z/2)]J_n(x)\), whose Wronskian with \(J_n\) is \(1/x\). Introduce
\[
 A_n(x)=x\,J_{n+1}(x)/J_n(x),\qquad
 B_n(x)=x\,H_{n-1}(x)/H_n(x),\qquad
 r_n=\frac{J_n(z)H_n(b)}{H_n(z)J_n(b)} .
\]
The derivative and order recurrences give
\[
 t_n=\frac{2n-A_n(z)-B_n(z)}{1-r_n},\qquad
 A_n(x)=\frac{x^2}{2(n+1)-A_{n+1}(x)},\qquad
 B_{n+1}(x)=\frac{x^2}{2n-B_n(x)} .
\]
The rational interval certificate verifies \(t_{n-1}+t_{n+1}-2t_n<-1/50\) for \(3\le n\le12\). It supplies the following initial bounds for the recurrences:
\[
 \begin{split}
 &0<B_{12}(z)<2,\qquad B_{11}(z)>B_{12}(z),\qquad
 B_{10}(z)+B_{12}(z)-2B_{11}(z)>0,\\
 &0<B_{12}(b)<5,\qquad 0<r_{12}<3\cdot10^{-6}.
 \end{split}
\]
The certificate uses outward-rounded rational intervals, Bessel series at brackets for \(z,b\), and the convergent \(\operatorname{arctanh}\) series for \(\log(b/z)\). The two disjoint sign-changing brackets identify the first two roots since \(j_{1,3}>j_{1/2,3}=3\pi>b\), with both tested brackets below \(7.02\). The series for the nonlogarithmic part of \(Y_0\) uses harmonic numbers. Differentiation gives the order-one initial values. All finite inequalities can be checked with the Python standard library. [Exact interval certificate](../Schiffer_Ansh/scratchpad/disk_dipole_interface_symbol.py) · [NIST, Bessel series](https://dlmf.nist.gov/10.8) · [NIST, recurrences](https://dlmf.nist.gov/10.6)

Both \(J_n(z)\) and \(J_n(b)\) are positive for \(n\ge12\) by monotonicity of the first zero. The normalized Bessel series gives \(A_n(z)\to0\); backward iteration and \(z<4\) then give \(0<A_n(z)<2\) for \(n\ge12\). Forward iteration gives \(0<B_n(z)<2\) and \(0<B_n(b)<5\) for \(n\ge12\), using \(b<8\). In particular these recurrences preserve their nonzero denominators. The sequence \(B_n(z)\) stays convex: if it is convex at \(n\), then \(2n-B_n(z)\) is concave there, and composition with the positive reciprocal, convex and decreasing, gives convexity of \(B_n(z)\) at \(n+1\). The initial forward denominators at indices 10 and 11 are positive by \(B_{11}(z)>B_{12}(z)>0\).

For a quantitative bound on the second differences of \(A_n(z)\), define \(F_0(t)=0\) on \(t\ge12\) and iterate
\[
 F_{m+1}(t)=\frac{z^2}{2(t+1)-F_m(t+1)} .
\]
These functions take values in \([0,2]\). Expanding the denominator as a geometric series shows inductively that \(F_{m+1}\) and \(F_{m+1}(t)-z^2/[2(t+1)]\) are nonnegative, decreasing and convex. Indeed every term is a product of nonnegative decreasing convex functions, with the zeroth term equal to \(z^2/[2(t+1)]\). At every integer \(n\ge12\), the iterations converge to \(A_n(z)\). On \([0,2]\) each inner scalar map has Lipschitz constant at most \(16/24^2<1\), and the true ratios satisfy the same recurrence and bounds. With \(\Delta^2 u_n=u_{n-1}+u_{n+1}-2u_n\) this gives
\[
 \Delta^2 A_n(z)\ \ge
 \frac{z^2}{(n+1)((n+1)^2-1)}\qquad(n\ge13).
\]

## The correction from the outer boundary

The ratio of consecutive reflections is
\[
 \frac{r_{n+1}}{r_n}
 =\frac{b^2A_n(z)B_{n+1}(z)}{z^2 A_n(b)B_{n+1}(b)}
 \ \le\ \frac{z^2}{b^2}\frac{2(n+1)}{2(n+1)-2}\frac{2n}{2n-2}
 <\frac25\qquad(n\ge12).
\]
Here the two order ratios at \(b\) are bounded below by \(b^2/[2(n+1)]\) and \(b^2/(2n)\) from positivity in their recurrences. The upper bound uses \(z<4\) and \(b>7\). Hence \(0<r_n\le e(2/5)^{n-12}\) with \(e=3\cdot10^{-6}\).

Put \(D_n=t_n-(2n-A_n(z)-B_n(z))\). Then \(0<D_n<2nr_n/(1-r_n)\). For \(n\ge13\),
\[
 \Delta^2 D_n\le D_{n-1}+D_{n+1}
 \le\frac{4e}{1-e}(n+1)(2/5)^{n-13}
 <\frac{9}{(n+1)^3}.
\]
For the last inequality, \((n+1)^4(2/5)^{n-13}\) is decreasing from \(14^4\), and \(4e\,14^4/(1-e)<9\). Since \(z>3\), the bound on \(\Delta^2A_n(z)\) strictly dominates this correction. Together with \(\Delta^2 B_n(z)\ge0\), it proves \(\Delta^2t_n<0\) for every \(n\ge13\).
