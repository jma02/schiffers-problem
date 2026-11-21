# A certified axial zero in the continuation of a soft sphere

Let \(x=ka\) denote the size parameter of a three-dimensional soft sphere, \(y=k|p|\) the scaled spatial radius, and \(d\) the incident direction. A fixed prescribed plane wave supplies the full field, analytically continued through the wall on punctured space. On the **downstream** ray \(p=yd/k\) write that field as \(f(x,y)\). There is a physical size and a strictly interior scaled radius with \(f(x,y)=0\) in the box
\[
\begin{aligned}
|x-1.06231744173829305719490| &\le 10^{-17},\\
|y-0.06261377617184905281738| &\le 10^{-18}.
\end{aligned}
\]
This zero cannot lie on any \(C^2\) Dirichlet wall of the continued field. The distinction matters because a central component of a hypothetical matching obstacle must meet the polar axes on its boundary, whereas a zero of the continued total field on an axis, by itself, does not identify a wall.

## Experiment 1. Find an additional zero

With ordinary spherical functions \(h_l=j_l+i n_l\), the two axial fields are
\[
 f_\sigma(x,y)=e^{i\sigma y}
 -\sum_{l\ge0}(2l+1)(\sigma i)^l b_l(x)h_l(y),\qquad
 b_l(x)=j_l(x)/h_l(x),\qquad \sigma=\pm1.
\]
In these coordinates the total field continues to every \(y>0\). Both rays have the prescribed zero \(y=x\). The [floating-point scan](axis_zeros.py) used the ratio recursion \(R_1(t)=1/t-i,\ R_{l+1}(t)=(2l+1)/t-1/R_l(t)\), where \(R_l=h_l/h_{l-1}\), to compute \(h_l(y)/h_l(x)\) without forming the very large individual functions. Spherical \(j_l(x)\) were evaluated by downward recurrence. The scan removed the wall zero and background phase by computing \(e^{-i\sigma y}f_\sigma/(y-x)\). A nonzero winding around a grid cell supplied starting values for two-real-variable Newton iterations.

For \(0.3\le x\le60\), the 350-by-320 exterior grid with \(0.03\le y-x\le50\) yielded no marked cells on either ray. The 350-by-300 interior grid with \(0.55\le y/x\le0.998\) also yielded none. An additional downstream grid with \(0.1\le x\le3\) and \(0.025\le y/x\le0.18\) supplied the box above. There the sum of absolute modal magnitudes is about \(6.95\times10^5\).

**What worked.** A search over both the true size and observation radius gave a simple interior zero with sufficiently moderate cancellation to refine and certify.

**What failed.** Deep interior summation in binary64 also produced false candidates at very large condition numbers. Absence of a marked cell gives no exclusion theorem. The box certification below checks one root independently of the grid.

## Experiment 2. Prove existence and test the curvature at the zero

[The interval checker](axis_zero_check.py) uses only the Python standard library. Center calculations serve to choose a test box. The certificate evaluates the field and derivatives on that box using 75-digit outward-rounded decimal intervals. It computes \(b_l'=-i/(x^2h_l(x)^2)\) from the Wronskian, \(h_l'=h_{l-1}-(l+1)h_l/y\) for \(l\ge1\), \(h_0'=(i-1/y)h_0\), and the second derivative from the spherical Bessel ODE. In the finite sum up to degree 82, the checker bounds \(j_l(t)\) by its convergent power series through index 22 and \(n_l(t)\) by the upward recurrence starting from sine and cosine. For \(t\le1.1\) the relative-to-leading-term series tail for \(j_l(t)\) is bounded by \(1.1^{46}/47!<10^{-57}\). The sine and cosine Taylor series have alternating remainders less than \(10^{-78}\) at the indicated truncation.

For completeness, the tails of \(f,f_x,f_y,f_{yy}\) are enclosed as well. The exact finite spherical Hankel polynomial is \(h_l(t)=(-i)^{l+1}e^{it}p_l(i/t)/t\), where the coefficients of \(p_l\) are \((l+m)!/(2^m m!(l-m)!)\). Dividing by the leading monomial shows that the absolute sum of the reversed polynomial at \(t=y\) is at most \(e^y\): the ratio of consecutive coefficients going down from \(m\) is \(2m/((l+m)(l-m+1))\le 1/(l-m+1)\). The positive-coefficient identity for \(t^2|h_l(t)|^2\) gives \(|h_l(x)|\ge (2l-1)!!/x^{l+1}\) from its top monomial. Also \(|j_l(x)|\le x^l/(2l+1)!!\). [Hankel positivity calculation](one_sided_small.md)

On \(1<x<1.063,\ 0.0626<y<0.063\), the absolute \(l\)-th field summand is therefore at most \(T_l=19(18.1)^l/(2l-1)!!\). Using the Wronskian expression, the absolute \(x\)-derivative is bounded by \((2l+1)T_l\). One or two \(y\)-derivatives of the explicit polynomial multiply the absolute bound by at most \(1+(l+1)/y\) or \(1+2(l+1)/y+(l+1)(l+2)/y^2\). All four tails beyond \(l=82\) are consequently at most \(\sum_{l>82}10^4(l+1)^2T_l<10^{-31}\); the ratio past this index is below \(1/2\), and the script checks the first term.

For \(F=(\Re f,\Im f)\), form a fixed real two-by-two matrix \(B\) from an approximate inverse of the center Jacobian. The interval test bounds each row of
\[
 |BF(z_0)| + |I-BDF(\mathrm{box})|\,\begin{pmatrix}10^{-17}\\10^{-18}\end{pmatrix}
\]
by \(2.84\times10^{-24}\) and \(2.90\times10^{-24}\), respectively. These are smaller than the two box radii. In the scaled sup norm, \(z\mapsto z-BF(z)\) is thus a contraction of the closed box into its interior, and \(B\) is invertible since \(BDF\) differs from the identity by norm less than one. This proves existence and uniqueness of a zero in that particular box. The enclosure for \(f_y\) excludes zero and the computation gives
\[
 -157.225898186 < \Im (f_{yy}/f_y) < -157.225898177 .
\]

**What worked.** This example uses the physical single incident plane wave and the exact outgoing continuation. Testing two variables certifies the additional axial zero even though its radius differs from the true wall radius by a factor of about 17.

**Where it stops.** The additional zero is inside the physical ball, and its curvature test fails. It produces no second obstacle.

## Experiment 3. Which axial zeros could carry a wall?

Let \(U\) be a complex-valued nontrivial analytic axisymmetric Helmholtz solution near an axis point \((0,z_0)\) in three dimensions, in scaled coordinates. Put \(f(z)=U(0,z)\). If \(f(z_0)=0\), let \(n\) be its finite vanishing order. An axisymmetric analytic solution is determined by its axial restriction: the successive coefficients of \(\rho^{2m}\) obey \(4(m+1)^2a_{m+1}=-(\partial_z^2+1)a_m\). This also proves that the first nonzero Taylor order of \(U\) at the point equals \(n\). The first homogeneous polynomial is the axisymmetric harmonic polynomial
\[
c_n R^n P_n((z-z_0)/R),\qquad c_n=f^{(n)}(z_0)/n!,\quad R^2=(z-z_0)^2+\rho^2 .
\]
The next homogeneous polynomial is harmonic too, since all terms of degree \(n-1\) and below vanish. Its coefficient is \(c_{n+1}=f^{(n+1)}(z_0)/(n+1)!\) in the same normalization.

Any \(C^1\) zero wall through this point has its tangent plane in the leading nodal cone. The vertical direction cosine on the unit circle in the tangent plane takes values in the finite real root set of \(P_n\). By connectedness and antipodal symmetry it must be zero throughout. Thus the tangent plane is horizontal and \(n\) is odd. If the wall is \(C^2\), write \(z-z_0=\kappa(e)\rho^2/2+o(\rho^2)\) in tangential direction \(e\). At order \(n+1\) one obtains
\[
c_n P_n'(0)\kappa(e)/2+c_{n+1}P_{n+1}(0)=0,
\qquad
\kappa(e)=\frac{2 f^{(n+1)}(z_0)}{(n+1)^2 f^{(n)}(z_0)} .
\]
Here \(P_n'(0)=nP_{n-1}(0)\) and \(P_{n+1}(0)=-nP_{n-1}(0)/(n+1)\). The right side must be real and the same in all tangent directions. At \(n=1\) this is precisely the test \(f_{yy}/(2f_y)\in\mathbb R\) failed by the certified example.

There is a full analytic germ test. For odd \(n\), \(U(\rho,z_0+\rho t)/\rho^n\), using a signed meridian coordinate \(\rho\), is analytic at \((0,0)\) and has nonzero \(t\)-derivative \(c_nP_n'(0)\) there. The complex analytic implicit function theorem gives a unique root \(t=T(\rho)\) with \(T(0)=0\). Rotational symmetry makes \(U\) even in \(\rho\), so \(\rho T(\rho)\) is even. Any \(C^1\) zero wall must coincide with this germ. Conversely, if all Taylor coefficients of the even convergent series \(\rho T(\rho)\) are real, its graph gives a real analytic local zero wall. It follows that even an axial zero passing the curvature test can be eliminated by a higher nonreal coefficient.

**What worked.** The additional wall conditions are computable from the one-dimensional axis trace and do not assume beforehand that the zero wall is rotationally symmetric.

**Where it stops.** For unrestricted size parameters, the argument has not eliminated every off-wall axial zero by a nonreal Taylor coefficient. It also does not test a disconnected toroidal component that misses the axis entirely.
