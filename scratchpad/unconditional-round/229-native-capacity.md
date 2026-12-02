# A measured capacity lower bound and an axial obstruction at native radius 2.23

Use \(k=1\), the [one-wave normalization](203-echo-test.md), native radius \(a\), outgoing norm \(S\), forward value \(Z\) with \(\Re Z=-S^2\), and a reporting disk \(B_b\), \(a<b<j_{0,1}\). There is an explicit lower bound
\[
 \operatorname{cap}_{B_b}(D)\ \ge\
 \frac{8S^2}{s+\sqrt{1+s^2}},\qquad s=Y_0(b)/J_0(b).
 \tag{1}
\]
Here relative capacity uses \(\int|\nabla v|^2\) and \(v\in H^1_0(B_b)\), while the whole-plane capacity below uses \(\int_{\mathbb R^2}(|v|^2+|\nabla v|^2)\). Both require trace one on the material, equivalently a capacitary obstacle constraint. Distances and capacities use the scaled coordinates throughout.

| \(a\) at most | \(b\) | \(S\) at least | Relative capacity greater than | Whole-plane \(H^1\) capacity greater than |
|---:|---:|---:|---:|---:|
| 2.22 | 2.34 | 0.73 | 0.1407 | 0.00199 |
| 2.23 | 2.35 | 0.67 | 0.1002 | 0.00142 |
| 2.23 | 2.35 | 0.73 | 0.1190 | 0.00169 |
| 2.33 | 2.38 | 0.67 | 0.0453 | 0.000113 |

The whole-plane bounds follow by multiplying an ambient trial by the radial cutoff equal to one on \(B_a\) and declining linearly to zero at \(b\). Its Dirichlet energy is at most \(1+(b-a)^{-2}\) times the original squared \(H^1\) norm, by pointwise Cauchy–Schwarz. The earlier uniform capacitary far-pattern expansion describes the small-capacity asymptotic. Formula (1) uses an explicit real-frequency estimate throughout this subresonant range. [Rational constants](229-native-capacity.py) · [Earlier capacitary expansion](../../Schiffer_Ansh/scratchpad/capacitary-far-pattern.md) · [Earlier eroded-room capacity tests](../../Schiffer_Ansh/scratchpad/eroded-room-schur-capacity.md)

## Proof and a weighted test

Let \(h\) be the regular Helmholtz solution in \(B_b\) with the measured outer trace. Extend the actual total pressure by zero through \(D\) and put \(z=U-h\in H^1_0(B_b)\). The form \(A(v,w)=\int_{B_b}(\nabla v\cdot\nabla\bar w-v\bar w)\) is positive definite on this space. The physical and regular Dirichlet energies and the disk Wronskian give
\[
 E=A(z,z)=4\left(\sum_n\frac{Y_{|n|}(b)}{J_{|n|}(b)}|b_n|^2-\Im Z\right).
\]
Indeed \(A(h,z)=0\), \(A(U,U)-A(h,h)=\int_{\partial B_b}(\partial_\nu U-\partial_\nu h)\bar U\), and \(H'_n-H_nJ'_n/J_n=2i/(\pi b J_n)\). For any entire regular Helmholtz wave \(g=\sum g_nJ_{|n|}(r)e^{in\theta}\), denote its weighted energy cost by \(C_b(D,g)=\inf\{A(v,v):v\in H^1_0(B_b),\ v=g\ {\rm on}\ D\}\), with quasi-everywhere constraints. The same Wronskian gives
\[
 16\left|\sum_n b_n\bar g_n\right|^2\le E\,C_b(D,g).
 \tag{2}
\]
In fact \(A(z,g)=0\) and \(g-v\) vanishes in the material. Using it as a physical fluid test gives \(-A(z,v)=\int_{\partial B_b}(\partial_\nu U-\partial_\nu h)\bar g\). Cauchy–Schwarz in the positive form gives (2). For a real cutoff \(\psi=1\) on \(D\), the Helmholtz equation yields \(A(g\psi,g\psi)=\int |g|^2|\nabla\psi|^2\). For the incident plane this is the ordinary Dirichlet energy. Thus \(16|Z|^2\le E\operatorname{cap}_{B_b}(D)\). The adjacent-order Wronskian gives \(Y_n/J_n>Y_{n+1}/J_{n+1}\) for all \(n\ge0\) since these \(J_n(b)\) are positive. Bound \(E\le4(sS^2-\Im Z)\), write \(x=\Im Z/S^2<s\), and minimize \((1+x^2)/(s-x)\). This proves (1) for \(S>0\); at zero the bound is immediate.

For example, \(g=\sin y\) measures the difference between the two transverse far-field readings, using \(g_n=(i^{|n|}/(2i))(e^{-in\pi/2}-e^{in\pi/2})\). For a proposed native contained in \(\{|y|\le d\}\cap B_a\),
\[
 C_b(D,\sin y)\le
 \left(\frac{\sqrt{32bd^3/3}}{b-a}+\sqrt{28bd/3}\right)^2.
 \tag{3}
\]
Use the radial cutoff above times one on \(|y|\le d\) declining linearly to zero at \(2d\). Bound \(|\sin y|\le |y|\), use a slice length at most \(2b\), and apply the triangle inequality for the two cutoff gradients. Equations (2) and (3) give a measured exclusion of concentration in an axial strip. An axially symmetric native illuminated along the axis has zero for this reading.

## A polygon with exactly zero third-eigenvalue gain

Let \(P\) be the 16,904-cell tangent polygon from the curved \(2.22\) comparison, using its preliminary dilation \(65/64\). Its forty active upper half-planes are frozen as rational triples in the companion file. Set \(K=[0.43,2.23]\times\{0\}\). The exact bounds are
\[
     1<\lambda_3(P)=\lambda_3(P\setminus K)<1.003 .
     \tag{4}
\]
On \(P\) the even and odd counts through one are at most \((2,0)\) on a \(1/24\) mesh. Through \(1.1\) they are at most \((2,1)\) on a \(1/16\) mesh. Two independent trials vanishing on the entire closed rectangle \([0.429,2.231]\times[-1/256,1/256]\) have Rayleigh quotient strictly below one on their span. A trial supported in the upper half-polygon and vanishing on the axis has quotient below \(1.003\). Its odd reflection puts the first odd eigenvalue \(\nu\) strictly between one and \(1.003\). Therefore the first two modes in \(P\) are even and \(\lambda_3(P)=\nu\). Every odd mode vanishes on the whole axis, so \(\nu\) remains in the Dirichlet spectrum after the slit is imposed. The perforated polygon still has two eigenvalues below one from the rectangular-removal trials. Monotonicity gives (4). The finite element choices are rounded to integers and checked by rational form bounds on 8,064 triangles for each trial space. [Frozen polygon](229-axial-polygon.json) · [Spectral verifier](229-axial-spectrum.py) · [Curved enclosure](223-curved-refinement.md)

For \(P'=(501/500)P\) this same segment leaves at least three eigenvalues **strictly** below one. The scaled rectangle on which the two low trials vanish still contains \(K\) in its interior. The scaled odd eigenvalue is below \(1.003/(501/500)^2<1\). It exceeds the first two guaranteed eigenvalues, since those two are strictly below \(1/(501/500)^2\) and the odd one is strictly larger than that threshold. In fact \(\lambda_3(P'\setminus K)=\lambda_3(P')\) by the same argument.

There are actual smooth natives of minimum enclosing radius exactly 2.23 approaching this obstruction. Take the ellipse centered at \((1.33,0)\) with horizontal semiaxis \(0.9\) and vertical semiaxis \(\epsilon\), together with the disk of radius \(\epsilon\) centered at \((-2.23+\epsilon,0)\). The two endpoints \((\pm2.23,0)\) certify the minimum radius, and both solids lie in the centered disk of that radius. As \(\epsilon\downarrow0\) the solids decrease to \(K\) and the single point \((-2.23,0)\). Every such native has whole-plane \(H^1\) capacity at least \(3.6\). Indeed the one-dimensional squared \(H^1\) norm on each vertical line is at least twice the squared value at zero, by the two half-line trace inequalities. Integrate over the horizontal length 1.8. For all sufficiently small \(\epsilon\), the actual prescribed-wave norm \(S\) exceeds 0.75, as established by the independent segment calculation below.

The zero-on-solid form spaces converge to the space zero on \(K\). The weak condition follows from inclusion of \(K\), and tests supported off the decreasing compact limit eventually miss the solids. The extra point has zero planar Sobolev capacity. Compact embedding and min–max give convergence of the perforated eigenvalues. For the exterior scattering problem use a fixed outer ball and its outgoing Dirichlet-to-Neumann map. The same form-space convergence, compactness, and the uniform Gårding inequality give convergence of the fields locally weakly in \(H^1\) and strongly in \(L^2\). Otherwise a normalized divergent solution would limit to a nonzero homogeneous outgoing screen solution, impossible by exterior uniqueness and the energy identity. Interior elliptic estimates on a fixed outer collar then give convergence of the far fields. Consequently \(\lambda_3(P\setminus D_\epsilon)-\lambda_3(P)\to0\) and \(\lambda_3(P'\setminus D_\epsilon)<1\) for sufficiently small \(\epsilon\). These are physical large-column counterexamples to a uniform positive third-eigenvalue gain from ordinary capacity. They make no claim of matching obstacles. [Monotone compact-core scattering proof](48-projective-data.md) · [Rigorous grazing-wave lower bound](229-axial-scattering.md)

One can make **every** native in the example asymmetric by also inserting a radius-\(\epsilon\) disk centered at \((0,1)\). Its limiting point has zero capacity and the two extreme tips still fix the radius. Even the measured patterns are then asymmetric. Exact reflection symmetry would give the same full column for this native and its distinct reflection, both lying in \(B_{2.23}\); their discrepancy would require three modes in that disk, whose ground eigenvalue already exceeds one. The asymmetric readings can nevertheless tend to zero while \(S>0.75\) and the third-eigenvalue gain tends to zero.

The larger seven-face polygon used through 2.365 presents a stronger spectral obstruction. It has five eigenvalues below 0.912 and no more than three even eigenvalues through one. At least two odd eigenvalues are below 0.912. Cutting the entire axis gives two copies of the upper half, each retaining the first two odd eigenvalues. Even removing the entire axis thus leaves four modes below 0.912. [Seven-face spectral bounds](214-list-two.md)

## A material test using the actual near-threshold mode

For a connected host \(V\) with \(\lambda_3<E<\lambda_4\), let \(\phi\) be its third real Dirichlet eigenfunction of unit \(L^2\) norm, assumed simple. Write
\[
 \mathcal C_V(D,\phi)
 =\inf_{w\in H^1_0(V),\,w=\phi\ \text{on }D}\|w\|_{H^1(V)}^2 .
\]
Three modes in \(V\setminus D\) through \(E\) require
\[
 \mathcal C_V(D,\phi)\le
        (E-\lambda_3)\frac{1+\lambda_4}{\lambda_4-E}.
 \tag{5}
\]
Take a nonzero trial in their span orthogonal to the first two modes of \(V\) and decompose it as \(c\phi+v\), with \(v\) orthogonal to the first three modes. Then \(c\ne0\) and \(\int(|\nabla v|^2-Ev^2)\le(E-\lambda_3)c^2\). The spectral gap bounds the left side below by \((\lambda_4-E)\|v\|_{H^1}^2/(1+\lambda_4)\). Now \(-v/c\) has exactly the required trace on \(D\). For \(P'\) and \(E=1\) the right side of (5) is **less than \(0.088\)**, using \(\lambda_3>1/(501/500)^2\) and \(\lambda_4>1.1/(501/500)^2\). The axial examples have this weighted capacity tending to zero despite their ordinary capacity bound.

Equations (2) and (5) can be combined. Here \(\phi\) is the first odd mode, hence positive on the open upper half after choosing its sign. Its normal derivative is positive on the interior of the axial boundary of that half by the Hopf lemma. Thus \(\sin y/\phi\) extends smoothly across the axis on any closed disk strictly inside \(P'\) with radius below \(\pi\). Choose a smooth cutoff \(\eta=1\) on \(B_a\) supported in such a \(B_b\) and set \(M=\eta\sin(y)/\phi\). Multiplication by \(M\) takes any trial for \(\mathcal C_{P'}(D,\phi)\) to one for \(C_b(D,\sin y)\) and gives
\[
 C_b(D,\sin y)\le
   (\|M\|_\infty^2+\|\nabla M\|_\infty^2)\,\mathcal C_{P'}(D,\phi).
\]
This yields a conditional spectral-removal test on an asymmetric measured column. Its application requires a certified multiplier bound and a valid rival enclosure at the desired radius. Neither follows from the total norm \(S\).
