# An exact second–third Dirichlet doublet at one-percent exponential curvature

For the [exponential-curvature oval](nonvanishing-curvature-resonant-insert.md) at the specified amplitude \(\epsilon=0.01\), there are exact closure and splitting controls with
\[
 \|(a,b)-(0.00002999178523635138,\ 0.000028447998204655944)\|_2<10^{-6},\qquad
 \lambda_2=\lambda_3,\qquad |\lambda_2-k_0^2|<0.0013,
 \quad k_0=3.817045139356612.
\]
In particular, the corresponding dilation to physical frequency \(3.8317059702665555\) lies in \((0.9961,0.9963)\), inside the \([0.995,0.997]\) box of the geometric checks. The exact closure controls \((c,d)\) lie inside the previously used coefficient box. This certifies the interior multiplicity at the stated finite amplitude. The proof gives an existence enclosure, with no assertion of uniqueness or transversality of a particular crossing or equality of exterior fields.

## Inputs and parameter disk

Write \(g=\log\rho\), where \(\rho\) is the radius of curvature, and write \(L\) for the Fourier multiplier \((1-m^2)^{-1}\) off \(m=\pm1\), set to zero at those two modes. Set \(h=L\rho\), so \(\Gamma(\theta)=e^{i\theta}(h+ih')\) and the outer normal is \(n=e^{i\theta}\), with \(ds=\rho\,d\theta\). The exact closure solution has zero first curvature coefficients. Denote by subscript zero the exactly closed center of the parameter disk in the statement. Below \(s=10^{-6}\), \(d_a=a-a_0\), \(d_b=b-b_0\), and similarly for the closure controls. The closure certificate gives \(\|(d_c,d_d)\|_2<0.216s\) on the whole disk, and the center closure correction is less than \(2\times10^{-17}\). [Closure verifier](counterexample_exponential_closure_box.py)

The two fixed real trials are the real and imaginary parts of an entire Helmholtz field \(F\) at \(k_0\). Its dipole term is exactly \((2/k_0)J_1(k_0r)e^{i\theta_{\rm polar}}\). Write \(Q=\partial_n F(\Gamma_0)\). We use the bounds
\[
 |F(\Gamma_0)|<2\times10^{-10},\quad |\partial_\theta F(\Gamma_0)|<6\times10^{-9},\quad
 |Q+0.8e^{i\theta}|<0.11,\quad |\nabla^2 f|_{\rm op}<15.
\]
The last inequality holds throughout a \(10^{-4}\) wall tube, for every unit real quadrature \(f=\Re(e^{-i\beta}F)\). Bounds are uniform in angle. The verifier evaluates the normalized Bessel modes and their first derivatives with outward rounding, bounds the angular Fourier tails in a complex annulus and bounds second directional derivatives throughout the real tube. [Trial coefficients](counterexample_exponential_center_trials.json) · [Center verifier](counterexample_exponential_center_bounds.py)

For clarity, closure at this amplitude is a convex two-variable problem. Minimize \(V(c,d)=\langle\exp g\rangle_\theta\) for fixed \(a,b\). Its gradient is the first Fourier moment and its Hessian is \(\langle\rho n_{\mathbb R}n_{\mathbb R}^T\rangle_\theta\ge e^{-.192}I/2\) in the verified control ball. The first moment at the starting point is interval-evaluated by convolving the Laurent coefficients of \(g\) through degree 12 in the exponential, with norm error at most \(e^{.192}(.192)^{13}/13!\). The gradient points outward on the radius-\(8\times10^{-6}\) parameter circle about that starting point, proving existence inside; strict convexity gives uniqueness. The center correction is at most the moment norm divided by the Hessian lower bound. At closure, the mixed derivative with respect to \((a,b)\) has operator norm \(3|\widehat\rho_3|/2\) by the trigonometric product formulas and \(\widehat\rho_1=0\). Since \(|\widehat\rho_3|\le .04+e^{\|g\|_A}-1-\|g\|_A\), the same check gives the claimed Lipschitz constant for the closure controls.

For the center field certificate, the normalized regular Fourier–Bessel mode of signed order \(m\ge0\) is \(z^m\sum_{j\ge0}(-k_0^2zw/4)^j m!/[j!(m+j)!]\); a negative order interchanges \(z,w\). In characteristic coordinates differentiating a mode either lowers its absolute order with factor \(|m|\), or raises it with factor \(-k_0^2/[4(|m|+1)]\). On the physical slice the normalized mode modulus is bounded by \(|z|^{|m|}\), by the integral representation of \(J_m\). This controls the directional derivatives on the full real tube. The interval verifier encloses values at 2,304 roots of unity using outward-rounded interval sums and products. It bounds the normal derivative error between adjacent angles by the tube Hessian times the arc length, plus the change of the normal and the reference vector. For the trace and tangential derivative it uses 768 of those points: the discrete Fourier coefficients are bounded by the maximum nodal value, with total alias error controlled by the analytic Laurent tail on \(1/1.2\le|t|\le1.2\). The tail bound follows directly by taking absolute values in the convergent Bessel and curvature series. [Bessel integral representation](https://dlmf.nist.gov/10.9)

In the unweighted Laurent coefficient sum norm, \(\|g\|_A<0.192\), \(\|\delta g\|_A\le3.216s\). Consequently \(0.82<\rho<1.22\),
\[
 \|\delta\rho\|_A<3.91s,\qquad \|\delta\rho-\rho_0\delta g\|_A<6.3s^2 ,
 \qquad |\delta h|,|\delta h'|,|\delta\Gamma|\le3.91s.
\]
The multipliers for \(L\), \(\partial_\theta L\) and \(L+i\partial_\theta L\) all have norm at most one. Since \(\|h-1\|_\infty\le e^{.192}-1<.212\), convexity sandwiches every domain between concentric disks of radii \(.788\) and \(1.212\).

## An exact quadratic form from two harmonic lifts

For each unit real quadrature \(f\), let \(H\) be the harmonic extension of its boundary values to the varied domain, and set \(u=f-H\). Then \(u\) has zero trace and for the positive Dirichlet Laplacian \(A\),
\[
             (A-k_0^2)u=k_0^2 H .
\]
On the boundary let \(q=\partial_n f(\Gamma_0)\) and \(h_1=L(\rho_0\delta g)\). Taylor expansion in the normal and tangent directions yields
\[
 |f(\Gamma)-q h_1|<0.00033s,\qquad
 |f(\Gamma)|<4s,\qquad |\partial_\theta f(\Gamma)|<80s.
\]
Indeed the first error is at most \(2\cdot10^{-10}+(6\cdot10^{-9}/.82)(3.91s)+15(3.91s)^2/2+.91(6.3s^2)\). For the last estimate use \(\Gamma'=i n\rho\), with the tangential derivative of \(f\) at the base at most \(6\cdot10^{-9}/.82\), and add \(15|\delta\Gamma|\) before multiplying by \(1.22\). Also
\[
 |\rho\partial_n f(\Gamma)-\rho_0q|<76s
\]
by the Hessian bound.

The maximum principle and area bound give \(\|H\|_2^2<75s^2\). The explicit test function \((1-t/b)f(\Gamma(\theta))\) in the inward normal collar \(0\le t\le b=.05\), extended by zero farther inside, gives the Dirichlet-energy estimate
\[
 \frac{\|\nabla H\|_2^2}{2\pi}
 \le \frac{1.22(4s)^2}{b}+\frac{b(80s)^2}{3(.82-b)}<530s^2.
\]
This collar is embedded: its inward parallels have support \(h-t\) and positive curvature radius \(\rho-t\), so they are nested regular convex curves. Their metric coefficient along \(\theta\) is \(\rho-t\).

All real unit quadratures have \(\|f\|_2>0.11\) with room to spare. On the concentric annulus \(.3<r<.6\) angular orthogonality isolates the dipole, and \(J_1(x)\ge x/2-x^3/16>.35\) there for \(x=k_0r\). This gives \(\|f\|_2\ge(2/k_0)(.35)\sqrt{\pi(.6^2-.3^2)/2}>.119\), hence \(\|u\|_2>.118\). The spectral projection on the open interval \((k_0^2-.0013,k_0^2+.0013)\) is injective on the real two-dimensional space of trials \(u\): otherwise \(.0013\|u\|_2\le k_0^2\|H\|_2\), contradicting the bounds. Disk comparison gives \(\lambda_1<(2.5/.788)^2\) and \(\lambda_4>(5/1.212)^2\), by the first disk radial and quadrupole zeros. Thus this interval contains precisely the second and third levels; write \(P\) for their joint projection. All other levels are more than one from \(k_0^2\). The asserted dilation bound follows from this interval by taking square roots and dividing by the physical frequency.

Use the two real quadratures as coordinates. For a coefficient unit vector define the symmetric two-dimensional quadratic form
\[
 R[f]=(2\pi)^{-1}\langle Pu,(A-k_0^2)Pu\rangle .
\]
Projection changes the unprojected quadratic form by at most \((2\pi)^{-1}\|(A-k_0^2)u\|_2^2\), by the spectral theorem and the gap greater than one. Green's identity gives exactly
\[
 \langle u,(A-k_0^2)u\rangle
 =-\int_{\partial\Omega} f\,\partial_n f\,ds+\int_\Omega |\nabla H|^2-k_0^2\int_\Omega |H|^2 .
\]
For example, \(k_0^2\int fH=\int_{\partial\Omega}(f\partial_n H-H\partial_n f)\), and the first boundary term equals the harmonic energy. The harmonic and projection corrections to \(R\) are less than
\[
 [530+(15+15^2)75/(2\pi)]s^2<0.0034s .
\]
Writing \(\langle\cdot\rangle_\theta\) for the normalized angular integral, the preceding boundary estimates now yield uniformly
\[
       \left|R[f]+\left\langle q^2\rho_0h_1\right\rangle_\theta\right|<0.0042s.
\]
Indeed the normalized boundary-integral error is at most \(1.22(.91)(.00033s)+(4s)(76s)<.0007s\).

## Rotation of the two-dimensional form

Define \(D=\rho_0L(\rho_0\delta g)\). On the control circle write \((d_a,d_b)=s(\cos\alpha,\sin\alpha)\). The [shape integral verifier](counterexample_exponential_doublet_shape_bounds.py) proves
\[
 \|D\|_{L^2(d\theta/2\pi)}<0.829s,\qquad
 \left\|\left\langle .64 D n_{\mathbb R}n_{\mathbb R}^T\right\rangle_\theta-
 .16s\begin{pmatrix}\cos\alpha&\sin\alpha\\ \sin\alpha&-\cos\alpha\end{pmatrix}\right\|_{\rm op}<.027s ,
\]
where \(n_{\mathbb R}=(\cos\theta,\sin\theta)\). The checker expands \(e^g\) through degree eight in the Laurent coefficient algebra with a bounded remainder. For the four control directions, it obtains the mass and second Fourier coefficient of each weight and bounds the pairwise \(L^2\) Gram entries by Parseval. The closure controls need only satisfy their Euclidean Lipschitz bound.

For any unit quadrature, replacing \(q\) by \(-.8\cos(\theta-\beta)\) in \(\langle q^2D\rangle_\theta\) costs at most
\[
  .829s\left(1.6(.11)/\sqrt2+.11^2\right)<.114s
\]
by Cauchy–Schwarz. Hence the exact \(R\) differs in operator norm from the *negative* rotating matrix above by less than \((.0042+.027+.114)s<.146s\). That matrix has eigenvalues \(\pm.16s\). Every matrix along the straight interpolation to \(R\) on the parameter boundary is therefore indefinite.

Let \(G\) be the Gram matrix of the two projected trials, using the same \((2\pi)^{-1}\) normalization. It is positive definite everywhere on the disk by the established injectivity. The two Dirichlet levels minus \(k_0^2\) are the eigenvalues of \(G^{-1/2}RG^{-1/2}\). Both matrices vary continuously: the smoothly varying strictly convex domains admit smooth pullbacks, the harmonic Dirichlet lift is continuous by its variational formulation, and the joint spectral subspace stays uniformly isolated. Congruence by \(((1-t)I+tG)^{-1/2}\) preserves indefiniteness on the parameter boundary. The two traceless entries \((M_{11}-M_{22},2M_{12})\) of the compressed matrix there consequently have the same winding as those of the rotating matrix, namely one. If the levels stayed distinct everywhere on the closed disk, those entries would define an everywhere nonzero extension across a disk of a loop of nonzero winding. Thus the doublet occurs strictly inside the control circle.

~~~sh
python scratchpad/counterexample_exponential_closure_box.py
python scratchpad/counterexample_exponential_center_bounds.py
python scratchpad/counterexample_exponential_doublet_shape_bounds.py
~~~
