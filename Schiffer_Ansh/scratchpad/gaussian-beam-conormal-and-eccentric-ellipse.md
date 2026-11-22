# A one-column Gaussian receiver that separates an eccentric outer wall from every wall in an off-axis star-shaped class

In the plane take \(I=e^{ikd\cdot x}\), \(U=I+w\), \(q=\partial_\nu U\) with \(\nu\) pointing out of the soft solid, and \(w=e^{ikr}F(\omega)/\sqrt r+O(r^{-3/2})\). A real angular receiver density \(p\) gives the exact entire wave and measured pairing
\[
 v(x)=\int_0^{2\pi}p(\theta)e^{-ik\omega(\theta)\cdot x}\,d\theta,\qquad
 B_D(v)=\int_{\partial D}v q\,ds
       =-\sqrt{8\pi k}\,e^{-i\pi/4}\int_0^{2\pi}p(\theta)F_D(\omega(\theta);d)\,d\theta.
 \tag{1}
\]
This follows from the outgoing single-layer representation \(w=-S_kq\). All tests use one physical incident plane wave, with the Gaussian applied only to observation angles. No beam propagation approximation is used.

## 1. A computable conormal bound at every frequency

Measure \(x\) from the star center \(c\), write \(r=|x|\), \(s=x\cdot\nu\), and assume \(s>0\) on the wall. With \(\alpha=(n-1)/2\), the exterior Morawetz–Ludwig flux for an outgoing solution is
\[
 J[w]=2\Re[(x\cdot\nabla\bar w+\alpha\bar w+ikr\bar w)\nabla w]
              -x(|\nabla w|^2-k^2|w|^2).
\]
Direct differentiation gives \(\operatorname{div}J=|\partial_r w-ikw|^2+|\nabla_{\rm tan(sphere)}w|^2\ge0\). On a large centered sphere the radial flux is \(r(|\partial_r w-ikw|^2-|\nabla_{\rm tan(sphere)}w|^2)+2\alpha\Re(\bar w\partial_r w)\), whose integral tends to zero by the outgoing expansion. Consequently \(\int_{\partial K}J[w]\cdot\nu\le0\). On the soft wall \(w=-I\) and \(\nabla w=-\nabla I+\nu q\). Substitution and integration on the interior of the solid for \(J[-I]\) give
\[
 E_K=\int_{\partial K}s|q|^2
 \ \le\ 2\Re\int_{\partial K}\bar I[\alpha+ik(r-d\cdot x)]q\,ds
       -2k^2\int_K(1-d\cdot x/r)\,dx .
 \tag{2}
\]
The point \(x=0\) introduces no distributional atom, as is seen by removing a small ball. The sign of the interior term improves the upper bound. It follows that \(E_K^{1/2}\le2\big(\int_{\partial K}[\alpha^2+k^2(r-d\cdot x)^2]/s\,ds\big)^{1/2}\). This derivation supplies all constants. [Morawetz and Ludwig](https://onlinelibrary.wiley.com/doi/abs/10.1002/cpa.3160210206) · [Spence's exterior DtN estimates](https://doi.org/10.1137/130932855)

In the plane a radial graph satisfies \(ds/s=(r/s)^2\,d\theta\). Thus \(s/r\ge\kappa>0\), \(K\subset B_h(c)\), and Cauchy–Schwarz in (1) give
\[
 E_K^{1/2}\le 2\kappa^{-1}\sqrt{\pi/2+3\pi k^2h^2},\qquad
 |B_K(v)|\le {2\pi\over\kappa^2}\sqrt{1+6k^2h^2}\ \sup_{B_h(c)}|v|.
 \tag{3}
\]
In particular the same coefficient bounds \(\|q\|_1\). If \(s\ge s_*>0\) then \(\|q\|_2\le E_K^{1/2}/\sqrt{s_*}\). One can retain the integrated squared trace along rays, replacing \(\sqrt{2\pi}\sup|v|\) in the weighted Cauchy–Schwarz step by \((\int\sup_{r\ {\rm admissible}}|v(c+r\omega)|^2\,d\theta)^{1/2}\).

For an independent data-dependent alternative, if a matching solid lies inside a trial curve \(\partial Q\) carrying the exterior continuation, integrate the ordinary Rellich flux \(J_0[U]=2\Re[(x\cdot\nabla\bar U)\nabla U]-x(|\nabla U|^2-k^2|U|^2)\). In two dimensions \(\operatorname{div}J_0=2k^2|U|^2\), so \(E_K\le\int_{\partial Q}J_0[U]\cdot\nu_Q\). Any known part of the enclosed fluid mass can be subtracted with coefficient \(2k^2\). For a matching strictly outer soft \(D\), this specializes to \(E_K=E_D-2k^2\int_{D\setminus K}|U_K|^2\).

An a posteriori estimate also follows. For any exact outgoing trial \(\tilde w\) with sources inside a given smooth star-shaped \(K\), set \(g=-(I+\tilde w)|_{\partial K}\), \(e=w-\tilde w\), \(z=\partial_\nu e\), \(b=x_\tau\cdot\nabla_\tau g+(\alpha-ikr)g\). Evaluating the outgoing inequality \(\int J[e]\cdot\nu\le0\) and completing the square yields
\[
 \int_{\partial K}s|z+b/s|^2\,ds
 \le \int_{\partial K}|b|^2/s+s(|\nabla_\tau g|^2-k^2|g|^2)\,ds .
\]
This certifies the error in a numerical wall pairing with the weighted norm of the beam trace, using only the trial residual and its tangential derivative.

## 2. Exact wrapped Gaussian, genuinely eccentric physical ellipse

Set \(k=1,\ f=100000\), take foci \((\pm f,0)\), and use incidence \(d=(0,1)\). Write elliptic coordinates \(x=(f\cosh u\cos\theta,f\sinh u\sin\theta)\). The true ellipse is one particular confocal ellipse with aspect ratio between \(1.9997\) and \(2\), specified below by a classical radial Mathieu zero. The hypothetical rival is any \(C^2\) soft radial graph about \(c=(f/2,0)\) contained in \(B_6(c)\) and satisfying \(s/r\ge1/2\). This includes translated ellipses with semiaxes \(6,2\) in every orientation. The trial disk itself has multiple Dirichlet eigenvalues below \(1\).

Let \(t=40/f^2\) and take \(p\) to be the ordinary heat kernel of the angular circle at time \(t\), centered at the minor-axis direction \(d\). This is the exactly normalized wrapped Gaussian with summands \((4\pi t)^{-1/2}\exp[-(\theta-\pi/2+2\pi m)^2/(4t)]\). On the trial disk,
\[
 |v(x)|\le e^{-t(f/2-6)^2}
       +{4\over3\sqrt\pi}(f/2+6)t^{3/2}+6t
       < 0.000046 .
 \tag{4}
\]
Indeed unwrap the angular integral to the real line about \(\pi/2\). Replacing \(-x_1\sin u+x_2\cos u\) by \(-x_1u+x_2\) costs at most \(|x_1||u|^3/6+|x_2|u^2/2\) inside the normalized Gaussian integral. Its moments are \(8t^{3/2}/\sqrt\pi\) and \(2t\), and the remaining Fourier Gaussian is explicit. Consequently (3) gives \(|B_K(v)|<0.018\).

For the **true lower bound**, let \(A=-\partial_\theta^2+f^2\cos^2\theta\) on the periodic angular circle and first use the real, unnormalized receiver \(p_A=e^{-tA}(d,\cdot)\). Write \(\lambda_j,\phi_j\) for its underlying operator \(A\)'s eigenpairs, in a real orthonormal basis of \(L^2(d\theta)\), simultaneously diagonalizing the translation by \(\pi\). The Helmholtz radial equation for order \(j\) is \(y''+[f^2\cosh^2u-\lambda_j]y=0\). Let \(R_j\) be its regular real radial solution and \(O_j=R_j+iY_j\) the outgoing companion with real part \(R_j\). For a soft wall at \(u=u_D\),
\[
 -\Im B_D(v_A)
 =8\pi\sum_j e^{-t\lambda_j}\phi_j(d)^2
             \left|{R_j(u_D)\over O_j(u_D)}\right|^2 .
 \tag{5}
\]
To verify normalization, the Herglotz wave with incoming density \(\phi_j\) separates by integrating the plane-wave kernel against the angular Mathieu equation in the direction variable. The two angular Mathieu operators in the integration and spatial variables agree on that kernel. The incident Herglotz wave is real or purely imaginary according to antipodal parity. Its outgoing stationary-phase part has far coefficient \(C_0\phi_j(\omega)\), \(C_0=\sqrt{2\pi}\,e^{-i\pi/4}\); the full outgoing counterpart to the real standing wave has twice this coefficient with the same incident normalization. The Dirichlet scattered far operator on this angular mode is therefore \(-2C_0(R_j/O_j)\phi_j\). Pairing with the heat kernel in (1) gives \(-8\pi i\sum e^{-t\lambda_j}\phi_j(d)^2 R_j/O_j\), and \(\Re(R_j/O_j)=|R_j/O_j|^2\). Reciprocity of this diagonal angular kernel, or smooth approximation of incidence \(\delta_d\), gives the same formula for the one prescribed plane wave. The heat trace converges absolutely by smoothing and \(|R_j/O_j|\le1\). [Separated Herglotz integral, formulas 28.28.2–3](https://dlmf.nist.gov/28.28) · [Radial Mathieu functions and Wronskians](https://dlmf.nist.gov/28.20)

The positive ground eigenfunction \(\phi_0\) attains its maximum at \(d\), hence \(\phi_0(d)^2\ge 1/(2\pi)\). For completeness, on the half period from a potential minimum to its neighboring maximum the potential increases strictly, with its mean between its endpoint values. The positive ground eigenvalue lies strictly between these endpoint values by the Rayleigh quotient and a constant test. Reflection gives zero derivative at both endpoints. In the ODE \(\phi_0''=(V-\lambda_0)\phi_0\), the sign changes once from negative to positive, so the derivative is negative in the open interval. Rotational symmetry by \(\pi\) then identifies the two maxima. A cosine Dirichlet test on \(|\theta-\pi/2|\le f^{-1/2}\), zero elsewhere, gives \(\lambda_0\le(1+\pi^2/4)f\).

Choose \(u_*= (\log 3)/2\), so \(\coth u_*=2\), and take \(u_D\) to be the first zero of the irregular companion \(Y_0\) at or beyond \(u_*\). The radial coefficient \(f^2\cosh^2u-\lambda_0\) is strictly greater than \(f^2/4\). Sturm comparison on \([u_*,u_*+2\pi/f]\) proves there is such a zero in the interval, and its Wronskian with \(R_0\) is nonzero. Hence the ground term in (5) gives \(|B_D(v_A)|\ge4e^{-t(1+\pi^2/4)f}\). This radius is defined by an ordinary real one-dimensional special-function root, including its choice of branch. The entire given interval has \(1.9997<\coth u\le2\), its semimajor axis is below \(1.16f\), and the resulting ellipse centered at the origin has \(s/r\ge 2ab/(a^2+b^2)\ge0.8\). The trial disk lies strictly inside every ellipse in this interval, for instance by the Cartesian ellipse equation.

It remains to replace \(p_A\) by the ordinary Gaussian \(p\) that is actually used in (4). Since \(V=f^2\cos^2\theta\ge0\), the parabolic maximum principle gives \(0\le p_A\le p\). Duhamel's formula and \(e^{-\sigma A}1\le1\) give
\[
 \int(p-p_A)\,d\theta=1-(e^{-tA}1)(d)
 \le\int_0^t(e^{s\partial_\theta^2}V)(d)\,ds
 ={f^2\over2}\int_0^t(1-e^{-4s})\,ds\ \le f^2t^2.
\]
The bound on the error in the true pairing is at most \(f^2t^2\,\|q_D\|_1\). Formula (3) for the true ellipse gives \(\|q_D\|_1<28f\). Therefore the same exact ordinary Gaussian beam satisfies
\[
 |B_D(v)|\ \ge\ 4e^{-40(1+\pi^2/4)/f}-28f^3t^2\ >3.54 ,
 \qquad \sup_K |B_K(v)|<0.018 .
\]
The two boundary contributions are genuinely unequal at the original frequency for a single plane-wave illumination. The same argument allows any prescribed fixed elliptic coordinate \(u_*>0\) by increasing \(f\); the radial companion has a zero within \(2\pi/f\), the true \(\|q_D\|_1\) is \(O_{u_*}(f)\), and one may take \(t=C/f^2\) with fixed sufficiently large \(C\). Choosing a confocal radius at a ground-companion zero is sufficient, and a strict neighborhood in that radius retains the margin.

**What worked.** The angular heat kernel of the separated ellipse makes all modal contributions have the same sign. The explicit conormal bound then controls the cost of replacing this auxiliary kernel by an ordinary Gaussian. The receiver is uniformly small on the full off-axis trial enclosure. **Limit.** The exclusion requires the stated confinement and star-angle bounds on possible smaller walls. It does not deduce those conditions for an arbitrary buried rival or determine a general obstacle from a single receiver.
