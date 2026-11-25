# Weaker angular decay certificates identify a ball from one traveling wave

Fix \(n\ge2\), \(k>0\), a real incident unit direction, and a nonempty bounded \(C^2\) sound-soft obstacle with connected exterior. Let \(a_\ell=\|\Pi_\ell F_c\|_{L^2(S^{n-1})}\) be the degree-\(\ell\) spherical harmonic norm of its one measured far field centered at a trial point \(c\). Centering means multiplying the laboratory column by \(e^{ikc\cdot(\omega-d)}\). Each of the following conditions characterizes a ball centered at \(c\) in the indicated dimensions.

* In every dimension it suffices that for some \(C<\infty,\ 0\le a<4\),
\[
 a_\ell\le C^{\ell+1}\frac{(\log(\ell+2))^{a\ell}}{(\ell!)^2}.
 \tag{1}
\]
* In odd dimensions \(n\ge3\) it suffices that \(\liminf_{\ell\to\infty}[-\log a_\ell]/\log(\ell!)\ge2\), with \(-\log0=+\infty\). Equivalently for every \(s<2\) one has \(a_\ell\le C_s^{\ell+1}/(\ell!)^s\).

The usual centered ball partial waves satisfy these bounds by the fixed-argument asymptotics of \(J_{\ell+(n-2)/2}(kR)/H_{\ell+(n-2)/2}^{(1)}(kR)\). The number and normalization of harmonics in each degree cost only polynomial factors. Below we prove the converses. No boundary regularity assumption on the rival beyond admissibility enters the test. [Ball expansion and the finite-type two-factorial criterion](../Schiffer_Ansh/scratchpad/variants/radiation/angular-decay-all-dimensions.md)

## In every dimension

Translate and rescale to \(c=0,\ k=1\). On any real meridian plane through the incident axis take angular coordinates \(b,u\) with \(b=d\cdot\omega,\ b^2+u^2=1\). Let \(r=e^\lambda\) and \(p=(n-1)/2\). The outgoing total and its real-space conjugate have meridian representations
\[
 e^{-ir}U_+=e^{ir(b-1)}+r^{-p}A_+,\qquad
 e^{ir}U_-=e^{-ir(b-1)}+r^{-p}A_- .
 \tag{2}
\]
They are holomorphic on the product of the \(\lambda\)-plane and the angular conic. On a compact logarithmic radial set, each fixed-order starting radial Hankel function and its adjacent order are bounded. The order recurrence then costs at most \(C^{\ell+1}\ell!\). The spherical harmonics restricted to the meridian have Laurent modes from \(-\ell\) to \(\ell\) in \(b+iu\); their sizes on both sheets are at most \(C^{\ell+1}(1+|b|)^\ell\) by the real addition theorem and \(|b\pm iu|\le2(1+|b|)\). These bounds and (1) give normal convergence and compact-base angular log growth \(O((1+|b|)\log^a(2+|b|))\). They give a real analytic continuation throughout real punctured space by termwise angular derivatives on real annuli and ellipticity. [Meridian construction](../Schiffer_Ansh/scratchpad/angular-decay-characterizes-ball.md)

Use any closed sector \(|\arg r|\le\beta<\pi,\ R=|r|\ge R_0\), on the physical radial determination. Write \(B=2+|b|\). The sharper uniform estimate is
\[
 \log^+|A_\pm|\le C_\beta\left(1+\sqrt B\log^{a/2}(2+B)
       +(B/R)\log^a(2+B/R)\right).
 \tag{3}
\]
Indeed the fixed-order outgoing and incoming Hankel asymptotics, after removing their respective exponentials, both hold on this closed sector. In the degree recurrence the maximum of adjacent normalized radial amplitudes grows at most by \(1+C(j+1)/R\) at the \(j\)-th step. The product of these factors is at most \(C^{\ell+1}(1+\ell!/R^\ell)\), by bounding it by \((1+C(\ell+1)/R)^\ell\) and using Stirling's inequality. The two resulting series have terms
\[
 (CB)^\ell\frac{\log^{a\ell}(\ell+2)}{(\ell!)^2},\qquad
 (CB/R)^\ell\frac{\log^{a\ell}(\ell+2)}{\ell!}.
\]
In general the log of the sum with \((\ell!)^{-h}\), \(h=1,2\), and argument \(z\ge0\) is \(O(1+z^{1/h}\log^{a/h}(2+z))\). Set \(M=C_1(1+z^{1/h}\log^{a/h}(2+z))\). For \(\ell\le M\) bound the logarithm weight by its value at \(M\) and use \(\sum v^\ell/(\ell!)^h\le e^{h v^{1/h}}\). For \(\ell>M\), Stirling and the eventual decrease of \(\log^{a/h}(\ell+2)/\ell\) give geometric tails on choosing \(C_1\) sufficiently large. This proves (3). [Hankel recurrence](https://dlmf.nist.gov/10.6) [Sectorial Hankel asymptotics](https://dlmf.nist.gov/10.17)

Multiply each expression in (2) separately over the two angular sheets. The products descend holomorphically to \((\lambda,b)\in\mathbb C^2\), also at \(b=\pm1\). Denote the first product by \(H\). On any far sector \(H(\lambda,1)\to1\) uniformly by (3). Suppose a closed irreducible common-zero curve \(Y\) carries nonconstant \(\lambda\). Its angular fiber \(b_j\) is discrete, counted with intersection multiplicities. On the complement of the discrete set \(Z=\{\lambda:H(\lambda,1)=0\}\), the traces
\[
 S_q(\lambda)=\sum_j (b_j-1)^{-q},\qquad q=2,4,\ldots,
\]
are holomorphic. Here are the estimates needed in the holomorphic trace lemma. On compact base sets outside \(Z\), normalize the divisor by \(H(\lambda,1)\), so the fiber origin \(b-1=0\) has value one. Jensen gives \(O(T\log^a(2+T))\) zeros on fiber disks of radius \(T\ge1\). After rescaling \(b-1=Tv\), the local area of the full zero divisor on compact product sets is \(O(T\log^a(2+T))\) by the same compact log growth and Poincaré–Lelong: the centered circular means of log modulus are nonnegative, controlling its local negative integral by its positive integral. A fixed smooth cutoff in \(v\) then yields distributional \(\bar\partial\) error \(O(T^{1-q}\log^a(2+T))\) from Stokes on the rescaled curve as in the referenced proof. Dyadic tail bounds and continuity at finite branching identify the holomorphic traces. [Closed-current trace argument](../Schiffer_Ansh/scratchpad/soft-disk-angular-fibers.md)

Fix \(\theta\) with \(1/2<\theta<1\) and \(a\theta<2\). Choose the sector half-angle \(\beta\) so that \(\pi/(2\theta)<\beta<\pi\), leaving room for a slightly smaller half-angle with the same strict inequality. Put \(x=\Re\lambda=\log R,\ f_j=r(b_j-1)\). On the whole far sector \(|b_j-1|\ge1\) for \(R\) sufficiently large, because bounded \(b\) in (3) makes both scattered amplitudes small whereas one signed incident exponential has magnitude at least one. At a common zero, (2) and (3) bound \(e^{|\Im f_j|}\), even if the two equations hold on different sheets. For \(B_j\le\exp(R^\theta)\) this gives
\[
             |\Im f_j|/|f_j|\le C R^{-\delta}
 \quad\text{for some }\delta>0 .
 \tag{4}
\]
Indeed \(B_j\asymp |b_j-1|\) on these zeros, \(\log^{a/2}(2+B)/\sqrt B\) is bounded, and the last term of (3) divided by \(R B\) costs \(O(R^{a\theta-2})\).

Uniform Jensen on the same sector gives for \(T\ge1\) the convenient upper bound \(N(T)\le C R T^{3/2}\) for the count within \(|b-1|\le T\). The incident log growth is \(O(RT)\), (3) is bounded by \(C T^{3/2}\) there after adjusting constants, and the normalizing \(H(\lambda,1)\) is bounded away from zero. Dyadic summation implies that the terms of the holomorphic trace
\[
       T_q(\lambda)=e^{-q\lambda}S_q(\lambda)=\sum_j f_j^{-q}
\]
with \(B_j>\exp(R^\theta)\) have total absolute value at most \(E(x)=C_q\exp(-c_q e^{\theta x})\). The whole trace tends uniformly to zero, since \(|b_j-1|\ge1\) and the same bound gives \(O(R^{1-q})\). By (4) each remaining term, for fixed even \(q\), lies in the cone \(\Re z\ge0,\ |\Im z|\le C_q e^{-\delta x}\Re z\). Therefore \(T_q=h+ig\) satisfies
\[
 h\ge-E(x),\qquad |g|\le C_q e^{-\delta x}|h|+C_q E(x).
 \tag{5}
\]

On any slightly narrower sector, apply Harnack on a fixed disk of radius \(s>0\) in \(\lambda\) to the nonnegative harmonic function \(h+E(x-s)\), where \(x\) is the center's real part. It bounds \(\sup|h|\) on the half-disk by \(C(|h(\lambda)|+E(x-s))\). Apply (5) and the harmonic gradient estimate for \(g\) to this half-disk. Cauchy–Riemann gives
\[
       |\partial_x h(\lambda)|
            \le C e^{-\delta x}|h(\lambda)|+C E(x-s).
\]
Since \(h\to0\) uniformly, integration backwards from infinity and Grönwall's inequality yield \(|h|\le C\exp(-c'e^{\theta x})\). The same bound for \(g\) follows from (5). On that narrower sector \(T_q(\log r)\) is holomorphic and decays as \(O(\exp(-c'|r|^\theta))\). Its opening is greater than \(\pi/\theta\). Watson's uniqueness theorem gives \(T_q=0\). For example the substitution \(w=r^\theta\) gives a holomorphic function in a sector wider than a half-plane decaying as \(e^{-c'|w|}\), precisely the order-one theorem. [Gillam and Gurarii on Watson uniqueness](https://arxiv.org/abs/math/0508425)

It follows that every even \(S_q\) vanishes on all of \(\mathbb C\setminus Z\). For any one such base fiber the meromorphic function \(\sum_j((b_j-1)^2-z)^{-1}\) has these moments as its Taylor coefficients. Every occupied squared coordinate contributes a genuine pole with residue minus a positive integer. The identically zero function therefore makes the fiber empty. A nonconstant holomorphic projection on the normalization of \(Y\) cannot be contained in the discrete \(Z\). Thus every common-zero curve has constant radial coordinate. [Meromorphic fiber test](../Schiffer_Ansh/scratchpad/soft-disk-angular-fibers.md)

Any physical wall intersects the open transverse meridian planes in zero arcs of this continued field. Such arcs consequently have constant radius, which then gives zero around their entire meridian circle by analyticity. All resulting radii belong to the same closed discrete set of positive zeros on the incident axis. Transverse points are dense away from that axis: otherwise the meridian tangent directions \(d\) and the transverse radial vector are both tangent to the wall on an open patch, and their flows give an open zero disk in a meridian, contradicting the incident wave at real infinity. Continuity puts every wall radius in that discrete set together with zero. Connected boundary components must each be whole concentric spheres, and connected exterior permits just one. This proves the converse in (1).

## Odd dimensions at the limiting factorial exponent

Write \(t=1/r\). In odd dimensions \(p=(n-1)/2\) is integral and the normalized radial Hankel factors at each harmonic degree are polynomials in \(t\), with bound \(C^{\ell+1}\ell!(1+|t|)^{\ell+p-1}\). Under the limiting exponent assumption, for every \(Q>1\) choose the factorial exponent \(s=1+1/Q\). The convergent meridian amplitudes in (2) are entire in \(t\) and the angular conic, with
\[
  \log^+|A_\pm(t,b,u)|\le C_Q(1+|t|)^Q(1+|b|)^Q.
\]
This follows by summing the degree series with denominator \((\ell!)^{1/Q}\); Stirling bounds its log by \(O(1+z^Q)\) at argument \(z\). As in the odd-dimensional ball proof, form the entire sheet product \(H_0=\prod_{u,u'}(1-t^{2p} A_+(t,b,u)A_-(t,b,u'))\), where each factor runs independently over the two conic sheets. Thus \(H_0(0,b)=1\), all joint zeros lie on its divisor, and the same log bound holds for \(H_0\). A joint irreducible curve under consideration is closed in finite \((t,b)\), since it misses \(t=0\), and lies as a reduced component of this divisor. Its projection onto \(b\) is nonconstant unless \(b\) is fixed; a constant-\(b\) curve is already impossible since \(H_0(0,b)=1\). Count \(r_j=1/t_j\) in its radial fiber at each \(b\).

For every fixed even \(q\ge4\) take \(Q>1\) sufficiently close to one that \(Q(q+1)<q+2\) and \(2+2Q<q+1\). The same closed-current radial trace proof gives an entire function \(S_q(b)=\sum_j r_j^q\). Indeed the fiber count for \(|t|\le T,\ T\ge1\), is \(O((1+|b|)^Q T^Q)\) by Jensen centered at zero, and the global curve area in a two-complex-dimensional ball of radius \(T\) is \(O(T^{2+2Q})\) by Jensen–Lelong and \(H_0(0,0)=1\). A radial cutoff derivative costs \(O(T^{-1})\), so its Stokes error for the holomorphic weight \(t^{-q}\) is \(O(T^{1+2Q-q})=o(1)\); convergence and continuity follow by the slice count. [Original radial moment proof](../Schiffer_Ansh/scratchpad/sphere-trace-audit.md)

For \(|r_j|\ge1\), the two exponential equations (2) give \(|\Im((b-1)r_j)|\le C_Q(1+|b|)^Q\), and the count of such points is \(O((1+|b|)^Q)\). The other roots satisfy \(|\Im((b-1)r_j)|\le(1+|b|)|r_j|\) and their \(q\)-th powers sum by the same dyadic count. Combining these estimates yields
\[
 \sum_j |\Im((b-1)r_j)|^q\le C_q(1+|b|)^{Q(q+1)}.
\]
For even \(q\), \(\Re z^q\ge c_q|z|^q-C_q|\Im z|^q\), by separating a narrow cone around the real axis. Thus the real part of the entire function \((b-1)^qS_q(b)\) has a polynomial lower bound of exponent \(Q(q+1)<q+2\). Borel–Carathéodory and Cauchy's formula make it a polynomial of degree at most \(q+1\). It has a zero of order at least \(q\) at \(b=1\), so \(S_q(b)\) is affine.

At each \(b\) form \(L_b(z)=\sum_j r_j^4/(1-zr_j^2)\), normally convergent off its discrete poles. The even moments just proved affine are its Taylor coefficients, hence \(L_b=(1-b)L_0+bL_1\) by meromorphic continuation in \(z\). Every distinct nonzero \(r_j^2\) gives a pole with nonzero residue, so all \(r_j^2\) belong to a fixed countable set. The connected curve must have constant radius. The same physical meridian argument finishes the ball characterization. In particular for each nonball and each trial center in odd dimensions there is a strict positive gap below two in the limiting lower factorial exponent. The gap may depend on the column and the center.

In three dimensions this closes an endpoint in the inverse problem for bodies of revolution. If the same traveling-wave column has \(m\ge2\) distinct candidate nonaxial revolution axes, they meet at a common point \(c\), and its coefficients there satisfy \(a_\ell\le C_m^{\ell+1}/(\ell!)^{2-1/m}\). Thus even a countably infinite candidate-axis set forces a centered ball without a logarithmic capacity assumption or uniform control of the constants \(C_m\). For a nonspherical physical generator the measured exponent \(\beta_c=\liminf[-\log a_\ell]/\log(\ell!)\) always gives the finite bound \(m\le\lfloor1/(2-\beta_c)\rfloor\) when at least two axes occur. [Multiple-axis interpolation and common-center theorem](../Schiffer_Ansh/scratchpad/many-axis-factorials.md)
