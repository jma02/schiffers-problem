# A measured near-disk tolerance at \(7.99\le kR\le8.01\)

Let \(D\) be a filled planar sound-soft \(C^2\) Jordan obstacle, with at least one boundary germ that is not real analytic. If
\[
 d_H(D,\overline B_R(c))\le 2.5\,10^{-7}R,\qquad
                         7.99\le kR\le8.01 ,
\]
then the full complex far field for **each prescribed single incident plane wave identifies \(D\) among all admissible sound-soft rivals**. The distance here is between the *closed materials*. The true obstacle may have arbitrarily small area, unbounded curvature across the class and no radial graph representation. The rival may have multiple components and no size or placement prior.

A larger, separate tolerance applies if \(\overline B_{(1-10^{-5})R}(c)\subset D\subset\overline B_R(c)\). In this case the entire band \(7.989\le kR\le8.011\) works. The true material may itself have several components in this sandwich if each connected wall component has a nonanalytic germ and the exterior is connected.

The qualitative statement that some filled-Hausdorff neighborhood works on an arbitrary compact band was already available, including for \(kR=8\). The result here supplies numerical material tolerances and a finite reproducible exterior-field certificate. It permits isolated exterior zeros. [Qualitative Hausdorff theorem](../scratchpad/planar-hausdorff-nonzero.md) · [Bounded-band result near ellipsoids](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/finite-regularity-near-ellipsoids.md)

## 1. A circuit of nonzero disk fields

For the unit disk let \(U_B\) be its total field, with the incident angle taken as zero. The [192-bit Arb checker](marked_disk_eight_check.py) proves the following statements throughout \(7.989\le k\le8.011\).

| Test set | Bound |
|---|---:|
| All full circles of radii \(r_j=1+3j/8,\ 1\le j\le32\) | \(|U_B|>.008\) |
| Transverse segment \(\theta=\pi/2,\ 11/8\le r\le13\) | \(|U_B|>.01\) |
| Entire region \(r\ge13\) | \(|U_B^s|<.992\) |
| Disk conormal on \(r=1\), in \(L^2(d\theta)\) | \(\|\partial_rU_B\|_2<21.30\) |

The first three tests make a connected unbounded set, dividing the fluid into bounded radial strips. The computation used 491 frequency-radius midpoint pairs and 127,529 terminal angular intervals. Independent radial intervals bound the transverse spoke. Rotating the circuit with the prescribed wave gives the same margins in every direction.

Here are details to reproduce the enclosures. Write \(H_n=H_n^{(1)}\), \(e_n=2-\mathbf1_{n=0}\) and \(a_n=e_ni^nJ_n(k)H_n(kr)/H_n(k)\), so that \(U_B=e^{ikr\cos\theta}-\sum a_n\cos(n\theta)\). Nicholson's integral gives decreasing \(|H_n(s)|\) in \(s>0\) and increasing modulus in \(n\ge0\). Sonine's bound controls the omitted orders \(n\ge37\) by \(2s^{37}/(37!(1-s/38))<10^{-20}\), where \(s=8.011/2\). For retained terms the total angular slope is at most \(kr+\sum n|a_n|\). The checker proves the lower bounds by midpoint enclosure with that slope on dyadic angular intervals of \([0,\pi]\), using disk reflection for the remaining half.

For real \(k\) in the band set \(A_n=\min(|J_n(8)|+.011,s^n/n!)\); the first term uses the integral bound \(|J_n'|\le1\). For \(n\ge1\), the order recurrences for \(H_n',J_n'\) give
\[
 |\partial_k a_n|\le2\big[A_{n+1}+(r+1+3n/7.989)A_n\big],
 \qquad |\partial_r a_n|\le2(k+n)A_n .
\]
For order zero the corresponding bounds are \(1+2(r+1),\,2k\), since \(|H_1(7.989)|<2|H_0(8.011)|\). Include \(r\) for the incident frequency derivative; on the transverse spoke its radial derivative vanishes. Summing the majorants gives the exact frequency and radial interpolation errors. At \(r=13\) use the derivative majorant on the sum of absolute scattered coefficients, then propagate each modulus to \(r\ge13\) by Nicholson. Finally the Wronskian and Parseval give
\(\|\partial_rU_B\|_2^2=(8/\pi)\sum e_n/|H_n(k)|^2\). Evaluate at \(8.011\) for an upper bound; the order recurrence gives at least sevenfold growth of \(|Y_n(8.011)|\) past order 36. The script checks this start and sums a geometric tail. [Hankel and Bessel bounds used in the earlier barrier proof](near-disk-exterior.md)

## 2. An exterior error bound with no curvature assumption

First normalize \(D\subset\overline B_1\) and \(\kappa=k\in[7.989,8.011]\). Write \(W=U_D-U_B\) with both totals extended by zero across their own solids. Thus \(W=U_D\) on \(B_1\), vanishes on \(D\), and is outgoing outside the unit circle. Put
\[
 I=\int_{B_1}|\nabla W|^2,\quad V=\int_{B_1}|W|^2,\quad
 T=\|W(1,\cdot)\|_{L^2(d\theta)},\quad Q=\|\partial_r U_B(1,\cdot)\|_2.
\]
The weak Green identity gives \(I-\kappa^2 V\le QT\). Indeed the normal derivative of the zero-extended comparison jumps by \(\partial_rU_B\) at \(r=1\), while the true boundary term vanishes when tested against \(W\). The remaining outgoing circle Dirichlet-to-Neumann term has nonpositive real part: its \(n\)-th multiplier is \(\kappa H_{|n|}'(\kappa)/H_{|n|}(\kappa)\), whose real part is the radial derivative of the logarithmic modulus. Equivalently one may test on a larger circle and subtract the Green identity of the free exterior annulus. This weak formulation permits contact between the true obstacle and the comparison circle.

For \(\overline B_{1-\delta}\subset D\), radial Cauchy–Schwarz yields \(T^2\le L I,\ V\le\delta L I\) with \(L=-\log(1-\delta)\). Consequently
\[
                   T\le QL/(1-\kappa^2\delta L).
\]
This step holds for arbitrary material in the shell.

For the more general filled-Hausdorff condition suppose \(D\) is connected and \(h\)-dense in \(\overline B_1\), \(h\le5\,10^{-7}\). The following estimates hold for **every** \(H^1\) function \(u\) on \(B_1\) vanishing on the solid in the Dirichlet sense, with \(I_u=\int_{B_1}|\nabla u|^2\):
\[
   \|u(1,\cdot)\|_2^2\le31h I_u,\qquad
                     \|u\|_{L^2(B_1)}^2\le310h^2 I_u.                  \tag{1}
\]
For each center \(y\in B_{1-2h}\), the material has a point within \(h\) and another further than \(2h\), using its density also at a far point of the disk. Its connectedness gives a material point on every circle about \(y\) of radius \(s\in[h,2h]\). Cut the circle there. Dirichlet Poincaré on an angular interval of length \(2\pi\) gives constant 4 on the integral of the squared angular derivative, hence a spatial factor \(4s^2\le16h^2\). Integrate first over the radii, then over centers in \(B_{1-2h}\). Each point of \(B_{1-4h}\) has the full annulus of centers, while each point on the energy side counts at most that annulus. Thus \(\|u\|^2_{L^2(B_{1-4h})}\le16h^2 I_u\). The proof applies first to smooth functions vanishing near the material, then by approximation; for the continuous zero-extended native field it also follows directly on almost every circle.

For \(1-6h\le r\le1-4h\), radial Cauchy–Schwarz gives \(\|u(1)\|_2^2\le2\|u(r)\|_2^2+2\log(1/r)I_u\). Average with weight \(r\,dr\) on that interval. Its mass is at least \(2h(1-6h)\) and \(-\log(1-6h)<7h\), proving the first inequality of (1). On \(1-4h\le r\le1\) one similarly has \(\|u(r)\|_2^2\le2\|u(1)\|_2^2+10hI_u\). The missing rim mass is at most \(8h\|u(1)\|_2^2+40h^2 I_u\), giving the second inequality. Applied to \(W\), the weak Green bound now gives \(T\le 31hQ/(1-310\kappa^2h^2)\).

To pass from this \(L^2\) trace to a pointwise bound out to infinity, the squared angular \(L^2\) norms of \(W\) and of \(\partial_\theta W\) each decrease with \(r>1\), by the outgoing Fourier–Hankel expansion. The first is at most \(T^2\). Take a radial cutoff \(\eta\) supported on \([1,1.3]\), equal to one on \([1.1,1.2]\), and linear on both other subintervals. The identity \(\int|\nabla(\eta W)|^2=\int(\kappa^2\eta^2+|\nabla\eta|^2)|W|^2\) bounds the total energy on the middle annulus by \((\kappa^2+100)(1.3^2-1)T^2/2\). Divide by \(\log(12/11)\) to bound the squared angular derivative norm at **all** \(r\ge1.2\). Cauchy–Schwarz on the angular Fourier series and \(\sum_{n\in\mathbb Z}(1+n^2)^{-1}\le1+\pi^2/3\) give
\[
 |W(r,\theta)|\le T\left[\frac{1+\pi^2/3}{2\pi}
      \left(1+\frac{(\kappa^2+100)(1.3^2-1)}{2\log(12/11)}\right)\right]^{1/2}.
\]
The checker gives a bound below \(.00450\) when \(\delta=10^{-5}\) and below \(.0070\) when \(h=5\,10^{-7}\). Thus the true \(U_D\) remains nonzero on the entire certified circuit in either case.

## 3. Excluding a rival from the first strip, including deep folds

If \(K\) matches, the unbounded common exterior \(G\) contains the circuit: a path on it from beyond both obstacles cannot first hit \(K\), by exterior field equality and the zero wall trace. For \(K\not\subset D\), a nonempty component \(\Omega\) of \(E_D\setminus\overline G\) meets its protruding interior material. The native field \(U_D\) vanishes on \(\partial\Omega\) by its own trace and the rival trace from \(G\). A nonzero real quadrature restricted to \(\Omega\) is a Dirichlet eigenfunction at \(\kappa^2\), by taking positive and negative level truncations before extending by zero. The chamber lies between consecutive circle barriers or entirely within \(B_{11/8}\).

For any annulus \(a<r<b\) the radial transformation \(v=\sqrt r\,u\) and interval Dirichlet Poincaré give \(\lambda_1\ge\pi^2/(b-a)^2-1/(4a^2)\). For consecutive circles the width is \(3/8\), so this exceeds \(\kappa^2\). For the innermost region in the core-ball case use \(a=1-\delta,\ b=11/8\); the same strict inequality holds at \(\delta=10^{-5}\).

In the filled-Hausdorff case the first chamber can penetrate far inside \(B_1\), so the simple annulus bound there would be invalid. Put \(b=11/8,\ s=1/200,\ P=\pi^2/(b-1+s)^2\). For a zero-extended chamber test \(u\), on \(1\le r\le b\) put \(v=\sqrt r\,u\) and extend \(v\) linearly from \(v(1)=u(1)\) to zero at \(1-s\), separately at each angle. Dirichlet Poincaré for this auxiliary radial function yields
\[
 (P-1/4)\int_{1<|x|<b}|u|^2
 \le \int_{1<|x|<b}|\nabla u|^2+s^{-1}\|u(1)\|_2^2 .
\]
Indeed \(\int_1^b|v'|^2=\int_1^b r|u_r|^2+\tfrac14\int_1^b |u|^2/r-\tfrac12|u(1)|^2\), using \(u(b)=0\). Applying (1) to the core energy, the factor on it after adding the interior mass is at most \(31h/s+310(P-1/4)h^2<1\). The whole chamber therefore has first eigenvalue at least \(P-1/4>68>\kappa^2\). Every protrusion is excluded.

Now \(K\subset D\). On a true wall touched by \(K\), nested exposed same-side contact propagates over that connected boundary. On any wall left untouched the physical field of \(K\) is real analytic across it and has zero Dirichlet trace along it. A smooth planar arc of the zero set of a nontrivial real Helmholtz field is analytic, including at critical zeros where the leading homogeneous harmonic has distinct tangent lines. This contradicts the nonanalytic mark. Each true wall is therefore present and the connected exterior assumption forces equality. [Contact propagation](../scratchpad/contact-audit.md) · [Analytic nodal wall germs](../scratchpad/nodal-marker-regularity.md)

To obtain the symmetric first assertion from the normalized result, translate and scale the reference to radius one. For \(\sigma=2.5\,10^{-7}\), the measured \(D\) is contained in \(\overline B_{1+\sigma}\). Dividing all lengths by \(1+\sigma\) gives a solid in \(\overline B_1\) with density radius at most \(2\sigma/(1+\sigma)<5\,10^{-7}\), and changes the wavenumber to \((1+\sigma)kR\in[7.989,8.011]\).

## A fixed asymmetric example

With the flat term set to zero at \(\theta=0\bmod 2\pi\), let
\[
       r(\theta)=1-10^{-6}
       \left(2+\sin^3\theta+\exp[-1/(1-\cos\theta)]\right).
\]
This positive smooth radius lies between \(1-4\,10^{-6}\) and one. It is analytic except at one point, where the exponential term has zero full jet but is positive nearby. At that mark \(r'=r''=0\) and \(r'''=-6\cdot10^{-6}\). Thus the arclength derivative of signed curvature there is nonzero. Any isometry preserving this bounded solid fixes its unique mark and preserves its inward normal. The only possible nonidentity isometry is reflection in the normal there, which would give zero arclength curvature derivative. This obstacle has no nontrivial rigid symmetry and is identified at every frequency in the larger stated band against arbitrary rival geometry.

**What worked.** Finite nonzero curves transfer through an explicit outgoing-disk energy bound; the connected solid supplies the required trace control even if it has arbitrarily little area. The artificial inward radial extension closes the one gap in the circuit through which a discrepancy chamber could otherwise reach the center. **Where the experiment stops.** For a completely analytic nearby true wall, this calculation forces every rival to be contained but allows a strictly buried rival. It gives no numerical tolerance for arbitrary high-frequency bands.
