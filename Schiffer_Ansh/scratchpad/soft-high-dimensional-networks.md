# Fixed-thickness curved carriers in dimension at least four

Scale distance by \(k\), so that the frequency is one and every thickness below is electrical. Fix \(n\ge4\) and \(0<q<(n-1)/2\). Let \(\Gamma\) be compact, of any diameter at least one. Assume there is a positive measure \(\lambda\) supported on \(\Gamma\) and constants \(A,a>0\) such that
\[
  \lambda(B(x,r))\le A r^q\quad(x\in\mathbb R^n,\ r>0),\qquad
  \lambda(B(y,r))\ge a r^q\quad(y\in\Gamma,\ 0<r\le1).
\]
There is a positive \(b=b(n,q,A/a)\) such that **every admissible sound-soft solid in the \(b\)-neighborhood of \(\Gamma\)** is identified against every soft rival at every incidence. This thickness is independent of diameter, total material, orientation and curvature. It permits arbitrarily long curved and branching wires with \(q=1\) in every \(n\ge4\), without requiring that the wire lie in a straight cylinder. For \(q=2\) it also permits arbitrarily wide curved two-dimensional carriers when \(n\ge6\).

## Experiment 1. Positive bounds for the auxiliary Helmholtz potential

Let \(N=c_n r^{2-n}\), let \(Y\) be the positive unit-mass Yukawa fundamental solution of \(1-\Delta\), and let \(G\) be the outgoing fundamental solution of \(-\Delta-1\). Write \(s=(n-1)/2\) and
\[
     J(r)=(N-Y)(r)+(1+r)^{-s}.
\]
This \(J\) is the Newtonian potential of a positive measure. For \(N-Y=N*Y\) this follows from the resolvent identity. The second summand has negative Laplacian of positive sign, proportional to \((n-1+(n-2-s)r)/[r(1+r)^{s+2}]\). There is no point mass at zero, and the radial Newton representation follows by integration, since it decays to zero. The representing measure need not have finite total mass; its Newton potential is finite off any kernel singularities.

There is \(C_n\) with \(|G|*Y\le C_n J\). Indeed \(|G(r)|\le C_n N(r)\) for \(r\le1\) and \(|G(r)|\le C_n(1+r)^{-s}\) for \(r\ge1\) by the real-axis Hankel estimates. For the convolution the first comparison uses \(N*Y=N-Y\). The second uses \((1+|x-y|)^{-s}\le(1+|x|)^{-s}(1+|y|)^s\) and finite polynomial moments of the Yukawa kernel.

Let \(p=N*\mu_K\) be the equilibrium potential of the proposed true solid \(K\). If \(p\le N*\nu\) for any positive comparison charge, then \(J*\mu_K\le J*\nu\) by positivity of the Newton representation. In particular, if \(\|J*\nu\|_\infty\) is sufficiently small depending only on \(n\), the solid is uniquely determined. For completeness put
\[
  H=\|(N-Y)*\mu_K\|_\infty,\qquad B=\||G|*Y*\mu_K\|_\infty .
\]
The screened Dirichlet extension \(V[f]\) of a wall trace satisfies both \(|V[f]|\le p\|f\|_\infty\) and \(|V[f]|\le (Y*\mu_K)\|f\|_\infty/(1-H)\). Its outgoing comparison correction \(2G*V[f]\) costs at most \(2B\|f\|_\infty/(1-H)\). Take \(H,B<1/20\) and invert the continuous trace equation by a convergent geometric series. The scattered field has modulus less than one outside \(\{p\ge1/2\}\). The harmonic minimum principle gives a connected exterior for this level set. On the level set \(Y*\mu_K\ge1/2-H\), yielding \(\|N*\mathbf1_{\{p\ge1/2\}}\|_\infty\le H/(1/2-H)<1\). The Newton form inequality excludes all discrepancies at frequency one. [Yukawa proof](soft-yukawa-comparison.md) · [All-dimensional formulation](soft-planar-yukawa-clouds.md)

**What worked.** The added far-distance weight is itself a positive Newton potential exactly in the dimensional range needed here. Geometric majorants can be used before the physical charge is known. **Limit.** The constants in the outgoing kernel comparison depend on dimension.

## Experiment 2. Compare with a smoothed measure on the carrier

For \(0<b<1/8\) let \(\lambda_b\) be the convolution of \(\lambda\) with normalized volume on \(B_b\). If \(x\) is within \(b\) of \(\Gamma\), choose a nearest \(y\). All the mass initially in \(B(y,b)\) is within \(3b\) of \(x\) after smoothing. Consequently \(m_b=\inf_{K}N*\lambda_b\ge c_n a b^{q+2-n}\). Here \(q<n-2\), so this tends to infinity as \(b\downarrow0\). Positive comparison gives \(p\le N*\nu\) with \(\nu=\lambda_b/m_b\).

At scales \(r\ge b\), \(\lambda_b(B(x,r))\le C_q A r^q\). At scales \(r<b\), its density is at most \(C_n A b^{q-n}\). The contribution of \((1+r)^{-s}\) is bounded by \(C_{n,q}A\) uniformly in diameter, by dyadic summation on \(r\ge1\) since \(q<s\).

For \(r\ge1,\ (N-Y)(r)\le N(r)\le C_n r^{-s}\); this contributes the same convergent tail. For \(r\le1\) the localized Newton convolution \(N*Y\) is at most \(C_n r^{4-n}\) if \(n>4\) and at most \(C(1+|\log r|)\) if \(n=4\). To see this, split its integral into the balls of radius \(r/2\) about zero and about the observation point, the remaining region at distance \(O(r)\), dyadic shells from \(2r\) to unit radius, and the exponentially decaying tail. On a shell of radius \(u\ge2r\) the local integrand contributes at most \(C_n u^{4-n}\) per dyadic scale. Using the growth bound and the small-ball density now gives
\[
 \|J*\lambda_b\|_\infty\le C_{n,q} A
 \begin{cases}
  1, & q>n-4,\\
  1+|\log b|, & q=n-4,\\
  b^{q+4-n}, & q<n-4 .
 \end{cases}
\]
For \(n=4,\ q>0\), the logarithmic kernel is summable against the given growth. Dividing by \(m_b\) makes all three bounds tend to zero, in the last case as \(b^2\). This proves the asserted diameter-independent result. At the borderline \(q=s<n-2\) the same argument up to the carrier diameter \(D\) adds \(C A\log(2+D)\) to the numerator instead of a uniform far bound, with the tail beyond \(2D\) bounded using total mass. This gives a logarithmic dependence on diameter in the required inverse thickness.

**What worked.** Smoothing the reference measure at the actual tube width makes the correction potential finite even when the unsmoothed charge has a singular near field. **Limit.** The lower and upper mass-growth constants are uniform across the permitted carriers. They restrict how densely different branches can pack.
