# Uniform wall-conormal oscillation for every incidence on the 2:1 ellipse

Let \(D=\{x^2+4y^2<1\}\). For the sound-soft total field with incident wave \(e^{ik d\cdot x}\), take \(6.85176334\le k\le6.85176341\). For **every** \(d\in S^1\) and **every** real \(\gamma\), \(\operatorname{Re}(e^{i\gamma}\partial_\nu U_{k,d})\) has at least six strict cyclic sign reversals on \(\partial D\). For each \(d\), there exists a phase for which this holds with **ten** reversals throughout the frequency interval. The ellipse has an interior Dirichlet eigenfrequency within that interval. [Exact spectral calculation](ellipse-transverse-spectrum.py)

## Experiment 1. Check the effect of rotating the plane wave

The [direction scan](ellipse-flux-directions.py) tested 129 directions in the first quadrant and 128 phases at the central frequency \(k_c=6.851763375\). At an angular conormal-density threshold of \(0.12\), the minimum sign count across both parameters was six. For each direction, the best tested phase gave at least ten. Moving to threshold \(1\) reduced these numbers to two and four.

**What worked.** The scan identified the margin needed for a proof covering the entire circle of directions. Since the ellipse is invariant under both axis reflections, directions in the first quadrant suffice. For oblique incidence the witnesses must be located on the full wall.

## Experiment 2. Enclose every incident direction

Parameterize directions as \(d_\alpha=(\cos\alpha,\sin\alpha)\). At angular nodes \(\alpha_j=j\Delta\), with \(\Delta=\pi/256\) and \(-1\le j\le129\), select 96 weights \(g_m^{(j)}\) using the same source locations as in the [axial certificate](ellipse-flux-certificate.md). The exact dyadic weights satisfy \(A_0=\max_j\sum_m|g_m^{(j)}|<76.713\). At \(k_c\), the largest rigorous residual over all 131 directions and 1024 wall nodes was below \(1.85\,10^{-14}\).

For \(\alpha\in[\alpha_i,\alpha_{i+1}]\), \(0\le i<128\), interpolate the weights cubically through nodes \(i-1,i,i+1,i+2\). Write the four real Lagrange weights as \(L_j(t)\), \(t=(\alpha-\alpha_i)/\Delta\). The outside two are \(-t(1-t)(2-t)/6\) and \(-(1+t)t(1-t)/6\), and the inside two are nonnegative. Thus \(\sum_j|L_j(t)|=1+t(1-t)\le5/4\). The comparison field uses the exact incident wave at \(\alpha\) and the interpolated outgoing coefficients, with total coefficient norm \(A\le5A_0/4\).

For \(E(\alpha,\theta)=e^{ik_c p(\theta)\cdot d_\alpha}\), write \(T_n\) for a bound on \(|\partial_\alpha^n E|\). All derivatives of \(ik_cp\cdot d_\alpha\) have modulus at most 7. The exponential derivative formula gives \(T_0,\ldots,T_4\) bounded by \(1,7,56,497,4809\), respectively. The same four-derivative bound on the tangentially differentiated incident trace or on the incident angular conormal density is
\[
   7[1+4\cdot7+6\cdot56+4\cdot497+4809]=50134 ,
\]
by Leibniz and \(|p'|,|N|\le1\), where \(N=(\cos\theta/2,\sin\theta)\). A four-point cubic interpolates any one of these functions with error at most its fourth derivative bound times \(\Delta^4/24\). Indeed the product \((1+t)t(1-t)(2-t)\le1\). For complex functions the divided-difference integral on the four-simplex gives the same absolute error bound. Equivalently apply the real formula to every scalar projection.

Let \(e\) denote the common grid bound at the angular nodes, with Fourier tails \(T,T_1\), degree \(n=255\), and strip bound \(10^{11}\) as in the axial proof. The same strip bound works here since \(A_0<77\) and the continued incident wave is bounded throughout the wall strip by \(e^{10}\). Put \(b=\Delta^4/24\), \(\delta=3.5\,10^{-8}\). Linearity in the outgoing coefficients and the interpolation bound give full-band residual bounds
\[
 F_0=\tfrac54(3e+4T)+4809b+\delta(1+A),\qquad
 F_1=\tfrac54[3n(e+T)+T_1]+50134b+\delta(8+8A).
\]
For the frequency extension use \(|p\cdot d|,|p'\cdot d|,|N\cdot d|\le1\). The checker gives \(F_0<7.94\,10^{-6}\), \(F_1<7.46\,10^{-5}\), and the uniform \(L^2(ds)\) normal error \(P<0.002620\).

**What worked.** Interpolation in incidence angle avoids recomputing a scattering solution for each direction in a continuum. Its error only involves fourth derivatives of the known incident field, since the outgoing part depends linearly on the chosen weights. Piecewise cubic interpolation keeps the coefficient norm below \(1.25 A_0\).

## Experiment 3. Enclose the phase and angular-window signs together

Use 256 disjoint windows of half-width \(h=1/1024\), centered at \(\theta_j=2\pi j/256\). At each center form the cubic interpolant \(I Q^a(k_c)\) of the four angular conormal-density samples for adjacent incidences. Throughout the central incidence interval, the true physical window mean differs from that cubic by at most
\[
  P/\sqrt{2h}
  +\frac{h^2}{6}
      \left[500+\frac{7A}{4}
        (49\cdot14+7\cdot5\cdot11+2\cdot7\cdot11\cdot5+2\cdot331)\right]
  +\delta(8+8A)+50134b < .12618 .
\]
The first two terms are the \(L^2\) transfer and symmetric-window Taylor error. The third bounds the frequency variation. The fourth accounts for the interpolated incident conormal at \(k_c\). The outgoing contributions are the same as in the [axial derivative estimates](ellipse-flux-certificate.md). For the angular second derivative of \(Q_{\mathrm{inc}}=ik(N\cdot d)e^{ikp\cdot d}\), the product rule gives \(7(1+2\cdot7+7+7^2)=497<500\), uniformly in direction.

For the cubic with complex nodal values \(z_0,z_1,z_2,z_3\), ordered from \(i-1\) to \(i+2\), the Bernstein controls on the central interval are
\[
 z_1,\quad z_1+\tfrac13(-z_0/3-z_1/2+z_2-z_3/6),\quad
 z_2-\tfrac13(z_0/6-z_1+z_2/2+z_3/3),\quad z_2 .
\]
Their real and imaginary interval hull encloses the entire interpolant. The checker rotates this rectangle with Arb for each of 128 closed phase boxes spanning \([0,\pi]\). A window is counted only when its projected mean has strict sign after including all errors. Ordered cyclic signs change at least six times on every direction/phase box. On every one of the 128 direction intervals some phase box has at least ten changes. Each strict mean is witnessed by a point in its arc. Reflections transfer these conclusions to all directions.

**What worked.** Bernstein control points enclose each interpolation interval without having to bound the derivatives of a computed conormal with respect to incidence. The phase interval test remains strict despite Fourier interpolation, frequency variation and the normal-trace error. This computation only covers the specified frequency interval and ellipse. [Verifier](ellipse-flux-all-directions.py) and [run output](ellipse-flux-all-directions.log)
