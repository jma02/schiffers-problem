# A positive medium cannot realize a transparent radial-amplitude traveling wave

Can a nonzero positive effective potential of perforated soft solids be invisible to one traveling plane wave? This experiment tests the inverse-design construction in which the total-field amplitude is prescribed radially and its phase is obtained by current conservation. Let \(k>0,\ n\ge2\), and let \(V\) be a smooth real compactly supported nonnegative potential. Suppose the total field satisfies \((\Delta+k^2)u=Vu\), equals \(e^{ik d\cdot x}\) outside a ball, and has radially symmetric modulus about some center. Then \(V=0\). The potential itself is allowed to depend on angle. Translate about the chosen center and absorb a constant incident phase.

## Experiment 1. The radial current fixes the angular phase

Let \(A(r)=|u|\). It is identically one outside a measuring ball. On its outermost positive annulus \(r_0<r<\infty\), it is smooth and the phase lifts globally, since for \(n\ge3\) this annulus is simply connected and in \(n=2\) the phase winding of the exterior traveling wave around a circle is zero. Write \(u=Ae^{ik\phi}\). The equations become
\[
   \operatorname{div}(A^2\nabla\phi)=0,\qquad
   V=\frac{\Delta A}{A}+k^2(1-|\nabla\phi|^2).
\]
The spherical harmonic coefficients of \(\phi\) solve independent second-order radial ODEs since \(A\) is radial. At any radius outside the support, its value and derivative are those of \(d\cdot x\). ODE uniqueness gives \(\phi=f(r)\,d\cdot\widehat x\), with
\[
  (r^{n-1}A^2 f')'=(n-1)r^{n-3}A^2 f,\qquad f(R)=R,\quad f'(R)=1. \tag{1}
\]
The endpoint terms needed at the inner edge follow directly from \(C^1\) regularity, even if \(A\) vanishes there. On the incidence ray the modulus of \(\partial_r u\) bounds \(k|Af'|\). At an equatorial point differentiation in the physical unit tangent direction \(d\) gives \(ikAf/r\). In particular \(|Af|\le Cr\) towards the center. At a positive-radius sphere of zeros every tangential derivative of \(u\) vanishes, so \(Af\to0\) there by continuity. In all cases
\[
  r^{n-1}A^2 f'\to0,\qquad r^{n-1}A^2 f'f\to0.
\]
For the first limit use \(A(r_0)=0\) when \(r_0>0\), and bounded \(A\) and \(n\ge2\) at the center. For the second use the estimates of the two products \(Af'\) and \(Af\).

Multiplying (1) by the negative part of \(f\) and integrating between that endpoint and \(R\) gives \(f\ge0\). The endpoint term vanishes by the second limit; one can integrate first from \(r_0+\epsilon\) and take the limit of the nonnegative terms. Interior uniqueness in (1) gives \(f>0\). Integrating (1) from the inner endpoint using the first limit then gives \(f'(r)>0\) throughout the positive annulus.

**What worked.** Spherical harmonics separate the weighted conductivity equation for the phase, even though the Schrödinger potential need not be radial. The current vanishes at a nodal inner endpoint, so the radial phase profile retains its sign and monotonicity.

## Experiment 2. Comparison in the reverse radial variable

Put \(s=f/r\) and \(t=R-r\), using a dot for \(d/dt\). At any equatorial point \(d\cdot\widehat x=0\) the phase gradient has magnitude \(s\). Write \(W(r)\) for the value of \(V\) there, which the phase formula makes independent of the equatorial point. Nonnegativity gives \(W\ge0\). The two equations become
\[
 \ddot A=\frac{n-1}{r}\dot A+\big(k^2(s^2-1)+W\big)A,\qquad
 \ddot s=\frac{n+1}{r}\dot s+\frac{2\dot A f'}{Ar}.                    \tag{2}
\]
At \(r=R\), \(A=s=1\), \(\dot A=\dot s=0\). The vector cone \(A\ge1,\ s\ge1,\ \dot A\ge0,\ \dot s\ge0\) is forward invariant in \(t\). On each compact subannulus one can treat \(f'(r)>0\) as the already known positive coefficient in the second equation. The locally Lipschitz system has each outward coordinate derivative nonnegative on the respective lower face; the usual first-exit argument after adding a small strictly inward perturbation, then passing to zero, proves invariance. Thus \(\ddot A,\ddot s\ge0\) as well.

In particular \(A(r)\ge1\) going inwards. This excludes any zero endpoint. At the regular center radial smoothness gives \(A'(0)=0\). Since \(\dot A\) was nonnegative and nondecreasing from zero, it is identically zero. The first equation in (2) now gives both \(s=1\) and \(W=0\) since \(s\ge1\). Therefore \(u=e^{ikd\cdot x}\) throughout, and \(V=0\).

**What worked.** Equatorial positivity alone drives a one-sided comparison of the amplitude and the relative stretch \(f/r\) inwards. Returning a positive radial-amplitude design smoothly to the center is incompatible with any nonzero contrast of a fixed nonnegative sign.

**Where it stops.** This rules out a concrete inverse-design strategy for a nonnegative transparent effective medium. It does not assert radial amplitude for general candidates, compactness of arbitrary perforated solids, or invisibility for any constructed medium. Spatially varying amplitude and phase inverse design without the nonnegativity constraint is discussed by [Vial and coauthors](https://arxiv.org/abs/1701.06021).
