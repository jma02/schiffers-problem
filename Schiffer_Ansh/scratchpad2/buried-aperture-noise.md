# One signed aperture measurement for buried obstacles, and a calibrated asymmetric example

Fix one plane wave and one positive frequency. Let \(D\) be a known sound-soft obstacle with far pattern \(T\). Assume all rivals \(K\) under consideration satisfy a full-column gap \(\|F_K-T\|_2\ge\gamma>0\). If their outgoing traces on one enclosing smooth reporting surface have a common \(H^{1/2}\) bound, **one real signed integral of the complex pattern on any prescribed nonempty open receiver aperture separates \(D\) uniformly from every rival**. The illumination, weight, and aperture are fixed before the rival is chosen. The aperture may miss the forward direction. In any dimension the same result holds on each measurable receiver set of positive surface measure.

The hypotheses hold for the planar [buried oscillation theorem](buried-oscillation-data-gap.md), including its simple trapped mode alternative on a fixed smooth filled Jordan core \(H\) with \(\lambda_2(H)>k^2\). Its earlier uncertainty about finite raw aperture receivers is resolved as well. The second-eigenvalue estimate bounds the full complex trace on a fixed reporting collar, although the field inside the core can be arbitrarily large. This also applies to variational rivals by filled smooth approximation. [Second-threshold bound](../scratchpad/one-wave-second-guard-threshold.md) · [Nonround guard and variational audit](nonround-second-guard-audit.md)

For its explicitly asymmetric example at \(k=6.3\), §3 below certifies a **numerical** full-column gap greater than \(0.94\) in the native normalization, followed by an actual degree-14 receiver weight, a missing angular interval and tolerances for errors in two readings. The arbitrary-aperture theorem does not require this numerical certificate. Its tolerance on a general small aperture can depend on the reporting bound.

The [continuous forward-window refinement](buried-forward-window.md) gives a separate explicit instrument needing no individual point sample in this example. Its degree-144 forward filter, combined with the same background weight, has a certified continuous angular noise tolerance of \(0.0017\).

## 1. Recover the separating real functional on a strict aperture

In a fixed physical convention let \(P(F)=\Re(cF(d))=\|F\|_2^2\) for a physical column, where \(c\) is the optical-theorem constant and \(d\) is forward. Write
\[
 J(f)=c f(d)-2\int f\,\overline T.
\]
For a physical difference \(f=F_K-T\), \(\Re J(f)=\|f\|_2^2\). The angular normalization in the power identity and the integral must agree.

Pass both scattered fields to a fixed large reporting sphere containing the two source regions. The trace transfer to that sphere is a bounded free exterior operation. Write \(f=Lh\), where \(L:X=H^{1/2}(\Gamma)\to C(S^{n-1})\) is the fixed outgoing trace-to-far map and \(\|h\|_X\le M\) for all rival differences. Green representation and the fixed exterior Dirichlet-to-Neumann map make \(Lh\) real analytic on the connected observation sphere, with complex trace pairings interpreted linearly. Let \(E\) have positive surface measure. The norm closure in \(X^*\) of the linear space of aperture functionals
\[
       h\longmapsto\int_E (Lh)\,\overline w,\qquad w\in L^2(E)
\]
contains \(J\circ L\). Indeed, any \(h\) annihilated by that space has \(Lh=0\) almost everywhere on \(E\), hence \(Lh=0\) everywhere by the zero-set theorem for real-analytic functions, and \(J(Lh)=0\). Hilbert-space orthogonal-complement duality gives the claimed **norm** closure. Choose \(w\) giving approximation error below \(\gamma^2/(2M)\). Then
\[
        \Re\int_E (F_K-T)\,\overline w>\gamma^2/2                 \tag{1}
\]
for every rival. A single real readout suffices. An additive error of \(L^2(E)\) norm strictly below \(\gamma^2/(4\|w\|_2)\) permits midpoint classification against the exact stored reference. For an open aperture, density allows \(w\in C_c^\infty(E)\). Applying the same annihilator argument to point evaluations on any uniqueness set for real-analytic far patterns gives a finite signed sum of raw receivers instead. For an open planar arc one such set consists of any sequence of distinct points accumulating inside it.

**What worked.** Approximating the forward term and the full angular term together produces an actual separator supported entirely on the prescribed aperture. The uniform exterior trace controls the approximation simultaneously for all of the possibly resonant cores. **What failed.** A norm bound in \(L^2\) on far columns alone does not give this aperture synthesis: \(L^2\) tests supported on a strict aperture cannot approximate the full optical functional over arbitrary angular data with power bounds. The chosen receiver need not have a nonnegative real density.

## 2. Explicit angular rows and their noise amplification

In the plane use \(d\theta/(2\pi)\) and the normalization \(y=-F/c_k,\ c_k=e^{i\pi/4}/\sqrt{8\pi k}\). Here \(P(y)=-4\Im y(d)\), so use \(c=4i\) above. Let a closed subarc of the desired aperture have angular length \(0<a\le\pi\). At \(N+1=2m+1\) equally spaced angles \(\theta_j\) including its endpoints let \(z_j=e^{i\theta_j}\). The Laurent interpolation functions and a bound for their sum on the full observation circle are
\[
 p_j(\theta)=e^{im(\theta_j-\theta)}
     \prod_{h\ne j}\frac{e^{i\theta}-z_h}{z_j-z_h},
 \qquad \sum_j |p_j(\theta)|\le \Lambda=(2\pi e/a)^{2m}.
\]
The chord denominators have modulus at least \(2a|j-h|/(\pi N)\), the numerators at most \(2\), and \(\sum_{j=0}^N(j!(N-j)!)^{-1}=2^N/N!\). Thus the finite complex weights are specified directly by \(J(p_j)\), with the scalar reading \(\Re\sum_j J(p_j)y(\theta_j)\). Interpolation is exact on Laurent degrees at most \(m\). If \(T_m\) is a uniform bound for \(\sum_{|l|>m}|\widehat f_l|\) over rival differences, then
\[
 \left|J(f)-\sum_j J(p_j)f(\theta_j)\right|
 \le (4+2\|T\|_2)(1+\Lambda)T_m.                              \tag{2}
\]
Noise of modulus at most \(\eta\) per raw sample adds at most \((4+2\|T\|_2)\Lambda\eta\). These follow by the sup norm of \(J\) and the Lebesgue bound. For every fixed imaginary strip width \(s>0\), the fixed reporting trace bound and the complex plane kernels in Green's representation give a uniform strip bound \(M_s\) for \(f\); the normal derivative of the kernel is also bounded on this compact strip modulo real periodicity. Thus \(T_m\le2 M_s e^{-s(m+1)}/(1-e^{-s})\) by shifting Fourier integrals. Taking \(s>2\log(2\pi e/a)\) makes the right side of (2) tend to zero. This proves that the rows eventually work on arbitrarily short fixed apertures.

To implement this row with one angular integral, replace each point value by an average against a nonnegative unit-mass density supported within \(\delta\) of its node, still inside the aperture. The normalized truncated circular Gaussian \(\exp[\tau(\cos(\theta-\theta_j)-1)]\) times the indicator of this interval is one choice, with any fixed \(\tau\ge0\). If \(B\) bounds \(|f'|\), replacing all the samples changes the scalar by at most \((4+2\|T\|_2)\Lambda B\delta\). Cauchy's formula and the strip bound supply \(B\). The weighted sum of these positive windows, with the stated complex coefficients, is a single fixed receiver density. The separate forward reading has been synthesized from the arc as part of these rows.

## 3. A numerical guard beyond the first resonance

Take the centered unit disk, \(k=6.3\), and the closed guard \(B_{1/2}\). Angular coordinates below are relative to the incident direction. Denote the disk column by \(y_0\). Every admissible \(K\subset B_{1/2}\), including disconnected and trapping configurations, satisfies
\[
                   \|y_K-y_0\|_{L^2(d\theta/(2\pi))}>0.95.     \tag{3}
\]
Here are the proof and independent constants. For the exterior expansion in \(H_n^{(1)}(kr)e^{il\theta}\), the scattered coefficients are \(b_l=-(i/4)i^{|l|}\widehat y_l\), and for the disk \(b_n^0=-i^n J_n(k)/H_n^{(1)}(k)=b_{-n}^0\). In a real phase \(\phi\) let \(h_l\) be the coefficient of the irregular radial wave \(Y_{|l|}\), obtained by real-function projection of \(i e^{-i\phi}b_l\). In particular \(h_{-l}=\overline{h_l}\). Set \(z=3.15,\ t=1.85,\ s_l=t-Y_{|l|}(z)/J_{|l|}(z)\), \(B=\|y_K\|_2/4\),
\[
 A^2=\max_{\text{even or odd}}\sum_{l\text{ of that parity}}s_l^{-1},
 \quad C=\tfrac12(t+\sqrt{1+t^2})B^2,\quad H=(A+\sqrt{A^2+4C})/2 .
\]
All \(s_l>0\). The filled guard disk has just one Dirichlet mode below \(k^2\), and no mode equal to it. One real phase eliminates the negative direction in the energy of the physical zero extension minus its regular disk lift. Its exact outer flux and the \(J,Y\) Wronskian give \(\sum_l s_l|h_l|^2\le H^2\). This is the established one-negative-mode inequality, with the incident plane at unit amplitude. [Energy proof and normalization](../scratchpad/oval-antipodal-circumradius.md)

If (3) fails, Parseval gives \(B\le\|y_0\|_2/4+0.95/4\). The projection \((\sqrt2\Re h_6,\sqrt2\Re h_7)\) must belong to the centered ellipse with semiaxes \(H/\sqrt{s_6}\), \(H/\sqrt{s_7}\). Its distance from the same-phase disk projection is at most \(0.95/4\) by Parseval and real orthogonal projection. As the phase varies, the disk projections sweep the **boundary** of the ellipse whose matrix has rows \(\sqrt2(\Re b_n^0,\Im b_n^0)\), \(n=6,7\), up to a common orthogonal change of phase coordinates. For a unit direction \((\cos v,\sin v)\) the disk ellipse support function minus the rival ellipse support function is
\[
 \sqrt2\,|b_6^0\cos v+b_7^0\sin v|
     -H\sqrt{\cos^2v/s_6+\sin^2v/s_7}>0.2390044>0.95/4.
\]
Thus even the rival ellipse enlarged by the radius-\(0.95/4\) disk lies strictly inside the target ellipse. This contradicts the phase projection lying within that distance of the target's boundary. The strict margins persist on a slightly larger guard radius, covering contacts with the stated closed disk. Fixed compact variational rivals pass by smooth approximation.

The 100-bit Arb check bounds \(H<5.259,\ s_6>292,\ s_7>4230\), and verifies the support inequality on the entire angle circle by a Lipschitz enclosure on 4096 intervals. It sums through Bessel order 31, propagates \(Y_n<-1\) for both arguments by recurrence, and bounds the remaining \(J_n\) by \((x/2)^n/n!\). [Guard checker](buried_aperture_guard_check.py)

**What worked.** Two high-order disk modes have independent complex phases. Every guarded rival has one common real-phase choice with a much smaller two-mode support ellipse. An estimate based only on one order loses this rank condition. This gives an explicit discrepancy in physical far data even at a frequency supporting a ground-resonant trapped chamber.

## 4. A Gaussian-tapered weight with absolute noise tolerances

Use the asymmetric true wall \(\rho^3=1+10^{-11}(3+\cos2\theta+\cos3\theta+\sin3\theta)\) from the [sign example](buried-oscillation-data-gap.md), with every prescribed incidence at \(k=6.3\). An explicitly eccentric allowed core is \(\overline B_{0.48}((0.02,0))\subset\overline B_{1/2}\), with the same guarantees for the entire closed half-radius guard. Both can contain a cavity of radius \(j_{0,1}/6.3\) with an exactly resonant ground mode in the closed-wall limit.

The outgoing difference between the true-wall and disk solutions has boundary value \(g\) of sup norm \(\le1600\epsilon\), Neumann data of arclength \(L^2\) norm \(\le500000\epsilon\) and wall length \(<7\), \(\epsilon=10^{-11}\). The comparison estimates there apply at \(k=6.3\) in every direction. The far Green formula with both boundary terms gives \(\|y_D-y_0\|_\infty\le(\sqrt7\,500000+7k\,1600)\epsilon<0.000015\). Consequently (3) puts every rival at distance \(>0.94\) from this actual \(D\). [Exterior comparison with all constants](winding-example.md)

In angular coordinates measured from \(d\), remove the interval \((0.436-0.006,0.436+0.006)\) and call the remaining aperture \(E\). Form the degree-14 truncation \(T_{14}\) of
\[
 y_0(\theta)=\sum_{n\ge0}(2-\delta_{n0})
                  [-4i J_n(6.3)/H_n^{(1)}(6.3)]\cos(n\theta).
\]
Use the fixed weight \(w(\theta)={\bf1}_E(\theta)\exp[(\cos\theta-1)/500]T_{14}(\theta)\). The 128-bit checker yields \(\|w-y_D\|_2<0.367\), \(\|w\|_2<10.75\). The missing arc costs \(<0.324\) in angular-mean \(L^2\), the positive Gaussian taper costs \(<0.043\) and the degree cutoff costs \(<10^{-6}\). The bound for the missing arc uses \(|y_0(0.436)|<6.57,\ \|y_0'\|_\infty<139\). [Weight and noise checker](buried_aperture_weight_check.py)

For \(f=y_K-y_D,\ x=\|f\|_2\), the actual calibrated reading is
\[
 R(f)=-4\Im f(d)-2\Re\int_E f(\theta)\overline{w(\theta)}\,\frac{d\theta}{2\pi}
       \ge x\big(x-2\|w-y_D\|_2\big)>0.20 .
\]
The checker retains the unrounded bounds from (3) and the aperture calculation in proving \(0.20\). If the forward error has modulus at most \(0.005\) and the angular-mean \(L^2(E)\) error is at most \(0.002\), then the measured \(R\) changes by less than \(0.064\). With the true reference stored exactly, threshold \(0.10\) separates every buried rival from the true host even under these errors. No estimate on the rival's internal field is used to calibrate this numerical reading. The generic one-aperture result in §§1–2 can also absorb the separate forward point, at the cost of its interpolation constants.

**What worked.** The explicit mode gap quantifies the angular energy that can be omitted and the error from a specified taper. **Where it stops.** The calibrated integral has a known complex trigonometric factor multiplying its Gaussian. An unmodified positive Gaussian is a different receiver, for which these bounds give no such comparison. On a very short arbitrary arc the interpolation proof establishes strictly positive separation but does not supply a comparably practical numerical tolerance.
